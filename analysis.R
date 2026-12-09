# =============================================================================
#  Heterogeneidad espacial de la densidad de accidentes de tránsito con
#  Random Forest geográficamente ponderado (manuscrito 9650)
#
#  Script reproducible de la versión revisada. Atiende las observaciones
#  1 a 5 del editor y genera el material para el repositorio (observación 9).
#
#   1. Comparación justa: todos los modelos se evalúan con el mismo esquema
#      (validación cruzada espacial por bloques y aleatoria, con repeticiones)
#      y se separan las métricas de AJUSTE de las de PREDICCIÓN.
#   2. Línea base: modelo nulo, binomial negativa con offset de área y GWR.
#   3. Especificación del GWRF: selección del ancho de banda, sensibilidad al
#      ancho de banda y estabilidad de la importancia local entre semillas.
#   4. Colinealidad: correlaciones, VIF e importancia por permutación sobre
#      datos retenidos, individual y por grupos de variables.
#   5. Exposición: elasticidad de los conteos respecto al área y a la
#      longitud vial, tasa por km de vía, barrios pequeños y sin accidentes,
#      e I de Moran de los residuos de todos los modelos.
#
#  Todas las métricas se calculan en la MISMA escala: log(TCD + 1).
#  Salidas: carpeta DIR_SAL (tablas .csv, figuras .png, parámetros y datos).
# =============================================================================

# ---- 0. Configuración --------------------------------------------------------

paquetes <- c("sf", "spdep", "ranger", "SpatialML", "GWmodel", "MASS",
              "ggplot2", "dplyr", "tidyr", "patchwork")
faltan <- paquetes[!vapply(paquetes, requireNamespace, logical(1), quietly = TRUE)]
if (length(faltan) > 0) install.packages(faltan)
suppressPackageStartupMessages(
  invisible(lapply(paquetes, library, character.only = TRUE)))
select <- dplyr::select  # MASS también exporta select()

RUTA_DATOS  <- "data/BD_final.geojson"    # ajustar la ruta si es necesario
DIR_SAL     <- "resultados_revision"

MODO_RAPIDO <- FALSE   # TRUE = prueba rápida (pocas repeticiones)

SEMILLA          <- 2026
K_FOLDS          <- 10                        # bloques / pliegues
N_REP            <- if (MODO_RAPIDO) 2 else 10 # repeticiones de la VC principal
N_REP_SENS       <- if (MODO_RAPIDO) 1 else 3  # repeticiones en sensibilidades
N_SEMILLAS_GWRF  <- if (MODO_RAPIDO) 2 else 5  # semillas para estabilidad local
N_SEMILLAS_RF    <- 10     # semillas para la importancia global OOB
BW_GRID          <- c(50, 75, 100, 125, 150)  # vecinos (kernel adaptativo)
BW_GWRF          <- NULL   # NULL = seleccionar con grf.bw(); o fijar p. ej. 100
NTREE_RF         <- 750
NTREE_GWRF       <- 500
N_PERM           <- 5      # permutaciones por variable en importancia retenida
K_VECINOS_MORAN  <- 4      # k vecinos más cercanos para el I de Moran
N_HILOS          <- max(1, parallel::detectCores() - 1)

dir.create(DIR_SAL, showWarnings = FALSE)
dir.create(file.path(DIR_SAL, "figuras"), showWarnings = FALSE)
guardar <- function(df, nombre) {
  write.csv(df, file.path(DIR_SAL, nombre), row.names = FALSE)
}
reloj <- function(...) message(format(Sys.time(), "%H:%M:%S"), "  ", ...)
t_inicio <- Sys.time()

# ---- 1. Datos ----------------------------------------------------------------

reloj("Leyendo datos")
X <- read_sf(RUTA_DATOS)
d <- st_drop_geometry(X)
cent <- suppressWarnings(st_coordinates(st_centroid(st_geometry(X))))

vias_km <- with(d, (residential_len_m + tertiary_len_m + secondary_len_m +
                    primary_len_m + trunk_len_m) / 1000)

# Transformaciones iguales a las del manuscrito original
datos <- data.frame(
  NOMBRE    = d$NOMBRE,
  n_acc     = d$n_accidentes,
  area_km2  = d$area_km2,
  vias_km   = vias_km,
  TCD       = d$dens_acc,
  logTCD    = log1p(d$dens_acc),
  RES_PROP  = d$prop_res,
  COM_PROP  = sqrt(d$prop_com),
  MPI       = d$IPM,
  TRUNK_DEN = log1p(d$dens_trunk),
  PRIM_DEN  = log1p(d$dens_primary),
  SEC_DEN   = log1p(d$dens_secondary),
  TER_DEN   = log1p(d$dens_tertiary),
  RESRD_DEN = log1p(d$dens_residential),
  INT_DEN   = log1p(d$dens_intersec2),
  SIG_DEN   = log1p(d$dens_semaforos),
  ANI       = d$ANI_2021,
  IOIEP     = d$IOIEP_pixel,
  cx        = cent[, 1],
  cy        = cent[, 2]
)
n <- nrow(datos)

PRED <- c("RES_PROP", "COM_PROP", "MPI", "TRUNK_DEN", "PRIM_DEN", "SEC_DEN",
          "TER_DEN", "RESRD_DEN", "INT_DEN", "SIG_DEN", "ANI", "IOIEP")
FORM    <- reformulate(PRED, "logTCD")
FORM_NB <- as.formula(paste("n_acc ~", paste(PRED, collapse = " + "),
                            "+ offset(log(area_km2))"))

# Dimensiones del manuscrito (para importancia por grupos)
DIMENSIONES <- list(
  "Uso del suelo"          = c("RES_PROP", "COM_PROP"),
  "Socioeconómica"         = c("MPI"),
  "Jerarquía vial"         = c("TRUNK_DEN", "PRIM_DEN", "SEC_DEN", "TER_DEN",
                               "RESRD_DEN"),
  "Complejidad y control"  = c("INT_DEN", "SIG_DEN"),
  "Ambiental (sensores)"   = c("ANI", "IOIEP")
)

# Matriz de pesos espaciales (la misma para todos los I de Moran)
lw <- nb2listw(knn2nb(knearneigh(cent, k = K_VECINOS_MORAN)), style = "W")

moran_df <- function(x, etiqueta) {
  m <- moran.test(x, lw, zero.policy = TRUE)
  data.frame(Serie = etiqueta, I = unname(m$estimate[1]),
             E_I = unname(m$estimate[2]), z = unname(m$statistic),
             p = m$p.value)
}

# ---- 2. Descripción de la variable dependiente (obs. 5) ----------------------

reloj("Descripción de la variable dependiente")
desc <- data.frame(
  Indicador = c("Barrios", "Accidentes totales", "CRS",
                "Barrios con 0 accidentes", "Barrios con 1 accidente",
                "Área mínima (m2)", "Área mediana (m2)",
                "Área mediana barrios con 0 accidentes (m2)",
                "Área mediana barrios con >0 accidentes (m2)",
                "TCD mediana (acc/km2)", "TCD máxima (acc/km2)",
                "Barrios sin vías OSM"),
  Valor = c(n, sum(datos$n_acc), st_crs(X)$input,
            sum(datos$n_acc == 0), sum(datos$n_acc == 1),
            round(min(datos$area_km2) * 1e6), round(median(datos$area_km2) * 1e6),
            round(median(datos$area_km2[datos$n_acc == 0]) * 1e6),
            round(median(datos$area_km2[datos$n_acc > 0]) * 1e6),
            round(median(datos$TCD), 1), round(max(datos$TCD), 1),
            sum(datos$vias_km == 0))
)
guardar(desc, "T0_descripcion_datos.csv")

moran_y <- rbind(moran_df(datos$TCD, "TCD"),
                 moran_df(datos$logTCD, "log(TCD+1)"))
guardar(moran_y, "T0b_moran_variable_dependiente.csv")

# ---- 3. Colinealidad (obs. 4) ------------------------------------------------

reloj("Colinealidad")
Xp <- datos[PRED]
cor_p <- cor(Xp)
cor_s <- cor(Xp, method = "spearman")
vif <- vapply(PRED, function(v) {
  r2 <- summary(lm(reformulate(setdiff(PRED, v), v), data = Xp))$r.squared
  1 / (1 - r2)
}, numeric(1))

guardar(data.frame(Variable = PRED, round(cor_p, 3)), "T1_correlaciones_pearson.csv")
guardar(data.frame(Variable = PRED, round(cor_s, 3)), "T1b_correlaciones_spearman.csv")
guardar(data.frame(Variable = PRED, VIF = round(vif, 2)), "T1c_VIF.csv")

pares <- which(abs(cor_p) >= 0.5 & upper.tri(cor_p), arr.ind = TRUE)
pares_df <- data.frame(Var1 = PRED[pares[, 1]], Var2 = PRED[pares[, 2]],
                       r = round(cor_p[pares], 3))
guardar(pares_df[order(-abs(pares_df$r)), ], "T1d_pares_correlacion_mayor_0.5.csv")

# Grupos de variables correlacionadas: enlace completo sobre 1-|r|, corte 0.5
# (dentro de cada grupo todos los pares tienen |r| >= 0.5)
grupo_cor <- cutree(hclust(as.dist(1 - abs(cor_p)), method = "complete"), h = 0.5)
GRUPOS_COR <- split(names(grupo_cor), grupo_cor)
GRUPOS_COR <- GRUPOS_COR[lengths(GRUPOS_COR) > 1]
names(GRUPOS_COR) <- vapply(GRUPOS_COR, paste, character(1), collapse = " + ")

# ---- 4. Funciones de modelación ---------------------------------------------

metricas <- function(obs, pred) {
  e <- obs - pred
  c(R2 = 1 - sum(e^2) / sum((obs - mean(obs))^2),
    MSE = mean(e^2), RMSE = sqrt(mean(e^2)), MAE = mean(abs(e)))
}

# RF: mtry y min.node.size por error OOB dentro de los datos de entrenamiento
GRID_RF <- expand.grid(mtry = c(floor(sqrt(length(PRED))),
                                floor(length(PRED) / 3),
                                floor(length(PRED) / 2)),
                       min.node.size = c(5, 10, 20))

ajustar_rf <- function(train, semilla, form = FORM, importancia = "impurity") {
  oob <- apply(GRID_RF, 1, function(g)
    ranger(form, data = train, num.trees = 500, mtry = g[["mtry"]],
           min.node.size = g[["min.node.size"]], seed = semilla,
           num.threads = N_HILOS)$prediction.error)
  mejor <- GRID_RF[which.min(oob), ]
  ranger(form, data = train, num.trees = NTREE_RF, mtry = mejor$mtry,
         min.node.size = mejor$min.node.size, importance = importancia,
         seed = semilla, num.threads = N_HILOS)
}
pred_rf <- function(modelo, nuevos) predict(modelo, nuevos)$predictions

# Regresión lineal (MCO) sobre log(TCD + 1): contraparte global de la GWR
ajustar_mco <- function(train) lm(FORM, data = train)
pred_mco <- function(modelo, nuevos) unname(predict(modelo, newdata = nuevos))

# Binomial negativa sobre el conteo con offset log(área) = modelo de densidad.
# Los predictores se estandarizan con las medias y DE del entrenamiento (no
# cambia el modelo, pero asegura la convergencia de glm.nb).
estandarizar <- function(df, ref) {
  for (v in PRED) df[[v]] <- (df[[v]] - mean(ref[[v]])) / sd(ref[[v]])
  df
}
ajustar_nb <- function(train, formula = FORM_NB) {
  # En algunos pliegues glm.nb informa no convergencia de la alternancia
  # theta/beta, pero los coeficientes son idénticos con 100 o 500 iteraciones
  # (verificado); por eso las advertencias se silencian.
  m <- suppressWarnings(MASS::glm.nb(formula, data = estandarizar(train, train),
                                     control = glm.control(maxit = 100)))
  m$ref <- train[PRED]
  m
}
# Para comparar en la misma escala, la predicción de la BN es el valor
# esperado de log(TCD + 1) bajo la distribución BN ajustada:
#   E[log(1 + Y/a)] = sum_y log(1 + y/a) * P(Y = y | mu, theta)
# (log(mu/a + 1) sobrestimaría sistemáticamente por la desigualdad de Jensen,
#  dada la fuerte sobredispersión).
esp_log_nb <- function(mu, theta, area) {
  vapply(seq_along(mu), function(i) {
    y_max <- qnbinom(1 - 1e-8, size = theta, mu = mu[i])
    yy <- 0:y_max
    sum(dnbinom(yy, size = theta, mu = mu[i]) * log1p(yy / area[i]))
  }, numeric(1))
}
pred_nb <- function(modelo, nuevos) {
  mu <- predict(modelo, newdata = estandarizar(nuevos, modelo$ref),
                type = "response")
  esp_log_nb(mu, modelo$theta, nuevos$area_km2)
}

# GWR (GWmodel): kernel bicuadrado adaptativo, ancho de banda por VC (LOO)
a_sp <- function(df) {
  SpatialPointsDataFrame(as.matrix(df[c("cx", "cy")]), df)
}
bw_gwr <- function(train) {
  invisible(capture.output(
    bw <- bw.gwr(FORM, data = a_sp(train), approach = "CV",
                 kernel = "bisquare", adaptive = TRUE)))
  bw
}
pred_gwr <- function(train, test, bw) {
  invisible(capture.output(
    p <- gwr.predict(FORM, data = a_sp(train), predictdata = a_sp(test),
                     bw = bw, kernel = "bisquare", adaptive = TRUE)))
  p$SDF$prediction
}

# GWRF (SpatialML). Se construye la llamada según los argumentos que acepte
# la versión instalada del paquete. En la validación cruzada se usa
# importance = "impurity" (rápida): las versiones antiguas de grf() fallan
# con importance = "none". La importancia no altera las predicciones.
ajustar_gwrf <- function(train, bw, mtry, semilla, importancia = "permutation") {
  args <- list(formula = FORM, dframe = train[c("logTCD", PRED)],
               bw = min(bw, nrow(train) - 1), kernel = "adaptive",
               coords = as.matrix(train[c("cx", "cy")]), ntree = NTREE_GWRF,
               mtry = mtry, importance = importancia, nthreads = N_HILOS,
               forests = TRUE)
  if ("print.results" %in% names(formals(grf))) args$print.results <- FALSE
  set.seed(semilla)
  invisible(capture.output(modelo <- suppressMessages(do.call(grf, args))))
  modelo
}
predict_grf <- utils::getFromNamespace("predict.grf", "SpatialML")
pred_gwrf <- function(modelo, nuevos, local_w = 1) {
  invisible(capture.output(
    p <- predict_grf(modelo, new.data = nuevos, x.var.name = "cx",
                 y.var.name = "cy", local.w = local_w,
                 global.w = 1 - local_w)))
  p
}

# Importancia por permutación sobre datos retenidos (aumento del MSE).
# Las variables de un mismo grupo se permutan con el mismo orden de filas.
imp_retenida <- function(modelo, test, grupos) {
  base <- mean((test$logTCD - pred_rf(modelo, test))^2)
  vapply(grupos, function(vars) {
    mean(replicate(N_PERM, {
      tp <- test
      idx <- sample(nrow(tp))
      tp[vars] <- tp[idx, vars, drop = FALSE]
      mean((tp$logTCD - pred_rf(modelo, tp))^2) - base
    }))
  }, numeric(1))
}

crear_pliegues <- function(esquema, r) {
  set.seed(SEMILLA + r)
  if (esquema == "Espacial por bloques") {
    kmeans(datos[c("cx", "cy")], centers = K_FOLDS, nstart = 25)$cluster
  } else {
    sample(rep_len(seq_len(K_FOLDS), n))
  }
}

# ---- 5. Ajuste con todos los datos (métricas de AJUSTE) ---------------------

reloj("Ajuste con todos los datos")
y <- datos$logTCD
ajuste <- list()

ajuste[["Nulo (media)"]] <- rep(mean(y), n)

mco_full <- ajustar_mco(datos)
ajuste[["MCO"]] <- pred_mco(mco_full, datos)

nb_full <- ajustar_nb(datos)
ajuste[["Binomial negativa"]] <- pred_nb(nb_full, datos)

pois_full <- suppressWarnings(glm(FORM_NB, data = estandarizar(datos, datos),
                                  family = poisson))
dispersion_pois <- sum(residuals(pois_full, type = "pearson")^2) /
  df.residual(pois_full)

bw_gwr_full <- bw_gwr(datos)
invisible(capture.output(
  gwr_full <- gwr.basic(FORM, data = a_sp(datos), bw = bw_gwr_full,
                        kernel = "bisquare", adaptive = TRUE)))
ajuste[["GWR"]] <- gwr_full$SDF$yhat

rf_full <- ajustar_rf(datos, SEMILLA, importancia = "permutation")
MTRY   <- rf_full$mtry
NODE   <- rf_full$min.node.size
ajuste[["RF"]] <- pred_rf(rf_full, datos)

# Ancho de banda del GWRF
if (is.null(BW_GWRF)) {
  reloj("Seleccionando ancho de banda del GWRF con grf.bw()")
  set.seed(SEMILLA)
  invisible(capture.output(
    sel_bw <- suppressMessages(grf.bw(FORM, dataset = datos[c("logTCD", PRED)],
                                      kernel = "adaptive",
                                      coords = as.matrix(datos[c("cx", "cy")]),
                                      bw.min = 40, bw.max = 160, step = 10,
                                      trees = NTREE_GWRF, mtry = MTRY,
                                      nthreads = N_HILOS))))
  BW_GWRF <- sel_bw$Best.BW
  guardar(sel_bw$tested.bandwidths, "T6a_grf_bw_seleccion.csv")
}
reloj("Ancho de banda GWRF = ", BW_GWRF, " vecinos")

gwrf_full <- ajustar_gwrf(datos, BW_GWRF, MTRY, SEMILLA)
ajuste[["GWRF"]] <- gwrf_full$LGofFit$LM_yfitPred

tabla_ajuste <- do.call(rbind, lapply(names(ajuste), function(m)
  data.frame(Modelo = m, Tipo = "Ajuste (mismos datos de entrenamiento)",
             t(metricas(y, ajuste[[m]])))))
tabla_ajuste <- rbind(
  tabla_ajuste,
  data.frame(Modelo = "RF", Tipo = "Fuera de bolsa (OOB)",
             t(metricas(y, rf_full$predictions))),
  data.frame(Modelo = "GWRF", Tipo = "Fuera de bolsa (OOB, bosques locales)",
             t(metricas(y, gwrf_full$LGofFit$LM_yfitOOB))))
guardar(tabla_ajuste, "T2_metricas_ajuste.csv")

# ---- 6. Validación cruzada repetida (métricas de PREDICCIÓN) ----------------

ESQUEMAS <- c("Espacial por bloques", "Aleatoria")
MODELOS  <- c("Nulo (media)", "Binomial negativa", "MCO", "GWR", "RF", "GWRF",
              "GWRF mixto (0.5 local + 0.5 global)")
BW_SENS  <- setdiff(BW_GRID, BW_GWRF)

pred_cv   <- list()   # predicciones por esquema, repetición y modelo
imp_cv    <- list()   # importancia retenida del RF (VC espacial)
sens_bw   <- list()   # GWRF con otros anchos de banda (VC espacial)
info_fold <- list()

for (esq in ESQUEMAS) {
  for (r in seq_len(N_REP)) {
    reloj("VC ", esq, " - repetición ", r, "/", N_REP)
    pliegue <- crear_pliegues(esq, r)
    P <- matrix(NA_real_, n, length(MODELOS), dimnames = list(NULL, MODELOS))
    P_bw <- matrix(NA_real_, n, length(BW_SENS),
                   dimnames = list(NULL, paste0("bw_", BW_SENS)))
    hacer_sens <- esq == "Espacial por bloques" && r <= N_REP_SENS

    for (k in seq_len(K_FOLDS)) {
      te <- which(pliegue == k)
      train <- datos[-te, ]
      test  <- datos[te, ]
      semilla_k <- SEMILLA + 100 * r + k

      P[te, "Nulo (media)"] <- mean(train$logTCD)

      P[te, "MCO"] <- pred_mco(ajustar_mco(train), test)

      nb_k <- tryCatch(ajustar_nb(train), error = function(e) NULL)
      if (!is.null(nb_k)) P[te, "Binomial negativa"] <- pred_nb(nb_k, test)

      bw_k <- tryCatch(bw_gwr(train), error = function(e) NA)
      P[te, "GWR"] <- tryCatch(pred_gwr(train, test, bw_k),
                               error = function(e) NA)

      rf_k <- ajustar_rf(train, semilla_k)
      P[te, "RF"] <- pred_rf(rf_k, test)

      gwrf_k <- ajustar_gwrf(train, BW_GWRF, rf_k$mtry, semilla_k,
                             importancia = "impurity")
      P[te, "GWRF"] <- pred_gwrf(gwrf_k, test, local_w = 1)
      P[te, "GWRF mixto (0.5 local + 0.5 global)"] <-
        pred_gwrf(gwrf_k, test, local_w = 0.5)

      info_fold[[length(info_fold) + 1]] <- data.frame(
        Esquema = esq, Rep = r, Pliegue = k, n_test = length(te),
        bw_GWR = bw_k, mtry_RF = rf_k$mtry, node_RF = rf_k$min.node.size)

      if (esq == "Espacial por bloques") {
        set.seed(semilla_k)
        grupos_ind <- setNames(as.list(PRED), PRED)
        imp_cv[[length(imp_cv) + 1]] <- data.frame(
          Rep = r, Pliegue = k,
          Tipo = c(rep("Variable", length(PRED)),
                   rep("Dimensión", length(DIMENSIONES)),
                   rep("Grupo correlacionado", length(GRUPOS_COR))),
          Elemento = c(PRED, names(DIMENSIONES), names(GRUPOS_COR)),
          DeltaMSE = c(imp_retenida(rf_k, test, grupos_ind),
                       imp_retenida(rf_k, test, DIMENSIONES),
                       imp_retenida(rf_k, test, GRUPOS_COR)))
      }

      if (hacer_sens) {
        for (b in BW_SENS) {
          g_b <- ajustar_gwrf(train, b, rf_k$mtry, semilla_k, importancia = "impurity")
          P_bw[te, paste0("bw_", b)] <- pred_gwrf(g_b, test, local_w = 1)
        }
      }
    }

    pred_cv[[length(pred_cv) + 1]] <- data.frame(
      Esquema = esq, Rep = r, id = seq_len(n), obs = y, P, check.names = FALSE)
    if (hacer_sens) {
      sens_bw[[length(sens_bw) + 1]] <- data.frame(
        Rep = r, id = seq_len(n), obs = y, P_bw,
        bw_principal = P[, "GWRF"], RF = P[, "RF"], check.names = FALSE)
    }
  }
}

pred_cv  <- do.call(rbind, pred_cv)
info_fold <- do.call(rbind, info_fold)
guardar(info_fold, "T3c_info_pliegues.csv")

# Métricas por repetición (se calculan sobre las n predicciones de cada rep.)
cv_largo <- pred_cv |>
  pivot_longer(all_of(MODELOS), names_to = "Modelo", values_to = "pred")

met_rep <- cv_largo |>
  group_by(Esquema, Rep, Modelo) |>
  summarise(n_na = sum(is.na(pred)),
            as.data.frame(t(metricas(obs[!is.na(pred)], pred[!is.na(pred)]))),
            .groups = "drop")
guardar(met_rep, "T3b_metricas_prediccion_por_repeticion.csv")

resumen_cv <- met_rep |>
  pivot_longer(c(R2, MSE, RMSE, MAE), names_to = "Metrica") |>
  group_by(Esquema, Modelo, Metrica) |>
  summarise(Media = mean(value), DE = sd(value),
            P2.5 = quantile(value, 0.025), P97.5 = quantile(value, 0.975),
            .groups = "drop") |>
  mutate(Modelo = factor(Modelo, levels = MODELOS)) |>
  arrange(Esquema, Metrica, Modelo)
guardar(resumen_cv, "T3_metricas_prediccion_resumen.csv")

# ---- 7. I de Moran de los residuos (obs. 5) ----------------------------------

reloj("I de Moran de residuos")
pred_media_cv <- cv_largo |>
  group_by(Esquema, Modelo, id) |>
  summarise(pred = mean(pred, na.rm = TRUE), .groups = "drop")

moran_res <- do.call(rbind, c(
  lapply(names(ajuste)[-1], function(m)
    cbind(Modelo = m, moran_df(y - ajuste[[m]], "Residuos de ajuste"))),
  list(cbind(Modelo = "RF", moran_df(y - rf_full$predictions, "Residuos OOB")),
       cbind(Modelo = "GWRF",
             moran_df(gwrf_full$LGofFit$LM_ResOOB, "Residuos OOB"))),
  lapply(split(pred_media_cv, list(pred_media_cv$Esquema, pred_media_cv$Modelo)),
         function(s) {
           s <- s[order(s$id), ]
           if (all(is.na(s$pred)) || s$Modelo[1] == "Nulo (media)") return(NULL)
           cbind(Modelo = s$Modelo[1],
                 moran_df(y - s$pred, paste("Residuos VC", tolower(s$Esquema[1]))))
         })))
guardar(moran_res, "T4_moran_residuos.csv")

# ---- 8. Importancia global y colinealidad (obs. 4) ---------------------------

reloj("Importancia global")
imp_cv <- do.call(rbind, imp_cv)
imp_cv_res <- imp_cv |>
  group_by(Tipo, Elemento) |>
  summarise(DeltaMSE_media = mean(DeltaMSE), DeltaMSE_DE = sd(DeltaMSE),
            Prop_positiva = mean(DeltaMSE > 0), .groups = "drop")

# Importancia OOB promediada sobre varias semillas (mismos hiperparámetros)
imp_semillas <- sapply(seq_len(N_SEMILLAS_RF), function(s)
  ranger(FORM, data = datos, num.trees = NTREE_RF, mtry = MTRY,
         min.node.size = NODE, importance = "permutation",
         seed = SEMILLA + s, num.threads = N_HILOS)$variable.importance[PRED])
imp_oob <- data.frame(Variable = PRED, Imp_OOB = rowMeans(imp_semillas),
                      DE_OOB = apply(imp_semillas, 1, sd))
imp_tab <- imp_oob |>
  left_join(imp_cv_res |> filter(Tipo == "Variable") |>
              select(Variable = Elemento, Imp_VC_espacial = DeltaMSE_media,
                     DE_VC = DeltaMSE_DE, Prop_positiva),
            by = "Variable") |>
  mutate(Rango_OOB = rank(-Imp_OOB),
         Rango_VC = rank(-Imp_VC_espacial),
         VIF = round(vif[Variable], 2)) |>
  arrange(Rango_OOB)
guardar(imp_tab, "T5_importancia_global_RF.csv")
guardar(imp_cv_res |> filter(Tipo != "Variable"), "T5b_importancia_por_grupos.csv")
rho_imp <- cor(imp_tab$Imp_OOB, imp_tab$Imp_VC_espacial, method = "spearman")

# Variables para PDP y mapas: promedio del rango OOB y del rango sobre datos
# retenidos (prioriza las que son importantes en ambos cálculos; con OOB
# solo, las posiciones 4 a 6 quedan empatadas dentro del error entre semillas)
imp_tab$Rango_medio <- (imp_tab$Rango_OOB + imp_tab$Rango_VC) / 2
TOP4 <- imp_tab$Variable[order(imp_tab$Rango_medio, -imp_tab$Imp_OOB)][1:4]
TOP4 <- TOP4[order(match(TOP4, imp_tab$Variable))]   # se presentan en orden de importancia OOB

# ---- 9. GWRF: estabilidad de la importancia local (obs. 3) -------------------

reloj("Estabilidad de la importancia local del GWRF")
BW_TODOS <- sort(unique(c(BW_GRID, BW_GWRF)))
LI <- list()        # importancia local por ancho de banda y semilla
gof_bw <- list()
for (b in BW_TODOS) {
  for (s in seq_len(N_SEMILLAS_GWRF)) {
    g <- if (b == BW_GWRF && s == 1) gwrf_full else
      ajustar_gwrf(datos, b, MTRY, SEMILLA + s - 1)
    LI[[paste(b, s)]] <- as.matrix(g$Local.Variable.Importance[, PRED])
    gof_bw[[length(gof_bw) + 1]] <- data.frame(
      bw = b, semilla = s,
      R2_ajuste = metricas(y, g$LGofFit$LM_yfitPred)[["R2"]],
      R2_OOB_local = metricas(y, g$LGofFit$LM_yfitOOB)[["R2"]])
  }
}
gof_bw <- do.call(rbind, gof_bw)

media_li <- function(b) Reduce(`+`, LI[paste(b, seq_len(N_SEMILLAS_GWRF))]) /
  N_SEMILLAS_GWRF
LI_main <- media_li(BW_GWRF)

cor_pares <- function(mats, v) {
  cc <- combn(length(mats), 2, function(ij)
    cor(mats[[ij[1]]][, v], mats[[ij[2]]][, v], method = "spearman"))
  mean(cc)
}
top1 <- function(m) PRED[apply(m, 1, which.max)]
mats_main <- LI[paste(BW_GWRF, seq_len(N_SEMILLAS_GWRF))]
tops_main <- sapply(mats_main, top1)
acuerdo_top1 <- mean(apply(tops_main, 1, function(t) max(table(t)) / length(t)))

estab <- data.frame(
  Variable = PRED,
  Rango_global_RF = match(PRED, imp_tab$Variable),
  Imp_local_media = colMeans(LI_main),
  Imp_local_DE_espacial = apply(LI_main, 2, sd),
  Prop_barrios_imp_no_positiva = colMeans(LI_main <= 0),
  Rho_entre_semillas = vapply(PRED, function(v) cor_pares(mats_main, v), numeric(1)))
for (b in setdiff(BW_TODOS, BW_GWRF)) {
  Lb <- media_li(b)
  estab[[paste0("Rho_vs_bw", b)]] <- vapply(PRED, function(v)
    cor(Lb[, v], LI_main[, v], method = "spearman"), numeric(1))
}
estab <- estab[order(estab$Rango_global_RF), ]
guardar(estab, "T7_estabilidad_importancia_local.csv")
guardar(gof_bw, "T6b_gwrf_ajuste_por_bw_y_semilla.csv")

dominante <- top1(LI_main)
guardar(data.frame(Variable = names(table(dominante)),
                   Barrios = as.integer(table(dominante))),
        "T7b_variable_localmente_dominante.csv")

# Sensibilidad al ancho de banda en VC espacial
sens_bw <- do.call(rbind, sens_bw)
sens_bw_res <- sens_bw |>
  rename(!!paste0("bw_", BW_GWRF) := bw_principal) |>
  pivot_longer(-c(Rep, id, obs), names_to = "Modelo", values_to = "pred") |>
  group_by(Modelo, Rep) |>
  summarise(as.data.frame(t(metricas(obs, pred))), .groups = "drop") |>
  group_by(Modelo) |>
  summarise(across(c(R2, RMSE, MAE), list(media = mean, de = sd)),
            .groups = "drop") |>
  mutate(bw = suppressWarnings(as.numeric(sub("bw_", "", Modelo))))
guardar(sens_bw_res, "T6_sensibilidad_bw_VC_espacial.csv")

# ---- 10. Exposición, barrios pequeños y sin accidentes (obs. 5) --------------

reloj("Sensibilidad de exposición")
# (a) Elasticidad del conteo respecto al área y a la longitud vial.
#     Si el coeficiente de log(área) es cercano a 1, la densidad por km2 es
#     una normalización adecuada. Se estima la BN por máxima verosimilitud
#     directa (optim), que coincide con glm.nb cuando este converge y es más
#     estable con exposiciones alternativas. Se usan los barrios con vías OSM
#     para que los AIC sean comparables.
nb_ml <- function(formula, data) {
  mf  <- model.frame(formula, data)
  Xm  <- model.matrix(formula, mf)
  yy  <- model.response(mf)
  off <- model.offset(mf)
  if (is.null(off)) off <- rep(0, length(yy))
  nll <- function(p) {
    mu <- exp(drop(Xm %*% p[-length(p)]) + off)
    -sum(dnbinom(yy, size = exp(p[length(p)]), mu = mu, log = TRUE))
  }
  p0 <- c(coef(lm.fit(Xm, log(yy + 0.5) - off)), log(0.5))
  o <- optim(p0, nll, method = "BFGS", control = list(maxit = 5000, reltol = 1e-14))
  o <- optim(o$par, nll, method = "Nelder-Mead", control = list(maxit = 20000, reltol = 1e-14))
  o <- optim(o$par, nll, method = "BFGS", control = list(maxit = 5000, reltol = 1e-14))
  k  <- length(o$par)
  se <- sqrt(diag(solve(optimHess(o$par, nll))))
  names(o$par) <- names(se) <- c(colnames(Xm), "log_theta")
  list(coef = o$par[-k], se = se[-k], theta = exp(o$par[k]),
       AIC = 2 * o$value + 2 * k, conv = o$convergence)
}
FORM_NB_LIBRE <- function(expo) as.formula(paste(
  "n_acc ~", paste(PRED, collapse = " + "), "+", expo))
con_vias <- datos$vias_km > 0
d_vias <- estandarizar(datos[con_vias, ], datos[con_vias, ])
expo_mod <- list(
  "BN offset log(área) [densidad por km2]" = "offset(log(area_km2))",
  "BN log(área) con coeficiente libre"     = "log(area_km2)",
  "BN offset log(km de vía) [tasa por km]" = "offset(log(vias_km))",
  "BN log(km de vía) con coeficiente libre" = "log(vias_km)")
expo_tab <- do.call(rbind, lapply(names(expo_mod), function(nm) {
  e <- expo_mod[[nm]]
  m <- nb_ml(FORM_NB_LIBRE(e), d_vias)
  libre <- !grepl("offset", e)
  b  <- if (libre) m$coef[[e]] else 1
  se <- if (libre) m$se[[e]] else NA
  data.frame(Modelo = nm, n = nrow(d_vias), Elasticidad = b,
             IC95_inf = b - 1.96 * se, IC95_sup = b + 1.96 * se,
             theta = m$theta, AIC = m$AIC, Convergencia_optim = m$conv)
}))
expo_tab$Dispersion_Pearson_Poisson <- c(dispersion_pois, NA, NA, NA)
guardar(expo_tab, "T8_exposicion_binomial_negativa.csv")

# (b) RF con respuestas o muestras alternativas: VC espacial + importancia
escenario_rf <- function(nombre, df, respuesta) {
  df$resp <- respuesta
  f <- reformulate(PRED, "resp")
  mets <- lapply(seq_len(N_REP_SENS), function(r) {
    set.seed(SEMILLA + r)
    pl <- kmeans(df[c("cx", "cy")], centers = K_FOLDS, nstart = 25)$cluster
    p <- numeric(nrow(df))
    for (k in seq_len(K_FOLDS)) {
      te <- which(pl == k)
      m <- ajustar_rf(df[-te, ], SEMILLA + 100 * r + k, form = f)
      p[te] <- predict(m, df[te, ])$predictions
    }
    metricas(df$resp, p)
  })
  mets <- do.call(rbind, mets)
  m_full <- ajustar_rf(df, SEMILLA, form = f, importancia = "permutation")
  imp <- m_full$variable.importance[PRED]
  data.frame(Escenario = nombre, n = nrow(df),
             R2_VC_espacial = mean(mets[, "R2"]),
             RMSE_VC_espacial = mean(mets[, "RMSE"]),
             R2_OOB = m_full$r.squared,
             Rho_importancia_vs_principal = cor(imp, imp_oob$Imp_OOB,
                                               method = "spearman"),
             Top4 = paste(names(sort(imp, decreasing = TRUE))[1:4], collapse = ", "))
}
umbral_area <- quantile(datos$area_km2, 0.10)
sens_tab <- rbind(
  escenario_rf("Principal: log(acc/km2 + 1)", datos, datos$logTCD),
  escenario_rf("Tasa por km de vía: log(acc/km + 1)", datos[con_vias, ],
               log1p(datos$n_acc[con_vias] / datos$vias_km[con_vias])),
  escenario_rf(sprintf("Sin el 10%% de barrios más pequeños (< %.0f m2)",
                       umbral_area * 1e6),
               datos[datos$area_km2 >= umbral_area, ],
               datos$logTCD[datos$area_km2 >= umbral_area]),
  escenario_rf("Sin barrios con 0 accidentes", datos[datos$n_acc > 0, ],
               datos$logTCD[datos$n_acc > 0]))
guardar(sens_tab, "T9_sensibilidad_respuesta_y_muestra.csv")

# ---- 11. Figuras -------------------------------------------------------------

reloj("Figuras")
tema <- theme_minimal(base_size = 10) +
  theme(axis.title = element_text(face = "bold"),
        panel.grid.minor = element_blank())
ggsave2 <- function(p, nombre, w = 7, h = 4.5) {
  ggsave(file.path(DIR_SAL, "figuras", nombre), p, width = w, height = h,
         dpi = 300, bg = "white")
}

# Las figuras se rotulan en inglés (idioma del manuscrito)
EN_MODELOS <- c("Nulo (media)" = "Null", "Binomial negativa" = "Negative binomial",
                "MCO" = "OLS", "GWR" = "GWR", "RF" = "RF", "GWRF" = "GWRF",
                "GWRF mixto (0.5 local + 0.5 global)" = "GWRF (mixed)")
EN_ESQUEMAS <- c("Espacial por bloques" = "Spatial block CV",
                 "Aleatoria" = "Random CV")

# Desempeño predictivo por modelo y esquema
p_cv <- met_rep |>
  filter(Modelo != "Nulo (media)") |>
  mutate(Modelo = factor(EN_MODELOS[Modelo], levels = EN_MODELOS[MODELOS]),
         Esquema = factor(EN_ESQUEMAS[Esquema], levels = EN_ESQUEMAS)) |>
  pivot_longer(c(R2, RMSE), names_to = "Metrica") |>
  ggplot(aes(Modelo, value, fill = Esquema)) +
  geom_boxplot(outlier.size = 0.8, width = 0.6) +
  facet_wrap(~ Metrica, scales = "free_y") +
  scale_fill_manual(values = c("#2c7bb6", "#fdae61")) +
  labs(x = NULL, y = NULL, fill = NULL) + tema +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "bottom")
ggsave2(p_cv, "F_desempeno_VC.png", w = 8, h = 4.5)

# Importancia global: OOB y datos retenidos (VC espacial)
p_imp <- imp_tab |>
  select(Variable, `OOB` = Imp_OOB, `Held-out (spatial block CV)` = Imp_VC_espacial) |>
  pivot_longer(-Variable, names_to = "Calculo") |>
  mutate(Variable = factor(Variable, levels = rev(imp_tab$Variable))) |>
  ggplot(aes(value, Variable, fill = Calculo)) +
  geom_col(position = position_dodge(0.75), width = 0.7) +
  geom_vline(xintercept = 0, linewidth = 0.3) +
  scale_fill_manual(values = c("#2c7fb8", "#fdae61")) +
  labs(x = "Permutation importance (increase in MSE)", y = NULL, fill = NULL) +
  tema + theme(legend.position = "bottom")
ggsave2(p_imp, "F_importancia_global.png", w = 6.5, h = 5)

# Perfiles de dependencia parcial (top 4) con distribución de los datos
pdp_var <- function(v) {
  rejilla <- seq(quantile(datos[[v]], 0.02), quantile(datos[[v]], 0.98),
                 length.out = 40)
  yhat <- vapply(rejilla, function(val) {
    tmp <- datos; tmp[[v]] <- val; mean(pred_rf(rf_full, tmp))
  }, numeric(1))
  ggplot(data.frame(x = rejilla, yhat = yhat), aes(x, yhat)) +
    geom_line(linewidth = 1, colour = "#d7301f") +
    geom_rug(data = datos, aes(x = .data[[v]]), inherit.aes = FALSE,
             alpha = 0.3, sides = "b") +
    labs(x = v, y = "Average prediction, log(TCD+1)") + tema
}
p_pdp <- wrap_plots(lapply(TOP4, pdp_var), ncol = 2) +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")")
ggsave2(p_pdp, "F_PDP_top4.png", w = 7, h = 6)

# Mapas de importancia local (media entre semillas, bw principal)
mapa_imp <- function(v) {
  Xm <- X; Xm$imp <- LI_main[, v]
  ggplot(Xm) + geom_sf(aes(fill = imp), colour = "grey70", linewidth = 0.1) +
    scale_fill_viridis_c(name = "Local\nimportance") + labs(title = v) +
    theme_void(base_size = 9) + theme(plot.title = element_text(face = "bold"))
}
p_mapas <- wrap_plots(lapply(TOP4, mapa_imp), ncol = 2) +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")")
ggsave2(p_mapas, "F_importancia_local_top4.png", w = 8, h = 7.5)

Xd <- X; Xd$dominante <- dominante
p_dom <- ggplot(Xd) + geom_sf(aes(fill = dominante), colour = "grey70", linewidth = 0.1) +
  scale_fill_brewer(palette = "Set2", name = "Locally dominant\npredictor") +
  theme_void(base_size = 9)
ggsave2(p_dom, "F_variable_dominante.png", w = 6.5, h = 5.5)

# Sensibilidad al ancho de banda
rf_ref <- resumen_cv |> filter(Esquema == "Espacial por bloques", Modelo == "RF",
                               Metrica == "R2")
p_bw <- bind_rows(
  sens_bw_res |> filter(!is.na(bw)) |>
    transmute(bw, R2 = R2_media, Serie = "Prediction (spatial block CV)"),
  gof_bw |> group_by(bw) |> summarise(R2 = mean(R2_OOB_local)) |>
    mutate(Serie = "OOB of local forests")) |>
  ggplot(aes(bw, R2, colour = Serie)) + geom_line() + geom_point() +
  geom_hline(yintercept = rf_ref$Media, linetype = 2) +
  annotate("text", x = min(BW_TODOS), y = rf_ref$Media, label = "RF (spatial block CV)",
           vjust = -0.5, hjust = 0, size = 3) +
  geom_vline(xintercept = BW_GWRF, linetype = 3, colour = "grey40") +
  scale_colour_manual(values = c("#2c7bb6", "#d7191c")) +
  labs(x = "Bandwidth (number of neighbours)", y = expression(R^2), colour = NULL) +
  tema + theme(legend.position = "bottom")
ggsave2(p_bw, "F_sensibilidad_bw.png", w = 6.5, h = 4.5)

# Mapa de calor de correlaciones
p_cor <- as.data.frame(as.table(cor_p)) |>
  ggplot(aes(Var1, Var2, fill = Freq)) + geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", Freq)), size = 2.4) +
  scale_fill_gradient2(low = "#2c7bb6", high = "#d7191c", limits = c(-1, 1),
                       name = "r") +
  labs(x = NULL, y = NULL) + tema +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave2(p_cor, "F_correlaciones.png", w = 6.5, h = 5.5)

# ---- 12. Parámetros finales y datos para el repositorio (obs. 9) ------------

reloj("Exportando parámetros y datos")
cuantas <- function(x) paste(names(table(x)), table(x), sep = ":", collapse = "  ")
parametros <- c(
  paste("Fecha:", format(Sys.time())),
  paste("Barrios:", n, "| Predictores:", length(PRED)),
  paste("Respuesta: log(TCD + 1), TCD = accidentes 2012-2023 / km2"),
  paste("CRS de los datos:", st_crs(X)$input),
  "",
  "RF (ranger), datos completos:",
  paste("  ntree =", NTREE_RF, "| mtry =", MTRY, "| min.node.size =", NODE),
  "  Sintonización: rejilla mtry {3,4,6} x min.node.size {5,10,20} por error OOB",
  "  Importancia: permutación",
  paste("  mtry en pliegues de VC:", cuantas(info_fold$mtry_RF)),
  "",
  "GWRF (SpatialML::grf):",
  paste("  Kernel: bicuadrado adaptativo | ancho de banda =", BW_GWRF, "vecinos"),
  "  Selección: grf.bw(), rango 40-160 paso 10, criterio R2 OOB local",
  paste("  ntree local =", NTREE_GWRF, "| mtry =", MTRY,
        "| min.node.size = 5 (ranger por defecto)"),
  "  Predicción en barrios retenidos: bosque local del barrio de entrenamiento más cercano",
  "",
  "GWR (GWmodel):",
  paste("  Kernel: bicuadrado adaptativo | ancho de banda (datos completos) =",
        bw_gwr_full, "vecinos (VC leave-one-out)"),
  paste("  Rango de ancho de banda en pliegues:",
        paste(range(info_fold$bw_GWR, na.rm = TRUE), collapse = "-")),
  "",
  "Binomial negativa (MASS::glm.nb): conteo ~ predictores + offset(log(área))",
  paste("  theta =", round(nb_full$theta, 3),
        "| dispersión de Pearson del Poisson =", round(dispersion_pois, 2)),
  "",
  "Validación cruzada:",
  paste("  Espacial: k-medias sobre centroides,", K_FOLDS, "bloques,", N_REP,
        "repeticiones (particiones distintas)"),
  paste("  Aleatoria:", K_FOLDS, "pliegues,", N_REP, "repeticiones"),
  paste("  Sensibilidades:", N_REP_SENS, "repeticiones | Semillas GWRF:",
        N_SEMILLAS_GWRF),
  paste("  Semilla base:", SEMILLA),
  "",
  paste("I de Moran: k =", K_VECINOS_MORAN,
        "vecinos más cercanos, pesos estandarizados por fila"),
  paste("Correlación de Spearman entre importancia OOB y retenida:",
        round(rho_imp, 3)),
  paste("Acuerdo de la variable localmente dominante entre semillas:",
        round(acuerdo_top1, 3)),
  "",
  paste("Tiempo total:", format(round(Sys.time() - t_inicio, 1)))
)
writeLines(parametros, file.path(DIR_SAL, "parametros_finales.txt"))
writeLines(capture.output(sessionInfo()), file.path(DIR_SAL, "sessionInfo.txt"))

guardar(datos, "datos_modelado_barrios.csv")
saveRDS(list(datos = datos, rf_full = rf_full, gwrf_full = gwrf_full,
             nb_full = nb_full, gwr_full = gwr_full, LI = LI,
             pred_cv = pred_cv, BW_GWRF = BW_GWRF),
        file.path(DIR_SAL, "objetos_modelos.rds"))

reloj("Listo. Resultados en '", DIR_SAL, "'")
cat("\n", paste(parametros, collapse = "\n"), "\n")
