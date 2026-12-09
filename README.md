# Spatial heterogeneity of traffic crash density using geographically weighted random forest

Code, neighborhood-level data and results for the manuscript *“Spatial Heterogeneity of Traffic Crash Density Using Geographically Weighted Random Forest”* (Bucaramanga, Colombia; 216 neighborhoods; crashes 2012–2023).

## Contents

| Path | Description |
|---|---|
| `analysis.R` | Single script that reproduces every table and figure of the revised manuscript |
| `data/BD_final.geojson` | Neighborhood polygons with crash counts and the twelve predictors (WGS 84 / UTM zone 18N, EPSG:32618) |
| `data/neighborhood_model_data.csv` | Modeling table (transformed variables and centroid coordinates) |
| `results/tables/` | All output tables (CSV) |
| `results/figures/` | All output figures (PNG) |
| `results/final_parameters.txt` | Final hyperparameters, bandwidths and validation settings |
| `results/sessionInfo.txt` | R version and package versions used |

## Data preparation (before `analysis.R`)

The file `data/BD_final.geojson` was built as follows:

1. **Neighborhoods.** The official neighborhood layer of Bucaramanga (219 polygons, local Bucaramanga coordinate system) was projected to MAGNA-SIRGAS / Colombia Bogotá zone (EPSG:3116); names were converted to upper case and trimmed. Three polygons with areas smaller than 1,000 m² (9.7, 13.6 and 189.7 m²) were excluded, leaving 216 neighborhoods (2,069–958,430 m²).
2. **Crashes.** Records for 2012–2023 (all severity levels) were taken from the open data of the municipal traffic authority; records without a valid neighborhood (missing or “NO DISPONIBLE”) were removed, and crashes were counted by neighborhood (38,612 crashes in total). TCD = crashes / area (km²).
3. **Predictors.** Land use and road network variables were computed from OpenStreetMap by intersecting with neighborhood boundaries; MPI was aggregated from DANE census units; ANI (median VIIRS VNP46A3 radiance) and IOIEP (median NDBI with vegetation masked by NDVI, Sentinel-2) were extracted within road buffers.
4. The final layer was exported in WGS 84 / UTM zone 18N (EPSG:32618), the system used for the distances between centroids in the models.

## What the script does

1. Builds the modeling dataset (response: log(TCD + 1); density predictors log(x + 1); COM_PROP square root).
2. Describes the response and computes Global Moran’s I (4 nearest neighbors, row-standardized).
3. Assesses collinearity (Pearson and Spearman correlations, VIF).
4. Fits six models with all data (null, OLS, negative binomial with area offset, GWR, RF, GWRF) and reports fit and out-of-bag metrics.
5. Runs 10-fold cross-validation repeated 10 times under spatial block (k-means on centroids) and random partitions, with identical folds for all models.
6. Computes Moran’s I of residuals, out-of-bag and held-out permutation importance (individual and grouped), GWRF local importance and its stability across seeds and bandwidths.
7. Evaluates exposure normalization (negative binomial elasticities for area and road length) and sensitivity analyses (crashes per km of road, excluding small neighborhoods, excluding zero-crash neighborhoods).

## How to run

```r
# R >= 4.3. Packages: sf, spdep, ranger, SpatialML, GWmodel, MASS, ggplot2, dplyr, tidyr, patchwork
source("analysis.R")   # run from the repository root; outputs go to resultados_revision/
```

Set `MODO_RAPIDO <- TRUE` at the top of the script for a quick test run. The full run takes about 1–2 hours on a standard laptop.

## Data sources and licenses

- Traffic crashes: open data published by the municipal traffic authority of Bucaramanga (aggregated to neighborhoods; no personal data).
- Road network and land use: © OpenStreetMap contributors, available under the Open Database License (ODbL).
- Multidimensional Poverty Index: DANE (Colombia).
- Nighttime lights: NASA Black Marble VNP46A3 (VIIRS).
- Built-up index: Copernicus Sentinel-2 L2A.

Derived data in this repository are distributed under the same terms as their sources; OpenStreetMap-derived variables remain under ODbL.
