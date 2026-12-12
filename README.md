# utah_sheep_rsf

R code for a habitat-selection analysis of two ecotypes of Rocky Mountain
bighorn sheep (*Ovis canadensis canadensis*) translocated to Antelope Island,
Utah: one group from Rocky Boy's Reservation, Montana (MT) and one from
Morenci, Arizona (AZ). The analysis compares resource selection by adult
females before and after the mean parturition period, 2020-2023.

## What the code does

Two models are fit separately for each period (pre- and post-parturition):

1. **Resource selection function (RSF).** Used vs. background locations,
   binomial GLM. Both ecotypes share one availability region (convex hull of
   all used locations, buffered 1 km, clipped to the study area), with 10,000
   background points per individual. The model has an ecotype-specific
   intercept and an ecotype interaction on every covariate, so each ecotype
   gets its own selection coefficients.
2. **Logistic discriminant model.** Used locations only, with ecotype
   (AZ = 1, MT = 0) as the response, as a direct test of differences between
   ecotypes.

Uncertainty for both comes from a nonparametric bootstrap that resamples
individual sheep (500 iterations). Fit is checked with binned residual plots,
AUC and the Boyce index, in-sample and by leave-one-individual-out
cross-validation.

## Files

| File | Purpose |
|---|---|
| `UT_Model_KTS6_guzz.R` | Main pipeline: covariate rasters, telemetry filtering, RSF, discriminant model, bootstrap, figures, tables, log-RSS maps |
| `Sensitivity_checks.R` | Standalone checks: background sample size, and an elevation quadratic in the discriminant model |
| `Sensitivity_bg_ecotypeint.R` | Background sample size check (250-5,000 points) on the final RSF |
| `Sensitivity_bg_ecotypeint_ext.R` | Extends that check to 10,000 and 20,000 points |
| `TABLES/build_tables_doc.js` | Builds a Word document of the manuscript tables from the CSVs the main script writes |

## Running it

Set `this_season` to `"pre"` or `"post"` near the top of the season section of
`UT_Model_KTS6_guzz.R` and run the script once for each. Three flags control
the slow steps; each uses a cached file when `FALSE`:

- `rerun_gis`: rebuild the covariate raster stacks
- `rerun_data`: reload and filter the GPS telemetry
- `rerun`: rerun the bootstraps

The sensitivity scripts reuse the caches written by the main script. The table
builder needs Node.js: run `npm install` in `TABLES/`, then
`node build_tables_doc.js`.

File paths in the scripts point to the original project folders and need
editing to run elsewhere.

Developed with R 4.5.1 and the packages terra, sf, tidyverse, amt, glmmTMB,
mgcv, data.table, DHARMa, ggeffects, patchwork, corrplot and leaflet.

## Data

This repository holds code only. The GPS telemetry, guzzler locations,
study-area boundary and covariate rasters are not included and are not
publicly available. Please contact the authors regarding data sharing.

## Contact

Kevin Shoemaker, University of Nevada, Reno
