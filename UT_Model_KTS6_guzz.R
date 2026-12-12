# Antelope Island Bighorn Sheep — Ecotype Habitat Analysis
# RSF (presence/background) and logistic discriminant analysis
# Comparing Rocky Boys (MT) vs Morenci (AZ) ecotypes
# KTS — Jan 2026 (LDA), Jun 2026 (RSF)
# KTS - added guzzler distance July 2026


# Setup -----------------------------------------------------------------------

rm(list = ls())

library(glmmTMB);  library(mgcv);      library(tidyverse)
library(data.table); library(terra);   library(sf)
library(amt);      library(leaflet);   library(corrplot)
library(DHARMa);   library(ggeffects); library(patchwork)

crs_proj    <- 26912   # NAD83 / UTM Zone 12N
crs_geog    <- 4269    # NAD83 geographic
crs_leaflet <- 4326    # WGS84 for leaflet

fig_dir    <- "FIGURES"
dir.create(fig_dir, showWarnings = FALSE)

fig_path <- function(...) file.path(fig_dir, ...)

tbl_dir    <- "TABLES"
dir.create(tbl_dir, showWarnings = FALSE)

tbl_path <- function(...) file.path(tbl_dir, ...)

# Load spatial data -----------------------------------------------------------

## Study area
study_area      <- st_read("UT_StudyArea_12_2023.shp") |> st_transform(crs_proj)
study_area_geog <- st_transform(study_area, crs_leaflet)
study_area_ext  <- ext(vect(study_area))

layer_names <- c("afg16","pfg16","elevation","slope","aspect_sw",
                 "rugged","tree","shrub","dist2guzz")   # dist2guzz = distance to permanent water (guzzlers)

## GIS raster stacks — cache to disk so subsequent runs can skip reloading
## and reprojecting rasters off the network drive and rebuilding the 4-year
## vegetation composites. Set rerun_gis <- TRUE to force a full rebuild
## (e.g., after source rasters or guzzler locations change).
rerun_gis      <- FALSE
gis_cache_pre  <- "stack_cache_pre.tif"
gis_cache_post <- "stack_cache_post.tif"

if (!rerun_gis && file.exists(gis_cache_pre) && file.exists(gis_cache_post)) {

  cat("Loading cached GIS raster stacks (set rerun_gis <- TRUE to rebuild)...\n")
  stackpre  <- rast(gis_cache_pre)
  stackpost <- rast(gis_cache_post)

} else {

  cat("Building GIS raster stacks from source rasters (this can take a while)...\n")

  ## Raster directories
  DataDir2 <- "K:/users/smccain/Rasters/Utah/Align Output"

  ## Helper: load and project a raster
  load_rast <- function(path) terra::project(terra::rast(path),
                                              sprintf("epsg:%d", crs_proj))

  ## Topography
  elevation <- load_rast(sprintf("%s/Elevation.tif",  DataDir2))
  slope     <- load_rast(sprintf("%s/Slope.tif",      DataDir2))
  rugged    <- load_rast(sprintf("%s/VRML.tif",     DataDir2))    # KTS: was "Rugged.tif" but something was off
  aspect    <- load_rast(sprintf("%s/Aspect.tif",     DataDir2))
  aspect[aspect < 0] <- NA   # -1 = flat/undefined aspect (ESRI convention); not a real bearing
  aspect_sw <- cos((aspect - 225) * (pi / 180))        # SW-facing index
  # Aspect.tif ships on a different native grid than Elevation/Slope (KTS,
  # Sep 2026 topo update); resample the derived cosine index (safe — no
  # 0/360 wraparound to worry about, unlike resampling raw compass degrees).
  aspect_sw <- terra::resample(aspect_sw, elevation, method = "bilinear")

  ## Natural-water distance (distwater.tif) dropped Oct 2026 per coauthors:
  ## those sources are dry most of the year. Removed from the stack entirely
  ## so its >0.2 km NA mask can't silently drop points via na.omit().

  ## Distance to permanent water (guzzlers) - aligned to elevation grid
  gz <- read.csv("Guzzler_locs.csv")
  gz_vect <- vect(gz, geom = c("UTM_Easting", "UTM_Northing"),
                  crs = sprintf("epsg:%d", crs_proj))
  guzzlerdist <- distance(elevation, gz_vect)   # min dist (m) to nearest guzzler
  guzzlerdist <- mask(guzzlerdist, vect(study_area))
  names(guzzlerdist) <- "guzzlerdist"
  writeRaster(guzzlerdist, "guzzlerdist.tif", overwrite = TRUE)
  # plot(guzzlerdist)

  ## Vegetation — annual/perennial forb-grass (16-day composites, 4 years)
  load_veg <- function(prefix, year, periods, dir = DataDir2) {
    dates <- switch(as.character(periods),
      "pre"  = c(sprintf("%d0305", year), sprintf("%d0321", year)),
      "post" = c(sprintf("%d0508", year), sprintf("%d0524", year))
    )
    # slight date offset for 2021+
    if (year >= 2021 && periods == "pre")
      dates <- c(sprintf("%d0306", year), sprintf("%d0322", year))
    if (year >= 2021 && periods == "post")
      dates <- c(sprintf("%d0509", year), sprintf("%d0525", year))
    layers <- lapply(dates, function(d)
      load_rast(sprintf("%s/%s_%s.tif", dir, prefix, d)))
    (layers[[1]] + layers[[2]]) / 2
  }

  years <- 2020:2023

  afg_pre  <- Reduce("+", lapply(years, load_veg, prefix = "afg", periods = "pre"))  / 4
  pfg_pre  <- Reduce("+", lapply(years, load_veg, prefix = "pfg", periods = "pre"))  / 4
  afg_post <- Reduce("+", lapply(years, load_veg, prefix = "afg", periods = "post")) / 4
  pfg_post <- Reduce("+", lapply(years, load_veg, prefix = "pfg", periods = "post")) / 4

  tree  <- Reduce("+", lapply(years, function(yr)
    load_rast(sprintf("%s/RAP_UT_TRE_%d.tif", DataDir2, yr)))) / 4
  shrub <- Reduce("+", lapply(years, function(yr)
    load_rast(sprintf("%s/RAP_UT_SHR_%d.tif", DataDir2, yr)))) / 4

  ## Build season-specific raster stacks
  make_stack <- function(afg, pfg) {
    s <- c(afg, pfg, elevation, slope, aspect_sw, rugged, tree, shrub, guzzlerdist)
    names(s) <- layer_names
    s
  }

  stackpre  <- make_stack(afg_pre,  pfg_pre)
  stackpost <- make_stack(afg_post, pfg_post)

  writeRaster(stackpre,  gis_cache_pre,  overwrite = TRUE)
  writeRaster(stackpost, gis_cache_post, overwrite = TRUE)
}

## Standalone rasters referenced later outside of `stack[["..."]]` lookups
elevation   <- stackpre[["elevation"]]
guzzlerdist <- stackpre[["dist2guzz"]]

# stackpre


# Load individual-level data --------------------------------------------------

## Telemetry cache — skip re-reading the multi-GB location CSV and redoing
## the per-individual thinning/filtering on subsequent runs. Set
## rerun_data <- TRUE to force reprocessing (e.g., after new GPS data or a
## change to the filtering thresholds below).
rerun_data  <- FALSE
data_cache  <- "telemetry_cache.rds"

if (!rerun_data && file.exists(data_cache)) {

  cat("Loading cached telemetry data (set rerun_data <- TRUE to rebuild)...\n")
  telemetry_cache <- readRDS(data_cache)
  ind_df   <- telemetry_cache$ind_df
  dat_pre  <- telemetry_cache$dat_pre
  dat_post <- telemetry_cache$dat_post

} else {

  cat("Building telemetry dataset from source CSVs (this can take a while)...\n")

  ModelDir <- "K:/public/Sean/SheepBackup/SheepProj/Utah"

  femdat_MT <- read.csv(sprintf("%s/Fem_RockyBoys.csv", ModelDir))
  femdat_AZ <- read.csv(sprintf("%s/Fem_Morenci.csv",   ModelDir))

  femdat_MT$ORIGIN <- factor("MT", levels = c("MT","AZ"))
  femdat_AZ$ORIGIN <- factor("AZ", levels = c("MT","AZ"))

  females_unscaled <- rbind(femdat_MT, femdat_AZ) |>
    filter(Julian_Day >= 65, Julian_Day <= 160) |>
    na.omit() |>
    mutate(day32 = case_when(
      day16 %in% c("sec-5","sec-6")  ~ "strata-1",
      day16 %in% c("sec-7","sec-8")  ~ "strata-2",
      day16 %in% c("sec-9","sec-10") ~ "strata-3"
    )) |>
    filter(day32 != "strata-2")

  # Individual lookup table (ID -> ORIGIN)
  ind_df <- females_unscaled |>
    group_by(ID) |>
    summarise(ORIGIN = first(ORIGIN), .groups = "drop")

  rm(femdat_MT, femdat_AZ, females_unscaled)


  # Load and prep telemetry data ------------------------------------------------

  dt <- fread("UtahFems2020_2023_50rand.csv")

  keep_cols <- c("case_","Date","Time","ID","sex","latitude","longitude",
                 "birthYear","period","herbaceousAGB","aspect_cos","aspect_sin",
                 "elevation","slope","rugged","waterdist","bare","litter","shrub","tree")

  df_used <- dt[dt$case_ == TRUE, ..keep_cols] |>
    as.data.frame() |>
    st_as_sf(coords = c("longitude","latitude"), crs = crs_geog) |>
    st_transform(crs_proj)

  rm(dt)

  ## Timestamps and derived time fields
  df_used <- df_used |>
    mutate(
      Date      = ymd(Date),
      Time      = hm(Time),
      YEAR      = year(Date),
      MONTH     = month(Date),
      YDAY      = yday(Date),
      HOUR      = lubridate::hour(Time),
      WDAY      = wday(Date),
      WEEK      = lubridate::week(Date),
      timestamp = Date + Time
    ) |>
    bind_cols(st_coordinates(df_used) |> as.data.frame() |>
                rename(X = X, Y = Y))

  ## Export full raw (unthinned) used locations, for collaborators who want
  ## the complete telemetry record rather than the thinned/filtered analytic
  ## dataset. Background/available points already excluded (case_ == TRUE
  ## filter above); coordinates are in both geographic (geometry) and
  ## projected UTM (X, Y) form.
  write.csv(st_drop_geometry(df_used), "AllSheep_RawTelemetry_2020_2023.csv",
            row.names = FALSE)

  ## Minimal export for Kelley: raw (unthinned) locations x ID x ecotype only.
  ## Individuals with no match in the MT/AZ roster (ind_df) are dropped, since
  ## they can't be labeled with an ecotype.
  telemetry_xy_ecotype <- df_used |>
    st_drop_geometry() |>
    select(ID, X, Y) |>
    left_join(ind_df, by = "ID") |>
    filter(!is.na(ORIGIN)) |>
    rename(Ecotype = ORIGIN)
  write.csv(telemetry_xy_ecotype, "AllSheep_XY_ID_Ecotype.csv", row.names = FALSE)

  ## Thin to one observation per individual per day
  reduce_dat <- function(df, idcol, obs_per_day = 1) {
    df |> group_by(!!sym(idcol), YEAR, YDAY) |>
      slice_sample(n = obs_per_day) |>
      ungroup()
  }

  set.seed(2020)   # reproducible daily-thinning draw (slice_sample above)
  dat <- reduce_dat(df_used, "ID", 1)

  ## Filter to individuals with sufficient data
  allids <- sort(unique(dat$ID))
  id_list <- lapply(allids, function(t) subset(dat, ID == t))

  nobs <- sapply(id_list, nrow);  names(nobs) <- allids
  days <- sapply(id_list, function(t)
    interval(min(t$timestamp), max(t$timestamp)) / days())
  names(days) <- allids

  tokeep <- intersect(names(days[days > 100]), names(nobs[nobs > 50]))
  dat <- subset(dat, ID %in% tokeep)

  ## Season labels
  dat <- dat |>
    mutate(
      SECTION = sapply(strsplit(period, "_"), `[`, 2),
      SEASON  = case_when(
        SECTION %in% c("sec-5","sec-6")  ~ "PRE",
        SECTION %in% c("sec-9","sec-10") ~ "POST",
        TRUE ~ NA_character_
      )
    )


  ## Season-specific subsets with minimum per-individual obs filter
  prep_season_dat <- function(dat, season_str, min_obs = 20) {
    d <- subset(dat, SEASON == season_str)
    ids <- as.character(sort(unique(d$ID)))
    d$ID <- factor(d$ID, levels = ids)
    keep <- names(table(d$ID))[table(d$ID) > min_obs]
    d <- d[d$ID %in% keep, ]
    d$ID <- factor(d$ID, levels = as.character(sort(unique(d$ID))))
    d
  }

  dat_pre  <- prep_season_dat(dat, "PRE")
  dat_post <- prep_season_dat(dat, "POST")

  saveRDS(list(ind_df = ind_df, dat_pre = dat_pre, dat_post = dat_post), data_cache)
}


# START SEASON-SPECIFIC ANALYSIS PIPELINE -----------
## Set this_season to "pre" or "post" and run from here down

this_season <-  "post"  #  "pre"  #

dat   <- if (this_season == "pre") dat_pre  else dat_post
stack <- if (this_season == "pre") stackpre else stackpost

dat$ID <- factor(dat$ID, levels = as.character(sort(unique(dat$ID))))
allids <- levels(dat$ID)
cat(sprintf("\nSeason: %s  |  n individuals: %d  |  n obs: %d\n",
            toupper(this_season), nlevels(dat$ID), nrow(dat)))


# RSF — build availability polygon and sample background points ---------------

## Availability polygon: convex hull of used pts + 1000 m buffer, clipped to study area
used_hull  <- st_convex_hull(st_union(dat))
avail_poly <- st_intersection(st_buffer(used_hull, dist = 1000), study_area)

## Sample 10000 background points per individual (Design II; 1000 was not converged, see SENSITIVITY/)
n_background <- 10000
set.seed(42)

background_sf <- bind_rows(lapply(levels(dat$ID), function(this_id) {
  this_origin <- ind_df$ORIGIN[ind_df$ID == this_id]
  pts    <- st_as_sf(st_sample(avail_poly, size = n_background, type = "random"))
  pts    <- st_set_crs(pts, crs_proj)
  coords <- st_coordinates(pts)
  pts$X      <- coords[, "X"]
  pts$Y      <- coords[, "Y"]
  pts$ID     <- factor(this_id, levels = levels(dat$ID))
  pts$ORIGIN <- this_origin
  pts$Used   <- 0L
  pts
}))

## Merge used + background
dat <- left_join(dat, ind_df, by = "ID")
dat$Used <- 1L

keep_cols <- c("ID","ORIGIN","Used","X","Y")

names(dat)

st_geometry(background_sf) <- "geometry"
rsf_master <- rbind(dat[, keep_cols], background_sf[, keep_cols])
rsf_master$ID <- factor(rsf_master$ID, levels = allids)
rsf_master <- rsf_master[order(rsf_master$ID, rsf_master$Used), ]


# RSF — extract and scale covariates ------------------------------------------

## Extract from seasonal stack
pts_vect  <- terra::vect(rsf_master)
rsf_master <- cbind(rsf_master, terra::extract(stack, pts_vect, ID = FALSE))

## NA check then drop
na_check <- rsf_master |> st_drop_geometry() |>
  summarise(across(all_of(layer_names), ~ sum(is.na(.))))
print(na_check)
rsf_master <- na.omit(rsf_master)

## Elevation orthogonal polynomial (unit-norm -> unit-variance rescaling)
   # Guard: only compute if elevation_1 not already present
if (!"elevation_1" %in% names(rsf_master)) {
  elev_poly <- poly(rsf_master$elevation, degree = 2, raw = FALSE)
  elev_poly_sd1 <- sd(elev_poly[, 1])
  elev_poly_sd2 <- sd(elev_poly[, 2])
  rsf_master$elevation_1 <- elev_poly[, 1] / elev_poly_sd1
  rsf_master$elevation_2 <- elev_poly[, 2] / elev_poly_sd2
} else {
  message("elevation_1 already present — skipping poly computation")
}

## Log-shift-scale helper (computes shift from data)
log_shift_scale <- function(x) {
  shift <- abs(min(x, na.rm = TRUE)) + 0.5
  list(x_s = scale(log(x + shift))[, 1], shift = shift,
       mean = mean(log(x + shift), na.rm = TRUE),
       sd   = sd(log(x + shift),   na.rm = TRUE))
}

afg_ls  <- log_shift_scale(rsf_master$afg16)
pfg_ls  <- log_shift_scale(rsf_master$pfg16)
rsf_master$afg16_s   <- afg_ls$x_s
rsf_master$pfg16_s   <- pfg_ls$x_s
rsf_master$slope_s   <- scale(rsf_master$slope)[, 1]
rsf_master$aspect_sw_s <- scale(rsf_master$aspect_sw)[, 1]
rsf_master$rugged_s  <- scale(rsf_master$rugged)[, 1]
rsf_master$tree_s    <- scale(pmin(rsf_master$tree,  10))[, 1]
rsf_master$shrub_s   <- scale(pmin(rsf_master$shrub, 30))[, 1]
rsf_master$dist2guzz_s <- scale(rsf_master$dist2guzz)[, 1]

## Save scaling parameters for raster prediction
scale_params <- list(
  elevation  = list(mean = mean(rsf_master$elevation), sd = sd(rsf_master$elevation)),
  slope      = list(mean = mean(rsf_master$slope),     sd = sd(rsf_master$slope)),
  aspect_sw  = list(mean = mean(rsf_master$aspect_sw), sd = sd(rsf_master$aspect_sw)),
  rugged     = list(mean = mean(rsf_master$rugged),    sd = sd(rsf_master$rugged)),
  dist2guzz   = list(mean = mean(rsf_master$dist2guzz),  sd = sd(rsf_master$dist2guzz)),
  tree       = list(cap = 10,
                    mean = mean(pmin(rsf_master$tree,  10)),
                    sd   = sd(pmin(rsf_master$tree,  10))),
  shrub      = list(cap = 30,
                    mean = mean(pmin(rsf_master$shrub, 30)),
                    sd   = sd(pmin(rsf_master$shrub, 30))),
  afg16      = list(shift = afg_ls$shift, mean = afg_ls$mean, sd = afg_ls$sd),
  pfg16      = list(shift = pfg_ls$shift, mean = pfg_ls$mean, sd = pfg_ls$sd),
  elevation_poly = elev_poly,
  elev_poly_sd1  = elev_poly_sd1,
  elev_poly_sd2  = elev_poly_sd2
)
saveRDS(scale_params, sprintf("scale_params_%s.rds", this_season))

## Transformation functions for raster application
apply_scale     <- function(x, p) (x - p$mean) / p$sd
apply_cap_scale <- function(x, p) (pmin(x, p$cap) - p$mean) / p$sd
apply_log_scale <- function(x, p) (log(x + p$shift) - p$mean) / p$sd
apply_poly_rast <- function(x, p) predict(p, newdata = as.vector(x))

## Build scaled raster stack for map predictions
stack_s <- c(
  app(stack[["elevation"]],  function(x) apply_scale(x,     scale_params$elevation)),
  app(stack[["slope"]],      function(x) apply_scale(x,     scale_params$slope)),
  app(stack[["aspect_sw"]],  function(x) apply_scale(x,     scale_params$aspect_sw)),
  app(stack[["rugged"]],     function(x) apply_scale(x,     scale_params$rugged)),
  app(stack[["tree"]],       function(x) apply_cap_scale(x, scale_params$tree)),
  app(stack[["shrub"]],      function(x) apply_cap_scale(x, scale_params$shrub)),
  app(guzzlerdist,           function(x) apply_scale(x,     scale_params$dist2guzz)),
  app(stack[["afg16"]],      function(x) apply_log_scale(x, scale_params$afg16)),
  app(stack[["pfg16"]],      function(x) apply_log_scale(x, scale_params$pfg16))
)
names(stack_s) <- c("elevation_s","slope_s","aspect_sw_s","rugged_s",
                    "tree_s","shrub_s","dist2guzz_s","afg16_s","pfg16_s")

elev_poly_r  <- apply_poly_rast(values(stack[["elevation"]]), scale_params$elevation_poly)
elevation_1r <- setValues(stack[["elevation"]], elev_poly_r[,1] / elev_poly_sd1)
elevation_2r <- setValues(stack[["elevation"]], elev_poly_r[,2] / elev_poly_sd2)
names(elevation_1r) <- "elevation_1";  names(elevation_2r) <- "elevation_2"
stack_s <- c(stack_s, elevation_1r, elevation_2r)


# Manuscript Table 3 — descriptive statistics of raw predictors --------------
# Mean (SD) of each raw (untransformed) predictor at used locations, split by
# ecotype, and at background (available) locations, pooled across ecotypes
# since both draw from the same shared availability polygon (Design II).
# Written per season to Table3_summary_<season>.csv for manual transfer to
# the manuscript Word table.

table3_vars <- c("afg16","pfg16","elevation","slope","rugged",
                 "aspect_sw","tree","shrub","dist2guzz")

table3_labels <- c(
  afg16      = "Annual forbs & grasses (kg/ha)",
  pfg16      = "Perennial forbs & grasses (kg/ha)",
  elevation  = "Elevation (m)",
  slope      = "Slope (°)",
  rugged     = "Ruggedness (index)",
  aspect_sw  = "SW Aspect (index, -1 to 1)",
  tree       = "Tree cover (%)",
  shrub      = "Shrub cover (%)",
  dist2guzz  = "Distance to permanent water (m)"
)

rsf_plain <- st_drop_geometry(rsf_master)

summarize_group <- function(df, vars) {
  sapply(vars, function(v) c(mean = mean(df[[v]], na.rm = TRUE),
                             sd   = sd(df[[v]],   na.rm = TRUE)))
}

mt_used <- summarize_group(subset(rsf_plain, Used == 1 & ORIGIN == "MT"), table3_vars)
az_used <- summarize_group(subset(rsf_plain, Used == 1 & ORIGIN == "AZ"), table3_vars)
bkgd    <- summarize_group(subset(rsf_plain, Used == 0),                 table3_vars)

## Adaptive precision: pick decimals so the SD shows >=2 significant digits
## (min 2, max 5 decimals) rather than a fixed %.2f, which silently rounds a
## small-scale covariate's SD to 0.00 and makes every group look identical.
fmt_mean_sd <- function(mean, sd) {
  decimals <- ifelse(sd > 0, pmax(2, pmin(5, 1 - floor(log10(sd)))), 2)
  mapply(function(m, s, d) sprintf(sprintf("%%.%df (%%.%df)", d, d), m, s),
         mean, sd, decimals)
}

table3 <- data.frame(
  Predictor  = unname(table3_labels[table3_vars]),
  MT         = fmt_mean_sd(mt_used["mean", ], mt_used["sd", ]),
  AZ         = fmt_mean_sd(az_used["mean", ], az_used["sd", ]),
  Background = fmt_mean_sd(bkgd["mean", ],    bkgd["sd", ]),
  row.names = NULL
)

write.csv(table3, tbl_path(sprintf("Table3_summary_%s.csv", this_season)), row.names = FALSE)

cat(sprintf(
  "\nTable 3 (%s-parturition) — n used: MT = %d, AZ = %d | n background: %d | n individuals: MT = %d, AZ = %d\n",
  toupper(this_season),
  sum(rsf_plain$Used == 1 & rsf_plain$ORIGIN == "MT"),
  sum(rsf_plain$Used == 1 & rsf_plain$ORIGIN == "AZ"),
  sum(rsf_plain$Used == 0),
  length(unique(rsf_plain$ID[rsf_plain$ORIGIN == "MT"])),
  length(unique(rsf_plain$ID[rsf_plain$ORIGIN == "AZ"]))
))


# RSF — collinearity diagnostics ----------------------------------------------

pred_vars_rsf <- c("elevation_1","elevation_2","afg16_s","pfg16_s",
                   "slope_s","rugged_s","aspect_sw_s","tree_s","shrub_s","dist2guzz_s")

rsf_pred_df <- st_drop_geometry(rsf_master[, pred_vars_rsf])

corrplot(cor(rsf_pred_df, use = "complete.obs"),
         method = "color", type = "upper", order = "hclust",
         addCoef.col = "black", tl.col = "black", tl.srt = 45, diag = FALSE)

calc_vif <- function(df) {
  sapply(names(df), function(v) {
    r2 <- summary(lm(as.formula(paste(v, "~ .")), data = df))$r.squared
    1 / (1 - r2)
  })
}
cat("\nRSF VIF:\n"); print(round(calc_vif(rsf_pred_df), 2))

## Automated collinearity flags — thresholds: |r| > 0.7 (Stewart et al. 2002,
## as used in the prior version of this manuscript) and VIF > 5 (e.g., Zuur
## et al. 2010). Diagnostic only, doesn't exclude covariates automatically;
## just surfaces anything crossing these cutoffs so it isn't easy to miss on
## a re-run after the covariate set changes.
check_collinearity <- function(df, label, r_thresh = 0.7, vif_thresh = 5) {
  r_mat <- cor(df, use = "complete.obs")
  r_mat[lower.tri(r_mat, diag = TRUE)] <- NA
  flagged_r <- which(abs(r_mat) > r_thresh, arr.ind = TRUE)
  if (nrow(flagged_r) > 0) {
    for (i in seq_len(nrow(flagged_r))) {
      v1 <- rownames(r_mat)[flagged_r[i, 1]]; v2 <- colnames(r_mat)[flagged_r[i, 2]]
      cat(sprintf("  FLAG (%s): |r| = %.2f between %s and %s (> %.1f)\n",
                  label, r_mat[flagged_r[i, 1], flagged_r[i, 2]], v1, v2, r_thresh))
    }
  } else {
    cat(sprintf("  %s: no covariate pairs exceed |r| > %.1f\n", label, r_thresh))
  }

  vifs <- calc_vif(df)
  flagged_vif <- vifs[vifs > vif_thresh]
  if (length(flagged_vif) > 0) {
    for (v in names(flagged_vif)) {
      cat(sprintf("  FLAG (%s): VIF = %.2f for %s (> %.1f)\n",
                  label, flagged_vif[v], v, vif_thresh))
    }
  } else {
    cat(sprintf("  %s: no covariates exceed VIF > %.1f\n", label, vif_thresh))
  }
}

cat("\nRSF collinearity flags:\n"); check_collinearity(rsf_pred_df, "RSF")


# Goodness-of-fit / performance helpers (shared by RSF and LDA) --------------
# Binned residual plot = internal-fit diagnostic (is the model correctly
# calibrated?) — the binary-GLM analog of a residuals-vs-fitted plot. A raw
# 0/1 residual carries almost no information on its own; averaging within
# bins of fitted probability makes miscalibration visible (Gelman & Hill
# 2006). NOT a substitute for AUC/Boyce (below), which test ranking/
# discrimination rather than calibration — see Methods_Revision_Notes.md.
binned_resid <- function(y, phat, nbins = NULL) {
  n <- length(y)
  if (is.null(nbins)) nbins <- max(4, floor(sqrt(n)))
  ord <- order(phat)
  data.frame(y = y[ord], phat = phat[ord],
             bin = ceiling(seq_len(n) / (n / nbins))) |>
    group_by(bin) |>
    summarise(mean_phat  = mean(phat),
              mean_resid = mean(y - phat),
              n          = n(),
              .groups = "drop") |>
    mutate(se = sqrt(mean_phat * (1 - mean_phat) / n))
}

plot_binned_resid <- function(br, title) {
  ggplot(br, aes(x = mean_phat, y = mean_resid)) +
    geom_ribbon(aes(ymin = -2 * se, ymax = 2 * se), fill = "grey70", alpha = 0.4) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
    geom_point(color = "#2166AC", size = 1.8) +
    labs(x = "Mean predicted probability (bin)", y = "Mean residual (bin)",
         title = title) +
    theme_classic(base_size = 11)
}

## Exact AUC via the Mann-Whitney U / rank-sum identity — no extra package
auc_score <- function(y, phat) {
  r  <- rank(phat)
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

## Continuous Boyce index (Boyce et al. 2002) — fixed-width bins spanning the
## combined used+background prediction range; Spearman correlation between
## bin rank and the predicted-to-expected (used/background) ratio. Computed
## on the linear predictor (monotonic in relative intensity, so rank-based
## Spearman correlation is unaffected by the log transform).
boyce_index <- function(pred_used, pred_avail, nbins = 10) {
  rng <- range(c(pred_used, pred_avail))
  breaks <- seq(rng[1], rng[2], length.out = nbins + 1)
  breaks[1] <- breaks[1] - 1e-8
  breaks[length(breaks)] <- breaks[length(breaks)] + 1e-8
  bin_used  <- cut(pred_used,  breaks, labels = FALSE)
  bin_avail <- cut(pred_avail, breaks, labels = FALSE)
  f_used  <- as.numeric(table(factor(bin_used,  levels = 1:nbins))) / length(pred_used)
  f_avail <- as.numeric(table(factor(bin_avail, levels = 1:nbins))) / length(pred_avail)
  pe   <- f_used / f_avail
  keep <- is.finite(pe) & f_avail > 0
  cor(seq_len(nbins)[keep], pe[keep], method = "spearman")
}

## Leave-one-individual-out cross-validated predictions. Refits `formula` on
## all individuals except each one in turn (grouped by `id_col`) and predicts
## on the held-out individual's own rows, returning out-of-fold predicted
## probabilities aligned with `data`'s rows. Individual-level (not row-level)
## folds are required here because rows from the same individual are
## correlated (used points share an individual's movement track; background
## points are drawn per-individual) — row-level CV would leak information
## across train/test and overstate predictive performance.
loio_predict <- function(formula, data, id_col) {
  ids  <- unique(data[[id_col]])
  phat <- rep(NA_real_, nrow(data))
  for (id in ids) {
    test_idx  <- data[[id_col]] == id
    m <- glm(formula, data = data[!test_idx, ], family = binomial(link = "logit"))
    phat[test_idx] <- predict(m, newdata = data[test_idx, ], type = "response")
  }
  phat
}


# RSF — fit model -------------------------------------------------------------

mod1 <- glm(
  Used ~ ORIGIN + elevation_1:ORIGIN + elevation_2:ORIGIN +   # ORIGIN = ecotype-specific intercept
         slope_s:ORIGIN + rugged_s:ORIGIN + aspect_sw_s:ORIGIN +
         afg16_s:ORIGIN + pfg16_s:ORIGIN +
         tree_s:ORIGIN + shrub_s:ORIGIN +
         dist2guzz_s:ORIGIN,
  data   = rsf_master,
  family = binomial(link = "logit")
)
summary(mod1)


# RSF — goodness-of-fit and performance diagnostics ---------------------------
# Binned residual plot = calibration/GOF check (replaces DHARMa, which is
# weak for a pure-Bernoulli response). AUC and the Boyce index = separate
# discrimination/performance metrics, computed per ecotype since mod1 fits
# ecotype-specific coefficients. Reported both in-sample (apparent
# performance, optimistically biased since each individual contributes many
# correlated rows) and via leave-one-individual-out cross-validation
# (predictive performance on a held-out animal).

rsf_phat <- predict(mod1, type = "response")
rsf_lp   <- predict(mod1, type = "link")

br_rsf <- binned_resid(rsf_master$Used, rsf_phat)
fig_binned_rsf <- plot_binned_resid(
  br_rsf, sprintf("RSF binned residuals (%s-parturition)", toupper(this_season)))
ggsave(fig_path(sprintf("RSF_binned_resid_%s.png", this_season)),
       fig_binned_rsf, width = 6, height = 4.5, dpi = 500)
fig_binned_rsf

cat("\nRunning RSF leave-one-individual-out cross-validation...\n")
rsf_cv_df   <- st_drop_geometry(rsf_master)
rsf_phat_cv <- loio_predict(formula(mod1), rsf_cv_df, id_col = "ID")
rsf_lp_cv   <- qlogis(pmin(pmax(rsf_phat_cv, 1e-10), 1 - 1e-10))

gof_rsf <- lapply(c("MT", "AZ"), function(o) {
  idx   <- rsf_master$ORIGIN == o
  used  <- idx & rsf_master$Used == 1
  avail <- idx & rsf_master$Used == 0
  data.frame(
    ORIGIN   = o,
    AUC      = round(auc_score(rsf_master$Used[idx], rsf_phat[idx]), 3),
    Boyce    = round(boyce_index(rsf_lp[used], rsf_lp[avail]), 3),
    AUC_cv   = round(auc_score(rsf_master$Used[idx], rsf_phat_cv[idx]), 3),
    Boyce_cv = round(boyce_index(rsf_lp_cv[used], rsf_lp_cv[avail]), 3)
  )
}) |> bind_rows()

write.csv(gof_rsf, tbl_path(sprintf("GOF_RSF_%s.csv", this_season)), row.names = FALSE)
cat(sprintf("\nRSF goodness-of-fit / performance (%s-parturition) — in-sample vs. leave-one-individual-out CV:\n",
            toupper(this_season)))
print(gof_rsf)


# RSF — bootstrap by individual -----------------------------------------------

ecotype_colors <- c(MT = "#2166AC", AZ = "#D6604D")
ecotype_shapes <- c(MT = 16, AZ = 17)   # circle vs triangle (B&W distinguishable)

var_labels_rsf <- c(
  elevation_1  = "Elevation (linear)",
  elevation_2  = "Elevation (quadratic)",
  afg16_s      = "Annual Forb/Grass",
  pfg16_s      = "Perennial Forb/Grass",
  slope_s      = "Slope",
  rugged_s     = "Ruggedness",
  aspect_sw_s  = "SW Aspect",
  tree_s       = "Tree Cover",
  shrub_s      = "Shrub Cover",
  dist2guzz_s   = "Distance to Permanent Water"
)

rsf_all_ids <- levels(rsf_master$ID)

## Resample individual IDs with replacement; STRATUM distinguishes duplicates
bootstrap_rsf <- function(df, ids) {
  id_list  <- lapply(ids, function(i) subset(df, ID == i))
  names(id_list) <- ids
  boot_ids <- sample(ids, size = length(ids), replace = TRUE)
  boot_list <- vector("list", length(boot_ids))
  for (i in seq_along(boot_ids)) {
    chunk <- id_list[[ boot_ids[i] ]]
    chunk$STRATUM <- i
    boot_list[[i]] <- chunk
  }
  do.call(rbind, boot_list)
}

boot_rsf_model <- function(df, model, ids) {
  coef(update(model, data = bootstrap_rsf(df, ids)))
}

## Run bootstrap — skip if saved file exists and rerun = FALSE
n_boot  <- 500
rerun   <- FALSE
boo_file <- sprintf("boo_rsf_%s.rds", this_season)

if (rerun || !file.exists(boo_file)) {
  set.seed(123)
  cat(sprintf("Running RSF bootstrap (n = %d)...\n", n_boot))
  pb       <- txtProgressBar(min = 0, max = n_boot, style = 3)
  t_start  <- proc.time()
  boo_rsf  <- sapply(seq_len(n_boot), function(i) {
    setTxtProgressBar(pb, i)
    boot_rsf_model(rsf_master, mod1, rsf_all_ids)
  })
  close(pb)
  elapsed <- (proc.time() - t_start)["elapsed"]
  cat(sprintf("Bootstrap complete: %.1f seconds\n", elapsed))
  saveRDS(boo_rsf, boo_file)
} else {
  cat(sprintf("Loading saved bootstrap from %s\n", boo_file))
  boo_rsf <- readRDS(boo_file)
}

## Reshape to tidy long format
boo_long <- as.data.frame(t(boo_rsf)) |>
  pivot_longer(everything(), names_to = "coef_name", values_to = "value") |>
  filter(!coef_name %in% c("(Intercept)", "ORIGINAZ")) |>
  mutate(
    ORIGIN    = case_when(
      str_detect(coef_name, "ORIGINMT") ~ "MT",
      str_detect(coef_name, "ORIGINAZ") ~ "AZ",
      TRUE ~ NA_character_
    ),
    predictor = str_remove(coef_name, ":?ORIGIN(MT|AZ):?") |>
                str_remove("^:") |> str_remove(":$")
  ) |>
  filter(!is.na(ORIGIN))

coef_summary_rsf <- boo_long |>
  group_by(predictor, ORIGIN) |>
  summarise(mean  = mean(value),
            lower = quantile(value, 0.025),
            upper = quantile(value, 0.975),
            .groups = "drop") |>
  mutate(label  = unname(var_labels_rsf[predictor]),
         ORIGIN = factor(ORIGIN, levels = c("MT","AZ")))

## Order predictors by average absolute effect
coef_order <- coef_summary_rsf |>
  group_by(predictor) |>
  summarise(abs_mean = mean(abs(mean)), .groups = "drop") |>
  arrange(abs_mean) |>
  pull(predictor)

coef_summary_rsf <- coef_summary_rsf |>
  mutate(predictor = factor(predictor, levels = coef_order),
         label     = factor(label, levels = unname(var_labels_rsf[coef_order])))


# RSF Figure 1 — Coefficient dot plot -----------------------------------------

fig_coef <- ggplot(coef_summary_rsf,
                   aes(x = mean, y = label, color = ORIGIN, shape = ORIGIN)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60", linewidth = 0.4) +
  geom_linerange(aes(xmin = lower, xmax = upper), linewidth = 0.8,
                 position = position_dodge(width = 0.55)) +
  geom_point(size = 2.8, position = position_dodge(width = 0.55)) +
  scale_color_manual(values = ecotype_colors, name = "Ecotype",
                     labels = c(MT = "Rocky Boys (MT)", AZ = "Morenci (AZ)")) +
  scale_shape_manual(values = ecotype_shapes, name = "Ecotype",
                     labels = c(MT = "Rocky Boys (MT)", AZ = "Morenci (AZ)")) +
  labs(x = "Coefficient (logit scale)", y = NULL) +
  theme_classic(base_size = 12) +
  theme(legend.position    = "bottom",
        legend.title       = element_text(face = "bold"),
        axis.text.y        = element_text(size = 10),
        panel.grid.major.x = element_line(color = "grey92", linewidth = 0.4))

ggsave(fig_path(sprintf("RSF_coef_%s.png", this_season)),
       fig_coef, width = 6, height = 5, dpi = 500)
fig_coef

# RSF Figure 2 — Bootstrap effects plots (log-RSS) ----------------------------

## predict_lp: swap coefficients into model, return linear predictor
predict_lp <- function(coef_vec, model, newdata) {
  model$coefficients <- coef_vec
  predict(model, newdata = newdata, type = "link")
}

## Generic prediction grid: vary one predictor across its data range,
## hold all others at 0 (scaled mean). x_plot is on the ORIGINAL (unscaled) scale.
make_pred_grid <- function(var_name, all_pred_vars, rsf_df, scale_p, n_pts = 100) {
  # base: all scaled predictors at 0
  base <- as.data.frame(matrix(0, nrow = n_pts,
                               ncol = length(all_pred_vars),
                               dimnames = list(NULL, all_pred_vars)))
  # sequence on the SCALED axis
  scaled_col <- rsf_df[[var_name]]
  x_scaled   <- seq(min(scaled_col, na.rm = TRUE),
                    max(scaled_col, na.rm = TRUE), length.out = n_pts)
  base[[var_name]] <- x_scaled

  # back-transform to original scale for x_plot
  raw_col <- rsf_df[[sub("_s$","", var_name)]]   # strip _s suffix to find raw column
  if (!is.null(raw_col)) {
    x_raw <- seq(min(raw_col, na.rm = TRUE), max(raw_col, na.rm = TRUE), length.out = n_pts)
  } else {
    x_raw <- x_scaled  # fallback if raw column not found
  }

  rbind(
    cbind(base, ORIGIN = factor("MT", levels = c("MT","AZ")), x_plot = x_raw),
    cbind(base, ORIGIN = factor("AZ", levels = c("MT","AZ")), x_plot = x_raw)
  )
}

## Elevation grid: vary raw elevation, convert to rescaled poly columns
make_elev_grid <- function(rsf_df, sp, n_pts = 100) {
  raw_seq  <- seq(min(rsf_df$elevation, na.rm = TRUE),
                  max(rsf_df$elevation, na.rm = TRUE), length.out = n_pts)
  poly_seq <- predict(sp$elevation_poly, newdata = as.vector(raw_seq))
  poly_seq[, 1] <- poly_seq[, 1] / sp$elev_poly_sd1
  poly_seq[, 2] <- poly_seq[, 2] / sp$elev_poly_sd2
  base <- as.data.frame(matrix(0, nrow = n_pts,
                               ncol = length(non_elev_vars),
                               dimnames = list(NULL, non_elev_vars)))
  rbind(
    cbind(base, elevation_1 = poly_seq[,1], elevation_2 = poly_seq[,2],
          ORIGIN = factor("MT", levels = c("MT","AZ")), x_plot = raw_seq),
    cbind(base, elevation_1 = poly_seq[,1], elevation_2 = poly_seq[,2],
          ORIGIN = factor("AZ", levels = c("MT","AZ")), x_plot = raw_seq)
  )
}

## Compute log-RSS for each predictor
non_elev_vars <- setdiff(pred_vars_rsf, c("elevation_1","elevation_2"))
rsf_df_plain  <- st_drop_geometry(rsf_master)
effects_list  <- list()

for (vname in non_elev_vars) {
  grid     <- make_pred_grid(vname, pred_vars_rsf, rsf_df_plain, scale_params)
  ref_grid <- grid;  ref_grid[[vname]] <- 0
  log_rss  <- apply(boo_rsf, 2, predict_lp, model = mod1, newdata = grid) -
              apply(boo_rsf, 2, predict_lp, model = mod1, newdata = ref_grid)
  effects_list[[vname]] <- data.frame(
    predictor = vname,
    label     = unname(var_labels_rsf[vname]),
    ORIGIN    = grid$ORIGIN,
    x_plot    = grid$x_plot,
    median    = apply(log_rss, 1, median),
    lower     = apply(log_rss, 1, quantile, 0.025),
    upper     = apply(log_rss, 1, quantile, 0.975)
  )
}

## Elevation block
elev_grid     <- make_elev_grid(rsf_df_plain, scale_params)
elev_ref_grid <- elev_grid
elev_ref_grid$elevation_1 <- 0;  elev_ref_grid$elevation_2 <- 0
log_rss_elev  <- apply(boo_rsf, 2, predict_lp, model=mod1, newdata=elev_grid) -
                 apply(boo_rsf, 2, predict_lp, model=mod1, newdata=elev_ref_grid)

effects_list[["elevation"]] <- data.frame(
  predictor = "elevation",
  label     = "Elevation (m)",
  ORIGIN    = elev_grid$ORIGIN,
  x_plot    = elev_grid$x_plot,
  median    = apply(log_rss_elev, 1, median),
  lower     = apply(log_rss_elev, 1, quantile, 0.025),
  upper     = apply(log_rss_elev, 1, quantile, 0.975)
)

effects_df <- bind_rows(effects_list) |>
  mutate(ORIGIN = factor(ORIGIN, levels = c("MT","AZ")),
         label  = factor(label,
                         levels = c("Elevation (m)", unname(var_labels_rsf[non_elev_vars]))))

# ## x-axis labels per panel: use original-scale units where available
# xaxis_labels <- c(
#   "Elevation (m)" = "Elevation (m)",
#   setNames(rep("Original scale", length(non_elev_vars)),
#            unname(var_labels_rsf[non_elev_vars]))
# )

fig_effects <- ggplot(effects_df, aes(x = x_plot, color = ORIGIN, fill = ORIGIN)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.18, color = NA) +
  geom_line(aes(y = median), linewidth = 0.9) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.4) +
  scale_color_manual(values = ecotype_colors, name = "Ecotype",
                     labels = c(MT = "Rocky Boys (MT)", AZ = "Morenci (AZ)")) +
  scale_fill_manual(values = ecotype_colors,  name = "Ecotype",
                    labels = c(MT = "Rocky Boys (MT)", AZ = "Morenci (AZ)")) +
  facet_wrap(~ label, scales = "free_x", ncol = 3) +
  labs(x = NULL, y = "log-RSS (relative to mean habitat)") +
  theme_classic(base_size = 11) +
  theme(strip.background   = element_rect(fill = "grey93", color = NA),
        strip.text         = element_text(face = "bold", size = 9),
        legend.position    = "bottom",
        legend.title       = element_text(face = "bold"),
        axis.text          = element_text(size = 8),
        panel.grid.major.y = element_line(color = "grey92", linewidth = 0.4))

## Manuscript numbering: pre-parturition = Figure 4, post-parturition = Figure 5
fig_effects_num <- c(pre = 4, post = 5)[[this_season]]
ggsave(fig_path(sprintf("Figure%d_RSF_effects_%s.png", fig_effects_num, this_season)),
       fig_effects, width = 8.5, height = 7, dpi = 500)
fig_effects

# RSF Figure 3 — log-RSS prediction map --------------------------------------

## Build raster prediction data frames
pred_df_base <- data.frame(
  elevation_1 = values(elevation_1r),
  elevation_2 = values(elevation_2r),
  afg16_s     = values(stack_s[["afg16_s"]]),
  pfg16_s     = values(stack_s[["pfg16_s"]]),
  slope_s     = values(stack_s[["slope_s"]]),
  rugged_s    = values(stack_s[["rugged_s"]]),
  aspect_sw_s = values(stack_s[["aspect_sw_s"]]),
  tree_s      = values(stack_s[["tree_s"]]),
  shrub_s     = values(stack_s[["shrub_s"]]),
  dist2guzz_s  = values(stack_s[["dist2guzz_s"]])
)

make_ecotype_df <- function(origin_str)
  cbind(pred_df_base, ORIGIN = factor(origin_str, levels = c("MT","AZ")))

ref_row <- function(origin_str)
  data.frame(elevation_1=0, elevation_2=0, afg16_s=0, pfg16_s=0,
             slope_s=0, rugged_s=0, aspect_sw_s=0, tree_s=0,
             shrub_s=0, dist2guzz_s=0,
             ORIGIN = factor(origin_str, levels = c("MT","AZ")))

sa_vect <- vect(study_area)

make_log_rss_rast <- function(origin_str) {
  lp     <- predict(mod1, newdata = make_ecotype_df(origin_str), type = "link")
  lp_ref <- predict(mod1, newdata = ref_row(origin_str),         type = "link")
  r <- mask(setValues(stack_s[[1]], lp - lp_ref), sa_vect)
  names(r) <- sprintf("log_RSS_%s", origin_str)
  r
}

log_rss_rast_MT <- make_log_rss_rast("MT")
log_rss_rast_AZ <- make_log_rss_rast("AZ")

plot(log_rss_rast_MT)
plot(log_rss_rast_AZ)

writeRaster(log_rss_rast_MT,
            sprintf("log_RSS_MT_%s.tif", this_season), overwrite = TRUE)
writeRaster(log_rss_rast_AZ,
            sprintf("log_RSS_AZ_%s.tif", this_season), overwrite = TRUE)

rast_to_df <- function(r, label) {
  df <- as.data.frame(r, xy = TRUE)
  names(df)[3] <- "log_RSS"
  df$ORIGIN <- label
  df[!is.na(df$log_RSS), ]
}

map_df <- rbind(
  rast_to_df(log_rss_rast_MT, "Rocky Boys (MT)"),
  rast_to_df(log_rss_rast_AZ, "Morenci (AZ)")
) |> mutate(ORIGIN = factor(ORIGIN, levels = c("Rocky Boys (MT)","Morenci (AZ)")))

log_rss_lim <- ceiling(max(abs(quantile(map_df$log_RSS, c(0.01,0.99), na.rm=TRUE))))

fig_map <- ggplot() +
  geom_raster(data = map_df, aes(x = x, y = y, fill = log_RSS)) +
  geom_sf(data = study_area, fill = NA, color = "grey20", linewidth = 0.4) +
  scale_fill_gradientn(
    colors = c("#2166AC","#92C5DE","#F7F7F7","#F4A582","#D6604D"),
    values = scales::rescale(c(-log_rss_lim, -log_rss_lim/2, 0,
                                log_rss_lim/2,  log_rss_lim)),
    limits = c(-log_rss_lim, log_rss_lim), oob = scales::squish,
    name   = "log-RSS\n(vs. mean\nhabitat)") +
  facet_wrap(~ ORIGIN, ncol = 2) +
  coord_sf(crs = crs_proj, expand = FALSE) +
  labs(x = NULL, y = NULL) +
  theme_classic(base_size = 11) +
  theme(strip.background  = element_rect(fill = "grey93", color = NA),
        strip.text        = element_text(face = "bold", size = 11),
        axis.text         = element_text(size = 7),
        legend.key.height = unit(1.2, "cm"),
        panel.border      = element_rect(color = "grey60", fill = NA, linewidth = 0.4))

ggsave(fig_path(sprintf("RSF_map_%s.png", this_season)),
       fig_map, width = 9, height = 5.5, dpi = 500)
fig_map

# Logistic discriminant analysis (LDA) ----------------------------------------
# Assess which habitat features distinguish AZ vs MT used locations directly.

dat_lda <- subset(rsf_master, Used == 1) |> st_drop_geometry() |> as.data.frame()

## Scale covariates independently from the full used-point distribution
## (separate from RSF scaling, which includes background points)
lda_ls_afg  <- log_shift_scale(dat_lda$afg16)
lda_ls_pfg  <- log_shift_scale(dat_lda$pfg16)

## Elevation: orthogonal quadratic on used points, terms rescaled to unit SD (as RSF)
lda_elev_poly <- poly(dat_lda$elevation, degree = 2, raw = FALSE)
lda_elev_sd   <- apply(lda_elev_poly, 2, sd)

dat_lda <- dat_lda |>
  mutate(
    afg16_s    = lda_ls_afg$x_s,
    pfg16_s    = lda_ls_pfg$x_s,
    aspect_sw_s = scale(aspect_sw)[,1],
    elevation_1 = lda_elev_poly[,1] / lda_elev_sd[1],
    elevation_2 = lda_elev_poly[,2] / lda_elev_sd[2],
    slope_s    = scale(slope)[,1],
    rugged_s   = scale(rugged)[,1],
    dist2guzz_s = scale(dist2guzz)[,1],
    shrub_s    = scale(shrub)[,1],
    tree_s     = scale(tree)[,1]
  )

pred_vars_lda <- c("elevation_1","elevation_2","afg16_s","pfg16_s","aspect_sw_s",
                   "slope_s","rugged_s","dist2guzz_s","shrub_s","tree_s")

## Collinearity diagnostics
corrplot(cor(dat_lda[, pred_vars_lda], use = "complete.obs"),
         method = "color", type = "upper", order = "hclust",
         addCoef.col = "black", tl.col = "black", tl.srt = 45, diag = FALSE)

cat("\nLDA VIF:\n"); print(round(calc_vif(dat_lda[, pred_vars_lda]), 2))
cat("\nLDA collinearity flags:\n"); check_collinearity(dat_lda[, pred_vars_lda], "LDA")

## Fit logistic discriminant model (response: 1=AZ, 0=MT)
mod1_lda <- glm(ORIGIN ~ elevation_1 + elevation_2 + slope_s + rugged_s + aspect_sw_s +
                         dist2guzz_s + afg16_s + pfg16_s + shrub_s + tree_s,
                data = dat_lda, family = binomial)
summary(mod1_lda)

## DHARMa diagnostics
res_lda <- DHARMa::simulateResiduals(mod1_lda)
testResiduals(res_lda)

## Binned residual plot (calibration) + AUC (discrimination) — same rationale
## as the RSF block above. No Boyce index here: Boyce is specific to the
## presence/background RSF design and doesn't apply to a two-class LDA. AUC
## reported both in-sample and via leave-one-individual-out CV.
lda_phat <- predict(mod1_lda, type = "response")
lda_y    <- as.numeric(dat_lda$ORIGIN == "AZ")

br_lda <- binned_resid(lda_y, lda_phat)
fig_binned_lda <- plot_binned_resid(
  br_lda, sprintf("LDA binned residuals (%s-parturition)", toupper(this_season)))
ggsave(fig_path(sprintf("LDA_binned_resid_%s.png", this_season)),
       fig_binned_lda, width = 6, height = 4.5, dpi = 500)
fig_binned_lda

cat("\nRunning LDA leave-one-individual-out cross-validation...\n")
lda_phat_cv <- loio_predict(formula(mod1_lda), dat_lda, id_col = "ID")

gof_lda <- data.frame(
  AUC    = round(auc_score(lda_y, lda_phat), 3),
  AUC_cv = round(auc_score(lda_y, lda_phat_cv), 3)
)
write.csv(gof_lda, tbl_path(sprintf("GOF_LDA_%s.csv", this_season)), row.names = FALSE)
cat(sprintf("\nLDA goodness-of-fit / performance (%s-parturition) — in-sample vs. leave-one-individual-out CV:\n",
            toupper(this_season)))
print(gof_lda)


# LDA — bootstrap by individual -----------------------------------------------

## Matching variable labels with RSF (same covariate = same label)
var_labels_lda <- c(
  elevation_1  = "Elevation (linear)",
  elevation_2  = "Elevation (quadratic)",
  afg16_s      = "Annual Forb/Grass",
  pfg16_s      = "Perennial Forb/Grass",
  aspect_sw_s  = "SW Aspect",
  slope_s      = "Slope",
  rugged_s     = "Ruggedness",
  dist2guzz_s   = "Distance to Permanent Water",
  shrub_s      = "Shrub Cover",
  tree_s       = "Tree Cover"
)

all_ids_lda <- levels(factor(dat_lda$ID))

bootstrap_ind <- function(df, ids) {
  id_list  <- lapply(ids, function(t) subset(df, ID == t))
  names(id_list) <- ids
  boot_ids <- sample(ids, replace = TRUE)
  for (i in seq_along(boot_ids)) id_list[[i]]$STRATUM <- i
  do.call(rbind, id_list[boot_ids])
}

boot_lda_model <- function(df, m, ids) {
  coef(update(m, data = bootstrap_ind(df, ids)))
}

## Run bootstrap — same rerun/file check pattern as RSF
n_boot_lda <- 500
boo_lda_file <- sprintf("boo_lda_%s.rds", this_season)

if (rerun || !file.exists(boo_lda_file)) {
  set.seed(456)
  cat(sprintf("Running LDA bootstrap (n = %d)...\n", n_boot_lda))
  pb      <- txtProgressBar(min = 0, max = n_boot_lda, style = 3)
  t_start <- proc.time()
  boo_lda <- sapply(seq_len(n_boot_lda), function(i) {
    setTxtProgressBar(pb, i)
    boot_lda_model(dat_lda, mod1_lda, all_ids_lda)
  })
  close(pb)
  cat(sprintf("Bootstrap complete: %.1f seconds\n",
              (proc.time() - t_start)["elapsed"]))
  saveRDS(boo_lda, boo_lda_file)
} else {
  cat(sprintf("Loading saved LDA bootstrap from %s\n", boo_lda_file))
  boo_lda <- readRDS(boo_lda_file)
}

## Coefficient summary
coef_summary_lda <- as.data.frame(t(boo_lda)) |>
  pivot_longer(everything(), names_to = "coefficient", values_to = "value") |>
  filter(coefficient != "(Intercept)") |>
  group_by(coefficient) |>
  summarise(mean  = mean(value),
            lower = quantile(value, 0.025),
            upper = quantile(value, 0.975),
            .groups = "drop") |>
  mutate(label = unname(var_labels_lda[coefficient]))


# Manuscript Table 4 — RSF + LDA coefficient estimates (bootstrap) -----------
# Combines RSF coefficients (MT, AZ) and LDA coefficients (AZ-vs-MT used-point
# discrimination) into one table per season, so all three estimates sit side
# by side for each covariate. Point estimate and 95% bootstrap CI are combined
# into one "beta (lower to upper)" string per column, rather than separate
# beta/CI columns, to keep the table manageable. Asterisk flags CIs that
# exclude zero. LDA elevation is an orthogonal quadratic (as in the RSF, but
# scaled on used points only).

fmt_coef <- function(mean, lower, upper) {
  sig <- ifelse(is.na(mean), "", ifelse(sign(lower) == sign(upper), "*", ""))
  ifelse(is.na(mean), "NA", sprintf("%.2f%s (%.2f to %.2f)", mean, sig, lower, upper))
}

table4_order <- names(var_labels_rsf)   # elevation_1, elevation_2, afg16_s, ...

## RSF: MT and AZ side by side
rsf_wide <- coef_summary_rsf |>
  select(predictor, ORIGIN, mean, lower, upper) |>
  pivot_wider(names_from = ORIGIN, values_from = c(mean, lower, upper),
              names_glue = "{ORIGIN}_{.value}")
rsf_wide <- rsf_wide[match(table4_order, rsf_wide$predictor), ]

## LDA: map to the same predictor names as the RSF table
lda_match <- c(elevation_1 = "elevation_1", elevation_2 = "elevation_2",
               afg16_s = "afg16_s", pfg16_s = "pfg16_s",
               slope_s = "slope_s", rugged_s = "rugged_s",
               aspect_sw_s = "aspect_sw_s", tree_s = "tree_s",
               shrub_s = "shrub_s", dist2guzz_s = "dist2guzz_s")

lda_rows <- coef_summary_lda[match(lda_match[table4_order], coef_summary_lda$coefficient), ]

## RSF ecotype contrast: beta_MT - beta_AZ computed within each bootstrap
## replicate (both come from the same resample), then mean and 2.5-97.5%
## percentiles. CI excluding zero = ecotypes differ; replaces eyeballing
## overlap of the two separate intervals.
boo_row <- function(v, origin)
  boo_rsf[rownames(boo_rsf) %in% c(paste0(v, ":ORIGIN", origin),
                                   paste0("ORIGIN", origin, ":", v)), ]
rsf_diff <- t(sapply(table4_order, function(v) {
  d <- boo_row(v, "MT") - boo_row(v, "AZ")
  c(mean = mean(d), lower = unname(quantile(d, 0.025)), upper = unname(quantile(d, 0.975)))
}))

table4 <- data.frame(
  Variable = unname(var_labels_rsf[table4_order]),
  MT_RSF   = fmt_coef(rsf_wide$MT_mean, rsf_wide$MT_lower, rsf_wide$MT_upper),
  AZ_RSF   = fmt_coef(rsf_wide$AZ_mean, rsf_wide$AZ_lower, rsf_wide$AZ_upper),
  MT_minus_AZ = fmt_coef(rsf_diff[, "mean"], rsf_diff[, "lower"], rsf_diff[, "upper"]),
  LDA      = fmt_coef(lda_rows$mean, lda_rows$lower, lda_rows$upper)
)

write.csv(table4, tbl_path(sprintf("Table4_coefs_%s.csv", this_season)), row.names = FALSE)

cat(sprintf(
  "\nTable 4 (%s-parturition) — %d predictors x (MT, AZ, LDA); RSF boot n = %d, LDA boot n = %d\n",
  toupper(this_season), nrow(table4), ncol(boo_rsf), ncol(boo_lda)
))


# LDA Figure 1 — Coefficient dot plot -----------------------------------------

fig_lda_coef <- ggplot(coef_summary_lda,
                       aes(x = mean, y = reorder(label, abs(mean)))) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.4) +
  geom_linerange(aes(xmin = lower, xmax = upper),
                 linewidth = 0.9, color = "#0072B2") +
  geom_point(size = 3, color = "#0072B2") +
  labs(x = "Standardized coefficient  (positive = AZ)", y = NULL) +
  theme_classic(base_size = 12) +
  theme(panel.grid.major.x = element_line(color = "grey92", linewidth = 0.4))

ggsave(fig_path(sprintf("LDA_coef_%s.png", this_season)),
       fig_lda_coef, width = 6, height = 4.5, dpi = 500)
fig_lda_coef

# LDA Figure 2 — Bootstrap effects plots --------------------------------------
# Effects computed via predict_lp on the original (unscaled) axis.
# All other predictors held at 0 (scaled mean). Y = P(AZ ecotype).

## Variable ranges from actual data (original scale for x_plot)
## Elevation is one panel (both polynomial terms vary together)
lda_effect_vars <- c("elevation", setdiff(pred_vars_lda, c("elevation_1","elevation_2")))
lda_raw_names   <- setNames(sub("_s$", "", lda_effect_vars), lda_effect_vars)
lda_effect_labels <- c(elevation = "Elevation", var_labels_lda)

lda_effects_list <- list()

for (vname in lda_effect_vars) {
  # original-scale sequence for x_plot
  raw_name <- lda_raw_names[vname]
  x_raw <- seq(min(dat_lda[[raw_name]], na.rm=TRUE),
               max(dat_lda[[raw_name]], na.rm=TRUE), length.out = 100)

  base <- as.data.frame(matrix(0, nrow = 100,
                               ncol = length(pred_vars_lda),
                               dimnames = list(NULL, pred_vars_lda)))
  if (vname == "elevation") {
    ep <- predict(lda_elev_poly, x_raw)
    base$elevation_1 <- ep[,1] / lda_elev_sd[1]
    base$elevation_2 <- ep[,2] / lda_elev_sd[2]
  } else {
    # scaled sequence
    base[[vname]] <- seq(min(dat_lda[[vname]], na.rm=TRUE),
                         max(dat_lda[[vname]], na.rm=TRUE), length.out = 100)
  }
  base$ORIGIN   <- factor("AZ", levels = c("MT","AZ"))  # predict P(AZ)
  ref           <- base; ref[, pred_vars_lda] <- 0

  # P(AZ) = plogis(linear predictor); use mean coefficients for the mean curve
  # bootstrap for uncertainty
  lp_mat  <- apply(boo_lda, 2,
                   function(cv) { mod1_lda$coefficients <- cv;
                                   predict(mod1_lda, newdata=base, type="link") })
  lp_ref  <- apply(boo_lda, 2,
                   function(cv) { mod1_lda$coefficients <- cv;
                                   predict(mod1_lda, newdata=ref,  type="link") })
  # work on probability scale for LDA (unlike RSF log-RSS)
  p_mat   <- plogis(lp_mat)

  lda_effects_list[[vname]] <- data.frame(
    predictor = vname,
    label     = unname(lda_effect_labels[vname]),
    x_plot    = x_raw,
    median    = apply(p_mat, 1, median),
    lower     = apply(p_mat, 1, quantile, 0.025),
    upper     = apply(p_mat, 1, quantile, 0.975)
  )
}

lda_effects_df <- bind_rows(lda_effects_list) |>
  mutate(label = factor(label, levels = unname(lda_effect_labels[lda_effect_vars])))

fig_lda_effects <- ggplot(lda_effects_df,
                          aes(x = x_plot, y = median)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.20, fill = "#0072B2") +
  geom_line(color = "#0072B2", linewidth = 0.9) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey50", linewidth = 0.4) +
  facet_wrap(~ label, scales = "free_x", ncol = 3) +
  labs(x = NULL, y = "P(AZ ecotype)") +
  theme_classic(base_size = 11) +
  theme(strip.background   = element_rect(fill = "grey93", color = NA),
        strip.text         = element_text(face = "bold", size = 9),
        axis.text          = element_text(size = 8),
        panel.grid.major.y = element_line(color = "grey92", linewidth = 0.4))

ggsave(fig_path(sprintf("LDA_effects_%s.png", this_season)),
       fig_lda_effects, width = 8.5, height = 7, dpi = 500)
fig_lda_effects

# LDA Figure 3 — P(AZ) spatial map --------------------------------------------

dat_sf_lda <- subset(rsf_master, Used == 1)
dat_sf_lda$PRED <- plogis(predict(mod1_lda, newdata = dat_lda))

template_fine <- rasterize(
  vect(study_area),
  rast(study_area_ext, resolution = c(100,100),
       crs = crs(vect(study_area)), vals = NA),
  field = "ORIG_FID"
)
pAZ_rast <- rasterize(vect(dat_sf_lda), template_fine,
                      field = "PRED",
                      fun   = function(x) mean(x, na.rm = TRUE),
                      background = NA)

pAZ_df <- as.data.frame(pAZ_rast, xy = TRUE) |>
  rename(pAZ = 3) |> filter(!is.na(pAZ))

fig_pAZ <- ggplot() +
  geom_tile(data = pAZ_df, aes(x = x, y = y, fill = pAZ)) +
  geom_sf(data = study_area, fill = NA, color = "grey20", linewidth = 0.4) +
  scale_fill_gradientn(
    colors = c("yellow","orange","red","darkred"),
    limits = c(0, 1), name = "P(AZ)") +
  coord_sf(crs = crs_proj, expand = FALSE) +
  labs(x = NULL, y = NULL) +
  theme_classic(base_size = 11) +
  theme(legend.key.height = unit(1.2, "cm"),
        axis.text         = element_text(size = 7),
        panel.border      = element_rect(color = "grey60", fill = NA, linewidth = 0.4))

ggsave(fig_path(sprintf("LDA_pAZ_map_%s.png", this_season)),
       fig_pAZ, width = 5, height = 6, dpi = 500)
fig_pAZ

# Manuscript Figure 3 — two-panel RSF coefficient plot (pre over post) --------
# Reads both seasons' cached bootstraps, so it doesn't depend on this_season
# (run the pipeline for both seasons first). Same mean / 2.5-97.5% bootstrap
# summary as the per-season dot plot, with a common predictor order (by mean
# |coefficient| across seasons and ecotypes) so panels compare row-for-row.

boo_summary <- function(season) {
  as.data.frame(t(readRDS(sprintf("boo_rsf_%s.rds", season)))) |>
    pivot_longer(everything(), names_to = "coef_name", values_to = "value") |>
    filter(!coef_name %in% c("(Intercept)", "ORIGINAZ")) |>
    mutate(
      ORIGIN    = case_when(str_detect(coef_name, "ORIGINMT") ~ "MT",
                            str_detect(coef_name, "ORIGINAZ") ~ "AZ"),
      predictor = str_remove(coef_name, ":?ORIGIN(MT|AZ):?") |>
                  str_remove("^:") |> str_remove(":$")
    ) |>
    group_by(predictor, ORIGIN) |>
    summarise(mean  = mean(value),
              lower = quantile(value, 0.025),
              upper = quantile(value, 0.975), .groups = "drop") |>
    mutate(season = season)
}

coef_both <- bind_rows(boo_summary("pre"), boo_summary("post"))

fig3_order <- coef_both |>
  group_by(predictor) |>
  summarise(abs_mean = mean(abs(mean)), .groups = "drop") |>
  arrange(abs_mean) |>
  pull(predictor)

coef_both <- coef_both |>
  mutate(label  = factor(unname(var_labels_rsf[as.character(predictor)]),
                         levels = unname(var_labels_rsf[fig3_order])),
         ORIGIN = factor(ORIGIN, levels = c("MT","AZ")),
         season = factor(season, levels = c("pre","post"),
                         labels = c("Pre-parturition","Post-parturition")))

fig3_coefplots <- ggplot(coef_both,
                         aes(x = mean, y = label, color = ORIGIN, shape = ORIGIN)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60", linewidth = 0.4) +
  geom_linerange(aes(xmin = lower, xmax = upper), linewidth = 0.8,
                 position = position_dodge(width = 0.55)) +
  geom_point(size = 2.8, position = position_dodge(width = 0.55)) +
  facet_wrap(~ season, ncol = 1) +
  scale_color_manual(values = ecotype_colors, name = "Ecotype",
                     labels = c(MT = "Rocky Boys (MT)", AZ = "Morenci (AZ)")) +
  scale_shape_manual(values = ecotype_shapes, name = "Ecotype",
                     labels = c(MT = "Rocky Boys (MT)", AZ = "Morenci (AZ)")) +
  labs(x = "Coefficient (logit scale)", y = NULL) +
  theme_classic(base_size = 12) +
  theme(legend.position    = "bottom",
        legend.title       = element_text(face = "bold"),
        axis.text.y        = element_text(size = 10),
        strip.background   = element_rect(fill = "grey90", color = "grey40"),
        strip.text         = element_text(face = "bold", size = 15),
        panel.grid.major.x = element_line(color = "grey92", linewidth = 0.4))

ggsave(fig_path("Figure3_rsf_coefplots.png"),
       fig3_coefplots, width = 6.5, height = 9, dpi = 500)
fig3_coefplots

# END -------------------------------------------------------------------------
