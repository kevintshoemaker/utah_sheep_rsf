# Background-density sensitivity, rerun Dec 2026 on the current RSF (ecotype-specific intercept). Standalone.
#  (A) RSF background density: refit mod1 with n_background per individual varied
#  (B) LDA: does adding an elevation quadratic improve fit / calibration?
# Reuses telemetry_cache.rds + stack_cache_*.tif; writes to SENSITIVITY/.

suppressMessages({library(terra); library(sf); library(dplyr); library(ggplot2)})
setwd("K:/public/Sean/BighornSheep/Utah")
dir.create("SENSITIVITY", showWarnings = FALSE)
crs_proj   <- 26912
study_area <- st_read("UT_StudyArea_12_2023.shp", quiet = TRUE) |> st_transform(crs_proj)
cc     <- readRDS("telemetry_cache.rds")
ind_df <- cc$ind_df

used_sf <- function(season) {
  d <- cc[[paste0("dat_", season)]]
  st_sf(ID = as.character(d$ID), X = d$X, Y = d$Y, geometry = st_geometry(d))
}
lss <- function(x) as.numeric(scale(log(x + abs(min(x)) + 0.5)))   # log-shift-scale, as in pipeline
z   <- function(x) as.numeric(scale(x))

# (A) Background-density sensitivity --------------------------------------------

rsf_formula <- Used ~ ORIGIN + elevation_1:ORIGIN + elevation_2:ORIGIN + slope_s:ORIGIN +
  rugged_s:ORIGIN + aspect_sw_s:ORIGIN + afg16_s:ORIGIN + pfg16_s:ORIGIN +
  tree_s:ORIGIN + shrub_s:ORIGIN + dist2guzz_s:ORIGIN

fit_rsf <- function(season, n_bg, seed = 42) {
  used  <- used_sf(season)
  ids   <- sort(unique(used$ID))
  hull  <- st_convex_hull(st_union(used))
  avail <- st_intersection(st_buffer(hull, dist = 1000), study_area)
  set.seed(seed)
  bg <- bind_rows(lapply(ids, function(id) {
    pts <- st_set_crs(st_as_sf(st_sample(avail, size = n_bg, type = "random")), crs_proj)
    xy  <- st_coordinates(pts)
    st_sf(ID = id, X = xy[, 1], Y = xy[, 2], geometry = st_geometry(pts))
  }))
  used$Used <- 1L; bg$Used <- 0L
  rm <- rbind(used, bg)
  rm$ORIGIN <- ind_df$ORIGIN[match(rm$ID, as.character(ind_df$ID))]
  stk <- rast(sprintf("stack_cache_%s.tif", season))
  df  <- cbind(st_drop_geometry(rm), terra::extract(stk, vect(rm), ID = FALSE))
  df  <- df[complete.cases(df), ]
  ep  <- poly(df$elevation, degree = 2, raw = FALSE)
  df$elevation_1 <- ep[, 1] / sd(ep[, 1]);  df$elevation_2 <- ep[, 2] / sd(ep[, 2])
  df$afg16_s <- lss(df$afg16);  df$pfg16_s <- lss(df$pfg16)
  df$slope_s <- z(df$slope);  df$aspect_sw_s <- z(df$aspect_sw);  df$rugged_s <- z(df$rugged)
  df$tree_s  <- z(pmin(df$tree, 10));  df$shrub_s <- z(pmin(df$shrub, 30))
  df$dist2guzz_s <- z(df$dist2guzz)
  df$ORIGIN <- factor(df$ORIGIN, levels = c("MT", "AZ"))
  m <- glm(rsf_formula, data = df, family = binomial)
  cf <- coef(m)[names(coef(m)) != "(Intercept)"]
  data.frame(season = season, n_bg = n_bg, seed = seed, n_rows = nrow(df),
             n_bg_kept = sum(df$Used == 0), coef = names(cf), est = unname(cf))
}

grid <- rbind(expand.grid(n_bg = c(250, 500, 1000, 2000, 5000), seed = 42),
              data.frame(n_bg = 1000, seed = c(1, 2, 3, 4)))   # extra seeds = Monte Carlo noise at default n
res_A <- bind_rows(lapply(c("pre", "post"), function(s)
  bind_rows(lapply(seq_len(nrow(grid)), function(i) {
    cat(sprintf("A: %s n_bg=%d seed=%d\n", s, grid$n_bg[i], grid$seed[i]))
    fit_rsf(s, grid$n_bg[i], grid$seed[i]) }))))
write.csv(res_A, "SENSITIVITY/background_density_coefs_long_ecotypeint.csv", row.names = FALSE)

# Deviation from n = 5000 in bootstrap-SE units (intercepts excluded: they scale with n by design)
dev <- bind_rows(lapply(c("pre", "post"), function(s) {
  b <- readRDS(sprintf("boo_rsf_%s.rds", s)); bse <- apply(b, 1, sd)
  ra <- res_A[res_A$season == s & !res_A$coef %in% c("(Intercept)", "ORIGINAZ"), ]
  ref <- ra[ra$n_bg == 5000, c("coef", "est")]; names(ref)[2] <- "ref5000"
  ra <- merge(ra, ref, by = "coef")
  key <- sapply(ra$coef, function(k) { alt <- paste(rev(strsplit(k, ":")[[1]]), collapse = ":"); if (k %in% rownames(b)) k else alt })
  ra$bootSE <- bse[match(key, names(bse))]
  ra$dev_in_SE <- (ra$est - ra$ref5000) / ra$bootSE
  ra }))
write.csv(dev, "SENSITIVITY/background_density_dev_ecotypeint.csv", row.names = FALSE)
summ <- dev |> group_by(season, n_bg, seed) |>
  summarise(max_abs_dev = max(abs(est - ref5000)), max_dev_in_bootSE = max(abs(dev_in_SE)),
            worst = coef[which.max(abs(dev_in_SE))], NA_se = sum(is.na(bootSE)), .groups = "drop")
cat("\n=== Max deviation from n=5000 fit ===\n"); print(as.data.frame(summ))
write.csv(summ, "SENSITIVITY/background_density_summary_ecotypeint.csv", row.names = FALSE)
wide <- res_A[res_A$seed == 42, c("season","coef","n_bg","est")] |> tidyr::pivot_wider(names_from = n_bg, values_from = est, names_prefix = "n")
cat("\nCoefficients by n_background (seed 42):\n"); print(as.data.frame(wide), digits = 3)
sd1000 <- res_A[res_A$n_bg == 1000, ] |> group_by(season, coef) |> summarise(seed_sd = sd(est), .groups = "drop")
cat("\nSeed SD at n=1000:\n"); print(as.data.frame(sd1000 |> group_by(season) |> summarise(median_sd = median(seed_sd), max_sd = max(seed_sd))))
cat("\nBackground rows kept:\n"); print(unique(res_A[res_A$seed == 42, c("season","n_bg","n_bg_kept")]))
