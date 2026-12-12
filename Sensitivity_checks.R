# Sensitivity checks (Oct 2026), standalone: does not touch pipeline caches/outputs.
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

rsf_formula <- Used ~ elevation_1:ORIGIN + elevation_2:ORIGIN + slope_s:ORIGIN +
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
write.csv(res_A, "SENSITIVITY/background_density_coefs_long.csv", row.names = FALSE)

# Summary: deviation from the n = 5000 fit, in units of the bootstrap SE
summ_A <- bind_rows(lapply(c("pre", "post"), function(s) {
  b  <- readRDS(sprintf("boo_rsf_%s.rds", s)); bse <- apply(b, 1, sd)
  ra <- res_A[res_A$season == s, ]
  ref <- ra[ra$n_bg == 5000, c("coef", "est")]; names(ref)[2] <- "ref5000"
  ra <- merge(ra, ref, by = "coef")
  ra$bootSE <- bse[match(sapply(ra$coef, function(k) {
    alt <- paste(rev(strsplit(k, ":")[[1]]), collapse = ":"); if (k %in% rownames(b)) k else alt }), names(bse))]
  ra$dev_in_SE <- abs(ra$est - ra$ref5000) / ra$bootSE
  ra |> group_by(season, n_bg, seed) |>
    summarise(max_abs_dev = max(abs(est - ref5000)), max_dev_in_bootSE = max(dev_in_SE), .groups = "drop")
}))
cat("\n=== (A) Max deviation of any coefficient from the n=5000 fit ===\n"); print(as.data.frame(summ_A))
write.csv(summ_A, "SENSITIVITY/background_density_summary.csv", row.names = FALSE)

wide <- res_A[res_A$seed == 42, ] |> tidyr::pivot_wider(names_from = n_bg, values_from = c(est, n_bg_kept), names_sep = "_")
cat("\nCoefficients by n_background (seed 42):\n"); print(as.data.frame(wide[, c("season", "coef", paste0("est_", c(250, 500, 1000, 2000, 5000)))]), digits = 3)

# (B) LDA elevation quadratic --------------------------------------------------

binned_resid <- function(y, phat) {
  n <- length(y); nb <- max(4, floor(sqrt(n))); o <- order(phat)
  data.frame(y = y[o], p = phat[o], bin = ceiling(seq_len(n) / (n / nb))) |>
    group_by(bin) |> summarise(mp = mean(p), mr = mean(y - p), n = n(), .groups = "drop") |>
    mutate(se = sqrt(mp * (1 - mp) / n))
}
auc_score <- function(y, p) { r <- rank(p); n1 <- sum(y == 1); n0 <- sum(y == 0); (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
loio_predict <- function(formula, data, id_col) {
  ph <- rep(NA_real_, nrow(data))
  for (id in unique(data[[id_col]])) { te <- data[[id_col]] == id
    m <- glm(formula, data = data[!te, ], family = binomial)
    ph[te] <- predict(m, newdata = data[te, ], type = "response") }
  ph
}

build_lda <- function(season) {
  used <- used_sf(season); used$ORIGIN <- ind_df$ORIGIN[match(used$ID, as.character(ind_df$ID))]
  stk <- rast(sprintf("stack_cache_%s.tif", season))
  df  <- cbind(st_drop_geometry(used), terra::extract(stk, vect(used), ID = FALSE))
  df  <- df[complete.cases(df), ]
  ep  <- poly(df$elevation, degree = 2, raw = FALSE)
  df$elevation_1 <- ep[, 1] / sd(ep[, 1]);  df$elevation_2 <- ep[, 2] / sd(ep[, 2])
  df$elevation_s <- z(df$elevation)
  df$afg16_s <- lss(df$afg16);  df$pfg16_s <- lss(df$pfg16)
  df$slope_s <- z(df$slope);  df$aspect_sw_s <- z(df$aspect_sw);  df$rugged_s <- z(df$rugged)
  df$dist2guzz_s <- z(df$dist2guzz);  df$shrub_s <- z(df$shrub);  df$tree_s <- z(df$tree)   # no caps (as in pipeline LDA)
  df$ORIGIN <- factor(df$ORIGIN, levels = c("MT", "AZ"))
  df
}

others <- "slope_s + rugged_s + aspect_sw_s + dist2guzz_s + afg16_s + pfg16_s + shrub_s + tree_s"
f_lin  <- as.formula(paste("ORIGIN ~ elevation_s +", others))
f_quad <- as.formula(paste("ORIGIN ~ elevation_1 + elevation_2 +", others))

rows_B <- list()
for (s in c("pre", "post")) {
  d <- build_lda(s); y <- as.numeric(d$ORIGIN == "AZ")
  cat(sprintf("\nB: %s, n = %d used locations, %d individuals\n", s, nrow(d), length(unique(d$ID))))
  for (v in c("linear", "quadratic")) {
    f <- if (v == "linear") f_lin else f_quad
    m <- glm(f, data = d, family = binomial); ph <- fitted(m)
    pcv <- loio_predict(f, d, "ID")
    br <- binned_resid(y, ph)
    rows_B[[length(rows_B) + 1]] <- data.frame(season = s, elevation = v, AIC = AIC(m), deviance = deviance(m),
      AUC = auc_score(y, ph), AUC_cv = auc_score(y, pcv),
      logloss_cv = -mean(y * log(pcv) + (1 - y) * log(1 - pcv)),
      n_bins = nrow(br), bins_outside_band = sum(abs(br$mr) > 2 * br$se))
    if (v == "quadratic") {
      set.seed(456); ids <- unique(d$ID)
      bq <- replicate(500, { bi <- sample(ids, replace = TRUE)
        dd <- do.call(rbind, lapply(bi, function(i) d[d$ID == i, ]))
        unname(coef(glm(f_quad, data = dd, family = binomial))["elevation_2"]) })
      cat(sprintf("   quadratic term: est = %.2f, individual-bootstrap 95%% CI (%.2f, %.2f)\n",
                  coef(m)["elevation_2"], quantile(bq, .025), quantile(bq, .975)))
      p <- ggplot(br, aes(mp, mr)) + geom_ribbon(aes(ymin = -2 * se, ymax = 2 * se), fill = "grey70", alpha = .4) +
        geom_hline(yintercept = 0, linetype = "dashed") + geom_point(color = "#2166AC") +
        labs(x = "Mean predicted probability (bin)", y = "Mean residual (bin)",
             title = sprintf("LDA with elevation quadratic: binned residuals (%s)", toupper(s))) + theme_classic(base_size = 11)
      ggsave(sprintf("SENSITIVITY/LDA_quadratic_binned_resid_%s.png", s), p, width = 6, height = 4.5, dpi = 300)
    }
  }
}
res_B <- bind_rows(rows_B)
cat("\n=== (B) LDA linear vs. quadratic elevation ===\n"); print(res_B, digits = 3)
write.csv(res_B, "SENSITIVITY/LDA_quadratic_comparison.csv", row.names = FALSE)
cat("\nDone.\n")
