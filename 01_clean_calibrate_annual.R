###########################################################################
# STEP 1 – Iceland Landsat NDVI: clean, cross-calibrate, seasonal correction
#
# Input : Phase 2 GEE CSVs (iceland_lsat_1km_*.csv) + iceland_cells_1km.csv
# Output: cell_year_ndvi.csv  – one harmonised late-summer NDVI value per
#                               1 km cell per year, with its standard error
#         calibration_models.rds, diagnostics (PNG + CSV)
#
# Workflow
#   1. Load & clean      cloud/snow/edge screening on the cell-scene means
#   2. Cross-calibrate   to Landsat 7 (ETM+) scale using same-cell pairs
#                        observed <= 8 days apart in overlap years:
#                          LC09 -> LC08   (2022–2025)
#                          LC08 -> LE07   (2013)
#                          LT05 -> LE07   (2006, 2009)
#                        Model: GAM  ndvi_ref ~ s(ndvi_src) + s(doy) + day_gap,
#                        predicted at day_gap = 0. Cell-grouped 5-fold CV.
#   3. Seasonal correction  per cell:
#                        ndvi ~ B-spline(doy) + year   (shared seasonal shape,
#                        year-specific level), robust refit after dropping
#                        outliers. Annual value = fitted NDVI at REF_DOY,
#                        with its standard error.
#
# Packages: data.table, mgcv, splines, ggplot2
###########################################################################

suppressPackageStartupMessages({
  library(data.table); library(mgcv); library(splines); library(ggplot2)
})

# ------------------------------ SETTINGS ---------------------------------
DATA_DIR  <- "data"              # folder with the GEE CSVs
OUT_DIR   <- "published_version/01_calibration"
CELLS_CSV <- NULL                # NULL = find iceland_cells_1km*.csv in DATA_DIR

# Cleaning
MIN_CLEAR_FRAC <- 0.5            # share of in-scene land in the cell that is clear
MIN_AVAIL_FRAC <- 0.5            # share of the cell's land inside the scene
MAX_NDSI       <- 0.4            # residual snow screen
MAX_GREEN      <- 0.30           # residual cloud / snow screen (bright)
MIN_NDVI       <- -0.2
DROP_L7_AFTER  <- 2017           # ETM+ orbit drift; no effect if no L7 data after 2017

# Calibration
PAIR_MAX_GAP   <- 8              # days between paired observations
PAIR_MIN_CLEAR <- 0.8            # stricter clear fraction for calibration pairs
PAIR_MAX_DIFF  <- 0.15           # drop pairs that changed a lot (residual cloud, real change)

# Calibration uncertainty (-> priors for sensor-offset terms in the INLA model)
CAL_BOOT      <- 100              # bootstrap refits (resampling cells) per calibration
CAL_SD_FLOOR  <- 0.005            # minimum prior sd (NDVI): one overlap year can't
                                  # pin a sensor offset more tightly than this

# Seasonal model
DOY_MIN  <- 152; DOY_MAX <- 273  # extraction window
SPLINE_DF <- 4                   # flexibility of the per-cell seasonal curve
REF_DOY   <- 225                 # 13 Aug – standardised late-summer date (~peak for vegetated cells)
OUTLIER_K <- 4                   # drop |resid| > K * robust SD, then refit
NEAR_DAYS <- 30                  # report obs within +-30 d of REF_DOY
MAX_GAP   <- 40                  # drop cell-years whose nearest obs is > 40 d from REF_DOY
MAX_SE    <- 0.10                # drop cell-years with SE > 0.10 (unreliable)

SENSOR_COLS <- c(LT05 = "#2a78d6", LE07 = "#eb6834", LC08 = "#1baf7a", LC09 = "#eda100")

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
set.seed(1)

# =========================================================================
# 1. LOAD & CLEAN
# =========================================================================
files <- list.files(DATA_DIR, "iceland_lsat_1km_.*\\.csv$", full.names = TRUE)
files <- files[file.size(files) > 1000]               # skip header-only exports
cat("Reading", length(files), "files\n")
obs <- rbindlist(lapply(files, fread), use.names = TRUE)
obs <- unique(obs, by = c("cell_id", "scene_id"))
n0 <- nrow(obs)

if (is.null(CELLS_CSV))
  CELLS_CSV <- list.files(DATA_DIR, "iceland_cells_1km.*\\.csv$", full.names = TRUE)[1]
cells <- fread(CELLS_CSV)

obs[, ndsi := (green - swir1) / (green + swir1)]
obs[, ndvi_sd := sqrt(pmax(ndvi_sq - ndvi^2, 0))]

clean_log <- data.table(step = "raw", n = n0)
keep_step <- function(cond, label) {
  obs <<- obs[cond]
  clean_log <<- rbind(clean_log, data.table(step = label, n = nrow(obs)))
}
keep_step(obs$clear_frac >= MIN_CLEAR_FRAC, "clear_frac")
keep_step(obs$avail_frac >= MIN_AVAIL_FRAC, "avail_frac")
keep_step(obs$ndsi <= MAX_NDSI | is.na(obs$ndsi), "ndsi (snow)")
keep_step(obs$green <= MAX_GREEN, "green (bright)")
keep_step(obs$ndvi >= MIN_NDVI, "ndvi floor")
keep_step(obs$doy >= DOY_MIN & obs$doy <= DOY_MAX, "doy window")
keep_step(!(obs$satellite == "LE07" & obs$year > DROP_L7_AFTER), "L7 drift")
print(clean_log)
fwrite(clean_log, file.path(OUT_DIR, "cleaning_log.csv"))

# =========================================================================
# 2. CROSS-SENSOR CALIBRATION (to Landsat 7 scale)
# =========================================================================
make_pairs <- function(src, ref) {
  a <- obs[satellite == src & clear_frac >= PAIR_MIN_CLEAR,
           .(cell_id, year, doy, ndvi_src = ndvi)]
  b <- obs[satellite == ref & clear_frac >= PAIR_MIN_CLEAR,
           .(cell_id, year, doy_ref = doy, ndvi_ref = ndvi)]
  p <- merge(a, b, by = c("cell_id", "year"), allow.cartesian = TRUE)
  p <- p[abs(doy_ref - doy) <= PAIR_MAX_GAP]
  p[, day_gap := doy_ref - doy]
  p <- p[abs(ndvi_ref - ndvi_src) <= PAIR_MAX_DIFF]
  p
}

fit_cal <- function(p) {
  k_doy <- if (uniqueN(p$doy) > 20) 5 else 3
  gam(ndvi_ref ~ s(ndvi_src, k = 6) + s(doy, k = k_doy) + day_gap,
      data = p, method = "REML")
}

cv_cal <- function(p, k = 5) {
  ids <- unique(p$cell_id)
  fold <- setNames(sample(rep(1:k, length.out = length(ids))), ids)
  p[, fold := fold[cell_id]]
  res <- rbindlist(lapply(1:k, function(f) {
    m <- fit_cal(p[fold != f])
    te <- p[fold == f]
    te[, pred := predict(m, newdata = te)]
    te
  }))
  # compare at the observed day_gap (that is what the target saw)
  attr(p, "cv_resid") <- res[, .(resid = mean(pred - ndvi_ref), n = .N), by = year]
  cv_last <<- attr(p, "cv_resid")
  data.table(
    n_pairs = nrow(p), n_cells = uniqueN(p$cell_id),
    years = paste(sort(unique(p$year)), collapse = ","),
    bias_raw = mean(res$ndvi_src - res$ndvi_ref),
    rmse_raw = sqrt(mean((res$ndvi_src - res$ndvi_ref)^2)),
    bias_cal = mean(res$pred - res$ndvi_ref),
    rmse_cal = sqrt(mean((res$pred - res$ndvi_ref)^2)))
}

apply_cal <- function(m, src_rows) {
  nd <- data.table(ndvi_src = src_rows$ndvi, doy = src_rows$doy, day_gap = 0)
  as.numeric(predict(m, newdata = nd))
}

obs[, ndvi_cal := ndvi]
cal_models <- list(); cal_stats <- list(); cal_pairs <- list(); cv_resid_by_year <- list()

# 2a. LC09 -> LC08
if (obs[satellite == "LC09", .N] > 0) {
  p <- make_pairs("LC09", "LC08"); cal_pairs$LC09 <- p
  cal_stats$LC09_to_LC08 <- cv_cal(p); cv_resid_by_year$LC09 <- cv_last
  cal_models$LC09_to_LC08 <- fit_cal(p)
  obs[satellite == "LC09", ndvi_cal := apply_cal(cal_models$LC09_to_LC08, .SD)]
}

# 2b. LC08 -> LE07 (fit on LC08 only), apply to LC08 and LC08-scaled LC09
if (obs[satellite == "LC08", .N] > 0) {
  p <- make_pairs("LC08", "LE07"); cal_pairs$LC08 <- p
  cal_stats$LC08_to_LE07 <- cv_cal(p); cv_resid_by_year$LC08 <- cv_last
  cal_models$LC08_to_LE07 <- fit_cal(p)
  idx <- obs$satellite %in% c("LC08", "LC09")
  obs[idx, ndvi_cal := apply_cal(cal_models$LC08_to_LE07,
                                 data.table(ndvi = ndvi_cal, doy = doy))]
}

# 2c. LT05 -> LE07
if (obs[satellite == "LT05", .N] > 0) {
  p <- make_pairs("LT05", "LE07"); cal_pairs$LT05 <- p
  cal_stats$LT05_to_LE07 <- cv_cal(p); cv_resid_by_year$LT05 <- cv_last
  cal_models$LT05_to_LE07 <- fit_cal(p)
  obs[satellite == "LT05", ndvi_cal := apply_cal(cal_models$LT05_to_LE07, .SD)]
}

cal_stats <- rbindlist(cal_stats, idcol = "model")
num <- names(cal_stats)[sapply(cal_stats, is.numeric)]
cal_stats[, (num) := lapply(.SD, function(z) round(z, 4)), .SDcols = num]
cat("\nCalibration (cell-grouped 5-fold CV):\n"); print(cal_stats)
fwrite(cal_stats, file.path(OUT_DIR, "calibration_cv_stats.csv"))
saveRDS(cal_models, file.path(OUT_DIR, "calibration_models.rds"))

# ---- 2d. Calibration uncertainty -> offset priors ------------------------
# (i) sampling: refit on bootstrap samples of cells; sd of the mean correction
#     applied to that sensor's observations
# (ii) systematic: spread of the out-of-fold residual offset between overlap
#      years (needs >= 2 overlap years)
boot_sd <- function(key, model_name) {
  p <- cal_pairs[[key]]; m0 <- cal_models[[model_name]]
  src <- obs[satellite == key][sample(.N, min(.N, 20000))]
  nd <- data.table(ndvi_src = src$ndvi, doy = src$doy, day_gap = 0)
  base <- mean(predict(m0, newdata = nd))
  ids <- unique(p$cell_id)
  d <- vapply(seq_len(CAL_BOOT), function(b) {
    bi <- sample(ids, length(ids), replace = TRUE)
    pb <- p[data.table(cell_id = bi), on = "cell_id", allow.cartesian = TRUE]
    mean(predict(fit_cal(pb), newdata = nd)) - base
  }, numeric(1))
  sd(d)
}
year_sd <- function(key) {
  r <- cv_resid_by_year[[key]]
  if (is.null(r) || nrow(r[n >= 200]) < 2) return(NA_real_)
  sd(r[n >= 200]$resid)
}
cat("\nBootstrapping calibration uncertainty (", CAL_BOOT, "refits each)...\n")
unc <- data.table(
  sensor = c("LT05", "LC08", "LC09"),
  model  = c("LT05_to_LE07", "LC08_to_LE07", "LC09_to_LC08"))
unc <- unc[model %in% names(cal_models)]
unc[, boot_sd := mapply(boot_sd, sensor, model)]
unc[, between_year_sd := sapply(sensor, year_sd)]
unc[, overlap_years := sapply(sensor, function(k) paste(cv_resid_by_year[[k]][n >= 200]$year, collapse = ","))]

# Offset groups used in the model (Landsat 7 = reference):
#   L5  : LT05 -> LE07
#   OLI : LC08 -> LE07 (+ LC09 -> LC08 chained)
# Where only one overlap year exists, the between-year sd is unknown; use the
# largest between-year sd observed for any sensor as a proxy, and never go
# below CAL_SD_FLOOR.
proxy_year_sd <- suppressWarnings(max(unc$between_year_sd, na.rm = TRUE))
if (!is.finite(proxy_year_sd)) proxy_year_sd <- 0
gsd <- function(s) {
  r <- unc[sensor == s]
  if (!nrow(r)) return(0)
  y <- if (is.na(r$between_year_sd)) proxy_year_sd else r$between_year_sd
  sqrt(r$boot_sd^2 + y^2)
}
priors <- data.table(
  group = c("L5", "OLI"),
  prior_sd_raw = c(gsd("LT05"), sqrt(gsd("LC08")^2 + gsd("LC09")^2)))
priors[, prior_sd := pmax(prior_sd_raw, CAL_SD_FLOOR)]
priors[, note := c("LT05 -> LE07",
                   "LC08 -> LE07 (+ LC09 -> LC08); single overlap year -> proxy between-year sd")]
cat("\nResidual calibration uncertainty:\n"); print(unc, digits = 3)
cat("\nPrior sd for sensor-offset terms (NDVI):\n"); print(priors, digits = 3)
fwrite(unc, file.path(OUT_DIR, "calibration_uncertainty.csv"))
fwrite(priors, file.path(OUT_DIR, "calibration_offset_priors.csv"))
fwrite(rbindlist(cv_resid_by_year, idcol = "sensor"),
       file.path(OUT_DIR, "calibration_residual_by_year.csv"))

# Calibration curves plot
curves <- rbindlist(lapply(names(cal_models), function(nm) {
  m <- cal_models[[nm]]
  x <- seq(-0.1, 0.9, by = 0.01)
  data.table(model = nm, ndvi_src = x,
             ndvi_ref = predict(m, data.table(ndvi_src = x, doy = REF_DOY, day_gap = 0)))
}))
g <- ggplot(curves, aes(ndvi_src, ndvi_ref - ndvi_src)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_line(linewidth = 0.8, colour = "#2a78d6") +
  facet_wrap(~model) +
  labs(x = "NDVI from source sensor", y = "Correction added (NDVI units)",
       title = "Cross-sensor calibration curves (at reference date, day gap = 0)") +
  theme_minimal(base_size = 11)
ggsave(file.path(OUT_DIR, "calibration_curves.png"), g, width = 9, height = 3.5, dpi = 600)   # Figure S1

# =========================================================================
# 3. SEASONAL CORRECTION – per cell, annual value at REF_DOY
# =========================================================================
knots_bdry <- c(DOY_MIN, DOY_MAX)
# One fixed basis for every cell: bs() called on a single value or on each cell's
# own DOYs would place the interior knot(s) at the quantiles of THOSE values, so
# the basis used to predict at REF_DOY would not match the one used in the fit.
SEAS_BASIS <- bs(DOY_MIN:DOY_MAX, df = SPLINE_DF, Boundary.knots = knots_bdry)
B_ref <- predict(SEAS_BASIS, REF_DOY)

fit_cell <- function(d) {
  yrs <- sort(unique(d$year))
  if (nrow(d) < SPLINE_DF + length(yrs) + 3) return(NULL)
  fitone <- function(dd) {
    B <- predict(SEAS_BASIS, dd$doy)
    Y <- factor(dd$year, levels = sort(unique(dd$year)))
    X <- cbind(B, model.matrix(~ Y - 1))       # year intercepts, spline w/o intercept
    lm.wfit(X, dd$ndvi_cal, w = dd$clear_frac)
  }
  f <- fitone(d)
  r <- f$residuals
  rsd <- 1.4826 * median(abs(r - median(r)))
  thr <- max(OUTLIER_K * rsd, 0.03)
  d <- d[abs(r) <= thr]
  if (nrow(d) < SPLINE_DF + uniqueN(d$year) + 3) return(NULL)
  f <- fitone(d)
  yrs <- sort(unique(d$year))
  p <- SPLINE_DF + length(yrs)
  if (f$rank < p) return(NULL)                   # rank deficient – skip cell
  sigma2 <- sum(d$clear_frac * f$residuals^2) / (nrow(d) - p)
  V <- chol2inv(qr.R(f$qr)) * sigma2             # full rank -> no pivoting
  beta <- f$coefficients
  nb <- SPLINE_DF
  # prediction at REF_DOY for each year: B_ref %*% b_spline + b_year
  out <- rbindlist(lapply(seq_along(yrs), function(i) {
    x0 <- c(as.numeric(B_ref), rep(0, length(yrs))); x0[nb + i] <- 1
    data.table(year = yrs[i],
               ndvi = sum(x0 * beta),
               se = sqrt(as.numeric(t(x0) %*% V %*% x0)))
  }))
  # shared seasonal curve peak (for information)
  grid <- DOY_MIN:DOY_MAX
  curve <- predict(SEAS_BASIS, grid) %*% beta[1:nb]
  out[, `:=`(peak_doy = grid[which.max(curve)],
             resid_sd = sqrt(sigma2))]
  # weighted share of each sensor group in the observations behind each
  # year's value (same weights as the fit) -> exposure to sensor offsets
  summ <- d[, .(n_obs = .N,
                n_near = sum(abs(doy - REF_DOY) <= NEAR_DAYS),
                min_gap = min(abs(doy - REF_DOY)),
                sensors = paste(sort(unique(satellite)), collapse = "+"),
                share_L5  = sum(clear_frac[satellite == "LT05"]) / sum(clear_frac),
                share_L7  = sum(clear_frac[satellite == "LE07"]) / sum(clear_frac),
                share_OLI = sum(clear_frac[satellite %in% c("LC08", "LC09")]) / sum(clear_frac)),
            by = year]
  merge(out, summ, by = "year")
}

cat("\nFitting seasonal model for", uniqueN(obs$cell_id), "cells...\n")
setkey(obs, cell_id)
t0 <- Sys.time()
cy <- obs[, fit_cell(.SD), by = cell_id,
          .SDcols = c("year", "doy", "ndvi_cal", "clear_frac", "satellite")]
cat("Done in", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")

n_before <- nrow(cy)
cy <- cy[min_gap <= MAX_GAP & se <= MAX_SE]
cat("Dropped", n_before - nrow(cy), "cell-years (min_gap >", MAX_GAP, "or se >", MAX_SE, ")\n")

cy <- merge(cy, cells[, .(cell_id, ix, iy, x, y, lon, lat, land_frac)], by = "cell_id")
setcolorder(cy, c("cell_id", "year", "ndvi", "se", "n_obs", "n_near", "min_gap",
                  "sensors", "peak_doy", "resid_sd"))
fwrite(cy, file.path(OUT_DIR, "cell_year_ndvi.csv"))

# =========================================================================
# 4. DIAGNOSTICS
# =========================================================================
cat("\nCell-years:", nrow(cy), " cells:", uniqueN(cy$cell_id),
    " years:", paste(range(cy$year), collapse = "-"), "\n")
print(summary(cy[, .(ndvi, se, n_obs, n_near, min_gap, peak_doy)]))

# Iceland-wide yearly median: raw scene NDVI (uncalibrated) vs harmonised value,
# computed on raw obs near REF_DOY so the comparison is like-for-like in season.
raw_year <- obs[abs(doy - REF_DOY) <= NEAR_DAYS,
                .(ndvi = median(ndvi)), by = .(year, satellite)]
cal_year <- cy[, .(ndvi = median(ndvi)), by = year]
yr <- rbind(raw_year[, .(year, ndvi, series = paste("raw", satellite))],
            cal_year[, .(year, ndvi, series = "harmonised (all sensors)")])
fwrite(yr, file.path(OUT_DIR, "iceland_median_by_year.csv"))

cols <- c(setNames(SENSOR_COLS, paste("raw", names(SENSOR_COLS))),
          "harmonised (all sensors)" = "#222222")
g <- ggplot(yr, aes(year, ndvi, colour = series)) +
  geom_line(data = yr[series == "harmonised (all sensors)"], linewidth = 1) +
  geom_point(data = yr[series != "harmonised (all sensors)"], size = 2) +
  scale_colour_manual(values = cols, name = NULL) +
  labs(x = NULL, y = "Median NDVI across sampled cells",
       title = "Iceland: raw NDVI by sensor (within 30 days of 13 Aug) vs harmonised 13 Aug NDVI") +
  theme_minimal(base_size = 11) + theme(legend.position = "bottom")
ggsave(file.path(OUT_DIR, "iceland_median_by_year.png"), g, width = 9, height = 5, dpi = 300)

cat("\nOutputs written to", normalizePath(OUT_DIR), "\n")
