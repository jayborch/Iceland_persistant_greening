###########################################################################
# STEP 3 – Iceland NDVI 1990–2025: space-time model in R-INLA with elevation
#           and summer temperature. Run with CLIMATE <- FALSE for the no-climate
#           model used in the climate screening (step 4).
#
# Inputs : cell_year_ndvi.csv, calibration_offset_priors.csv  (step 1)
#          cell_year_climate.csv                               (step 2)
#          data/projected_DEM_50m.tif  (ISN93 / EPSG:3057, 50 m)
#          optional glacier layer (see GLACIER_TIF)
#
# The 50 m DEM is averaged onto the SAME 1 km grid as the sampled cells
# (cell edges at multiples of 1000 m in ISN93). Model, covariates and
# predictions are all at 1 km.
#
# Model (t = (year - 2007.5) / 10, trends per decade):
#
#   ndvi[c,y] = b0 + f(elev[c]) + b_sd*elev_sd[c]       terrain (natural spline + ruggedness)
#             + (b1 + b_te*elev_std[c]) * t              national trend, varying with elevation
#             + d_L5*share_L5[c,y] + d_OLI*share_OLI[c,y]  sensor-calibration offsets with
#                                                        informative priors (CALIB_OFFSETS)
#             + u(s)                                     persistent spatial pattern (SPDE)
#             + t * v(s)                                 regional linear trend (SPDE, range
#                                                        fixed at V_RANGE_FIXED, e.g. 50 km)
#             + t * vl(s)                                LOCAL linear trend (SPDE, range estimated,
#                                                        ~10-20 km): local degradation / recovery
#                                                        mapped everywhere (TREND_LOCAL)
#             + sum_k B_k(year) z_k(s)                   SLOW smooth deviations from the linear
#                                                        trend: broad SPDE fields (replicates)
#                                                        x smooth time basis with the linear part
#                                                        removed. "regional": smooth spatial
#                                                        B-spline surfaces (iid coefficients, one
#                                                        hyperparameter); "regional_spde": SPDE
#                                                        replicates; "national": rw2 curve
#             + beta(s) * T'[c,y]                        CLIMATE: summer temperature anomaly of the
#                                                        cell (vs its 1990-2025 mean, ERA5-Land);
#                                                        beta = b_T + b_Te*elev (+ SPDE field)
#                                                        (CLIMATE, CLIM_TERMS). T' contains both the
#                                                        year-to-year swings and the warming trend,
#                                                        so t, v, vl become the trend NOT explained
#                                                        by temperature.
#             + w(s, y)                                  FAST year-to-year weather: SPDE x AR1
#             + a[c] + t * b[c]                          cell-level level and slope (iid)
#             + e[c,y],  e ~ N(0, 1/(tau * scale[c,y])),  scale = (median(se)/se)^2
#
# Products: "condition" maps = observed land condition: everything except the
#             year-to-year parts (w and the year-to-year temperature swings);
#             includes the climate-driven long-term change beta * T'-trend.
#           "nonclimate" maps = condition WITHOUT the climate-driven part.
#           "full" maps add w and the yearly temperature effect (actual yearly NDVI).
#           All on the Landsat 7 scale (sensor offsets = 0).
#           trend_components_1km.tif: total, climate-driven and non-climate trend.
#
# Outputs (OUT_DIR):
#   dem_1km.tif (cache, in data/)  elev_mean, elev_sd, land_frac on the 1 km grid
#   baseline_theilsen_trends.csv
#   inla_fit.rds, inla_mode.rds, inla_objects.rds (read by steps 5-8)
#   inla_fixed_effects.csv, inla_hyperpar.csv, elevation_effect.csv/.png
#   trend_map_1km.tif                  linear trend/decade mean, sd, P(>0), P(<0)
#   ndvi_condition_mean_1km.tif / _sd  36 layers, land condition (no weather)
#   ndvi_annual_mean_1km.tif / _sd     36 layers, full (with weather)
#   iceland_condition_mean.csv, iceland_annual_mean.csv
#   validate_<mode>[_fold<k>]/holdout_validation.csv, holdout_predictions.csv,
#     holdout_cell_trends.csv, block_folds.csv   (VALIDATE = TRUE; see settings)
#
# Packages: data.table, terra, splines, INLA (+ fmesher)
###########################################################################

suppressPackageStartupMessages({ library(data.table); library(terra); library(splines) })

# ------------------------------ SETTINGS ---------------------------------
CY_CSV    <- "published_version/01_calibration/cell_year_ndvi.csv"
DEM_TIF   <- "data/projected_DEM_50m.tif"
DEM_1KM   <- "data/dem_1km.tif"          # cache: built once from DEM_TIF
ZERO_IS_SEA <- FALSE                     # TRUE if the DEM has 0 (not NA) over the sea
OUT_DIR   <- "published_version/07_model_final"   # this model's fit, maps and tables
WARM_FROM <- "published_version/06_model_fine"    # if OUT_DIR has no previous fit, start from this fit's values

# Prediction grid
CELL_M          <- 1000
MIN_LAND_FRAC   <- 0.5      # keep 1 km cells that are >= 50 % land (DEM not NA)
GLACIER_TIF     <- NULL     # optional raster of ice fraction 0-1 on any grid (e.g. GEE
GLACIER_BAND    <- "f_ice"  #   Phase 3 band f_ice); NULL = distance rule below
MAX_ICE_FRAC    <- 0.5
GRID_MAX_DIST_KM <- 6       # without glacier layer: keep cells within 6 km of a
                            # sampled cell (samples avoid ice, so ice caps drop out)

# Elevation terms
ELEV_SPLINE_DF <- 4         # flexibility of the elevation curve
USE_ELEV_SD    <- TRUE      # within-cell elevation sd (ruggedness)
ELEV_TREND     <- TRUE      # trend x elevation interaction

# Run level – start with "preview", then scale up (warm-started by name).
#   preview : fine 15 km | slow 30 km | fast 50 km, fast approximation
#   standard: fine  8 km | slow 20 km | fast 30 km, fast approximation
#   final   : as standard, full approximation (numbers to report)
RUN_LEVEL <- "preview"    # start with "preview" (~2-3 h); then "standard" (overnight); "final" for reporting
LEVELS <- list(
  preview  = list(f = c(15, 5), m = c(30, 10), c = c(50, 15), fast = TRUE,  n_samples = 100),
  standard = list(f = c(8, 3),  m = c(20, 6),  c = c(30, 10), fast = TRUE,  n_samples = 200),
  final    = list(f = c(8, 3),  m = c(20, 6),  c = c(30, 10), fast = FALSE, n_samples = 500))
L <- LEVELS[[RUN_LEVEL]]
MAX_EDGE_FINE   <- L$f[1]; CUTOFF_FINE   <- L$f[2]
MAX_EDGE_MED    <- L$m[1]; CUTOFF_MED    <- L$m[2]
MAX_EDGE_COARSE <- L$c[1]; CUTOFF_COARSE <- L$c[2]
FAST <- L$fast
N_SAMPLES <- L$n_samples
SUBSAMPLE_CELLS <- NULL     # e.g. 1500 to fit on a random subset of cells (testing)

# Components
SLOW_MODEL         <- "national"  # smooth non-linear deviations from the linear trend:
                                   #  "regional": smooth spatial B-spline surfaces x smooth
                                   #              time basis (simple iid model; avoids the
                                   #              INLA crash seen with a 2nd SPDE space-time field)
                                   #  "regional_spde": SPDE replicates (crashed on INLA 25.10.19)
                                   #  "national": one smooth Iceland-wide curve (same basis)
                                   #  "national_rw2": rw2 curve (too wiggly: took weather dips)
                                   #  "none"    : linear trends only (v5b)
SLOW_DF            <- 6     # flexibility of the time basis (6 -> bends on a ~6-7 yr scale)
SLOW_KNOT_KM       <- 40    # "regional": spacing of the spatial B-spline knots (broadness)
SLOW_SD_PRIOR      <- c(0.02, 0.01) # "regional": P(sd of each deviation surface > 0.02) = 0.01
SLOW_RANGE_PRIOR   <- c(30, 0.05)   # "regional_spde": P(range < 30 km) = 0.05
SLOW_SIGMA_PRIOR   <- c(0.03, 0.01) # P(sd of deviation fields > 0.03 NDVI) = 0.01
INCLUDE_SLOW       <- SLOW_MODEL != "none"
INCLUDE_FAST       <- TRUE  # w(s, y): fast year-to-year weather anomalies
FAST_TIME_MODEL    <- "ar1" # "ar1" (data decide year-to-year carry-over; ~0.4 so far).
                            # "iid" crashed the inla program during set-up (INLA 25.10)
INCLUDE_CELL_SLOPE <- TRUE  # per-cell trends: keep single-cell quirks out of v
V_PRIOR_RANGE      <- c(30, 0.05)  # P(range of trend field v < 30 km) = 0.05
TREND_LOCAL        <- TRUE   # second, LOCAL trend field vl (two-scale trend: regional v + local vl)
                             # -> local change is mapped at every 1 km cell, not only at samples
VL_PRIOR_RANGE     <- c(15, 0.5)    # median prior range of the local trend field (km)
VL_RANGE_FIXED     <- 15     # km: FIX the local trend's range (NULL = estimate). Left free it
                             # shrank to ~6 km on the preview mesh (below mesh resolution ->
                             # blotchy/triangular trend maps and competition with cell slopes)
VL_PRIOR_SIGMA     <- c(0.03, 0.01) # P(sd of local trend > 0.03 NDVI/decade) = 0.01
V_RANGE_FIXED      <- 50     # km: FIX the range of the regional trend field v (NULL = estimate).
                             # The data pull v to ~11 km (below the preview mesh) even with the
                             # prior; fixing it keeps v regional. Finer trend detail goes to the
                             # per-cell slopes, which are not mapped.
YEAR_EFFECT        <- "none"       # "none" | "constrained" (needs INCLUDE_FAST) | "iid"
if (!INCLUDE_FAST && YEAR_EFFECT == "constrained") YEAR_EFFECT <- "iid"

# Sensor-calibration uncertainty (from step 1)
CALIB_OFFSETS   <- TRUE
CALIB_PRIOR_CSV <- "published_version/01_calibration/calibration_offset_priors.csv"
CALIB_SD_MULT   <- 1        # sensitivity: e.g. 0.5 or 2 x the estimated prior sd

# Climate – from step 2
CLIMATE          <- TRUE
CLIMATE_CSV      <- "published_version/02_climate/cell_year_climate.csv"
CLIM_VAR         <- "t_jja_anom"  # cell's summer temperature anomaly (°C); see climate_check.csv,
                                  # e.g. "t_30d_anom" (30 days before 13 Aug) or "gdd5_anom"
CLIM_TERMS       <- "elev"        # "global": one beta | "elev": beta + beta x elevation |
                                  # "spatial": elev + smooth spatial beta(s) (SPDE)
CLIM_RANGE_PRIOR <- c(50, 0.5)    # spatial beta field: median range 50 km
CLIM_SIGMA_PRIOR <- c(0.01, 0.01) # P(sd of beta(s) > 0.01 NDVI per °C) = 0.01
CLIM_BW_KM       <- 5             # kernel to carry the sampled cells' climate to the 1 km grid

# Fitting
WARM_START    <- TRUE       # start each hyperparameter from the previous run (by name)
MANUAL_INIT   <- c()        # e.g. c("log(Range) for v" = 4.1) to override starting values
INIT_FIELDS   <- TRUE       # pass starting values into the SPDE fields (set FALSE if
                            # inla crashes during set-up; INLA then uses its defaults)
OPT_TOLERANCE <- 0.001      # tighter than INLA's default -> fewer post-search corrections
                            # (NULL = INLA default)
NUM_THREADS   <- "16:1"

# Validation (out-of-sample prediction of withheld cells, all their years)
#   VALIDATE_MODE "cells" : random HOLDOUT_SHARE of the sampled cells - tests prediction at
#                           the sampling density, i.e. how the 1 km maps are made
#   VALIDATE_MODE "blocks": spatial block CV - square blocks of BLOCK_KM are assigned to
#                           N_FOLDS folds at random; fold FOLD is withheld. Tests prediction
#                           far from data. Run once per fold (FOLD = 1..N_FOLDS), e.g. with
#                           RUN_LEVEL "preview", then combine the folds' holdout_predictions.csv
# A validation run writes to OUT_DIR/validate_<mode>[_fold<k>], warm-starts from the
# main fit in OUT_DIR, and skips the maps (section 7). Main fit and maps are untouched.
VALIDATE      <- FALSE
VALIDATE_MODE <- "cells"    # "cells" | "blocks"
HOLDOUT_SHARE <- 0.10       # cells mode
BLOCK_KM      <- 50         # blocks mode: block side (km), larger than the range of u
N_FOLDS       <- 5
FOLD          <- 1
VAL_SEED      <- 2026       # same seed -> same holdout cells / same block folds every run

# Sensitivity runs: refit with one setting changed; results go to OUT_DIR/sens_<name>,
# warm-started from the main fit in OUT_DIR; maps skipped (05_paper_numbers.R with
# MODEL_DIR = the sens_<name> folder computes the numbers). Use RUN_LEVEL "preview" and run
# "baseline" too, so every check is compared with the same mesh.
#   "baseline" : no change (reference on the same mesh)
#   "gdd5"     : growing degree days > 5 °C instead of June-August temperature
#   "snowoff"  : snow-off date instead of June-August temperature
#   "from1996" : years 1990-1995 left out
#   "to2020"   : years 2021-2025 left out
#   "slowdf4"  : less flexible national curve (SLOW_DF 4)
SENS_RUN <- NULL            # NULL = main run; or one of the names above
YEAR_MIN <- NULL; YEAR_MAX <- NULL
CLIM_STANDARDISE <- FALSE   # divide the climate anomaly by its SD (beta per SD)
SENS_PRESETS <- list(
  baseline = list(),
  gdd5     = list(CLIM_VAR = "gdd5_anom", CLIM_STANDARDISE = TRUE),
  snowoff  = list(CLIM_VAR = "snow_off_doy_anom", CLIM_STANDARDISE = TRUE),
  from1996 = list(YEAR_MIN = 1996),
  to2020   = list(YEAR_MAX = 2020),
  slowdf4  = list(SLOW_DF = 4))
if (!is.null(SENS_RUN)) {
  if (VALIDATE) stop("Set VALIDATE <- FALSE for a sensitivity run")
  if (!SENS_RUN %in% names(SENS_PRESETS)) stop("SENS_RUN must be one of: ", paste(names(SENS_PRESETS), collapse = ", "))
  for (nm in names(SENS_PRESETS[[SENS_RUN]])) assign(nm, SENS_PRESETS[[SENS_RUN]][[nm]])
  WARM_FROM <- OUT_DIR
  OUT_DIR <- file.path(OUT_DIR, paste0("sens_", SENS_RUN))
  cat("SENSITIVITY RUN '", SENS_RUN, "' -> ", OUT_DIR, " | CLIM_VAR ", CLIM_VAR, " | SLOW_DF ", SLOW_DF,
      " | years ", if (is.null(YEAR_MIN)) "" else YEAR_MIN, "-", if (is.null(YEAR_MAX)) "" else YEAR_MAX, "\n", sep = "")
}

if (VALIDATE) {
  WARM_FROM <- OUT_DIR
  OUT_DIR <- file.path(OUT_DIR, paste0("validate_", VALIDATE_MODE,
                                       if (VALIDATE_MODE == "blocks") paste0("_fold", FOLD)))
  cat("VALIDATION RUN (", VALIDATE_MODE, ") -> ", OUT_DIR, "\n", sep = "")
}
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
set.seed(2026)

# =========================================================================
# 1. DATA
# =========================================================================
cy <- fread(CY_CSV)
if (!is.null(YEAR_MIN)) cy <- cy[year >= YEAR_MIN]
if (!is.null(YEAR_MAX)) cy <- cy[year <= YEAR_MAX]
years <- sort(unique(cy$year)); nT <- length(years)
cy[, `:=`(t = (year - 2007.5) / 10, yr = match(year, years),
          x_km = x / 1000, y_km = y / 1000)]

# =========================================================================
# 2. DEM -> 1 km (aligned to the sample-cell grid), cached
# =========================================================================
build_dem_1km <- function() {
  cat("Building 1 km elevation layers from", DEM_TIF, "...\n")
  dem <- rast(DEM_TIF)[[1]]
  if (ZERO_IS_SEA) dem <- classify(dem, cbind(-Inf, 0, NA), right = TRUE)
  r  <- res(dem)[1]
  fact <- round(CELL_M / r)
  if (abs(fact * r - CELL_M) > 1e-6) stop("DEM resolution must divide 1000 m (got ", r, ")")
  e <- ext(dem)
  ae <- ext(floor(e$xmin / CELL_M) * CELL_M, ceiling(e$xmax / CELL_M) * CELL_M,
            floor(e$ymin / CELL_M) * CELL_M, ceiling(e$ymax / CELL_M) * CELL_M)
  fine <- rast(ae, resolution = r, crs = crs(dem))
  aligned <- isTRUE(all.equal(origin(dem) %% r, origin(fine) %% r, tolerance = 1e-6))
  demA <- if (aligned) extend(crop(dem, fine, snap = "near"), fine) else
    resample(dem, fine, method = "bilinear")
  elev_mean <- aggregate(demA, fact, mean, na.rm = TRUE)
  elev_sd   <- aggregate(demA, fact, sd,   na.rm = TRUE)
  land_frac <- aggregate(!is.na(demA), fact, mean)
  out <- c(elev_mean, elev_sd, land_frac)
  names(out) <- c("elev_mean", "elev_sd", "land_frac")
  writeRaster(out, DEM_1KM, overwrite = TRUE)
  out
}
dem1k <- if (file.exists(DEM_1KM)) rast(DEM_1KM) else build_dem_1km()
stopifnot(all(abs(res(dem1k) - CELL_M) < 1e-6),
          abs(ext(dem1k)$xmin %% CELL_M) < 1e-6, abs(ext(dem1k)$ymin %% CELL_M) < 1e-6)

# =========================================================================
# 3. PREDICTION GRID (1 km, land, not glacier)
# =========================================================================
grid <- as.data.table(as.data.frame(dem1k, xy = TRUE, cells = TRUE, na.rm = FALSE))
grid <- grid[!is.na(land_frac) & land_frac >= MIN_LAND_FRAC & !is.na(elev_mean)]
grid[is.na(elev_sd), elev_sd := 0]

if (!is.null(GLACIER_TIF) && file.exists(GLACIER_TIF)) {
  gl <- rast(GLACIER_TIF)
  gl <- if (GLACIER_BAND %in% names(gl)) gl[[GLACIER_BAND]] else gl[[1]]
  ice <- extract(gl, as.matrix(grid[, .(x, y)]))[, 1]
  grid <- grid[is.na(ice) | ice < MAX_ICE_FRAC]
  cat("Glacier mask from", GLACIER_TIF, "\n")
} else {
  samp <- unique(cy[, .(x, y)])
  pts  <- rasterize(as.matrix(samp), dem1k[[1]], values = 1)
  dist <- distance(pts)
  grid <- grid[values(dist)[cell, 1] <= GRID_MAX_DIST_KM * 1000]
  cat("Glacier exclusion: cells within", GRID_MAX_DIST_KM, "km of a sampled cell\n")
}
cat("Prediction grid cells:", nrow(grid), "\n")

# =========================================================================
# 4. COVARIATES (sampled cells and grid, identical construction)
# =========================================================================
cells <- unique(cy[, .(cell_id, x, y)])
cv <- as.data.table(extract(dem1k, as.matrix(cells[, .(x, y)])))
cells <- cbind(cells, cv[, .(elev_mean, elev_sd)])
cells[is.na(elev_sd), elev_sd := 0]
miss <- cells[is.na(elev_mean), .N]
if (miss) cat("Dropping", miss, "sampled cells without DEM elevation\n")
cells <- cells[!is.na(elev_mean)]

elev_all <- c(cells$elev_mean, grid$elev_mean)
ns_basis <- ns(elev_all / 1000, df = ELEV_SPLINE_DF)       # km units
ELEV_COLS <- paste0("elev", seq_len(ELEV_SPLINE_DF))
mk_cov <- function(d) {
  B <- predict(ns_basis, d$elev_mean / 1000); colnames(B) <- ELEV_COLS
  out <- as.data.table(B)
  if (USE_ELEV_SD) out[, elevsd := (d$elev_sd - sd_mu) / sd_sd]
  out[, elev_std := (d$elev_mean - el_mu) / el_sd]
  out
}
el_mu <- mean(cells$elev_mean); el_sd <- sd(cells$elev_mean)
sd_mu <- mean(cells$elev_sd);   sd_sd <- sd(cells$elev_sd)
cells <- cbind(cells, mk_cov(cells))
grid  <- cbind(grid,  mk_cov(grid))
COVARIATES <- c(ELEV_COLS, if (USE_ELEV_SD) "elevsd")

cy <- merge(cy, cells[, c("cell_id", COVARIATES, "elev_std"), with = FALSE], by = "cell_id")
if (ELEV_TREND) cy[, t_elev := t * elev_std]

# ---- climate: anomaly per cell-year, and the same on the 1 km grid ----
if (CLIMATE) {
  suppressPackageStartupMessages(library(Matrix))
  clim <- fread(CLIMATE_CSV)
  if (!CLIM_VAR %in% names(clim)) stop(CLIM_VAR, " not in ", CLIMATE_CSV)
  clim <- clim[, .(cell_id, year, Tc = get(CLIM_VAR))]
  cy[clim, Tc := i.Tc, on = .(cell_id, year)]
  # A whole year without climate would be treated as an average summer (anomaly 0)
  # and bias the temperature effect - stop instead
  yr_miss <- cy[, .(f = mean(is.na(Tc))), by = year][f > 0.5, year]
  if (length(yr_miss))
    stop("No climate for years ", paste(yr_miss, collapse = ", "), " in ", CLIMATE_CSV,
         " - rerun 02_prepare_climate.R with the missing Earth Engine export")
  nmiss <- sum(is.na(cy$Tc))
  if (nmiss) cat("Cell-years without climate:", nmiss, "-> anomaly set to 0\n")
  cy[is.na(Tc), Tc := 0]
  CLIM_SD <- 1
  if (CLIM_STANDARDISE) { CLIM_SD <- sd(cy$Tc); cy[, Tc := Tc / CLIM_SD]
    cat(sprintf("Climate covariate standardised: divided by its SD %.3f (beta is per SD)\n", CLIM_SD)) }
  cy[, Tc_elev := Tc * elev_std]
  cat(sprintf("Climate covariate %s: sd %.2f °C, range %.1f to %.1f\n",
              CLIM_VAR, sd(cy$Tc), min(cy$Tc), max(cy$Tc)))

  # carry the sampled cells' climate to every grid cell (Gaussian kernel; ERA5 is
  # ~11 km, so this only interpolates between neighbouring samples)
  kern <- function(grid_cells, sample_cells, tmpl, h_km) {
    rs <- res(tmpl)[1] / 1000; R <- ceiling(3 * h_km / rs)
    off <- expand.grid(dc = -R:R, dr = -R:R); off$d2 <- (off$dc^2 + off$dr^2) * rs^2
    off <- off[off$d2 <= (3 * h_km)^2, ]; w_off <- exp(-off$d2 / (2 * h_km^2))
    lut <- integer(ncell(tmpl)); lut[grid_cells] <- seq_along(grid_cells)
    rc <- rowColFromCell(tmpl, sample_cells); ii <- jj <- xx <- vector("list", length(sample_cells))
    for (k in seq_along(sample_cells)) {
      r <- rc[k, 1] + off$dr; c <- rc[k, 2] + off$dc
      ok <- r >= 1 & r <= nrow(tmpl) & c >= 1 & c <= ncol(tmpl)
      g <- lut[cellFromRowCol(tmpl, r[ok], c[ok])]; kp <- g > 0
      ii[[k]] <- g[kp]; jj[[k]] <- rep(k, sum(kp)); xx[[k]] <- w_off[ok][kp]
    }
    W <- sparseMatrix(i = unlist(ii), j = unlist(jj), x = unlist(xx),
                      dims = c(length(grid_cells), length(sample_cells)))
    Diagonal(x = 1 / pmax(rowSums(W), 1e-12)) %*% W
  }
  # Every cell's FULL climate series, from the climate file: cy only has the years with
  # an NDVI value, and years without one would otherwise enter as anomaly 0, which
  # flattens each cell's warming trend and the grid temperature in sparse years
  ca <- clim[cell_id %in% cy$cell_id & year %in% years]
  ca[, Tc := Tc / CLIM_SD]
  cm <- dcast(ca, cell_id ~ year, value.var = "Tc")
  cm <- merge(cm, unique(cy[, .(cell_id, x, y)]), by = "cell_id")
  Tcell <- as.matrix(cm[, as.character(years), with = FALSE]); Tcell[is.na(Tcell)] <- 0
  tdec <- (years - 2007.5) / 10
  Ttrend_cell <- as.numeric(Tcell %*% (tdec - mean(tdec)) / sum((tdec - mean(tdec))^2))  # °C/decade
  Wc <- kern(grid$cell, cellFromXY(dem1k, as.matrix(cm[, .(x, y)])), dem1k, CLIM_BW_KM)
  nogrid <- rowSums(Wc) == 0
  T_grid <- as.matrix(Wc %*% Tcell)                  # ng x nT anomalies (°C)
  Ttrend_grid <- as.numeric(Wc %*% Ttrend_cell)      # °C per decade
  cat(sprintf("Climate on the grid: warming %.2f °C/decade (median), %d grid cells without nearby sample\n",
              median(Ttrend_grid), sum(nogrid)))
}
cat("Covariates:", paste(c(COVARIATES, if (ELEV_TREND) "t_elev"), collapse = ", "), "\n")

# =========================================================================
# 5. BASELINE – per-cell Theil–Sen + Mann–Kendall
# =========================================================================
theil_sen <- function(yr, v) {
  ij <- combn(length(yr), 2)
  median((v[ij[2, ]] - v[ij[1, ]]) / (yr[ij[2, ]] - yr[ij[1, ]]))
}
base <- cy[, if (.N >= 15) .(
              n_years = .N,
              sen_slope_decade = 10 * theil_sen(year, ndvi),
              mk_p = suppressWarnings(cor.test(year, ndvi, method = "kendall",
                                               exact = FALSE)$p.value)),
           by = .(cell_id, x, y)]
fwrite(base, file.path(OUT_DIR, "baseline_theilsen_trends.csv"))
cat(sprintf("Baseline: median Sen slope %.4f NDVI/decade; %.0f%% sig.+, %.0f%% sig.-\n",
            median(base$sen_slope_decade),
            100 * mean(base$mk_p < 0.05 & base$sen_slope_decade > 0),
            100 * mean(base$mk_p < 0.05 & base$sen_slope_decade < 0)))

# =========================================================================
# 6. INLA MODEL
# =========================================================================
if (!requireNamespace("INLA", quietly = TRUE))
  stop("INLA not installed – data preparation done; install INLA to continue.")
suppressPackageStartupMessages({ library(INLA); library(fmesher); library(Matrix) })
inla.setOption(num.threads = NUM_THREADS)

cat("Run level:", RUN_LEVEL, "| slow deviations:", SLOW_MODEL, "| fast field:", INCLUDE_FAST,
    "(", FAST_TIME_MODEL, ") | calibration offsets:", CALIB_OFFSETS, "\n")
if (!is.null(SUBSAMPLE_CELLS)) {
  keep <- sample(unique(cy$cell_id), min(SUBSAMPLE_CELLS, uniqueN(cy$cell_id)))
  cy <- cy[cell_id %in% keep]
  cat("Subsample:", uniqueN(cy$cell_id), "cells\n")
}
cy[, holdout := FALSE]
if (VALIDATE) {
  cl_xy <- unique(cy[, .(cell_id, x_km, y_km)])
  set.seed(VAL_SEED)
  if (VALIDATE_MODE == "cells") {
    ho <- sample(cl_xy$cell_id, round(HOLDOUT_SHARE * nrow(cl_xy)))
  } else if (VALIDATE_MODE == "blocks") {
    cl_xy[, block := paste(floor(x_km / BLOCK_KM), floor(y_km / BLOCK_KM))]
    bl <- sort(unique(cl_xy$block))
    fold_of <- setNames(sample(rep_len(seq_len(N_FOLDS), length(bl))), bl)
    cl_xy[, fold := fold_of[block]]
    fwrite(cl_xy[, .(cell_id, block, fold)], file.path(OUT_DIR, "block_folds.csv"))
    ho <- cl_xy[fold == FOLD, cell_id]
  } else stop("VALIDATE_MODE must be 'cells' or 'blocks'")
  set.seed(2026)
  cy[cell_id %in% ho, holdout := TRUE]
  # distance from each withheld cell to the nearest training cell (km)
  tr <- cl_xy[!cell_id %in% ho]; hx <- cl_xy[cell_id %in% ho]
  hx[, dist_km := vapply(seq_len(.N), function(i)
    sqrt(min((tr$x_km - x_km[i])^2 + (tr$y_km - y_km[i])^2)), numeric(1))]
  cy[hx, dist_km := i.dist_km, on = "cell_id"]
  cat("Withheld", length(ho), "of", nrow(cl_xy), "cells;", sum(cy$holdout), "cell-years;",
      "median distance to nearest training cell", round(median(hx$dist_km), 1), "km\n")
}
cy[, y_fit := fifelse(holdout, NA_real_, ndvi)]
cy[, scale := (median(se) / se)^2]
cy[, cell := as.integer(factor(cell_id))]
cy[, cell2 := cell]

# ---- sensor-calibration offsets (Landsat 7 = reference) ----------------
# off_L5 / off_OLI = share of each cell-year's observations from that sensor
# group. Their coefficients get N(0, sd^2) priors with sd = residual
# calibration uncertainty from step 1. Predictions are
# made on the Landsat 7 scale (offsets = 0), so this uncertainty propagates
# into trends, maps and change classes without shifting them.
if (CALIB_OFFSETS) {
  if (!all(c("share_L5", "share_OLI") %in% names(cy)))
    stop("cell_year_ndvi.csv has no sensor shares – rerun 01_clean_calibrate_annual.R")
  cpri <- fread(CALIB_PRIOR_CSV)
  sd_L5  <- CALIB_SD_MULT * cpri[group == "L5",  prior_sd]
  sd_OLI <- CALIB_SD_MULT * cpri[group == "OLI", prior_sd]
  cy[, `:=`(off_L5 = share_L5, off_OLI = share_OLI)]
  cat(sprintf("Calibration offset priors: sd(L5) = %.4f, sd(OLI) = %.4f NDVI\n", sd_L5, sd_OLI))
  # fallback if the offset terms crash INLA: add calibration variance to each
  # cell-year's error instead (same uncertainty, treated as independent noise)
  cy[, scale_infl := median(se)^2 / (se^2 + (share_L5 * sd_L5)^2 + (share_OLI * sd_OLI)^2)]
} else cy[, scale_infl := scale]

loc_obs <- as.matrix(cy[, .(x_km, y_km)])

# ---- meshes --------------------------------------------------------------
gthin <- grid[(round(x / 1000) %% 3 == 0) & (round(y / 1000) %% 3 == 0), .(x / 1000, y / 1000)]
hull_pts <- unique(rbind(unname(as.matrix(unique(cy[, .(x_km, y_km)]))), unname(as.matrix(gthin))))
make_mesh <- function(max_edge, cutoff) {
  bnd_in  <- fm_nonconvex_hull_inla(hull_pts, convex = max(10, max_edge))
  bnd_out <- fm_nonconvex_hull_inla(hull_pts, convex = 4 * max_edge)
  fm_mesh_2d_inla(boundary = list(bnd_in, bnd_out),
                  max.edge = c(max_edge, 4 * max_edge), cutoff = cutoff)
}
mesh_f <- make_mesh(MAX_EDGE_FINE, CUTOFF_FINE)
cat("Fine mesh (u, v) nodes:", mesh_f$n, "\n")

# ---- warm start by name ---------------------------------------------------
# Starting values for each hyperparameter are taken from the previous run
# where the same hyperparameter exists (matched by its INLA name), so a run
# with a changed structure still starts close for the shared parts.
# MANUAL_INIT (named vector, names = INLA hyperparameter names as printed in
# summary/log) overrides, e.g. to restart from a stopped run's last theta.
MODE_RDS <- file.path(OUT_DIR, "inla_mode.rds")
if (!file.exists(MODE_RDS) && file.exists(file.path(WARM_FROM, "inla_mode.rds"))) {
  MODE_RDS_READ <- file.path(WARM_FROM, "inla_mode.rds")
  cat("Warm start from", WARM_FROM, "(shared hyperparameters only)\n")
} else MODE_RDS_READ <- MODE_RDS
warm <- NULL
if (WARM_START) {
  if (file.exists(MODE_RDS_READ)) {
    pm <- readRDS(MODE_RDS_READ)
    tg <- if (!is.null(pm$tags)) pm$tags else names(pm$theta)
    if (!is.null(tg)) warm <- setNames(as.numeric(pm$theta), tg)
  }
  if (is.null(warm) && file.exists(file.path(OUT_DIR, "inla_fit.rds"))) {
    pf <- readRDS(file.path(OUT_DIR, "inla_fit.rds"))
    if (!is.null(pf$misc$theta.tags)) warm <- setNames(as.numeric(pf$mode$theta), pf$misc$theta.tags)
    rm(pf); invisible(gc())
  }
  if (!is.null(warm)) cat("Warm start: found", length(warm), "previous hyperparameter values\n")
}
if (length(MANUAL_INIT)) warm[names(MANUAL_INIT)] <- MANUAL_INIT
ini <- function(tag, default) {
  if (!is.null(warm) && tag %in% names(warm) && is.finite(warm[[tag]])) warm[[tag]] else default
}
spde_hyper <- function(name, range0, sd0) {
  if (!INIT_FIELDS) return(NULL)
  list(theta1 = list(initial = ini(paste("log(Range) for", name), log(range0))),
       theta2 = list(initial = ini(paste("log(Stdev) for", name), log(sd0))))
}

# ---- level u and regional trend v (fine mesh) ----------------------------
spde_u <- inla.spde2.pcmatern(mesh_f, prior.range = c(30, 0.5), prior.sigma = c(0.3, 0.01))
# Informative range prior: v is the REGIONAL linear trend; P(range < V_PRIOR_RANGE[1]) =
# V_PRIOR_RANGE[2]. Local trend quirks belong to the per-cell slopes.
spde_v <- inla.spde2.pcmatern(mesh_f, prior.range = V_PRIOR_RANGE, prior.sigma = c(0.05, 0.01))
A_u <- inla.spde.make.A(mesh_f, loc_obs)
A_v <- inla.spde.make.A(mesh_f, loc_obs, weights = cy$t)
idx_u <- inla.spde.make.index("u", spde_u$n.spde)
idx_v <- inla.spde.make.index("v", spde_v$n.spde)
hyp_u <- spde_hyper("u", 37, 0.15)
# v: never warm-start the range below the prior's lower region (avoids restarting
# on the collapsed ridge seen in earlier runs)
hyp_v <- spde_hyper("v", 60, 0.015)
if (!is.null(hyp_v)) hyp_v$theta1$initial <- max(hyp_v$theta1$initial, log(V_PRIOR_RANGE[1] * 1.5))
if (!is.null(V_RANGE_FIXED)) {
  if (is.null(hyp_v)) hyp_v <- list(theta2 = list(initial = log(0.015)))
  hyp_v$theta1 <- list(initial = log(V_RANGE_FIXED), fixed = TRUE)
}

FIXED <- c("intercept", "t", COVARIATES, if (ELEV_TREND) "t_elev",
           if (CLIMATE) "Tc", if (CLIMATE && CLIM_TERMS %in% c("elev", "spatial")) "Tc_elev",
           if (CALIB_OFFSETS) c("off_L5", "off_OLI"))
fixed_df <- data.frame(intercept = 1, cell = cy$cell, cell2 = cy$cell2, yr = cy$yr)
for (v in setdiff(FIXED, "intercept")) fixed_df[[v]] <- cy[[v]]

A_list <- list(A_u, A_v, 1); eff_list <- list(idx_u, idx_v, fixed_df)
if (CLIMATE && CLIM_TERMS == "spatial") {
  # spatially varying temperature effect: SPDE field with the anomaly as weight
  spde_bT <- inla.spde2.pcmatern(mesh_f, prior.range = CLIM_RANGE_PRIOR, prior.sigma = CLIM_SIGMA_PRIOR)
  A_bT <- inla.spde.make.A(mesh_f, loc_obs, weights = cy$Tc)
  idx_bT <- inla.spde.make.index("bT", spde_bT$n.spde)
  A_list <- c(list(A_bT), A_list); eff_list <- c(list(idx_bT), eff_list)
}
if (TREND_LOCAL) {
  # local trend: same mesh and time weights as v, its own (short) range
  spde_vl <- inla.spde2.pcmatern(mesh_f, prior.range = VL_PRIOR_RANGE, prior.sigma = VL_PRIOR_SIGMA)
  idx_vl <- inla.spde.make.index("vl", spde_vl$n.spde)
  hyp_vl <- spde_hyper("vl", 15, 0.01)
  if (!is.null(VL_RANGE_FIXED)) {
    if (is.null(hyp_vl)) hyp_vl <- list(theta2 = list(initial = log(0.01)))
    hyp_vl$theta1 <- list(initial = log(VL_RANGE_FIXED), fixed = TRUE)
  }
  A_list <- c(list(A_v), A_list); eff_list <- c(list(idx_vl), eff_list)
}

# ---- SLOW component: smooth deviations from the linear trend -------------
# Time basis: natural spline in year (SLOW_DF) with the intercept and linear
# part projected out, so it only describes bends (the linear trend stays in
# t, v and the cell slopes). Columns are orthogonal with RMS 1 over the years.
slow_basis <- function(years, df) {
  B <- cbind(1, ns(years, df = df))
  X <- cbind(1, years - mean(years))
  R <- B - X %*% solve(crossprod(X), crossprod(X, B))
  sv <- svd(R); keep <- sv$d > 1e-8 * sv$d[1]
  sv$u[, keep, drop = FALSE] * sqrt(length(years))
}
Bdev <- slow_basis(years, SLOW_DF); K_SLOW <- ncol(Bdev)
lin_constr <- list(A = rbind(rep(1, nT), years - mean(years)), e = c(0, 0))
fixed_df$ysm <- cy$yr                                  # index for the rw2 national curve
pc_sm <- list(prec = list(prior = "pc.prec", param = c(0.02, 0.01)))
# "national": one Iceland-wide smooth deviation = Bdev %*% beta (K iid coefficients).
# Smooth by construction (same time basis as "regional"), so it cannot pick up
# single-year weather dips (the rw2 version did: 1992, 2011, 2015).
A_nb <- Matrix(Bdev[cy$yr, , drop = FALSE], sparse = TRUE)
A_list <- c(list(A_nb), A_list); eff_list <- c(list(list(nb = seq_len(K_SLOW))), eff_list)
pc_nb <- list(prec = list(prior = "pc.prec", param = c(0.02, 0.01)))

# Smooth spatial basis for "regional": tensor-product quadratic B-splines on a
# regular knot grid (SLOW_KNOT_KM), columns without data support dropped, scaled
# so that coefficient sd ~ surface sd. Same construction for the grid.
bs2d_setup <- function(xy, h) {
  kx <- seq(min(xy[, 1]) - 3 * h, max(xy[, 1]) + 3 * h, by = h)
  ky <- seq(min(xy[, 2]) - 3 * h, max(xy[, 2]) + 3 * h, by = h)
  list(kx = kx, ky = ky)
}
bs2d <- function(xy, st) {
  Bx <- splines::splineDesign(st$kx, xy[, 1], ord = 3, outer.ok = TRUE, sparse = TRUE)
  By <- splines::splineDesign(st$ky, xy[, 2], ord = 3, outer.ok = TRUE, sparse = TRUE)
  nx <- ncol(Bx); ny <- ncol(By)
  as(Bx[, rep(seq_len(nx), each = ny), drop = FALSE] *
     By[, rep(seq_len(ny), times = nx), drop = FALSE], "CsparseMatrix")
}
if (SLOW_MODEL == "regional") {
  st_bs <- bs2d_setup(loc_obs, SLOW_KNOT_KM)
  Bs_obs <- bs2d(loc_obs, st_bs)
  st_bs$keep <- which(colSums(Bs_obs) > 1)                    # columns supported by data
  Bs_obs <- Bs_obs[, st_bs$keep]
  st_bs$norm <- 1 / sqrt(mean(rowSums(Bs_obs^2)))
  Bs_obs <- Bs_obs * st_bs$norm
  nS <- ncol(Bs_obs)
  cat("Slow deviations: smooth surfaces with", nS, "spatial B-splines (",
      SLOW_KNOT_KM, "km knots ) x", K_SLOW, "smooth time functions\n")
  A_zb <- do.call(cbind, lapply(seq_len(K_SLOW), function(k)
    Diagonal(x = Bdev[cy$yr, k]) %*% Bs_obs))
  rm(Bs_obs)
  A_list <- c(list(A_zb), A_list); eff_list <- c(list(list(zb = seq_len(ncol(A_zb)))), eff_list)
  pc_zb <- list(prec = list(prior = "pc.prec", param = SLOW_SD_PRIOR))
}
if (SLOW_MODEL == "regional_spde") {
  # z_k(s), k = 1..K: independent broad SPDE fields (replicates, shared
  # hyperparameters); deviation at (s, year) = sum_k Bdev[year, k] * z_k(s)
  mesh_m <- make_mesh(MAX_EDGE_MED, CUTOFF_MED)
  cat("Slow deviations: mesh nodes", mesh_m$n, "x", K_SLOW, "smooth time functions\n")
  spde_z <- inla.spde2.pcmatern(mesh_m, prior.range = SLOW_RANGE_PRIOR,
                                prior.sigma = SLOW_SIGMA_PRIOR)
  A_sp <- inla.spde.make.A(mesh_m, loc_obs)
  A_z <- do.call(cbind, lapply(seq_len(K_SLOW), function(k)
    Diagonal(x = Bdev[cy$yr, k]) %*% A_sp))
  rm(A_sp)
  idx_z <- inla.spde.make.index("z", spde_z$n.spde, n.repl = K_SLOW)
  A_list <- c(list(A_z), A_list); eff_list <- c(list(idx_z), eff_list)
  hyp_z <- spde_hyper("z", 80, 0.01)
}
# (fixed_df changed above: rebuild its slot in eff_list)
eff_list[[length(eff_list)]] <- fixed_df

# ---- FAST field w: year-to-year weather anomalies --------------------------
if (INCLUDE_FAST) {
  mesh_c <- make_mesh(MAX_EDGE_COARSE, CUTOFF_COARSE)
  cat("Fast field: mesh nodes", mesh_c$n, "x", nT, "years\n")
  spde_w <- inla.spde2.pcmatern(mesh_c, prior.range = c(100, 0.5), prior.sigma = c(0.1, 0.01))
  A_w <- inla.spde.make.A(mesh_c, loc_obs, group = cy$yr, n.group = nT)
  idx_w <- inla.spde.make.index("w", spde_w$n.spde, n.group = nT)
  A_list <- c(list(A_w), A_list); eff_list <- c(list(idx_w), eff_list)
  hyp_w <- spde_hyper("w", 95, 0.024)
  w_constr <- NULL
  if (YEAR_EFFECT == "constrained") {
    Ag0 <- inla.spde.make.A(mesh_c, cbind(grid$x / 1000, grid$y / 1000))
    wv <- as.numeric(crossprod(Ag0, grid$land_frac)) / sum(grid$land_frac)
    w_constr <- list(A = as.matrix(kronecker(Diagonal(nT), Matrix(wv, nrow = 1))),
                     e = rep(0, nT))
  }
}

stk <- inla.stack(data = list(y = cy$y_fit, scale = cy$scale, scale_infl = cy$scale_infl),
                  A = A_list, effects = eff_list, tag = "est")

# ---- priors / starting values ----------------------------------------------
pc_cell  <- list(prec = list(prior = "pc.prec", param = c(0.1, 0.01),
                             initial = ini("Log precision for cell", 4.85)))
pc_slope <- list(prec = list(prior = "pc.prec", param = c(0.05, 0.01),
                             initial = ini("Log precision for cell2", 9.0)))
pc_year  <- list(prec = list(prior = "pc.prec", param = c(0.1, 0.01),
                             initial = ini("Log precision for yr", 8)))
rho_w <- list(rho = list(prior = "pc.cor1", param = c(0.5, 0.7),
                         initial = ini("Group rho_intern for w", 0.8)))
cgroup_w <- if (FAST_TIME_MODEL == "ar1") list(model = "ar1", hyper = rho_w) else
  list(model = FAST_TIME_MODEL)

# Formula for a given set-up (slow field on/off, offsets on/off, starting values on/off)
make_form <- function(slow, off, init, loc = TREND_LOCAL, csp = CLIMATE && CLIM_TERMS == "spatial") {
  hy <- function(h) if (init && !is.null(h)) paste0(", hyper = ", h) else ""
  fx <- setdiff(FIXED, if (!off) c("off_L5", "off_OLI"))
  paste(
    "y ~ 0 +", paste(fx, collapse = " + "),
    "+ f(u, model = spde_u", hy("hyp_u"), ")",
    "+ f(v, model = spde_v", if (!is.null(V_RANGE_FIXED)) ", hyper = hyp_v" else hy("hyp_v"), ")",
    if (loc) paste0("+ f(vl, model = spde_vl", if (!is.null(VL_RANGE_FIXED)) ", hyper = hyp_vl" else hy("hyp_vl"), ")"),
    if (csp) "+ f(bT, model = spde_bT)",
    "+ f(cell, model = 'iid', hyper = pc_cell)",
    if (INCLUDE_CELL_SLOPE) "+ f(cell2, t, model = 'iid', hyper = pc_slope)",
    if (YEAR_EFFECT != "none") "+ f(yr, model = 'iid', hyper = pc_year)",
    if (slow == "regional") "+ f(zb, model = 'iid', hyper = pc_zb)",
    if (slow == "regional_spde") paste0("+ f(z, model = spde_z", hy("hyp_z"), ", replicate = z.repl)"),
    if (slow == "national") "+ f(nb, model = 'iid', hyper = pc_nb)",
    if (slow == "national_rw2") paste0("+ f(ysm, model = 'rw2', values = seq_len(nT), scale.model = TRUE, constr = FALSE,",
                                   " extraconstr = lin_constr, hyper = pc_sm)"),
    if (INCLUDE_FAST) paste0("+ f(w, model = spde_w", hy("hyp_w"), ", group = w.group,",
                             if (YEAR_EFFECT == "constrained") " extraconstr = w_constr,",
                             " control.group = cgroup_w)"))
}
fixed_ctrl <- function(off) {
  if (!off) return(list(prec = list(default = 0.001)))
  list(mean = list(off_L5 = 0, off_OLI = 0, default = 0),
       prec = list(off_L5 = 1 / sd_L5^2, off_OLI = 1 / sd_OLI^2, default = 0.001))
}

# Attempts, most complete first. If the inla program crashes during set-up
# (seconds to minutes), the next simpler set-up is tried automatically.
# Without offsets, calibration uncertainty enters via inflated error variance.
CSP <- CLIMATE && CLIM_TERMS == "spatial"
NAT <- if (SLOW_MODEL == "none") "none" else "national"
attempts <- list(
  list(name = "as configured",                  slow = SLOW_MODEL, loc = TREND_LOCAL, csp = CSP,   off = CALIB_OFFSETS, init = INIT_FIELDS, tol = OPT_TOLERANCE, thr = NUM_THREADS),
  list(name = "no starting values / tolerance", slow = SLOW_MODEL, loc = TREND_LOCAL, csp = CSP,   off = CALIB_OFFSETS, init = FALSE, tol = NULL, thr = NUM_THREADS),
  list(name = "climate effect without spatial field", slow = SLOW_MODEL, loc = TREND_LOCAL, csp = FALSE, off = CALIB_OFFSETS, init = FALSE, tol = NULL, thr = NUM_THREADS),
  list(name = "national smooth curve",          slow = NAT,        loc = TREND_LOCAL, csp = FALSE, off = CALIB_OFFSETS, init = FALSE, tol = NULL, thr = NUM_THREADS),
  list(name = "without local trend field",      slow = NAT,        loc = FALSE,       csp = FALSE, off = CALIB_OFFSETS, init = FALSE, tol = NULL, thr = NUM_THREADS),
  list(name = "linear trends only (v5b)",       slow = "none",     loc = FALSE,       csp = FALSE, off = CALIB_OFFSETS, init = FALSE, tol = NULL, thr = NUM_THREADS),
  list(name = "v4-like, calibration as extra variance", slow = "none", loc = FALSE,   csp = FALSE, off = FALSE, init = FALSE, tol = NULL, thr = NUM_THREADS),
  list(name = "v4-like, 8 threads",             slow = "none",     loc = FALSE,       csp = FALSE, off = FALSE, init = FALSE, tol = NULL, thr = "8:1"))
key <- function(a) paste(a$slow, a$loc, a$csp, a$off, a$init, is.null(a$tol), a$thr)
attempts <- attempts[!duplicated(sapply(attempts, key))]

stk_data <- inla.stack.data(stk)
fit <- NULL
for (a in attempts) {
  form_txt <- make_form(a$slow, a$off, a$init, a$loc, a$csp)
  cat("\n================ Attempt:", a$name, "================\n", form_txt, "\n")
  sc <- if (a$off || !CALIB_OFFSETS) stk_data$scale else stk_data$scale_infl
  t0 <- Sys.time()
  fit <- tryCatch(
    inla(as.formula(form_txt), family = "gaussian",
         control.family = list(hyper = list(prec = list(
           initial = ini("Log precision for the Gaussian observations", 7.68)))),
         control.fixed = fixed_ctrl(a$off),
         data = stk_data, scale = sc,
         control.predictor = list(A = inla.stack.A(stk), compute = VALIDATE),
         control.compute = if (FAST) list(config = TRUE)
                           else list(config = TRUE, waic = TRUE, dic = TRUE),
         control.inla = c(if (FAST) list(int.strategy = "eb", strategy = "gaussian")
                          else list(int.strategy = "eb"),
                          if (!is.null(a$tol)) list(tolerance = a$tol)),
         num.threads = a$thr, verbose = TRUE, safe = FALSE),
    error = function(e) { cat("\n>>> Attempt '", a$name, "' crashed after ",
                              round(difftime(Sys.time(), t0, units = "mins"), 1),
                              " min: ", conditionMessage(e), "\n", sep = ""); NULL })
  if (!is.null(fit)) break
}
if (is.null(fit)) stop("All attempts crashed – send the console output.")
SLOW_MODEL <- a$slow; INCLUDE_SLOW <- SLOW_MODEL != "none"; TREND_LOCAL <- a$loc
CLIM_SPATIAL <- a$csp
CALIB_MODE <- if (a$off) "offsets" else if (CALIB_OFFSETS) "variance" else "none"
CALIB_OFFSETS <- a$off
cat("\n>>> Fitted with set-up '", a$name, "' (slow deviations: ", SLOW_MODEL,
    ", calibration: ", CALIB_MODE, ") in ",
    round(difftime(Sys.time(), t0, units = "mins"), 1), " min\n", sep = "")

if (SLOW_MODEL == "regional")
  Bs_grid <- bs2d(cbind(grid$x / 1000, grid$y / 1000), st_bs)[, st_bs$keep] * st_bs$norm

tags <- if (!is.null(fit$misc$theta.tags)) fit$misc$theta.tags else names(fit$mode$theta)
saveRDS(fit, file.path(OUT_DIR, "inla_fit.rds"))
saveRDS(fit, file.path(OUT_DIR, paste0("inla_fit_", RUN_LEVEL, ".rds")))
saveRDS(list(theta = fit$mode$theta, tags = tags, level = RUN_LEVEL), MODE_RDS)
cat("Marginal log-likelihood:", round(fit$mlik[1, 1], 1), "\n")
fwrite(as.data.table(fit$summary.fixed, keep.rownames = "term"),
       file.path(OUT_DIR, "inla_fixed_effects.csv"))
fwrite(as.data.table(fit$summary.hyperpar, keep.rownames = "parameter"),
       file.path(OUT_DIR, "inla_hyperpar.csv"))
print(summary(fit))
if (CALIB_OFFSETS) {
  cat("\nSensor offsets: prior sd vs posterior\n")
  print(cbind(prior_sd = c(sd_L5, sd_OLI),
              fit$summary.fixed[c("off_L5", "off_OLI"), c("mean", "sd", "0.025quant", "0.975quant")]))
}

saveRDS(list(mesh_f = mesh_f,
             mesh_m = if (SLOW_MODEL == "regional_spde") mesh_m else NULL,
             Bs_grid = if (SLOW_MODEL == "regional") Bs_grid else NULL,
             tmesh = NULL, SLOW_MODEL = SLOW_MODEL, Bdev = Bdev,
             mesh_c = if (INCLUDE_FAST) mesh_c else NULL,
             grid = grid, tmpl = wrap(dem1k[[1]]), years = years,
             COVARIATES = COVARIATES, ELEV_TREND = ELEV_TREND,
             INCLUDE_SLOW = INCLUDE_SLOW, INCLUDE_FAST = INCLUDE_FAST,
             INCLUDE_ST = INCLUDE_FAST, YEAR_EFFECT = YEAR_EFFECT,
             RUN_LEVEL = RUN_LEVEL, MODEL_VERSION = 6, CALIB_MODE = CALIB_MODE,
             FIT_SETUP = a$name, TREND_LOCAL = TREND_LOCAL,
             CLIMATE = CLIMATE, CLIM_VAR = if (CLIMATE) CLIM_VAR else NULL,
             CLIM_SD = if (CLIMATE) CLIM_SD else NULL, SENS_RUN = SENS_RUN, SLOW_DF = SLOW_DF,
             CLIM_SPATIAL = CLIM_SPATIAL,
             T_grid = if (CLIMATE) T_grid else NULL,
             Ttrend_grid = if (CLIMATE) Ttrend_grid else NULL),
        file.path(OUT_DIR, "inla_objects.rds"))

if (VALIDATE) {
  # Predictive intervals for a NEW observation: uncertainty of the expected value plus the
  # observation noise of that cell-year (precision tau x its weight, as in the fit)
  ii  <- inla.stack.index(stk, "est")$data
  pr  <- fit$summary.fitted.values[ii, ]
  tau <- fit$summary.hyperpar["Precision for the Gaussian observations", "mean"]
  w_used <- if (CALIB_MODE == "variance") cy$scale_infl else cy$scale
  cy[, `:=`(pred = pr$mean, pred_sd_mean = pr$sd,
            pred_sd = sqrt(pr$sd^2 + 1 / (tau * w_used)))]
  ho <- cy[holdout == TRUE]
  ho[, resid := pred - ndvi]
  cover <- function(z) mean(abs(ho$resid) <= qnorm(0.5 + z / 2) * ho$pred_sd)
  val <- ho[, .(mode = VALIDATE_MODE, fold = if (VALIDATE_MODE == "blocks") FOLD else NA_integer_,
                cells = uniqueN(cell_id), n = .N,
                median_dist_km = median(unique(ho[, .(cell_id, dist_km)])$dist_km),
                bias = mean(resid), rmse = sqrt(mean(resid^2)), mae = mean(abs(resid)),
                cor = cor(pred, ndvi), r2 = 1 - sum(resid^2) / sum((ndvi - mean(ndvi))^2))]
  val[, `:=`(cover50 = cover(0.50), cover90 = cover(0.90), cover95 = cover(0.95))]
  # anomaly skill: year-to-year departures of each withheld cell from its own mean
  ho[, `:=`(a_obs = ndvi - mean(ndvi), a_pred = pred - mean(pred)), by = cell_id]
  val[, `:=`(rmse_anomaly = sqrt(mean((ho$a_pred - ho$a_obs)^2)), cor_anomaly = cor(ho$a_pred, ho$a_obs))]
  # per-cell trends: observed (least squares) vs predicted, cells with >= 15 years
  tr_c <- ho[, if (.N >= 15) .(obs = 10 * coef(lm(ndvi ~ year))[2],
                               pred = 10 * coef(lm(pred ~ year))[2]), by = cell_id]
  val[, `:=`(trend_cells = nrow(tr_c), cor_trend = if (nrow(tr_c) > 2) cor(tr_c$obs, tr_c$pred) else NA_real_,
             rmse_trend = if (nrow(tr_c)) sqrt(mean((tr_c$pred - tr_c$obs)^2)) else NA_real_)]
  cat("\nOut-of-sample validation (withheld cells):\n"); print(val, digits = 3)
  fwrite(val, file.path(OUT_DIR, "holdout_validation.csv"))
  fwrite(ho[, .(cell_id, year, ndvi, se, pred, pred_sd, pred_sd_mean, dist_km)],
         file.path(OUT_DIR, "holdout_predictions.csv"))
  fwrite(tr_c, file.path(OUT_DIR, "holdout_cell_trends.csv"))
  cat("Validation run: maps skipped. Outputs in", normalizePath(OUT_DIR), "\n")
}

if (!VALIDATE && is.null(SENS_RUN)) {   # maps only from the main fit; closed at the end of the file
# =========================================================================
# 7. POSTERIOR SAMPLES -> MAPS
#    condition = terrain + trend + u + v*t + slow deviations   (no weather)
#    full      = condition + w (+ national year effect)   (actual yearly NDVI)
#    Both on the Landsat 7 scale (sensor offsets = 0).
# =========================================================================
cat("Drawing", N_SAMPLES, "posterior samples...\n")
smp <- inla.posterior.sample(N_SAMPLES, fit)
nm <- rownames(smp[[1]]$latent)
get_mat <- function(prefix) {
  i <- grep(paste0("^", prefix, ":"), nm)
  m <- sapply(smp, function(s) s$latent[i, 1])
  if (is.null(dim(m))) matrix(m, nrow = 1) else m
}
ng <- nrow(grid); rowrep <- function(v) matrix(v, ng, N_SAMPLES, byrow = TRUE)
gloc <- cbind(grid$x / 1000, grid$y / 1000)
Ag_f <- inla.spde.make.A(mesh_f, gloc)

# Elevation effect curve (for reporting)
eg <- seq(min(elev_all), max(elev_all), length.out = 200)
Beg <- predict(ns_basis, eg / 1000)
BE <- sapply(ELEV_COLS, function(v) as.numeric(get_mat(v)))      # N x df
curve_s <- Beg %*% t(BE)
ee <- data.table(elev_m = eg, effect_mean = rowMeans(curve_s),
                 lo = apply(curve_s, 1, quantile, 0.025), hi = apply(curve_s, 1, quantile, 0.975))
ref0 <- ee$effect_mean[1]
ee[, `:=`(effect_mean = effect_mean - ref0, lo = lo - ref0, hi = hi - ref0)]
fwrite(ee, file.path(OUT_DIR, "elevation_effect.csv"))
png(file.path(OUT_DIR, "elevation_effect.png"), 800, 550, res = 110)
par(mar = c(4.5, 4.5, 2.5, 1))
plot(ee$elev_m, ee$effect_mean, type = "n", ylim = range(ee$lo, ee$hi), las = 1, bty = "n",
     xlab = "Mean cell elevation (m)", ylab = "NDVI effect (relative to lowest)",
     main = "Estimated elevation effect on NDVI (95% CrI)", font.main = 1)
polygon(c(ee$elev_m, rev(ee$elev_m)), c(ee$lo, rev(ee$hi)), col = "#2e7d3b33", border = NA)
lines(ee$elev_m, ee$effect_mean, lwd = 2, col = "#2e7d3b")
rug(sample(cells$elev_mean, min(1000, nrow(cells))), col = "grey50")
dev.off()

# Linear-predictor pieces on the grid
base_s <- rowrep(as.numeric(get_mat("intercept"))) + as.matrix(Ag_f %*% get_mat("u"))
for (v in COVARIATES) base_s <- base_s + outer(grid[[v]], as.numeric(get_mat(v)))
trend_s <- rowrep(as.numeric(get_mat("t"))) + as.matrix(Ag_f %*% get_mat("v"))
if (TREND_LOCAL) trend_s <- trend_s + as.matrix(Ag_f %*% get_mat("vl"))   # local trend
# climate: beta per grid cell (NDVI per °C), climate-driven trend = beta x warming trend
if (CLIMATE) {
  beta_g <- rowrep(as.numeric(get_mat("Tc")))
  if ("Tc_elev" %in% FIXED) beta_g <- beta_g + outer(grid$elev_std, as.numeric(get_mat("Tc_elev")))
  if (CLIM_SPATIAL) beta_g <- beta_g + as.matrix(Ag_f %*% get_mat("bT"))
  clim_trend <- beta_g * Ttrend_grid                       # NDVI per decade, ng x N
}
if (ELEV_TREND) trend_s <- trend_s + outer(grid$elev_std, as.numeric(get_mat("t_elev")))
G <- if (YEAR_EFFECT != "none") get_mat("yr") else matrix(0, nT, N_SAMPLES)
if (SLOW_MODEL == "regional") {
  Zb <- get_mat("zb"); nS <- ncol(Bs_grid)
  Zk <- lapply(seq_len(K_SLOW), function(k)                # deviation surface k, ng x N
    as.matrix(Bs_grid %*% Zb[((k - 1) * nS + 1):(k * nS), , drop = FALSE]))
}
if (SLOW_MODEL == "regional_spde") {
  Z <- get_mat("z"); nZ <- mesh_m$n; Ag_m <- inla.spde.make.A(mesh_m, gloc)
  Zk <- lapply(seq_len(K_SLOW), function(k)                # deviation field k, ng x N
    as.matrix(Ag_m %*% Z[((k - 1) * nZ + 1):(k * nZ), , drop = FALSE]))
}
S_nat <- if (SLOW_MODEL == "national") Bdev %*% get_mat("nb") else
         if (SLOW_MODEL == "national_rw2") get_mat("ysm") else NULL   # nT x N
if (INCLUDE_FAST) { W <- get_mat("w"); nW <- mesh_c$n; Ag_c <- inla.spde.make.A(mesh_c, gloc) }

to_rast <- function(mat, layer_names) {
  mat <- as.matrix(mat)
  vals <- matrix(NA_real_, ncell(dem1k), ncol(mat)); vals[grid$cell, ] <- mat
  r <- rast(dem1k[[1]], nlyrs = ncol(mat)); values(r) <- vals; names(r) <- layer_names; r
}

# total (observed) trend = non-climate trend + climate-driven trend
trend_tot <- if (CLIMATE) trend_s + clim_trend else trend_s
writeRaster(to_rast(cbind(rowMeans(trend_tot), apply(trend_tot, 1, sd),
                          rowMeans(trend_tot > 0), rowMeans(trend_tot < 0)),
                    c("trend_per_decade", "trend_sd", "prob_greening", "prob_browning")),
            file.path(OUT_DIR, "trend_map_1km.tif"), overwrite = TRUE)
if (CLIMATE) {
  writeRaster(to_rast(cbind(rowMeans(trend_tot), rowMeans(clim_trend), apply(clim_trend, 1, sd),
                            rowMeans(trend_s), apply(trend_s, 1, sd),
                            rowMeans(trend_s > 0), rowMeans(trend_s < 0),
                            rowMeans(beta_g), apply(beta_g, 1, sd), Ttrend_grid),
                      c("trend_total", "trend_climate", "trend_climate_sd",
                        "trend_nonclimate", "trend_nonclimate_sd",
                        "prob_nonclimate_greening", "prob_nonclimate_browning",
                        "beta_ndvi_per_degC", "beta_sd", "warming_degC_per_decade")),
              file.path(OUT_DIR, "trend_components_1km.tif"), overwrite = TRUE)
  wlg <- grid$land_frac / sum(grid$land_frac)
  cs <- function(m) quantile(colSums(m * wlg), c(0.5, 0.025, 0.975))
  cat("\nIceland-wide trend (NDVI/decade, median and 95% CrI):\n")
  print(rbind(total = cs(trend_tot), climate_driven = cs(clim_trend), non_climate = cs(trend_s),
              beta_ndvi_per_degC = cs(beta_g)), digits = 3)
}

cond_mean <- matrix(NA_real_, ng, nT); cond_sd <- cond_mean
ncl_mean <- cond_mean; ncl_sd <- cond_mean; ice_ncl <- matrix(NA_real_, nT, N_SAMPLES)
full_mean <- cond_mean; full_sd <- cond_mean
ice_cond <- matrix(NA_real_, nT, N_SAMPLES); ice_full <- ice_cond
wl <- grid$land_frac / sum(grid$land_frac)
for (k in seq_len(nT)) {
  tk <- (years[k] - 2007.5) / 10
  eta <- base_s + tk * trend_s
  if (SLOW_MODEL %in% c("regional", "regional_spde"))
    for (j in seq_len(K_SLOW)) eta <- eta + Bdev[k, j] * Zk[[j]]
  if (!is.null(S_nat)) eta <- eta + rowrep(S_nat[k, ])
  if (CLIMATE) {                                   # non-climate condition, then add climate trend
    ncl_mean[, k] <- rowMeans(eta); ncl_sd[, k] <- apply(eta, 1, sd); ice_ncl[k, ] <- colSums(eta * wl)
    eta <- eta + tk * clim_trend
  }
  cond_mean[, k] <- rowMeans(eta); cond_sd[, k] <- apply(eta, 1, sd)
  ice_cond[k, ] <- colSums(eta * wl)
  if (CLIMATE) eta <- eta + beta_g * (T_grid[, k] - Ttrend_grid * (tk - mean((years - 2007.5) / 10)))
  eta <- eta + rowrep(G[k, ])
  if (INCLUDE_FAST) eta <- eta + as.matrix(Ag_c %*% W[((k - 1) * nW + 1):(k * nW), ])
  full_mean[, k] <- rowMeans(eta); full_sd[, k] <- apply(eta, 1, sd)
  ice_full[k, ] <- colSums(eta * wl)
}
writeRaster(to_rast(cond_mean, paste0("ndvi_", years)),
            file.path(OUT_DIR, "ndvi_condition_mean_1km.tif"), overwrite = TRUE)
writeRaster(to_rast(cond_sd, paste0("ndvi_sd_", years)),
            file.path(OUT_DIR, "ndvi_condition_sd_1km.tif"), overwrite = TRUE)
writeRaster(to_rast(full_mean, paste0("ndvi_", years)),
            file.path(OUT_DIR, "ndvi_annual_mean_1km.tif"), overwrite = TRUE)
writeRaster(to_rast(full_sd, paste0("ndvi_sd_", years)),
            file.path(OUT_DIR, "ndvi_annual_sd_1km.tif"), overwrite = TRUE)
summ_ice <- function(m) data.table(year = years, mean = rowMeans(m),
                                   lo = apply(m, 1, quantile, 0.025),
                                   hi = apply(m, 1, quantile, 0.975))
fwrite(summ_ice(ice_full), file.path(OUT_DIR, "iceland_annual_mean.csv"))
fwrite(summ_ice(ice_cond), file.path(OUT_DIR, "iceland_condition_mean.csv"))
if (CLIMATE) {
  writeRaster(to_rast(ncl_mean, paste0("ndvi_", years)),
              file.path(OUT_DIR, "ndvi_nonclimate_mean_1km.tif"), overwrite = TRUE)
  writeRaster(to_rast(ncl_sd, paste0("ndvi_sd_", years)),
              file.path(OUT_DIR, "ndvi_nonclimate_sd_1km.tif"), overwrite = TRUE)
  fwrite(summ_ice(ice_ncl), file.path(OUT_DIR, "iceland_nonclimate_mean.csv"))
}
cat("Done. Outputs in", normalizePath(OUT_DIR), "\n")
}  # end if (!VALIDATE && is.null(SENS_RUN))
