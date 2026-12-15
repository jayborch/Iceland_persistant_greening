###########################################################################
# STEP 5 – Numbers and the national-curves figure for the paper
#
# Reads the fitted climate model (step 3, MODEL_DIR) and writes everything the
# manuscript still needs from the current fit, without refitting:
#
#   A. Land-weighted trend components (Iceland and by elevation band), with
#      95% credible intervals from joint posterior samples:
#        total, climate-driven, non-climate trend (NDVI/decade),
#        climate share of the total trend, beta (NDVI per °C), warming (°C/decade)
#      + fixed-effect trend and beta at chosen elevations (m)
#   B. National curves 1990–2025 (raw observed, full, temperature-corrected,
#      condition, non-climate) with credible bands, and the early-1990s test:
#      how far 1990–1994 lies below each curve's own linear trend.
#   C. Basics: cells, cell-years, years per cell, mesh nodes, grid area,
#      elevation mean and SD (m per SD for the elevation interactions).
#
# Outputs (MODEL_DIR/paper/):
#   paper_numbers.txt            everything above, formatted for the manuscript
#   paper_numbers.csv            same numbers as a table (median, lo, hi)
#   trends_by_elevation.csv
#   national_curves.csv          per year and series: absolute median/lo/hi and
#                                departure from the series' 1990-2025 mean (dep, dep_lo, dep_hi)
#   early1990s_test.csv
#   fig_national_curves.png
#
# Inputs: MODEL_DIR/inla_fit.rds, MODEL_DIR/inla_objects.rds, CY_CSV
# Packages: data.table, INLA, Matrix
###########################################################################

suppressPackageStartupMessages({ library(data.table); library(INLA); library(Matrix) })

# ------------------------------ SETTINGS ---------------------------------
if (!exists("MODEL_DIR")) MODEL_DIR <- "published_version/07_model_final"   # set before source() to run on another fit
CY_CSV     <- "published_version/01_calibration/cell_year_ndvi.csv"
N_SAMPLES  <- 500                 # joint posterior samples
SEED       <- 2026
THREADS    <- "16:1"
ELEV_BANDS <- c(0, 200, 400, 600, 800, Inf)   # m, for trends by elevation band
ELEV_AT    <- c(50, 100, 300, 600, 900)       # m, fixed-effect trend and beta at these elevations
EARLY      <- 1990:1994           # years tested for the early-1990s dip
OUT        <- file.path(MODEL_DIR, "paper")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ------------------------------ LOAD -------------------------------------
cat("Reading the fit (this can take a minute)...\n")
fit <- readRDS(file.path(MODEL_DIR, "inla_fit.rds"))
ob  <- readRDS(file.path(MODEL_DIR, "inla_objects.rds"))
grid  <- ob$grid; years <- ob$years; nT <- length(years)
tk    <- (years - 2007.5) / 10                        # time in decades, as in step 3
CLIM  <- isTRUE(ob$CLIMATE)
if (!CLIM) stop("This script is for the climate model (step 3 with CLIMATE <- TRUE).")
Tt <- ob$Ttrend_grid                                  # warming, °C/decade per grid cell
Tg <- ob$T_grid                                       # temperature anomaly per grid cell and year
z  <- colMeans(Tg == 0)
if (any(z > 0.5)) stop("Temperature is 0 for whole years (", paste(years[z > 0.5], collapse = ", "),
                       ") - this fit used incomplete climate data.")

cat("Drawing", N_SAMPLES, "joint posterior samples...\n")
smp <- inla.posterior.sample(N_SAMPLES, fit, seed = SEED, num.threads = THREADS)
nm  <- rownames(smp[[1]]$latent)
has <- function(p) any(grepl(paste0("^", p, ":"), nm))
get_mat <- function(p) {                              # rows = elements, cols = samples
  i <- grep(paste0("^", p, ":"), nm)
  m <- sapply(smp, function(s) s$latent[i, 1])
  if (is.null(dim(m))) matrix(m, nrow = 1) else m
}
fx <- function(p) if (has(p)) as.numeric(get_mat(p)) else rep(0, N_SAMPLES)

gloc <- cbind(grid$x / 1000, grid$y / 1000)
Ag_f <- inla.spde.make.A(ob$mesh_f, gloc)
U  <- get_mat("u");  V <- get_mat("v")
VL <- if (has("vl")) get_mat("vl") else NULL
BT <- if (has("bT")) get_mat("bT") else NULL
W  <- if (has("w"))  get_mat("w")  else NULL
S_nat <- if (has("nb")) ob$Bdev %*% get_mat("nb") else matrix(0, nT, N_SAMPLES)   # nT x N
b_t <- fx("t"); b_te <- fx("t_elev"); b_T <- fx("Tc"); b_Te <- fx("Tc_elev")
es  <- grid$elev_std

# Weighted summaries are linear in the latent field, so each is a weight
# vector times the projection matrix times the samples (no grid x sample matrices)
wA <- function(w) as.numeric(crossprod(Ag_f, w))      # mesh weights for grid weights w
field <- function(w, M) if (is.null(M)) rep(0, N_SAMPLES) else as.numeric(crossprod(wA(w), M))

components <- function(wt) {
  w <- wt / sum(wt)
  nonclim <- b_t + b_te * sum(w * es) + field(w, V) + field(w, VL)
  climate <- b_T * sum(w * Tt) + b_Te * sum(w * es * Tt) + field(w * Tt, BT)
  beta    <- b_T + b_Te * sum(w * es) + field(w, BT)
  list(total = nonclim + climate, climate = climate, nonclimate = nonclim,
       share = climate / (nonclim + climate), beta = beta, warming = rep(sum(w * Tt), N_SAMPLES))
}
q3 <- function(x) quantile(x, c(0.5, 0.025, 0.975), names = FALSE)
UNITS <- c(total = "NDVI/decade", climate = "NDVI/decade", nonclimate = "NDVI/decade",
           share = "fraction", beta = "NDVI per °C", warming = "°C/decade")
CV <- if (is.null(ob$CLIM_VAR)) "t_jja_anom" else ob$CLIM_VAR
if (CV != "t_jja_anom" || (!is.null(ob$CLIM_SD) && ob$CLIM_SD != 1)) {   # sensitivity runs
  u <- if (!is.null(ob$CLIM_SD) && ob$CLIM_SD != 1) paste("SD of", CV) else paste("unit of", CV)
  UNITS[["beta"]] <- paste("NDVI per", u); UNITS[["warming"]] <- paste(u, "per decade")
}

# =========================================================================
# A. TREND COMPONENTS
# =========================================================================
land <- grid$land_frac
cmp_ice <- components(land)
tab <- rbindlist(lapply(names(cmp_ice), function(k) {
  v <- q3(cmp_ice[[k]]); data.table(domain = "Iceland", quantity = k, units = UNITS[[k]],
                                    median = v[1], lo = v[2], hi = v[3])
}))
tab <- rbind(tab, data.table(domain = "Iceland", quantity = "P(total trend > 0)", units = "probability",
                             median = mean(cmp_ice$total > 0), lo = NA, hi = NA))
tab <- rbind(tab, data.table(domain = "Iceland", quantity = "P(non-climate trend > 0)", units = "probability",
                             median = mean(cmp_ice$nonclimate > 0), lo = NA, hi = NA))

band <- cut(grid$elev_mean, ELEV_BANDS, right = FALSE, dig.lab = 5)
eb <- rbindlist(lapply(levels(band), function(b) {
  sel <- band == b & !is.na(band)
  if (!any(sel)) return(NULL)
  cc <- components(land * sel)
  rbindlist(lapply(names(cc), function(k) {
    v <- q3(cc[[k]]); data.table(elev_band_m = b, area_km2 = sum(land[sel]), quantity = k,
                                 units = UNITS[[k]], median = v[1], lo = v[2], hi = v[3])
  }))
}))
fwrite(eb, file.path(OUT, "trends_by_elevation.csv"))

# elevation in metres per SD of elev_std (elev_std was standardised on the sampled cells)
el_fit <- lm(grid$elev_mean ~ grid$elev_std)
el_mu <- unname(coef(el_fit)[1]); el_sd <- unname(coef(el_fit)[2])
at <- rbindlist(lapply(ELEV_AT, function(e) {
  s <- (e - el_mu) / el_sd
  rbind(data.table(elevation_m = e, quantity = "non-climate trend (fixed effects)", units = "NDVI/decade",
                   t(setNames(q3(b_t + b_te * s), c("median", "lo", "hi")))),
        data.table(elevation_m = e, quantity = "beta (fixed effects)", units = "NDVI per °C",
                   t(setNames(q3(b_T + b_Te * s), c("median", "lo", "hi")))))
}))

# =========================================================================
# B. NATIONAL CURVES
# =========================================================================
wl  <- land / sum(land)
cov_names <- intersect(ob$COVARIATES, names(grid))
base <- fx("intercept") + field(wl, U)
for (v in cov_names) base <- base + fx(v) * sum(wl * grid[[v]])
cw <- components(land)                                # land-weighted trend parts per sample
Ag_c <- if (!is.null(W)) inla.spde.make.A(ob$mesh_c, gloc) else NULL
wC   <- if (!is.null(W)) as.numeric(crossprod(Ag_c, wl)) else NULL
nW   <- if (!is.null(W)) ob$mesh_c$n else 0

ser <- list(full = matrix(NA_real_, nT, N_SAMPLES))
ser$tcorr <- ser$condition <- ser$nonclimate <- ser$full
for (k in seq_len(nT)) {
  ncl  <- base + tk[k] * cw$nonclimate + S_nat[k, ]
  cond <- ncl + tk[k] * cw$climate
  d    <- Tg[, k] - Tt * tk[k]                         # year-to-year temperature deviation
  tdev <- b_T * sum(wl * d) + b_Te * sum(wl * es * d) + field(wl * d, BT)
  wk   <- if (!is.null(W)) as.numeric(crossprod(wC, W[((k - 1) * nW + 1):(k * nW), , drop = FALSE]))
          else rep(0, N_SAMPLES)
  ser$nonclimate[k, ] <- ncl
  ser$condition[k, ]  <- cond
  ser$full[k, ]       <- cond + tdev + wk
  ser$tcorr[k, ]      <- ncl + wk                       # full minus beta x T'
}

# raw observed: mean of cell anomalies + overall mean (removes changes in which cells are observed)
cy <- fread(CY_CSV)
cy[, anom := ndvi - mean(ndvi), by = cell_id]
raw <- cy[, .(raw = mean(anom) + mean(cy$ndvi), n_cells = .N), by = year][order(year)]
raw <- raw[match(years, year)]

# absolute values, and departures from each series' own 1990-2025 mean (per sample),
# which compare shapes: the raw mean covers the sampled cells, the model curves the whole grid
qs <- function(m) list(apply(m, 1, median), apply(m, 1, quantile, 0.025), apply(m, 1, quantile, 0.975))
curves <- rbindlist(c(
  list(data.table(series = "raw observed", year = years, median = raw$raw, lo = NA_real_, hi = NA_real_,
                  dep = raw$raw - mean(raw$raw, na.rm = TRUE), dep_lo = NA_real_, dep_hi = NA_real_)),
  lapply(names(ser), function(s) {
    m <- ser[[s]]; a <- qs(m); d <- qs(sweep(m, 2, colMeans(m)))
    data.table(series = s, year = years, median = a[[1]], lo = a[[2]], hi = a[[3]],
               dep = d[[1]], dep_lo = d[[2]], dep_hi = d[[3]])
  })))
fwrite(curves, file.path(OUT, "national_curves.csv"))

# early-1990s test: residual of 1990–94 from each series' own linear trend, and that trend
X  <- cbind(1, tk); P <- solve(crossprod(X), t(X)); H <- X %*% P
iE <- which(years %in% EARLY)
if (!length(iE)) iE <- seq_len(min(5, nT))           # record starts later: test its first 5 years
early <- function(m) {                                 # m: nT x samples (or nT x 1)
  m <- as.matrix(m)
  list(dip = colMeans((m - H %*% m)[iE, , drop = FALSE]), slope = as.numeric(P[2, ] %*% m))
}
et <- rbindlist(lapply(c("raw observed", names(ser)), function(s) {
  e <- early(if (s == "raw observed") raw$raw else ser[[s]])
  d <- q3(e$dip); sl <- q3(e$slope)
  data.table(series = s,
             early_departure = d[1], early_lo = if (s == "raw observed") NA else d[2],
             early_hi = if (s == "raw observed") NA else d[3],
             linear_trend = sl[1], trend_lo = if (s == "raw observed") NA else sl[2],
             trend_hi = if (s == "raw observed") NA else sl[3])
}))
fwrite(et, file.path(OUT, "early1990s_test.csv"))

# ---- figure -----------------------------------------------------------------
COL <- c(full = "#9aa0a6", tcorr = "#5b8cc4", condition = "#2e7d3b", nonclimate = "#d07a1e")
LAB <- c(full = "Full model (incl. weather)", tcorr = "Temperature-corrected",
         condition = "Lasting condition", nonclimate = "Lasting condition without temperature effect")
png(file.path(OUT, "fig_national_curves.png"), 1600, 950, res = 180)
par(mar = c(4.2, 4.8, 1.2, 1), mgp = c(2.8, 0.7, 0))
yl <- range(c(curves$dep_lo, curves$dep_hi, curves$dep), na.rm = TRUE)
plot(years, years, type = "n", ylim = yl, las = 1, bty = "n", xlab = "Year",
     ylab = "NDVI relative to 1990-2025 mean", cex.axis = 0.85)
abline(h = pretty(yl), col = "grey92", lwd = 0.8); abline(h = 0, col = "grey70", lwd = 0.8)
rect(min(EARLY) - 0.5, yl[1] - 1, max(EARLY) + 0.5, yl[2] + 1, col = "#00000008", border = NA)
for (s in c("condition", "nonclimate")) {
  cc <- curves[series == s]
  polygon(c(years, rev(years)), c(cc$dep_lo, rev(cc$dep_hi)), col = adjustcolor(COL[[s]], 0.18), border = NA)
}
for (s in c("full", "tcorr", "condition", "nonclimate"))
  lines(years, curves[series == s]$dep, col = COL[[s]], lwd = if (s %in% c("condition", "nonclimate")) 2.4 else 1.6)
points(years, curves[series == "raw observed"]$dep, pch = 21, bg = "white", col = "grey25", cex = 0.9)
legend("topleft", bty = "n", cex = 0.8, inset = c(0.01, 0),
       legend = c("Raw observed mean", LAB), pch = c(21, NA, NA, NA, NA), pt.bg = "white",
       col = c("grey25", COL), lwd = c(NA, 1.6, 1.6, 2.4, 2.4))
dev.off()

# =========================================================================
# C. BASICS
# =========================================================================
ncy <- nrow(cy); ncell <- uniqueN(cy$cell_id)
ypc <- cy[, .N, by = cell_id]$N
basics <- data.table(
  item = c("sampled cells with data", "cell-years", "years per cell (median)", "years per cell (range)",
           "cells per year (range)", "fine mesh nodes (u, v, vl)", "weather mesh nodes (w)",
           "prediction grid cells (1 km)", "prediction land area (km2)",
           "elevation of sampled cells: mean (m)", "elevation: m per SD (elevation interactions)",
           "posterior samples"),
  value = c(ncell, ncy, median(ypc), paste(range(ypc), collapse = "-"),
            paste(range(raw$n_cells, na.rm = TRUE), collapse = "-"), ob$mesh_f$n,
            if (!is.null(ob$mesh_c)) ob$mesh_c$n else NA, nrow(grid), round(sum(land)),
            round(el_mu), round(el_sd), N_SAMPLES))

# =========================================================================
# WRITE
# =========================================================================
allnum <- rbind(tab[, .(section = "A. Iceland", item = quantity, units, median, lo, hi)],
                eb[, .(section = paste0("A. elevation ", elev_band_m, " m"), item = quantity, units,
                       median, lo, hi)],
                at[, .(section = paste0("A. at ", elevation_m, " m"), item = quantity, units, median, lo, hi)],
                et[, .(section = "B. early 1990s", item = paste(series, "- departure 1990-94"),
                       units = "NDVI", median = early_departure, lo = early_lo, hi = early_hi)],
                et[, .(section = "B. linear trend of series", item = series,
                       units = "NDVI/decade", median = linear_trend, lo = trend_lo, hi = trend_hi)],
                fill = TRUE)
fwrite(allnum, file.path(OUT, "paper_numbers.csv"))

f <- function(m, lo, hi, d = 4) if (is.na(lo)) formatC(m, format = "f", digits = d) else
  sprintf(paste0("%.", d, "f (%.", d, "f to %.", d, "f)"), m, lo, hi)
sink(file.path(OUT, "paper_numbers.txt"), split = TRUE)
cat("PAPER NUMBERS -", MODEL_DIR, "| run level:", ob$RUN_LEVEL, "|", N_SAMPLES,
    "posterior samples, seed", SEED, "\n")
cat("Medians with 95% credible intervals. Land-weighted over the prediction grid.\n")

cat("\n== A. Trend components, Iceland ==\n")
for (i in seq_len(nrow(tab))) {
  r <- tab[i]
  if (r$quantity == "share") cat(sprintf("  %-26s %s\n", "climate share of total",
                                         sprintf("%.0f%% (%.0f%% to %.0f%%)", 100 * r$median, 100 * r$lo, 100 * r$hi)))
  else cat(sprintf("  %-26s %s  %s\n", r$quantity, f(r$median, r$lo, r$hi, if (grepl("^P", r$quantity)) 3 else 4), r$units))
}

cat("\n== A. By elevation band ==\n")
w <- dcast(eb[quantity %in% c("total", "climate", "nonclimate", "share", "beta")],
           elev_band_m + area_km2 ~ quantity, value.var = "median")
setcolorder(w, c("elev_band_m", "area_km2", "total", "climate", "nonclimate", "share", "beta"))
w[, share := sprintf("%.0f%%", 100 * share)]
print(w, digits = 3)

cat("\n== A. Fixed-effect trend and beta at chosen elevations ==\n")
print(dcast(at, elevation_m ~ quantity, value.var = "median"), digits = 3)

cat("\n== B. National curves: departure of 1990-1994 from each series' linear trend ==\n")
cat("   (negative = early years lie below the series' own trend line)\n")
for (i in seq_len(nrow(et))) {
  r <- et[i]
  cat(sprintf("  %-14s departure %s | linear trend %s NDVI/decade\n", r$series,
              f(r$early_departure, r$early_lo, r$early_hi), f(r$linear_trend, r$trend_lo, r$trend_hi)))
}
dr <- et[series == "raw observed", early_departure]; dc <- et[series == "condition"]
cat(sprintf("\n  Raw: 1990-94 lies %.4f below its trend. Condition: %.4f (%.4f to %.4f).\n",
            -dr, -dc$early_departure, -dc$early_hi, -dc$early_lo))
cat(if (dc$early_hi > 0 && dc$early_lo < 0) "  -> The early-1990s dip is NOT present in lasting condition (CrI includes 0).\n"
    else if (dc$early_hi < 0) "  -> Lasting condition was also below its trend in the early 1990s (CrI excludes 0).\n"
    else "  -> Lasting condition was ABOVE its trend in the early 1990s.\n")

cat("\n== C. Basics ==\n")
for (i in seq_len(nrow(basics))) cat(sprintf("  %-46s %s\n", basics$item[i], basics$value[i]))
cat(sprintf("\nElevation interactions are per SD of elevation = %.0f m.\n", el_sd))
sink()
cat("\nOutputs in", normalizePath(OUT), "\n")
