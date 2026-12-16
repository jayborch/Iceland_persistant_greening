###########################################################################
# STEP 6 – Raw NDVI trends versus the model's lasting-condition trends
#
# For every sampled cell:
#   raw   : Theil-Sen slope of its annual NDVI (cell_year_ndvi.csv, calibrated to the
#           Landsat 7 scale) + Mann-Kendall test
#   model : slope of its lasting condition (step 3, climate model) over the same period,
#           from joint posterior samples: national trend x elevation + regional and
#           local trend fields + the cell's own slope + temperature-driven trend
#           + the slope of the smooth national curve over that period
#
# A. Full period 1990-2025: agreement, spread, share of significant greening/browning
# B. Period sensitivity: every start year START_YEARS x end year END_YEARS.
#    National summary per period, and how much each cell's trend moves between periods.
#
# Outputs (MODEL_DIR/raw_vs_model/):
#   raw_vs_model_cells.csv        per cell, 1990-2025
#   raw_vs_model_summary.txt      everything formatted for the paper
#   period_sensitivity.csv        per start x end period
#   cell_period_spread.csv        per cell: SD and range of its trend across periods
#   fig_raw_vs_model.png          (a) raw vs model cell trends, (b) trend vs start year,
#                                 (c) trend vs end year, (d) share of cells significantly
#                                 greening by period
# Packages: data.table, INLA, Matrix
###########################################################################
suppressPackageStartupMessages({ library(data.table); library(INLA); library(Matrix) })

# ------------------------------ SETTINGS ---------------------------------
MODEL_DIR   <- "published_version/07_model_final"
CY_CSV      <- "published_version/01_calibration/cell_year_ndvi.csv"
START_YEARS <- 1990:1995
END_YEARS   <- 2020:2025
MIN_YEARS   <- 15                 # cells need >= this many years in a period
N_SAMPLES   <- 500
SEED        <- 2026
THREADS     <- "16:1"
P_SIG       <- 0.05               # raw: Mann-Kendall p; model: posterior P(trend < 0 or > 0) >= 1 - P_SIG
OUT <- file.path(MODEL_DIR, "raw_vs_model"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# =========================================================================
# RAW TRENDS (all periods at once from one table of year pairs per cell)
# =========================================================================
cy <- fread(CY_CSV)[order(cell_id, year)]
cat("Cell-years:", nrow(cy), "| cells:", uniqueN(cy$cell_id), "\n")
pairs <- cy[, {
  n <- .N
  if (n < 2) NULL else {
    ij <- which(upper.tri(matrix(0, n, n)), arr.ind = TRUE)     # i < j
    list(yi = year[ij[, 1]], yj = year[ij[, 2]],
         slope = (ndvi[ij[, 2]] - ndvi[ij[, 1]]) / (year[ij[, 2]] - year[ij[, 1]]),
         sgn = sign(ndvi[ij[, 2]] - ndvi[ij[, 1]]))
  }
}, by = cell_id]
cat("Year pairs:", nrow(pairs), "\n")

periods <- CJ(start = START_YEARS, end = END_YEARS); NP <- nrow(periods)
raw_period <- function(s, e) {
  n <- cy[year >= s & year <= e, .(n = .N), by = cell_id][n >= MIN_YEARS]
  r <- pairs[yi >= s & yj <= e & cell_id %in% n$cell_id,
             .(sen = 10 * median(slope), S = sum(sgn)), by = cell_id]
  r <- merge(r, n, by = "cell_id")
  r[, z := (S - sign(S)) / sqrt(n * (n - 1) * (2 * n + 5) / 18)]   # Mann-Kendall, no tie correction
  r[, p := 2 * pnorm(-abs(z))]
  r[, `:=`(start = s, end = e)][]
}
cat("Theil-Sen slopes for", nrow(periods), "periods...\n")
RAW <- rbindlist(lapply(seq_len(nrow(periods)), function(k) raw_period(periods$start[k], periods$end[k])))

# =========================================================================
# MODEL TRENDS AT THE SAMPLED CELLS
# =========================================================================
cat("Reading the fit...\n")
fit <- readRDS(file.path(MODEL_DIR, "inla_fit.rds"))
ob  <- readRDS(file.path(MODEL_DIR, "inla_objects.rds"))
grid <- ob$grid; years <- ob$years; tk <- (years - 2007.5) / 10

# sampled cells -> their 1 km grid cell (same ISN93 1 km grid)
cells <- unique(cy[, .(cell_id, x, y)])
cells[, key := paste(floor(x / 1000), floor(y / 1000))]
gk <- paste(floor(grid$x / 1000), floor(grid$y / 1000))
cells[, g := match(key, gk)]
cat("Sampled cells matched to the prediction grid:", sum(!is.na(cells$g)), "of", nrow(cells), "\n")
cells <- cells[!is.na(g)]
cells[, `:=`(elev_std = grid$elev_std[g], elev_m = grid$elev_mean[g], warming = ob$Ttrend_grid[g])]

cat("Drawing", N_SAMPLES, "joint posterior samples...\n")
smp <- inla.posterior.sample(N_SAMPLES, fit, seed = SEED, num.threads = THREADS)
nm  <- rownames(smp[[1]]$latent)
has <- function(p) any(grepl(paste0("^", p, ":"), nm))
get_mat <- function(p) {
  i <- grep(paste0("^", p, ":"), nm)
  m <- sapply(smp, function(s) s$latent[i, 1]); if (is.null(dim(m))) matrix(m, nrow = 1) else m
}
fx  <- function(p) if (has(p)) as.numeric(get_mat(p)) else rep(0, N_SAMPLES)
rr  <- function(v) matrix(v, nrow(cells), N_SAMPLES, byrow = TRUE)
A   <- inla.spde.make.A(ob$mesh_f, cbind(cells$x / 1000, cells$y / 1000))
fld <- function(p) if (has(p)) as.matrix(A %*% get_mat(p)) else matrix(0, nrow(cells), N_SAMPLES)

beta  <- rr(fx("Tc")) + outer(cells$elev_std, fx("Tc_elev")) + fld("bT")
trend <- rr(fx("t")) + outer(cells$elev_std, fx("t_elev")) + fld("v") + fld("vl") +
         beta * cells$warming                                      # NDVI/decade, linear part

# the cell's own slope b_c: model cell index = factor(cell_id) over the fitted cells
if (has("cell2")) {
  B2 <- get_mat("cell2")
  ids <- sort(unique(cy[year %in% years]$cell_id))   # cells in the fit (its years only)
  if (nrow(B2) == length(ids)) {
    trend <- trend + B2[match(cells$cell_id, ids), , drop = FALSE]
    cat("Cell-specific slopes included\n")
  } else cat("!! cell2 has", nrow(B2), "elements but cy has", length(ids),
             "cells - cell-specific slopes left out (trends at the cell's location)\n")
}

# slope of the smooth national curve over each period (same for all cells)
S_nat <- if (has("nb")) ob$Bdev %*% get_mat("nb") else matrix(0, length(years), N_SAMPLES)
nat_slope <- function(s, e) {
  i <- which(years >= s & years <= e); X <- cbind(1, tk[i])
  as.numeric(solve(crossprod(X), t(X))[2, ] %*% S_nat[i, , drop = FALSE])
}

MOD <- rbindlist(lapply(seq_len(nrow(periods)), function(k) {
  s <- periods$start[k]; e <- periods$end[k]
  m <- trend + rr(nat_slope(s, e))
  data.table(cell_id = cells$cell_id, start = s, end = e, model = rowMeans(m),
             model_lo = apply(m, 1, quantile, 0.025), model_hi = apply(m, 1, quantile, 0.975),
             p_pos = rowMeans(m > 0))
}))
# national (mean over sampled cells) model trend per period, with CrI
MOD_NAT <- rbindlist(lapply(seq_len(nrow(periods)), function(k) {
  s <- periods$start[k]; e <- periods$end[k]
  v <- colMeans(trend) + nat_slope(s, e)
  data.table(start = s, end = e, model_nat = median(v),
             model_nat_lo = quantile(v, 0.025), model_nat_hi = quantile(v, 0.975))
}))

D <- merge(RAW, MOD, by = c("cell_id", "start", "end"))
D <- merge(D, cells[, .(cell_id, x, y, elev_m)], by = "cell_id")

# =========================================================================
# A. FULL PERIOD
# =========================================================================
F0 <- D[start == min(START_YEARS) & end == max(END_YEARS)]
fwrite(F0[, .(cell_id, x, y, elev_m, n_years = n, raw_sen = sen, raw_p = p,
              model = model, model_lo, model_hi, p_pos)], file.path(OUT, "raw_vs_model_cells.csv"))
cls_raw <- function(d) d[, fifelse(p < P_SIG & sen > 0, "greening", fifelse(p < P_SIG & sen < 0, "browning", "no trend"))]
cls_mod <- function(d) d[, fifelse(p_pos >= 1 - P_SIG, "greening", fifelse(p_pos <= P_SIG, "browning", "no trend"))]
F0[, `:=`(raw_cls = cls_raw(F0), mod_cls = cls_mod(F0))]
xt <- F0[, .N, by = .(raw = raw_cls, model = mod_cls)]
agreeA <- F0[, .(cells = .N, cor = cor(sen, model), spearman = cor(sen, model, method = "spearman"),
                 raw_mean = mean(sen), raw_median = median(sen), raw_sd = sd(sen),
                 model_mean = mean(model), model_median = median(model), model_sd = sd(model),
                 same_sign = mean(sign(sen) == sign(model)),
                 raw_green = mean(raw_cls == "greening"), raw_brown = mean(raw_cls == "browning"),
                 mod_green = mean(mod_cls == "greening"), mod_brown = mean(mod_cls == "browning"),
                 class_agree = mean(raw_cls == mod_cls))]

# =========================================================================
# B. PERIOD SENSITIVITY
# =========================================================================
PS <- D[, .(cells = .N, raw_median = median(sen), raw_mean = mean(sen),
            raw_green = mean(p < P_SIG & sen > 0), raw_brown = mean(p < P_SIG & sen < 0),
            model_mean = mean(model),
            mod_green = mean(p_pos >= 1 - P_SIG), mod_brown = mean(p_pos <= P_SIG)), by = .(start, end)]
PS <- merge(PS, MOD_NAT, by = c("start", "end"))[order(start, end)]
fwrite(PS, file.path(OUT, "period_sensitivity.csv"))

SP <- D[, .(periods = .N, raw_sd = sd(sen), raw_range = diff(range(sen)),
            model_sd = sd(model), model_range = diff(range(model)),
            raw_sign_changes = as.integer(any(sen > 0) & any(sen < 0)),
            raw_sig_changes = as.integer(length(unique(fifelse(p < P_SIG, sign(sen), 0))) > 1)),
        by = cell_id][periods == NP]
fwrite(SP, file.path(OUT, "cell_period_spread.csv"))

# =========================================================================
# REPORT
# =========================================================================
pc <- function(x) sprintf("%.1f%%", 100 * x)
sink(file.path(OUT, "raw_vs_model_summary.txt"), split = TRUE)
cat("RAW vs MODEL TRENDS -", MODEL_DIR, "| run level:", ob$RUN_LEVEL, "|", N_SAMPLES, "samples\n")
cat("Raw: Theil-Sen + Mann-Kendall (p <", P_SIG, "). Model: lasting condition, significant if",
    "P(>0) or P(<0) >=", 1 - P_SIG, ". Trends in NDVI/decade. Cells need >=", MIN_YEARS, "years.\n")

cat(sprintf("\n== A. %d-%d, %d cells ==\n", min(START_YEARS), max(END_YEARS), agreeA$cells))
with(agreeA, {
  cat(sprintf("  Mean trend:    raw %.4f | model %.4f\n", raw_mean, model_mean))
  cat(sprintf("  Median trend:  raw %.4f | model %.4f\n", raw_median, model_median))
  cat(sprintf("  SD across cells: raw %.4f | model %.4f (raw %.1f x more spread)\n", raw_sd, model_sd, raw_sd / model_sd))
  cat(sprintf("  Correlation raw vs model: Pearson %.2f, Spearman %.2f | same sign: %s\n", cor, spearman, pc(same_sign)))
  cat(sprintf("  Significant greening: raw %s | model %s\n", pc(raw_green), pc(mod_green)))
  cat(sprintf("  Significant browning: raw %s | model %s\n", pc(raw_brown), pc(mod_brown)))
  cat(sprintf("  Same class (greening / no trend / browning): %s\n", pc(class_agree)))
})
cat("\n  Cross-table (rows raw, columns model):\n")
print(dcast(xt, raw ~ model, value.var = "N", fill = 0))

cat(sprintf("\n== B. Period sensitivity: start %d-%d x end %d-%d (%d periods) ==\n",
            min(START_YEARS), max(START_YEARS), min(END_YEARS), max(END_YEARS), nrow(periods)))
rng <- function(v) sprintf("%.4f to %.4f (range %.4f)", min(v), max(v), diff(range(v)))
cat("  National trend, raw (mean of cell Sen slopes):  ", rng(PS$raw_mean), "\n")
cat("  National trend, raw (median of cell Sen slopes):", rng(PS$raw_median), "  (for reference)\n")
cat("  National trend, model (mean lasting condition): ", rng(PS$model_nat), "\n")
cat(sprintf("  Raw trend changes %.1f x as much as the model trend between periods\n",
            diff(range(PS$raw_mean)) / diff(range(PS$model_nat))))
cat("  Share of cells with significant greening, raw:   ", pc(min(PS$raw_green)), "to", pc(max(PS$raw_green)), "\n")
cat("  Share of cells with significant greening, model: ", pc(min(PS$mod_green)), "to", pc(max(PS$mod_green)), "\n")
cat("\n  Per cell, across the", nrow(periods), "periods:\n")
cat(sprintf("    median SD of the cell's trend: raw %.4f | model %.4f (ratio %.1f)\n",
            median(SP$raw_sd), median(SP$model_sd), median(SP$raw_sd / SP$model_sd)))
cat(sprintf("    cells whose raw trend changes sign between periods: %s\n", pc(mean(SP$raw_sign_changes))))
cat(sprintf("    cells whose raw significance class changes:         %s\n", pc(mean(SP$raw_sig_changes))))
cat("\n  Trend by start year (end", max(END_YEARS), "):\n")
print(PS[end == max(END_YEARS), .(start, raw_mean, raw_median, model_nat, model_nat_lo, model_nat_hi, raw_green, mod_green)], digits = 3)
cat("\n  Trend by end year (start", min(START_YEARS), "):\n")
print(PS[start == min(START_YEARS), .(end, raw_mean, raw_median, model_nat, model_nat_lo, model_nat_hi, raw_green, mod_green)], digits = 3)
sink()

# =========================================================================
# FIGURE
# =========================================================================
C_RAW <- "#7a7f86"; C_MOD <- "#2e7d3b"
png(file.path(OUT, "fig_raw_vs_model.png"), 2000, 1500, res = 190)
par(mfrow = c(2, 2), mar = c(4.4, 5.4, 2.2, 1), mgp = c(3.4, 0.7, 0))

lim <- quantile(c(F0$sen, F0$model), c(0.005, 0.995))
plot(F0$model, F0$sen, pch = 16, cex = 0.35, col = adjustcolor(C_RAW, 0.35), xlim = lim, ylim = lim,
     las = 1, bty = "n", xlab = "Model lasting trend (NDVI/decade)", ylab = "Raw Theil-Sen trend (NDVI/decade)",
     main = sprintf("(a) Cell trends %d-%d (r = %.2f)", min(START_YEARS), max(END_YEARS), agreeA$cor),
     font.main = 1, cex.main = 1)
abline(0, 1, col = "grey30"); abline(h = 0, v = 0, col = "grey88")

line_panel <- function(sub, xv, xlab, main) {
  yl <- range(c(sub$raw_mean, sub$model_nat_lo, sub$model_nat_hi))
  plot(sub[[xv]], sub$raw_mean, type = "n", ylim = yl, las = 1, bty = "n", xlab = xlab,
       ylab = "National trend (NDVI/decade)", main = main, font.main = 1, cex.main = 1)
  polygon(c(sub[[xv]], rev(sub[[xv]])), c(sub$model_nat_lo, rev(sub$model_nat_hi)),
          col = adjustcolor(C_MOD, 0.2), border = NA)
  lines(sub[[xv]], sub$model_nat, col = C_MOD, lwd = 2.2); points(sub[[xv]], sub$model_nat, pch = 19, col = C_MOD)
  lines(sub[[xv]], sub$raw_mean, col = C_RAW, lwd = 2.2); points(sub[[xv]], sub$raw_mean, pch = 21, bg = "white", col = C_RAW)
}
line_panel(PS[end == max(END_YEARS)], "start", "Start year",
           sprintf("(b) Trend to %d by start year", max(END_YEARS)))
legend("topright", bty = "n", cex = 0.85, lwd = 2.2, pch = c(21, 19), pt.bg = "white", col = c(C_RAW, C_MOD),
       legend = c("Raw (mean of cell Theil-Sen slopes)", "Model lasting condition (95% CrI)"))
line_panel(PS[start == min(START_YEARS)], "end", "End year",
           sprintf("(c) Trend from %d by end year", min(START_YEARS)))

yl <- c(0, max(c(PS$raw_green, PS$mod_green)) * 1.05)
plot(range(START_YEARS), yl, type = "n", las = 1, bty = "n", xlab = "Start year",
     ylab = "Cells with significant greening", yaxt = "n",
     main = "(d) Share of cells classed as greening, by period", font.main = 1, cex.main = 1)
axis(2, pretty(yl), paste0(100 * pretty(yl), "%"), las = 1)
for (e in END_YEARS) {
  sub <- PS[end == e]; last <- e == max(END_YEARS)
  lines(sub$start, sub$raw_green, col = adjustcolor(C_RAW, if (last) 1 else 0.45), lwd = if (last) 2.2 else 1)
  lines(sub$start, sub$mod_green, col = adjustcolor(C_MOD, if (last) 1 else 0.45), lwd = if (last) 2.2 else 1)
}
legend("bottomleft", bty = "n", cex = 0.85, lwd = c(2.2, 2.2, 1), col = c(C_RAW, C_MOD, "grey60"),
       legend = c("Raw (Mann-Kendall p < 0.05)", "Model (P > 0.95)",
                  sprintf("Thin lines: end years %d-%d", min(END_YEARS), max(END_YEARS) - 1)))
dev.off()
cat("\nOutputs in", normalizePath(OUT), "\n")
