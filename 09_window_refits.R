###########################################################################
# STEP 9 – Does the model trend depend on the years in the record?
#
# Step 6 compares raw and model trends for many start/end years, but there the
# model is always the one fitted to 1990-2025 (only the national curve's slope
# changes with the period). Here the model is REFITTED without the first or last
# years, and compared with the full-record fit over the same window:
#   from1996 : fitted to 1996-2025 (cold early 1990s left out)
#   to2020   : fitted to 1990-2020 (warm, green late 2010s at the end of the record)
# All fits use the fine mesh with the fast approximation (as the holdout validation),
# so they differ only in the years used.
# National trend = mean over sampled cells (model) and mean of cell Theil-Sen slopes (raw).
#
# Inputs : <dir>/raw_vs_model/period_sensitivity.csv  from step 6, run on
#          FULL_DIR (windows 1990-2020, 1996-2025, 1990-2025) and on each refit
# Outputs: OUT_DIR/window_refits.csv, window_refits.txt, FigS4_window_refits.png
# Packages: data.table
###########################################################################
suppressPackageStartupMessages(library(data.table))

# ------------------------------ SETTINGS ---------------------------------
FULL_DIR <- "published_version/06_model_fine"                    # fine-mesh fit to 1990-2025 (fast)
REFITS   <- list(from1996 = c(1996, 2025), to2020 = c(1990, 2020))   # sens_<name> folders in FULL_DIR
OUT_DIR  <- "published_version/06_model_fine/window_refits"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

ps <- function(d) fread(file.path(d, "raw_vs_model", "period_sensitivity.csv"))
full <- ps(FULL_DIR)
pick <- function(p, s, e) {
  r <- p[start == s & end == e]
  if (nrow(r) != 1) stop("No period ", s, "-", e, " in ", deparse(substitute(p)))
  r
}

rows <- list()
f0 <- pick(full, 1990, 2025)
rows[[1]] <- data.table(window = "1990-2025", fit = "full record (reference)",
                        raw_mean = f0$raw_mean, raw_median = f0$raw_median,
                        model = f0$model_nat, model_lo = f0$model_nat_lo, model_hi = f0$model_nat_hi,
                        raw_green = f0$raw_green, mod_green = f0$mod_green)
for (nm in names(REFITS)) {
  s <- REFITS[[nm]][1]; e <- REFITS[[nm]][2]
  a <- pick(full, s, e)
  b <- pick(ps(file.path(FULL_DIR, paste0("sens_", nm))), s, e)
  rows[[length(rows) + 1]] <- data.table(window = paste0(s, "-", e), fit = "full record",
    raw_mean = a$raw_mean, raw_median = a$raw_median, model = a$model_nat,
    model_lo = a$model_nat_lo, model_hi = a$model_nat_hi, raw_green = a$raw_green, mod_green = a$mod_green)
  rows[[length(rows) + 1]] <- data.table(window = paste0(s, "-", e), fit = paste("refitted to", s, "-", e),
    raw_mean = b$raw_mean, raw_median = b$raw_median, model = b$model_nat,
    model_lo = b$model_nat_lo, model_hi = b$model_nat_hi, raw_green = b$raw_green, mod_green = b$mod_green)
}
res <- rbindlist(rows)
fwrite(res, file.path(OUT_DIR, "window_refits.csv"))

# ------------------------------ REPORT -----------------------------------
ref_raw <- f0$raw_mean; ref_mod <- f0$model_nat
sink(file.path(OUT_DIR, "window_refits.txt"), split = TRUE)
cat("National trend (NDVI/decade): raw = mean of cell Theil-Sen slopes; model = mean lasting-condition\n",
    "trend over the sampled cells (95% CrI). Fine mesh, fast approximation for all fits.\n\n", sep = "")
print(res[, .(window, fit, raw_mean, model, model_lo, model_hi, raw_green, mod_green)], digits = 3)
cat("\nChange relative to 1990-2025 (window minus full period):\n")
for (nm in names(REFITS)) {
  w <- paste(REFITS[[nm]], collapse = "-")
  r <- res[window == w]
  cat(sprintf("  %s: raw %+.4f | model, full-record fit %+.4f | model refitted to the window %+.4f\n",
              w, r$raw_mean[1] - ref_raw, r$model[1] - ref_mod, r$model[2] - ref_mod))
}
cat("\nThe refitted model is the honest test: if its trend stays close to the full-record fit while\n",
    "the raw trend moves, the model's stability is a result rather than an assumption.\n", sep = "")
sink()

# ------------------------------ FIGURE -----------------------------------
png(file.path(OUT_DIR, "FigS4_window_refits.png"), round(140 / 25.4 * 600), round(75 / 25.4 * 600), res = 600)
par(mar = c(3.2, 4.4, 0.8, 0.8), mgp = c(2.2, 0.55, 0), tcl = -0.25, las = 1, cex = 0.75)
wins <- unique(res$window); xw <- seq_along(wins)
yl <- range(c(res$raw_mean, res$model_lo, res$model_hi)); yl <- yl + c(-1, 1) * 0.08 * diff(yl)
plot(range(xw) + c(-0.5, 0.5), yl, type = "n", xaxt = "n", xlab = "Years in the record", ylab = "", bty = "n")
mtext("National trend (NDVI/decade)", side = 2, line = 3.1, las = 0, cex = 0.75)
axis(1, xw, wins, tick = FALSE)
abline(h = ref_mod, col = "grey85", lty = 2)
for (i in xw) {
  r <- res[window == wins[i]]
  points(i - 0.2, r$raw_mean[1], pch = 21, bg = "white", col = "#6b7079", cex = 1.2)
  segments(i, r$model_lo[1], i, r$model_hi[1], col = "#2e7d3b", lwd = 1.4)
  points(i, r$model[1], pch = 19, col = "#2e7d3b", cex = 1.1)
  if (nrow(r) > 1) {
    segments(i + 0.2, r$model_lo[2], i + 0.2, r$model_hi[2], col = "#d07a1e", lwd = 1.4)
    points(i + 0.2, r$model[2], pch = 17, col = "#d07a1e", cex = 1.1)
  }
}
legend("topright", bty = "n", cex = 0.9, pch = c(21, 19, 17), pt.bg = "white",
       col = c("#6b7079", "#2e7d3b", "#d07a1e"),
       legend = c("Raw (mean of cell Theil-Sen slopes)", "Model fitted to 1990-2025",
                  "Model refitted to these years only"))
dev.off()
cat("Wrote", OUT_DIR, "\n")
