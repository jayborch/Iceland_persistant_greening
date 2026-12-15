###########################################################################
# STEP 8 – Animations of the INLA gridded NDVI predictions, 1990–2025
#
# Input : maps of the climate model (step 3) in MODEL_DIR. Map sets:
#   condition : lasting condition, no year-to-year weather (includes the
#               warming-driven trend)            ndvi_condition_mean_1km.tif
#   nonclimate: TEMPERATURE-CORRECTED condition - lasting condition with the
#               whole temperature effect removed (warming trend and warm/cold
#               summers)                          ndvi_nonclimate_mean_1km.tif
#   full      : actual yearly NDVI incl. weather  ndvi_annual_mean_1km.tif
#   tcorr     : TEMPERATURE-CORRECTED yearly NDVI = full - beta(s) x T'(s, year),
#               i.e. actual NDVI as if every summer had the cell's average
#               temperature; other weather remains. Built here from the full maps,
#               the beta layer of trend_components_1km.tif and the temperature
#               anomalies in inla_objects.rds.
#   (36 layers ndvi_1990 ... ndvi_2025; sets whose inputs are missing are skipped)
#
# GIFs (choose with MAKE, or on the command line:
#       Rscript 08_animate_ndvi.R change anomaly):
#   ndvi_<set>_absolute.gif   predicted NDVI each year
#   ndvi_<set>_anomaly.gif    NDVI minus each cell's 1990–2025 mean
#   ndvi_<set>_change.gif     NDVI minus each cell's 1990–1994 mean
#                             (accumulated greening/browning, contrast-stretched)
# Smooth motion: SUBFRAMES interpolated frames between consecutive years.
# Optional overlay: grazing-area polygons (GRAZING_SHP, filtered on
# GRAZING_FIELD == GRAZING_VALUE) drawn as outlines on every frame.
#
# Packages: data.table, terra, magick
###########################################################################

suppressPackageStartupMessages({ library(data.table); library(terra); library(magick) })

# ------------------------------ SETTINGS ---------------------------------
MODEL_DIR <- "published_version/07_model_final"   # folder with the model's maps
OUT_DIR <- MODEL_DIR       # GIFs are written next to the maps

# Grazing-area overlay (set GRAZING_SHP <- NULL to switch off)
GRAZING_SHP   <- "data/GrazingLands/GrazingLands/gis_dataowner_gl_beitilond.shp"
GRAZING_FIELD <- "skilgre"
GRAZING_VALUE <- "Beitarsvæði"   # polygons to show
GRAZING_COL   <- "grey10"          # outline colour
GRAZING_LWD   <- 0.7
GRAZING_SIMPLIFY_M <- 100          # simplify outlines (m) to keep frames light; 0 = off
# Map sets (see header). "derive" sets are computed here, not read from a file.
MAP_SETS <- list(
  condition  = list(tif = file.path(MODEL_DIR, "ndvi_condition_mean_1km.tif"),
                    ice = file.path(MODEL_DIR, "iceland_condition_mean.csv"), label = "land condition"),
  nonclimate = list(tif = file.path(MODEL_DIR, "ndvi_nonclimate_mean_1km.tif"),
                    ice = file.path(MODEL_DIR, "iceland_nonclimate_mean.csv"), label = "temperature-corrected condition"),
  full       = list(tif = file.path(MODEL_DIR, "ndvi_annual_mean_1km.tif"),
                    ice = file.path(MODEL_DIR, "iceland_annual_mean.csv"),    label = "incl. weather"),
  tcorr      = list(tif = file.path(MODEL_DIR, "ndvi_annual_mean_1km.tif"),
                    ice = NA, derive = "tcorr", label = "temperature-corrected, other weather kept"))
SETS <- c("condition", "nonclimate", "full", "tcorr")   # sets whose inputs don't exist are skipped

MAKE <- c("absolute", "anomaly", "change")
args <- commandArgs(trailingOnly = TRUE)     # e.g. Rscript 08_animate_ndvi.R condition change
if (length(intersect(args, names(MAP_SETS)))) SETS <- intersect(args, names(MAP_SETS))
if (length(intersect(args, c("absolute", "anomaly", "change"))))
  MAKE <- intersect(args, c("absolute", "anomaly", "change"))

BASELINE_YEARS   <- 1990:1994   # for the "change" GIF
CHANGE_STRETCH_Q <- 0.95        # colour limit = this quantile of |change| (lower = more contrast)
TIME_SD_YEARS    <- 0           # extra temporal smoothing (Gaussian sd, years); 0 = none
SUBFRAMES <- 4                  # frames per year (interpolated) -> smooth motion
FPS       <- 10                 # must divide 100
HOLD_END  <- 15                 # frames to pause on the last year
WIDTH <- 800; HEIGHT <- 740; RES <- 100

NDVI_LIM <- c(0, 0.8)           # used when ABS_STRETCH = "linear"
ABS_STRETCH <- "quantile"       # absolute GIF colours: "quantile" = equal-area colour bands
                                # (pooled over all years) -> small changes cross band edges and
                                # become visible; "linear" = plain 0-0.8 scale
ABS_N_BANDS <- 16               # number of colour bands for "quantile"
PAL_ABS_Q <- colorRampPalette(c("#7b4a1e", "#b98547", "#e3cf94", "#f3efc6", "#c9e39c",
                                "#8cc46f", "#4ea455", "#1f7a3d", "#0d5530", "#06382a"))
PAL_ABS  <- colorRampPalette(c("#f3f0e8", "#d9e8c4", "#9fcf86", "#5ea85a", "#2e7d3b", "#11502a"))(100)
PAL_ANOM <- colorRampPalette(c("#7a4a12", "#c08a4a", "#e9e6df", "#7fbf7b", "#1b6b2f"))(101)
PAL_CHG  <- colorRampPalette(c("#4a2604", "#9a5512", "#d9a463", "#f2f0ea",
                               "#74c476", "#1f8a3e", "#00401a"))(101)

# ---- grazing polygons ------------------------------------------------------
# The .dbf may be read as UTF-8 or Latin-1 depending on its .cpg file, so the
# filter value is matched after converting both to plain ASCII (æ -> ae etc.).
to_ascii <- function(x) tolower(trimws(iconv(enc2utf8(as.character(x)), "UTF-8", "ASCII//TRANSLIT", sub = "")))
GRAZ <- NULL
if (!is.null(GRAZING_SHP)) {
  if (!file.exists(GRAZING_SHP)) {
    cat("Grazing shapefile not found:", GRAZING_SHP, "- no overlay\n")
  } else {
    g <- vect(GRAZING_SHP)
    if (!GRAZING_FIELD %in% names(g))
      stop("Field '", GRAZING_FIELD, "' not in ", GRAZING_SHP, ". Fields: ", paste(names(g), collapse = ", "))
    vals <- g[[GRAZING_FIELD]][, 1]
    keep <- to_ascii(vals) == to_ascii(GRAZING_VALUE)
    if (!any(keep)) {                     # encoding mismatch fallback: match the start
      keep <- startsWith(to_ascii(vals), substr(to_ascii(GRAZING_VALUE), 1, 6))
    }
    cat("Grazing overlay:", sum(keep), "of", nrow(g), "polygons where", GRAZING_FIELD, "=",
        GRAZING_VALUE, "\n")
    cat("  (values in field:", paste(unique(vals), collapse = " | "), ")\n")
    if (any(keep)) {
      GRAZ <- g[keep]
      if (GRAZING_SIMPLIFY_M > 0) GRAZ <- simplifyGeom(GRAZ, tolerance = GRAZING_SIMPLIFY_M)
    }
  }
}

animate_set <- function(SET) {
# =========================================================================
# DATA
# =========================================================================
MAP_TIF <- MAP_SETS[[SET]]$tif; ICE_CSV <- MAP_SETS[[SET]]$ice; LAB <- MAP_SETS[[SET]]$label
if (!file.exists(MAP_TIF)) { cat(MAP_TIF, "not found – skipping", SET, "\n"); return(invisible()) }
cat("\n== Map set:", SET, "==\n")
r <- rast(MAP_TIF)
years <- as.integer(sub("ndvi_", "", names(r))); nT <- length(years)
tmpl <- r[[1]]
if (identical(MAP_SETS[[SET]]$derive, "tcorr")) {
  # full NDVI minus the temperature effect beta(s) x T'(s, year). In step 3 the full
  # map is non-climate condition + beta x T' + weather, and beta x T' is linear in
  # beta, so subtracting posterior-mean beta x T' from the posterior-mean map is exact.
  f_tc <- file.path(MODEL_DIR, "trend_components_1km.tif")
  f_ob <- file.path(MODEL_DIR, "inla_objects.rds")
  if (!file.exists(f_tc) || !file.exists(f_ob)) {
    cat("tcorr needs", f_tc, "and", f_ob, "- skipping\n"); return(invisible()) }
  ob <- readRDS(f_ob)
  if (is.null(ob$T_grid)) { cat("No temperature in this model - skipping tcorr\n"); return(invisible()) }
  if (!identical(as.integer(ob$years), years)) stop("Years of the maps and of inla_objects.rds differ")
  beta <- rast(f_tc)[["beta_ndvi_per_degC"]]
  if (!compareGeom(beta, tmpl, stopOnError = FALSE)) beta <- resample(beta, tmpl)
  Tm <- matrix(NA_real_, ncell(tmpl), nT); Tm[ob$grid$cell, ] <- ob$T_grid
  Tr <- rast(tmpl, nlyrs = nT); values(Tr) <- Tm
  r <- r - beta * Tr; names(r) <- paste0("ndvi_", years)
  rm(ob, Tm, Tr); invisible(gc())
  cat("Temperature-corrected NDVI: full maps minus beta x summer temperature anomaly\n")
}
graz <- NULL
if (!is.null(GRAZ)) graz <- if (same.crs(GRAZ, tmpl)) GRAZ else project(GRAZ, crs(tmpl))
ok <- which(!is.na(values(tmpl)[, 1]))
M <- values(r)[ok, , drop = FALSE]
cat("Grid cells:", length(ok), " years:", min(years), "-", max(years), "\n")

if (TIME_SD_YEARS > 0) {
  K <- outer(years, years, function(a, b) dnorm(a - b, sd = TIME_SD_YEARS))
  M <- (M %*% K) / matrix(colSums(K), nrow(M), nT, byrow = TRUE)
}
ice <- if (!is.na(ICE_CSV) && file.exists(ICE_CSV)) fread(ICE_CSV) else NULL

# =========================================================================
# DRAWING
# =========================================================================
e  <- as.vector(ext(tmpl))
xs <- seq(e[1], e[2], length.out = ncol(tmpl) + 1)
ys <- seq(e[3], e[4], length.out = nrow(tmpl) + 1)

draw_frame <- function(vals, lim, pal, yr_f, ts, band, ts_lab, leg_lab, title, zero_line,
                       brk = NULL) {
  layout(matrix(1:2, ncol = 1), heights = c(4.2, 1.3))
  par(mar = c(0.5, 0.5, 3, 0.5))
  v <- rep(NA_real_, ncell(tmpl)); v[ok] <- pmin(pmax(vals, lim[1]), lim[2])
  m <- matrix(v, nrow = nrow(tmpl), ncol = ncol(tmpl), byrow = TRUE)
  if (is.null(brk)) {
    image(xs, ys, t(m[nrow(m):1, ]), col = pal, zlim = lim, asp = 1,
          axes = FALSE, xlab = "", ylab = "", useRaster = TRUE)
  } else {
    image(xs, ys, t(m[nrow(m):1, ]), col = pal, breaks = brk, asp = 1,
          axes = FALSE, xlab = "", ylab = "", useRaster = TRUE)
  }
  if (!is.null(graz)) {
    lines(graz, col = GRAZING_COL, lwd = GRAZING_LWD)
    u <- par("usr")
    lx <- u[1] + 0.70 * diff(u[1:2]); ly <- u[3] + 0.045 * diff(u[3:4])
    segments(lx, ly, lx + 0.04 * diff(u[1:2]), ly, col = GRAZING_COL, lwd = 1.2)
    text(lx + 0.05 * diff(u[1:2]), ly, "Grazing areas", adj = c(0, 0.5), cex = 0.75, col = "grey20")
  }
  title(main = paste0(title, "  ", floor(yr_f + 1e-9)), cex.main = 1.15,
        font.main = 1, col.main = "grey15")
  usr <- par("usr")
  x0 <- usr[1] + 0.04 * diff(usr[1:2]); x1 <- usr[1] + 0.36 * diff(usr[1:2])
  y0 <- usr[3] + 0.03 * diff(usr[3:4]); y1 <- y0 + 0.025 * diff(usr[3:4])
  bx <- seq(x0, x1, length.out = length(pal) + 1)
  rect(bx[-length(bx)], y0, bx[-1], y1, col = pal, border = NA)
  rect(x0, y0, x1, y1, border = "grey40", lwd = 0.5)
  if (is.null(brk)) {
    tk <- pretty(lim, 4); tk <- tk[tk >= lim[1] & tk <= lim[2]]
    tx <- x0 + (tk - lim[1]) / diff(lim) * (x1 - x0); tl <- format(tk)
  } else {                                        # equal-width boxes, labels at every 4th break
    j <- unique(c(seq(1, length(brk), by = 4), length(brk)))
    tx <- bx[j]; tl <- formatC(brk[j], format = "f", digits = 2)
  }
  text(tx, y0 - 0.012 * diff(usr[3:4]), tl, adj = c(0.5, 1), cex = 0.75, col = "grey25")
  text(x0, y1 + 0.012 * diff(usr[3:4]), leg_lab, adj = c(0, 0), cex = 0.8, col = "grey20")

  par(mar = c(3, 4.2, 0.5, 1.2))
  yl <- range(c(ts, band$lo, band$hi), na.rm = TRUE)
  plot(years, ts, type = "n", ylim = yl, xlab = "", ylab = ts_lab, las = 1,
       cex.axis = 0.8, cex.lab = 0.85, bty = "n", col.axis = "grey30")
  abline(h = pretty(yl, 4), col = "grey92", lwd = 0.8)
  if (zero_line) abline(h = 0, col = "grey60", lwd = 0.8)
  if (!is.null(band))
    polygon(c(years, rev(years)), c(band$lo, rev(band$hi)), col = "#2e7d3b22", border = NA)
  lines(years, ts, lwd = 2, col = "#2e7d3b")
  abline(v = yr_f, col = "grey40", lty = 3)
  points(yr_f, approx(years, ts, xout = yr_f)$y, pch = 21, bg = "#2e7d3b",
         col = "white", cex = 1.8, lwd = 2)
}

make_gif <- function(S, lim, pal, ts, band, ts_lab, leg_lab, title, zero_line, file, brk = NULL) {
  tmpd <- tempfile("frames_"); dir.create(tmpd); fr <- character(0); n <- 0
  for (k in seq_len(nT)) {
    subs <- if (k < nT) (0:(SUBFRAMES - 1)) / SUBFRAMES else 0
    for (f in subs) {
      vals <- if (f == 0) S[, k] else (1 - f) * S[, k] + f * S[, k + 1]
      n <- n + 1; path <- file.path(tmpd, sprintf("f%04d.png", n))
      png(path, WIDTH, HEIGHT, res = RES, bg = "white")
      draw_frame(vals, lim, pal, years[k] + f, ts, band, ts_lab, leg_lab, title, zero_line, brk)
      dev.off(); fr <- c(fr, path)
    }
  }
  fr <- c(fr, rep(tail(fr, 1), HOLD_END))
  image_write(image_animate(image_read(fr), fps = FPS, optimize = TRUE), file.path(OUT_DIR, file))
  unlink(tmpd, recursive = TRUE)
  cat("Wrote", file.path(OUT_DIR, file), "(", length(fr), "frames )\n")
}

# =========================================================================
# GIFs
# =========================================================================
if ("absolute" %in% MAKE) {
  ts <- if (!is.null(ice)) ice$mean else colMeans(M, na.rm = TRUE)
  brk <- NULL; pal <- PAL_ABS; lim <- NDVI_LIM
  if (ABS_STRETCH == "quantile") {
    brk <- unique(round(quantile(M, seq(0, 1, length.out = ABS_N_BANDS + 1), na.rm = TRUE), 4))
    brk[1] <- brk[1] - 1e-6; brk[length(brk)] <- brk[length(brk)] + 1e-6
    pal <- PAL_ABS_Q(length(brk) - 1); lim <- range(brk)
    cat("Absolute colour bands (NDVI):", paste(round(brk, 2), collapse = " "), "\n")
  }
  make_gif(M, lim, pal, ts, if (!is.null(ice) && TIME_SD_YEARS == 0) ice else NULL,
           "Iceland mean NDVI", "Predicted NDVI (13 Aug)",
           paste0("Iceland NDVI (", LAB, ", 1 km)"), FALSE, paste0("ndvi_", SET, "_absolute.gif"), brk)
}
if ("anomaly" %in% MAKE) {
  A <- M - rowMeans(M, na.rm = TRUE)
  lim <- c(-1, 1) * ceiling(quantile(abs(A), 0.99, na.rm = TRUE) * 100) / 100
  make_gif(A, lim, PAL_ANOM, colMeans(A, na.rm = TRUE), NULL, "Mean anomaly",
           "NDVI anomaly vs 1990-2025 mean", paste0("NDVI anomaly (", LAB, ", 1 km)"),
           TRUE, paste0("ndvi_", SET, "_anomaly.gif"))
}
if ("change" %in% MAKE) {
  bc <- which(years %in% BASELINE_YEARS)
  C <- M - rowMeans(M[, bc, drop = FALSE], na.rm = TRUE)
  lim <- c(-1, 1) * ceiling(quantile(abs(C), CHANGE_STRETCH_Q, na.rm = TRUE) * 100) / 100
  b <- paste0(min(BASELINE_YEARS), "-", max(BASELINE_YEARS))
  cat("Change colour scale ±", lim[2], "(saturates beyond)\n")
  make_gif(C, lim, PAL_CHG, colMeans(C, na.rm = TRUE), NULL, "Change vs baseline",
           paste0("NDVI change since ", b, " (darker = more)"),
           paste0("NDVI change since ", b, " (", LAB, ", 1 km)"), TRUE, paste0("ndvi_", SET, "_change.gif"))
}

}

for (SET in SETS) animate_set(SET)
