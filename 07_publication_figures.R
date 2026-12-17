###########################################################################
# STEP 7 – Publication figures (International Journal of Remote Sensing)
#
# Makes all seven manuscript figures as 600 dpi PNGs, 170 mm wide:
#   Fig1_study_area.png        elevation and sampled cells
#   FigS3_meshes.png           SPDE meshes of the coarse and fine runs (needs MESH_COARSE_DIR)
#   Fig2_data_coverage.png     clear observations per cell-year by sensor, cells per year
#   Fig3_model_schematic.png   how the model components add up (schematic)
#   Fig4_national_curves.png   raw, full, temperature-corrected, condition, non-climate
#   Fig5_trend_maps.png        total and temperature-driven trend, P(greening), trends by elevation
#   FigS2_nonclimate_trend.png non-climate trend (supplement; nearly identical to the total)
#   Fig6_beta_elevation.png    temperature sensitivity vs elevation (CLIM_TERMS "elev")
#   Fig6_beta_map.png          ... or mean and SD maps when the spatial beta field is fitted
#   Fig7_raw_vs_model.png      raw Theil-Sen vs model trends, period sensitivity
# Maps carry a scale bar, north arrow and latitude/longitude graticule.
#
# Also writes numbers the manuscript asks for:
#   figure_numbers.txt         observations per cell-year (1990s vs 2021+), cells per year
#   browning_cells.csv         the cells with significant lasting browning (lon, lat, elevation)
#
# Inputs (all produced by earlier steps):
#   cell_year_ndvi.csv (step 1), data/dem_1km.tif, data/projected_DEM_50m.tif
#   MODEL_DIR/inla_objects.rds, trend_components_1km.tif, trend_map_1km.tif   (step 3)
#   MODEL_DIR/paper/national_curves.csv, trends_by_elevation.csv              (step 5)
#   MODEL_DIR/raw_vs_model/raw_vs_model_cells.csv, period_sensitivity.csv     (step 6)
#   MESH_COARSE_DIR/inla_objects.rds (coarse fit, for Figure S3)
# Packages: data.table, terra
###########################################################################
suppressPackageStartupMessages({ library(data.table); library(terra) })

# ------------------------------ SETTINGS ---------------------------------
MODEL_DIR <- "published_version/07_model_final"
CY_CSV    <- "published_version/01_calibration/cell_year_ndvi.csv"
DEM_1KM   <- "data/dem_1km.tif"
ICELAND_SHP <- NULL               # Iceland outline for Fig 1 (polygons, any format/CRS, e.g. LMI IS 50V);
                                  # NULL = GADM outline via the geodata package, downloaded once to data/
DEM_FIG     <- "data/projected_DEM_50m.tif"   # elevation for Fig 1 (falls back to DEM_1KM)
FIG1_RES_M  <- 250                # Fig 1 elevation resampled to this cell size (m)
MESH_COARSE_DIR <- "published_version/05_model_coarse"   # coarse-mesh fit (Figure S3); NULL = fine mesh only
OUT       <- file.path(MODEL_DIR, "figures")
WIDTH_MM  <- 170                 # full text width
DPI       <- 600
FONT      <- 1                   # base text scale
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

px <- function(mm) round(mm / 25.4 * DPI)
open_png <- function(name, h_mm, w_mm = WIDTH_MM) {
  png(file.path(OUT, name), px(w_mm), px(h_mm), res = DPI, family = "sans")
  par(cex = 0.75 * FONT, mgp = c(2.1, 0.55, 0), tcl = -0.25, las = 1)
}
done <- function(name) { dev.off(); cat("Wrote", file.path(OUT, name), "\n") }
ylab_m <- function(txt, line = 3.3) mtext(txt, side = 2, line = line, las = 0, cex = par("cex"))

COL_RAW <- "#6b7079"; COL_FULL <- "#9aa0a6"; COL_TC <- "#4a7fc0"
COL_COND <- "#2e7d3b"; COL_NCL <- "#d07a1e"
PAL_DIV  <- colorRampPalette(c("#7a4a12", "#c08a4a", "#efe3c8", "#f7f7f2", "#cfe8c0", "#5fae5f", "#16602e"))
PAL_SEQ  <- function(n) hcl.colors(n, "YlGnBu", rev = TRUE)
PAL_SD   <- function(n) hcl.colors(n, "Purples", rev = TRUE)

# ------------------------------ DATA -------------------------------------
ob   <- readRDS(file.path(MODEL_DIR, "inla_objects.rds"))
tmpl <- if (inherits(ob$tmpl, "PackedSpatRaster")) unwrap(ob$tmpl) else ob$tmpl
grid <- ob$grid
cy   <- fread(CY_CSV)
dem  <- if (file.exists(DEM_1KM)) rast(DEM_1KM)[[1]] else NULL
if (!is.null(dem) && !compareGeom(dem, tmpl, stopOnError = FALSE)) dem <- resample(dem, tmpl)

g2r <- function(v) { r <- rast(tmpl, nlyrs = 1); x <- rep(NA_real_, ncell(r)); x[grid$cell] <- v; values(r) <- x; r }
in_grid <- g2r(rep(1, nrow(grid)))
land <- if (!is.null(dem)) !is.na(dem) else !is.na(in_grid)       # all land incl. ice caps
land[land == 0] <- NA
excluded <- mask(land, in_grid, inverse = TRUE)                   # land outside the prediction grid
coast <- as.lines(as.polygons(land, dissolve = TRUE))
crs_r <- crs(tmpl)

# ------------------------------ MAP HELPERS --------------------------------
graticule_lines <- function(lons = seq(-24, -14, 2), lats = 63:66) {
  ll <- c(lapply(lons, function(lo) cbind(lo, seq(62.8, 67, length.out = 60))),
          lapply(lats, function(la) cbind(seq(-25.5, -12.5, length.out = 80), la)))
  v <- vect(lapply(ll, function(m) m), type = "lines", crs = "EPSG:4326")
  list(lines = project(v, crs_r), lons = lons, lats = lats)
}
GRAT <- graticule_lines()
E_MAP <- ext(land) + 8000                                            # map frame: land + 8 km
add_graticule <- function() {
  gl <- crop(GRAT$lines, E_MAP)
  lines(gl, col = "grey65", lwd = 0.35, lty = 3)
  e <- as.vector(E_MAP)                                              # xmin, xmax, ymin, ymax
  # where each meridian crosses the bottom edge / each parallel the left edge
  cut_edge <- function(v, edge) {
    ln <- if (edge == "bottom") vect(rbind(c(e[1], e[3]), c(e[2], e[3])), type = "lines", crs = crs_r)
          else vect(rbind(c(e[1], e[3]), c(e[1], e[4])), type = "lines", crs = crs_r)
    p <- intersect(v, ln); if (nrow(p)) crds(p)[1, ] else c(NA, NA)
  }
  for (i in seq_along(GRAT$lons)) { xy <- cut_edge(GRAT$lines[i], "bottom")
    if (!is.na(xy[1])) text(xy[1], e[3], bquote(.(abs(GRAT$lons[i]))*degree*W), pos = 1, xpd = TRUE,
                            cex = 0.75, col = "grey30", offset = 0.25) }
  for (j in seq_along(GRAT$lats)) { xy <- cut_edge(GRAT$lines[length(GRAT$lons) + j], "left")
    if (!is.na(xy[1])) text(e[1], xy[2], bquote(.(GRAT$lats[j])*degree*N), pos = 2, xpd = TRUE,
                            cex = 0.75, col = "grey30", offset = 0.25) }
}
add_furniture <- function(scale = TRUE, cst = coast) {
  lines(cst, col = "grey25", lwd = 0.4)
  add_graticule()
  if (scale) sbar(100000, xy = "bottomright", type = "bar", divs = 2, below = "km",
                  labels = c("0", "", "100"), cex = 0.7, lwd = 0.6)
  north(xy = "bottomleft", type = 2, cex = 0.8)
}
map_panel <- function(r, pal, lim, title, legtitle, pts = NULL, pts_col = "black", cex_title = 0.8) {
  r <- clamp(r, lim[1], lim[2], values = TRUE)                        # extremes take the end colours
  plot(r, col = pal(100), range = lim, type = "continuous", axes = FALSE, box = FALSE,
       ext = E_MAP, mar = c(1.4, 2.6, 2.2, 4.4), colNA = NA,
       plg = list(title = legtitle, title.cex = 0.8, cex = 0.72), main = "")
  plot(excluded, col = "grey88", legend = FALSE, add = TRUE, axes = FALSE)
  if (!is.null(pts)) points(pts, pch = 16, cex = 0.35, col = pts_col)
  add_furniture()
  mtext(title, side = 3, adj = 0, line = 0.9, cex = cex_title, font = 2)
}
sym_lim <- function(v, q = 0.98) { m <- signif(quantile(abs(v), q, na.rm = TRUE), 2); c(-m, m) }

# =========================================================================
# FIGURE 1 – study area
# =========================================================================
cells <- unique(cy[, .(cell_id, x, y)])
# Iceland outline (shapefile or GADM) -> clip the elevation raster to it
isl <- if (!is.null(ICELAND_SHP)) vect(ICELAND_SHP) else {
  g <- if (requireNamespace("geodata", quietly = TRUE))
    tryCatch(geodata::gadm("ISL", level = 0, path = "data"), error = function(e) NULL) else NULL
  if (is.null(g)) {                     # no geodata package, or the download failed (returns NULL)
    cat("!! No Iceland outline (geodata missing or GADM download failed): Figure 1 uses the",
        "DEM's land area instead. Install geodata or set ICELAND_SHP for a proper outline.\n")
    as.polygons(land, dissolve = TRUE)
  } else g
}
isl <- aggregate(project(isl, crs_r))
fig_dem <- file.path(dirname(DEM_FIG), sprintf("dem_fig1_%dm.tif", FIG1_RES_M))
if (!file.exists(fig_dem) && file.exists(DEM_FIG)) {          # cached after the first run
  d50 <- rast(DEM_FIG)[[1]]
  aggregate(d50, max(1, round(FIG1_RES_M / res(d50)[1])), mean, na.rm = TRUE, filename = fig_dem)
}
elev <- if (file.exists(fig_dem)) rast(fig_dem) else dem
elev <- clamp(mask(crop(elev, isl, snap = "out"), isl), lower = 0, values = TRUE)

open_png("Fig1_study_area.png", 118)
eb <- c(0, 100, 200, 400, 600, 800, 1000, 1300, 1600, 2200)
nb <- length(eb) - 1
plot(elev, col = hcl.colors(nb + 2, "Grays", rev = TRUE)[1:nb],    # light -> dark grey, no black
     breaks = eb, axes = FALSE, box = FALSE, ext = E_MAP, mar = c(1.4, 3.6, 0.8, 9),
     plg = list(title = "Elevation (m)", title.cex = 0.8, cex = 0.75))
points(cells$x, cells$y, pch = 16, cex = 0.18, col = "#9b1c1c")
add_furniture(cst = isl)
e <- as.vector(E_MAP)
legend(e[2] + 0.02 * (e[2] - e[1]), e[3] + 0.30 * (e[4] - e[3]), xjust = 0, yjust = 1, bty = "n",
       cex = 0.75, xpd = TRUE, legend = sprintf("Sampled cells\n(n = %d)", nrow(cells)),
       pch = 16, col = "#9b1c1c", pt.cex = 0.7)
done("Fig1_study_area.png")

# =========================================================================
# FIGURE 2 – data coverage
# =========================================================================
sh <- intersect(c("share_L5", "share_L7", "share_OLI"), names(cy))
if (length(sh) == 3 && "n_obs" %in% names(cy)) {
  cov <- cy[, .(cells = .N, L5 = mean(n_obs * share_L5), L7 = mean(n_obs * share_L7),
                OLI = mean(n_obs * share_OLI), all = mean(n_obs)), by = year][order(year)]
  open_png("Fig2_data_coverage.png", 80)
  layout(matrix(1:2, 1), widths = c(2.2, 1))
  par(mar = c(3.2, 3.6, 1.4, 0.6))
  M <- t(as.matrix(cov[, .(L5, L7, OLI)]))
  bp <- barplot(M, col = c("#c08a4a", "#7a9cc6", "#2e7d3b"), border = NA, space = 0.15,
                names.arg = rep("", ncol(M)), ylab = "Clear observations per cell-year", las = 1)
  i5 <- which(cov$year %% 5 == 0); axis(1, at = bp[i5], labels = cov$year[i5], tick = FALSE, line = -0.6)
  legend("topleft", bty = "n", cex = 0.8, fill = c("#c08a4a", "#7a9cc6", "#2e7d3b"), border = NA,
         legend = c("Landsat 5 TM", "Landsat 7 ETM+", "Landsat 8-9 OLI"))
  mtext("(a)", side = 3, adj = 0, line = 0.2, font = 2, cex = 0.8)
  par(mar = c(3.2, 4.4, 1.4, 0.8), mgp = c(3.1, 0.55, 0))
  plot(cov$year, cov$cells, type = "h", lwd = 1.6, col = "grey50", ylim = c(0, max(cov$cells) * 1.05),
       xlab = "", ylab = "Cells with an annual value", bty = "n")
  mtext("(b)", side = 3, adj = 0, line = 0.2, font = 2, cex = 0.8)
  done("Fig2_data_coverage.png")
} else cov <- NULL

# =========================================================================
# FIGURE 3 – model schematic (illustrative series, not data)
# =========================================================================
set.seed(3); yrs <- 1990:2025; tt <- (yrs - 2007.5) / 10
lev <- 0.42
comp <- list(
  "Lasting trend (national, regional, local, cell)" = 0.014 * tt + 0.004 * sin((yrs - 1990) / 6),
  "Temperature effect  \u03b2 T\u2032"               = 0.008 * (0.25 * tt + rnorm(length(yrs), 0, 0.8)),
  "Year-to-year weather  w(s, y)"                  = as.numeric(arima.sim(list(ar = 0.4), length(yrs), sd = 0.018)),
  "Sensor offsets"                                 = ifelse(yrs < 2000, -0.007, ifelse(yrs >= 2013, 0.008, 0)),
  "Observation noise"                              = rnorm(length(yrs), 0, 0.008))
tot <- lev + Reduce(`+`, comp)
open_png("Fig3_model_schematic.png", 120)
layout(matrix(c(1:6, rep(7, 6)), 6), widths = c(1, 1.15), heights = c(1.15, 1, 1, 1, 1, 1))
cols <- c(COL_COND, "#c0392b", COL_FULL, "#7a9cc6", "grey55")
# persistent level: constant in time, different between places
par(mar = c(0.3, 2.6, 1.4, 0.6))
others <- c(0.18, 0.31, 0.55)
plot(range(yrs), c(0.1, 0.62), type = "n", axes = FALSE, xlab = "", ylab = "")
for (o in others) lines(range(yrs), c(o, o), col = "grey75", lwd = 1, lty = 2)
lines(range(yrs), c(lev, lev), col = "grey20", lwd = 1.6)
axis(2, at = c(0.2, 0.4, 0.6), cex.axis = 0.75, lwd = 0.5, tcl = -0.15, mgp = c(1, 0.3, 0))
text(min(yrs), lev + 0.025, "this cell", adj = c(0, 0), cex = 0.7)
text(min(yrs), others[1] + 0.025, "other cells", adj = c(0, 0), cex = 0.7, col = "grey50")
mtext("Persistent level  u(s): constant in time, differs between places", side = 3, adj = 0, line = 0.15, cex = 0.62)
# time-varying components on one common scale (NDVI)
yl <- c(-0.05, 0.05)
for (i in seq_along(comp)) {
  par(mar = c(0.3, 2.6, 1.3, 0.6))
  plot(yrs, comp[[i]], type = if (i == 5) "p" else "l", pch = 16, cex = 0.4, lwd = 1.4, col = cols[i],
       axes = FALSE, xlab = "", ylab = "", ylim = yl)
  abline(h = 0, col = "grey85", lwd = 0.6)
  axis(2, at = c(-0.04, 0, 0.04), cex.axis = 0.75, lwd = 0.5, tcl = -0.15, mgp = c(1, 0.3, 0))
  mtext(paste("+", names(comp)[i]), side = 3, adj = 0, line = 0.1, cex = 0.62)
}
par(mar = c(3, 3.6, 2.2, 0.8))
plot(yrs, tot, type = "n", xlab = "Year", ylab = "", bty = "n"); ylab_m("NDVI", 2.6)
lines(yrs, lev + comp[[1]], col = COL_COND, lwd = 2)
lines(yrs, tot - comp[[5]], col = COL_FULL, lwd = 1.2)
points(yrs, tot, pch = 21, bg = "white", cex = 0.7, col = "grey25")
legend("topleft", bty = "n", cex = 0.75, lwd = c(NA, 1.2, 2), pch = c(21, NA, NA), pt.bg = "white",
       col = c("grey25", COL_FULL, COL_COND),
       legend = c("Annual NDVI (sum of all parts)", "Full model (expected NDVI)", "Lasting condition (level + trend)"))
mtext("= annual NDVI of one cell (illustrative values)", side = 3, adj = 0, line = 0.6, cex = 0.65)
done("Fig3_model_schematic.png")

# =========================================================================
# FIGURE 4 – national curves (from 08)
# =========================================================================
nc <- fread(file.path(MODEL_DIR, "paper", "national_curves.csv"))
open_png("Fig4_national_curves.png", 95)
par(mar = c(3.4, 4.4, 0.8, 0.8), mgp = c(2.2, 0.55, 0))
yl <- range(c(nc$dep, nc$dep_lo, nc$dep_hi), na.rm = TRUE)
plot(range(nc$year), yl, type = "n", xlab = "Year", ylab = "", bty = "n"); ylab_m("NDVI relative to 1990-2025 mean", 3.1)
abline(h = 0, col = "grey75", lwd = 0.6)
rect(1989.5, yl[1] - 1, 1994.5, yl[2] + 1, col = "#00000009", border = NA)
for (s in c("condition", "nonclimate")) { d <- nc[series == s]
  polygon(c(d$year, rev(d$year)), c(d$dep_lo, rev(d$dep_hi)),
          col = adjustcolor(if (s == "condition") COL_COND else COL_NCL, 0.18), border = NA) }
d <- nc[series == "full"];  lines(d$year, d$dep, col = COL_FULL, lwd = 1.1)
d <- nc[series == "tcorr"]; lines(d$year, d$dep, col = COL_TC, lwd = 1.1)
d <- nc[series == "condition"];  lines(d$year, d$dep, col = COL_COND, lwd = 2)
d <- nc[series == "nonclimate"]; lines(d$year, d$dep, col = COL_NCL, lwd = 2)
d <- nc[series == "raw observed"]; points(d$year, d$dep, pch = 21, bg = "white", col = COL_RAW, cex = 0.65)
legend("bottomright", bty = "n", cex = 0.75, ncol = 2,
       legend = c("Raw observed mean", "Full model (incl. weather)", "Temperature-corrected",
                  "Lasting condition", "Lasting condition without temperature effect"),
       pch = c(21, NA, NA, NA, NA), pt.bg = "white", lwd = c(NA, 1.1, 1.1, 2, 2),
       col = c(COL_RAW, COL_FULL, COL_TC, COL_COND, COL_NCL))
done("Fig4_national_curves.png")

# =========================================================================
# FIGURE 5 – trend maps
# =========================================================================
tc <- rast(file.path(MODEL_DIR, "trend_components_1km.tif"))
tm <- rast(file.path(MODEL_DIR, "trend_map_1km.tif"))
fix <- function(r) { if (!compareGeom(r, tmpl, stopOnError = FALSE)) r <- resample(r, tmpl, "near"); r }
r_tot <- fix(tc[["trend_total"]]); r_clim <- fix(tc[["trend_climate"]])
r_ncl <- fix(tc[["trend_nonclimate"]]); r_pg <- fix(tm[["prob_greening"]])
brw <- NULL
f_rvm <- file.path(MODEL_DIR, "raw_vs_model", "raw_vs_model_cells.csv")
if (file.exists(f_rvm)) {
  rv <- fread(f_rvm)
  brw <- rv[p_pos <= 0.05]
  if (nrow(brw)) {
    ll <- unique(cy[, .(cell_id, lon, lat)])
    brw <- merge(brw, ll, by = "cell_id", all.x = TRUE)
    fwrite(brw[order(lat), .(cell_id, lon, lat, elev_m, model, model_lo, model_hi, raw_sen)],
           file.path(OUT, "browning_cells.csv"))
  }
}
l_main <- sym_lim(c(values(r_tot), values(r_ncl)))
l_clim <- c(0, signif(quantile(values(r_clim), 0.995, na.rm = TRUE), 2))
open_png("Fig5_trend_maps.png", 128)
par(mfrow = c(2, 2))
map_panel(r_tot, PAL_DIV, l_main, "(a) Total lasting trend", "NDVI per\ndecade")
map_panel(r_clim, PAL_SEQ, l_clim, "(b) Temperature-driven trend", "NDVI per\ndecade")
map_panel(r_pg, PAL_DIV, c(0, 1), "(c) Probability of lasting greening", "P(trend\n> 0)",
          pts = if (!is.null(brw) && nrow(brw)) cbind(brw$x, brw$y) else NULL)
if (!is.null(brw) && nrow(brw))
  mtext(sprintf("Dots: significant browning (n = %d)", nrow(brw)), side = 3, adj = 0, line = 0.05,
        cex = 0.55, col = "grey25")
# (d) trend components by elevation band (from 08)
f_eb <- file.path(MODEL_DIR, "paper", "trends_by_elevation.csv")
if (file.exists(f_eb)) {
  eb <- fread(f_eb)[quantity %in% c("total", "nonclimate", "climate")]
  bands <- unique(eb$elev_band_m); xb <- seq_along(bands)
  lab <- gsub("\\[|\\)", "", bands); lab <- sub(",Inf", "+", lab); lab <- sub(",", "-", lab)
  par(mar = c(3.4, 4.6, 2.2, 1))
  yl <- c(0, max(eb$hi) * 1.08)
  plot(range(xb) + c(-0.4, 0.4), yl, type = "n", xaxt = "n", xlab = "Elevation (m)", ylab = "", bty = "n")
  ylab_m("Trend (NDVI/decade)", 3.3)
  axis(1, xb, lab, cex.axis = 0.72, gap.axis = 0)
  sty <- list(total = list(off = -0.18, col = "grey25", pch = 19), nonclimate = list(off = 0, col = COL_NCL, pch = 17),
              climate = list(off = 0.18, col = "#2c7fb8", pch = 15))
  for (q in names(sty)) { d <- eb[quantity == q][match(bands, elev_band_m)]; st <- sty[[q]]
    segments(xb + st$off, d$lo, xb + st$off, d$hi, col = st$col, lwd = 1.1)
    points(xb + st$off, d$median, pch = st$pch, col = st$col, cex = 0.9) }
  legend("topright", bty = "n", cex = 0.72, pch = c(19, 17, 15), col = c("grey25", COL_NCL, "#2c7fb8"),
         legend = c("Total lasting trend", "Non-climate trend", "Temperature-driven trend"))
  mtext("(d) Trends by elevation (95% CrI)", side = 3, adj = 0, line = 0.9, cex = 0.8, font = 2)
}
done("Fig5_trend_maps.png")

# supplementary: non-climate trend (nearly identical to the total, see text)
open_png("FigS2_nonclimate_trend.png", 100)
map_panel(r_ncl, PAL_DIV, l_main, "Non-climate trend, 1990-2025", "NDVI per\ndecade")
done("FigS2_nonclimate_trend.png")

# =========================================================================
# FIGURE 6 – temperature sensitivity
# =========================================================================
r_b <- fix(tc[["beta_ndvi_per_degC"]]); r_bs <- fix(tc[["beta_sd"]])
if (!isTRUE(ob$CLIM_SPATIAL)) {
  # No spatial beta field (CLIM_TERMS "elev"): beta varies with elevation only,
  # so a map would just redraw the DEM. Plot beta against elevation instead.
  bt <- data.table(elev = grid$elev_mean, b = r_b[grid$cell][, 1], s = r_bs[grid$cell][, 1])
  bt <- bt[is.finite(b) & is.finite(elev)][order(elev)]
  # plot only the elevation range covered by the sampled cells (above it is extrapolation)
  samp_elev <- grid$elev_mean[match(cellFromXY(tmpl, cbind(cells$x, cells$y)), grid$cell)]
  samp_elev <- samp_elev[is.finite(samp_elev)]
  bt <- bt[elev >= min(samp_elev) & elev <= max(samp_elev)]
  open_png("Fig6_beta_elevation.png", 70, 90)
  par(mar = c(3.4, 4.4, 1, 0.8))
  plot(bt$elev, bt$b, type = "n", bty = "l", xlab = "", ylab = "",
       ylim = range(0, bt$b - 1.96 * bt$s, bt$b + 1.96 * bt$s))
  polygon(c(bt$elev, rev(bt$elev)), c(bt$b - 1.96 * bt$s, rev(bt$b + 1.96 * bt$s)),
          col = adjustcolor(COL_TC, 0.25), border = NA)
  lines(bt$elev, bt$b, lwd = 1.6, col = COL_TC); abline(h = 0, col = "grey60", lty = 2)
  set.seed(1); rug(sample(samp_elev, min(400, length(samp_elev))), col = "grey40", ticksize = 0.025)
  mtext("Mean cell elevation (m)", side = 1, line = 2.2, cex = par("cex"))
  ylab_m("Temperature sensitivity (NDVI per °C)", 3.2)
  done("Fig6_beta_elevation.png")
} else {
bq <- signif(quantile(values(r_b), c(0.005, 0.995), na.rm = TRUE), 2)
neg <- bq[1] < 0
lb <- if (neg) sym_lim(values(r_b), 0.995) else c(0, bq[2])
ls <- c(0, signif(quantile(values(r_bs), 0.995, na.rm = TRUE), 2))
open_png("Fig6_beta_map.png", 64)
par(mfrow = c(1, 2))
map_panel(r_b, if (neg) PAL_DIV else PAL_SEQ, lb, "(a) Temperature sensitivity", "NDVI\nper \u00b0C")
map_panel(r_bs, PAL_SD, ls, "(b) Posterior SD", "NDVI\nper \u00b0C")
done("Fig6_beta_map.png")
}

# =========================================================================
# FIGURE 7 – raw vs model (from 09)
# =========================================================================
f_ps <- file.path(MODEL_DIR, "raw_vs_model", "period_sensitivity.csv")
if (file.exists(f_rvm) && file.exists(f_ps)) {
  ps <- fread(f_ps)
  open_png("Fig7_raw_vs_model.png", 140)
  par(mfrow = c(2, 2), mar = c(3.4, 4.7, 1.6, 0.8), mgp = c(2.2, 0.55, 0))
  lim <- quantile(c(rv$raw_sen, rv$model), c(0.003, 0.997))
  plot(rv$model, rv$raw_sen, pch = 16, cex = 0.25, col = adjustcolor(COL_RAW, 0.35), xlim = lim, ylim = lim,
       xlab = "Model lasting trend (NDVI/decade)", ylab = "", bty = "n"); ylab_m("Raw Theil-Sen trend (NDVI/decade)")
  abline(0, 1, col = "grey20", lwd = 0.8); abline(h = 0, v = 0, col = "grey88", lwd = 0.6)
  mtext(sprintf("(a) Cell trends, 1990-2025 (r = %.2f)", cor(rv$raw_sen, rv$model)), side = 3, adj = 0,
        line = 0.2, font = 2, cex = 0.8)
  lp <- function(sub, xv, xlab, title) {
    yl <- range(c(sub$raw_mean, sub$model_nat_lo, sub$model_nat_hi))
    plot(sub[[xv]], sub$raw_mean, type = "n", ylim = yl, xlab = xlab, ylab = "", bty = "n"); ylab_m("National trend (NDVI/decade)")
    polygon(c(sub[[xv]], rev(sub[[xv]])), c(sub$model_nat_lo, rev(sub$model_nat_hi)), col = adjustcolor(COL_COND, 0.18), border = NA)
    lines(sub[[xv]], sub$model_nat, col = COL_COND, lwd = 2); points(sub[[xv]], sub$model_nat, pch = 19, col = COL_COND, cex = 0.7)
    lines(sub[[xv]], sub$raw_mean, col = COL_RAW, lwd = 2); points(sub[[xv]], sub$raw_mean, pch = 21, bg = "white", col = COL_RAW, cex = 0.7)
    mtext(title, side = 3, adj = 0, line = 0.2, font = 2, cex = 0.8)
  }
  lp(ps[end == max(end)], "start", "Start year", sprintf("(b) Trend to %d by start year", max(ps$end)))
  legend("bottomleft", bty = "n", cex = 0.72, lwd = 2, pch = c(21, 19), pt.bg = "white", col = c(COL_RAW, COL_COND),
         legend = c("Raw (mean of cell Theil-Sen slopes)", "Model lasting condition (95% CrI)"))
  lp(ps[start == min(start)], "end", "End year", sprintf("(c) Trend from %d by end year", min(ps$start)))
  yl <- c(0, max(c(ps$raw_green, ps$mod_green)) * 1.05)
  plot(range(ps$start), yl, type = "n", xlab = "Start year", ylab = "", yaxt = "n", bty = "n")
  ylab_m("Cells with significant greening")
  axis(2, pretty(yl), paste0(100 * pretty(yl), "%"))
  for (e in sort(unique(ps$end))) { s <- ps[end == e]; last <- e == max(ps$end)
    lines(s$start, s$raw_green, col = adjustcolor(COL_RAW, if (last) 1 else 0.4), lwd = if (last) 2 else 0.8)
    lines(s$start, s$mod_green, col = adjustcolor(COL_COND, if (last) 1 else 0.4), lwd = if (last) 2 else 0.8) }
  legend("bottomleft", bty = "n", cex = 0.72, lwd = c(2, 2, 0.8), col = c(COL_RAW, COL_COND, "grey60"),
         legend = c("Raw (Mann-Kendall p < 0.05)", "Model (P > 0.95)",
                    sprintf("Thin lines: end years %d-%d", min(ps$end), max(ps$end) - 1)))
  mtext("(d) Share of cells classed as greening", side = 3, adj = 0, line = 0.2, font = 2, cex = 0.8)
  done("Fig7_raw_vs_model.png")
}

# =========================================================================
# FIGURE S3 – SPDE meshes: coarse (preview) and fine (final) runs
#   top row: mesh for the level and trend fields (u, v, vl); bottom row: mesh for
#   the year-to-year weather field (w). Mesh coordinates are in km.
# =========================================================================
draw_mesh <- function(m, title) {
  if (is.null(m)) return(invisible())
  xy <- m$loc[, 1:2] * 1000; tv <- m$graph$tv
  ed <- unique(t(apply(rbind(tv[, 1:2], tv[, 2:3], tv[, c(3, 1)]), 1, sort)))
  plot(land, col = "grey88", legend = FALSE, axes = FALSE, box = FALSE, ext = E_MAP,
       mar = c(0.6, 0.6, 1.8, 0.6))
  e <- as.vector(E_MAP)
  clip(e[1], e[2], e[3], e[4])                         # mesh only inside the map frame
  segments(xy[ed[, 1], 1], xy[ed[, 1], 2], xy[ed[, 2], 1], xy[ed[, 2], 2], col = "#2c5f8a", lwd = 0.25)
  lines(coast, col = "grey25", lwd = 0.4)
  do.call(clip, as.list(par("usr")))
  text(e[1], e[4], sprintf("%s (%s nodes)", title, format(m$n, big.mark = ",")), adj = c(0, -0.6),
       cex = 0.95, font = 2, xpd = TRUE)
}
runs <- list(fine = ob)
if (!is.null(MESH_COARSE_DIR) && file.exists(file.path(MESH_COARSE_DIR, "inla_objects.rds")))
  runs <- c(list(coarse = readRDS(file.path(MESH_COARSE_DIR, "inla_objects.rds"))), runs)
lab <- c(coarse = "Coarse", fine = "Fine")
open_png("FigS3_meshes.png", if (length(runs) == 2) 128 else 64)
par(mfcol = c(2, length(runs)))
k <- 0
for (r in names(runs)) {
  k <- k + 1
  draw_mesh(runs[[r]]$mesh_f, sprintf("(%s) %s: level and trend fields", letters[2 * k - 1], lab[[r]]))
  draw_mesh(runs[[r]]$mesh_c, sprintf("(%s) %s: weather field", letters[2 * k], lab[[r]]))
}
done("FigS3_meshes.png")

# =========================================================================
# NUMBERS FOR THE MANUSCRIPT
# =========================================================================
sink(file.path(OUT, "figure_numbers.txt"), split = TRUE)
cat("Numbers for the manuscript (from", CY_CSV, ")\n\n")
if (!is.null(cov)) {
  cat(sprintf("Clear observations per cell-year: 1990-1999 mean %.1f | 2021-2025 mean %.1f | all years %.1f\n",
              cov[year <= 1999, mean(all)], cov[year >= 2021, mean(all)], mean(cy$n_obs)))
  cat(sprintf("Cells with an annual value per year: %d-%d (lowest in %s)\n", min(cov$cells), max(cov$cells),
              paste(cov[cells == min(cells), year], collapse = ", ")))
}
if (!is.null(brw) && nrow(brw)) {
  cat(sprintf("\nCells with significant lasting browning (model P(>0) <= 0.05): %d\n", nrow(brw)))
  cat(sprintf("  elevation median %.0f m (range %.0f-%.0f); latitude %.2f-%.2f; longitude %.2f-%.2f\n",
              median(brw$elev_m), min(brw$elev_m), max(brw$elev_m), min(brw$lat, na.rm = TRUE),
              max(brw$lat, na.rm = TRUE), min(brw$lon, na.rm = TRUE), max(brw$lon, na.rm = TRUE)))
  cat("  full list (with coordinates to check against imagery):", file.path(OUT, "browning_cells.csv"), "\n")
}
sink()
cat("\nAll figures in", normalizePath(OUT), "\n")
