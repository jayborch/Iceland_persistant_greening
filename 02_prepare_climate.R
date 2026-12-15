###########################################################################
# STEP 2 – ERA5-Land summer climate per sampled cell and year
#
# Inputs : CLIM_DIR/era5land_climate_*.csv  (Earth Engine export, one file per block of years)
#          CY_CSV                            (step 1: list of sampled cells)
# Output : OUT_DIR/cell_year_climate.csv
#            cell_id, year, ERA5-Land values (2 m temperature, degree days, snow-off
#            date, precipitation) and per-cell ANOMALIES
#            <var>_anom = value - the cell's own 1990-2025 mean   (used in the model)
#            <var>_anom_lag1 = previous summer, for the main temperature variables
#
# Anomalies are relative to each cell's own mean, so a constant elevation offset
# between the ERA5-Land pixel and the 1 km cell (e.g. a lapse-rate correction)
# would cancel; no such correction is applied.
# Packages: data.table
###########################################################################

suppressPackageStartupMessages(library(data.table))

# ------------------------------ SETTINGS ---------------------------------
CLIM_DIR  <- "data"                                            # Earth Engine CSV exports
CY_CSV    <- "published_version/01_calibration/cell_year_ndvi.csv"
OUT_DIR   <- "published_version/02_climate"
ID_PROP   <- "cell_id"
YEARS_REF <- 1990:2025                                         # period for the per-cell mean
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ------------------------------ READ -------------------------------------
f <- list.files(CLIM_DIR, pattern = "^era5land_climate_.*\\.csv$", full.names = TRUE)
if (!length(f)) stop("No era5land_climate_*.csv files in ", CLIM_DIR)
cl <- rbindlist(lapply(f, fread), use.names = TRUE, fill = TRUE)
setnames(cl, ID_PROP, "cell_id")
cl <- unique(cl, by = c("cell_id", "year"))
cat("Files read:", paste(basename(f), collapse = ", "), "\n")
cat("Climate rows:", nrow(cl), "| cells:", uniqueN(cl$cell_id), "| years:",
    paste(range(cl$year), collapse = "-"), "\n")
# every year must be present (the export runs in blocks of years; a missing
# block leaves a hole of several years)
miss_y <- setdiff(YEARS_REF, unique(cl$year))
if (length(miss_y))
  stop("Climate missing for years: ", paste(miss_y, collapse = ", "),
       " - put the export covering these years (era5land_climate_<from>_<to>.csv) in ", CLIM_DIR)

cells <- unique(fread(CY_CSV)[, .(cell_id)])
cl <- cl[cell_id %in% cells$cell_id]
miss <- setdiff(cells$cell_id, cl$cell_id)
if (length(miss)) cat("NDVI cells without climate:", length(miss), "\n")

# ------------------------------ ANOMALIES --------------------------------
tvars <- intersect(c("t_jun", "t_jul", "t_aug", "t_jja", "t_jul_aug", "t_30d"), names(cl))
vars  <- intersect(c(tvars, "gdd5", "p_jja_mm", "p_jul_aug_mm", "snow_off_doy"), names(cl))
for (v in vars) {
  mu <- cl[year %in% YEARS_REF, .(m = mean(get(v), na.rm = TRUE)), by = cell_id]
  cl <- merge(cl, mu, by = "cell_id")
  set(cl, j = paste0(v, "_anom"), value = cl[[v]] - cl$m)
  cl[, m := NULL]
}
setorder(cl, cell_id, year)
for (v in intersect(c("t_jja_anom", "t_30d_anom", "gdd5_anom"), names(cl)))
  cl[, (paste0(v, "_lag1")) := data.table::shift(get(v)), by = cell_id]

out <- cl[, c("cell_id", "year", vars, paste0(vars, "_anom"),
              grep("_lag1$", names(cl), value = TRUE)), with = FALSE]
fwrite(out, file.path(OUT_DIR, "cell_year_climate.csv"))

nat <- cl[year %in% YEARS_REF, .(t = mean(t_jja_anom, na.rm = TRUE)), by = year]
cat(sprintf("Iceland-mean summer (June-August) warming, linear: %+.2f °C/decade\n",
            10 * coef(lm(t ~ year, nat))[2]))
cat("Written", file.path(OUT_DIR, "cell_year_climate.csv"), "\n")
