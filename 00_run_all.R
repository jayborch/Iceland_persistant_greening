###########################################################################
# 00 - Run the whole analysis, in order, into one folder: published_version/
#
# Open the RStudio project (or setwd() to this folder), put the data in data/
# (see README.md) and run:
#   source("00_run_all.R")
#
# Each step runs one numbered script. The scripts are not edited: each is copied
# to published_version/_run/, its settings lines (e.g. OUT_DIR <- ...) are set to
# the values below, and the copy is sourced in a clean environment. If a setting
# line can't be found the run stops.
#
# Restartable: finished steps leave a marker in published_version/_run/ and are
# skipped when you source this again (add a step's label to REDO to rerun it).
#
#   step  script                          output folder
#   1     01_clean_calibrate_annual.R     01_calibration        annual NDVI per cell-year
#   2     02_prepare_climate.R            02_climate            ERA5-Land anomalies
#   3     03_INLA_climate.R (no climate)  03_noclimate_coarse   weather field only, coarse mesh
#   4     04_climate_screening.R          04_climate_screening  which climate variable to use
#   3     03_INLA_climate.R               05_model_coarse       climate model, coarse mesh
#   3     03_INLA_climate.R               06_model_fine         fine mesh, fast approximation
#   3     03_INLA_climate.R               07_model_final        fine mesh, full approximation (the paper)
#   5-8   05_paper_numbers.R, 06_raw_vs_model_trends.R,
#         07_publication_figures.R, 08_animate_ndvi.R   -> inside 07_model_final/
#   3     03_INLA_climate.R (validation)  07_model_final/validate_cells   10% of cells withheld
#   3,6,9 refits without 1990-95 / 2021-25  06_model_fine/sens_*, window_refits   (Figure S4)
#         collected copies of everything in the manuscript -> paper/
###########################################################################

# ------------------------------ SETTINGS ---------------------------------
PUB        <- "published_version"
DATA_DIR   <- "data"
OLD_WARM   <- ""               # optional: folder of an earlier fit, used only for starting values
N_SAMPLES  <- 500              # posterior samples everywhere (seed 2026)
CLIM_VAR   <- "t_jja_anom"     # run pauses after screening if another variable wins
CLIM_TERMS <- "elev"           # beta = b_T + b_Te x elevation (no spatial beta field)
RUN_VALIDATION   <- TRUE       # holdout validation (Table 4)
RUN_ANIMATIONS   <- TRUE       # Animations S1-S3 (needs the magick package)
RUN_WINDOW_REFITS <- TRUE      # refit (fine mesh, fast) without 1990-95 and without 2021-25 (Figure S4)
VALIDATION_LEVEL <- "standard" # mesh for the holdout fit: "preview" (~2-3 h) or "standard"
THREADS    <- "16:1"           # INLA threads for every model step (number of cores)
TEST_MODE  <- FALSE            # TRUE: quick check of the whole chain on TEST_CELLS cells, coarse
TEST_CELLS <- 300              #   mesh for every fit, 50 samples -> published_version_test/
STOP_AFTER <- NULL             # e.g. "screening" to stop and look before the climate fits
REDO       <- character()      # labels to rerun, e.g. "figures"

SCRIPTS <- c(calibration = "01_clean_calibrate_annual.R",
             climate     = "02_prepare_climate.R",
             model       = "03_INLA_climate.R",
             screening   = "04_climate_screening.R",
             numbers     = "05_paper_numbers.R",
             raw_model   = "06_raw_vs_model_trends.R",
             figures     = "07_publication_figures.R",
             animations  = "08_animate_ndvi.R",
             windows     = "09_window_refits.R")
miss <- SCRIPTS[!file.exists(SCRIPTS)]
if (length(miss)) stop("Not found in ", getwd(), ": ", paste(miss, collapse = ", "))

if (TEST_MODE) { PUB <- paste0(PUB, "_test"); N_SAMPLES <- 50 }
lv <- function(level) if (TEST_MODE) "preview" else level      # test: coarse mesh everywhere

# ------------------------------ FOLDERS ----------------------------------
D <- list(cal    = file.path(PUB, "01_calibration"),
          clim   = file.path(PUB, "02_climate"),
          nocl   = file.path(PUB, "03_noclimate_coarse"),
          scr    = file.path(PUB, "04_climate_screening"),
          coarse = file.path(PUB, "05_model_coarse"),
          fine   = file.path(PUB, "06_model_fine"),
          final  = file.path(PUB, "07_model_final"),
          paper  = file.path(PUB, "paper"),
          run    = file.path(PUB, "_run"))
for (d in D) dir.create(d, showWarnings = FALSE, recursive = TRUE)
CY   <- file.path(D$cal, "cell_year_ndvi.csv")
CAL  <- file.path(D$cal, "calibration_offset_priors.csv")
CLIM <- file.path(D$clim, "cell_year_climate.csv")
LOG  <- file.path(D$run, "run_log.txt")

# ------------------------------ HELPER -----------------------------------
# set : each NAME's first "NAME <- ..." (or 'if (!exists("NAME")) NAME <- ...') line
#       becomes NAME <- value
# subs: exact text replacements c(old = new); each must be found
run_step <- function(label, script, set = list(), subs = character()) {
  marker <- file.path(D$run, paste0("done_", label))
  if (file.exists(marker) && !label %in% REDO) {
    cat("== skip", label, "(finished", readLines(marker)[1], ")\n"); return(invisible())
  }
  x <- readLines(script, warn = FALSE, encoding = "UTF-8")
  for (nm in names(set)) {
    pat <- paste0("^(if \\(!exists\\(\"", nm, "\"\\)\\) )?", nm, "\\s*<-")
    i <- grep(pat, x)[1]
    if (is.na(i)) stop(script, ": no line starting '", nm, " <-'")
    x[i] <- paste(nm, "<-", paste(deparse(set[[nm]]), collapse = " "))
  }
  for (old in names(subs)) {
    if (!any(grepl(old, x, fixed = TRUE))) stop(script, ": text not found: ", old)
    x <- gsub(old, subs[[old]], x, fixed = TRUE)
  }
  tmp <- file.path(D$run, paste0(label, "__", basename(script)))
  writeLines(x, tmp, useBytes = TRUE)
  cat("\n==================== ", label, " (", basename(script), ") ====================\n", sep = "")
  t0 <- Sys.time()
  e <- new.env(parent = globalenv())
  set.seed(2026)
  # parse the whole script first (UTF-8; a parse error stops here instead of part of the
  # script running), then evaluate it expression by expression in the clean environment
  exprs <- parse(text = x, keep.source = FALSE)
  for (ex in exprs) eval(ex, envir = e)
  while (sink.number() > 0) sink()
  grDevices::graphics.off()
  mins <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
  writeLines(c(format(Sys.time()), paste(mins, "min")), marker)
  cat(sprintf("%s  %-22s %8.1f min\n", format(Sys.time(), "%Y-%m-%d %H:%M"), label, mins),
      file = LOG, append = TRUE)
  rm(e); gc(verbose = FALSE)
  invisible()
}
stop_here <- function(label) if (identical(STOP_AFTER, label)) {
  cat("\nStopped after '", label, "' (STOP_AFTER). Set STOP_AFTER <- NULL and source again.\n", sep = "")
  invokeRestart("abort")
}

# settings for every model fit
fit_set <- function(out, level, warm, climate = TRUE)
  list(CY_CSV = CY, OUT_DIR = out, WARM_FROM = warm, RUN_LEVEL = lv(level),
       NUM_THREADS = THREADS, SUBSAMPLE_CELLS = if (TEST_MODE) TEST_CELLS else NULL,
       OPT_TOLERANCE = if (TEST_MODE) 0.05 else 0.001,       # test: stop the search early
       N_SAMPLES = N_SAMPLES, CALIB_PRIOR_CSV = CAL, CLIMATE = climate,
       CLIMATE_CSV = CLIM, CLIM_VAR = CLIM_VAR, CLIM_TERMS = CLIM_TERMS,
       VALIDATE = FALSE, SENS_RUN = NULL)
SEEDED <- c("smp <- inla.posterior.sample(N_SAMPLES, fit)" =
            "smp <- inla.posterior.sample(N_SAMPLES, fit, seed = 2026L)")

# =========================================================================
# 1-2. Calibration and annual NDVI; ERA5-Land anomalies
# =========================================================================
run_step("calibration", SCRIPTS[["calibration"]],
         set = c(list(DATA_DIR = DATA_DIR, OUT_DIR = D$cal), if (TEST_MODE) list(CAL_BOOT = 3)))
run_step("climate", SCRIPTS[["climate"]],
         set = list(CLIM_DIR = DATA_DIR, CY_CSV = CY, OUT_DIR = D$clim))

# =========================================================================
# 3-4. No-climate model (coarse) and climate screening
# =========================================================================
run_step("noclimate_coarse", SCRIPTS[["model"]],
         set = fit_set(D$nocl, "preview", OLD_WARM, climate = FALSE), subs = SEEDED)
run_step("screening", SCRIPTS[["screening"]],
         set = list(NOCLIM_DIR = D$nocl, CLIMATE_CSV = CLIM, OUT_DIR = D$scr))
best <- read.csv(file.path(D$scr, "climate_check.csv"))$variable[1]
if (best != CLIM_VAR) {
  cat("\n!! Screening picked", best, "but CLIM_VAR is", CLIM_VAR,
      "- look at", file.path(D$scr, "climate_check.csv"), ", set CLIM_VAR, and source again.\n")
  invokeRestart("abort")
}
stop_here("screening")

# =========================================================================
# 5-7. Climate model: coarse -> fine -> final (each starts from the previous)
# =========================================================================
run_step("model_coarse", SCRIPTS[["model"]], set = fit_set(D$coarse, "preview", D$nocl), subs = SEEDED)
stop_here("model_coarse")
run_step("model_fine", SCRIPTS[["model"]], set = fit_set(D$fine, "standard", D$coarse), subs = SEEDED)
stop_here("model_fine")
run_step("model_final", SCRIPTS[["model"]], set = fit_set(D$final, "final", D$fine), subs = SEEDED)

# =========================================================================
# Results from the final model
# =========================================================================
run_step("paper_numbers", SCRIPTS[["numbers"]],
         set = list(MODEL_DIR = D$final, CY_CSV = CY, N_SAMPLES = N_SAMPLES, THREADS = THREADS))
run_step("raw_vs_model", SCRIPTS[["raw_model"]],
         set = list(MODEL_DIR = D$final, CY_CSV = CY, N_SAMPLES = N_SAMPLES, THREADS = THREADS))
run_step("figures", SCRIPTS[["figures"]],
         set = list(MODEL_DIR = D$final, CY_CSV = CY, MESH_COARSE_DIR = D$coarse))

if (RUN_ANIMATIONS)
  run_step("animations", SCRIPTS[["animations"]], set = list(MODEL_DIR = D$final))

# holdout validation: 10% of cells withheld -> 07_model_final/validate_cells/
if (RUN_VALIDATION) {
  vs <- fit_set(D$final, VALIDATION_LEVEL, D$final)
  vs$VALIDATE <- TRUE; vs$VALIDATE_MODE <- "cells"
  run_step("validate_cells", SCRIPTS[["model"]], set = vs)
}

# =========================================================================
# Does the model trend depend on the years in the record? (fine mesh, fast approximation)
#   step 6 on the full-record fit with the same settings (06_model_fine) for the windows,
#   two refits with years left out (03 SENS_RUN "from1996" / "to2020" -> 06_model_fine/sens_*),
#   step 6 on each, then step 9 compares them. Same mesh and approximation as the validation.
# =========================================================================
if (RUN_WINDOW_REFITS) {
  run_step("raw_vs_model_fine", SCRIPTS[["raw_model"]],
           set = list(MODEL_DIR = D$fine, CY_CSV = CY, N_SAMPLES = N_SAMPLES, THREADS = THREADS,
                      START_YEARS = c(1990, 1996), END_YEARS = c(2020, 2025)))
  WIN <- list(from1996 = c(1996, 2025), to2020 = c(1990, 2020))
  for (nm in names(WIN)) {
    s <- fit_set(D$fine, "standard", D$fine); s$SENS_RUN <- nm
    run_step(paste0("refit_", nm), SCRIPTS[["model"]], set = s)
    run_step(paste0("raw_vs_model_", nm), SCRIPTS[["raw_model"]],
             set = list(MODEL_DIR = file.path(D$fine, paste0("sens_", nm)), CY_CSV = CY,
                        N_SAMPLES = N_SAMPLES, THREADS = THREADS, START_YEARS = WIN[[nm]][1], END_YEARS = WIN[[nm]][2]))
  }
  run_step("window_refits", SCRIPTS[["windows"]],
           set = list(FULL_DIR = D$fine, OUT_DIR = file.path(D$fine, "window_refits")))
}

# =========================================================================
# Collect what the paper uses into published_version/paper/
# =========================================================================
cp <- function(from, to_sub) {
  to <- file.path(D$paper, to_sub); dir.create(to, showWarnings = FALSE, recursive = TRUE)
  ok <- file.exists(from)
  if (any(!ok)) cat("  not found, skipped:", basename(from[!ok]), "\n")
  invisible(file.copy(from[ok], to, overwrite = TRUE))
}
F <- D$final
cp(list.files(file.path(F, "figures"), pattern = "^Fig.*\\.png$", full.names = TRUE), "figures")
# Figure S1 = calibration curves (made by 02)
if (file.exists(file.path(D$cal, "calibration_curves.png")))
  file.copy(file.path(D$cal, "calibration_curves.png"),
            file.path(D$paper, "figures", "FigS1_calibration_curves.png"), overwrite = TRUE)
cp(list.files(F, pattern = "\\.gif$", full.names = TRUE), "animations")
cp(file.path(D$fine, "window_refits", "FigS4_window_refits.png"), "figures")
cp(file.path(D$fine, "window_refits", c("window_refits.csv", "window_refits.txt")), "tables")
cp(c(file.path(D$cal, "iceland_median_by_year.png"),
     file.path(D$scr, "climate_check.png"),
     file.path(F, "elevation_effect.png"),
     file.path(F, "paper", "fig_national_curves.png"),
     file.path(F, "raw_vs_model", "fig_raw_vs_model.png")), "figures_extra")
cp(c(file.path(F, "paper", c("paper_numbers.txt", "paper_numbers.csv", "trends_by_elevation.csv",
                             "national_curves.csv", "early1990s_test.csv")),
     file.path(F, "figures", c("figure_numbers.txt", "browning_cells.csv")),
     file.path(F, c("elevation_effect.csv",
                    "iceland_annual_mean.csv", "iceland_condition_mean.csv",
                    "iceland_nonclimate_mean.csv")),
     file.path(F, "raw_vs_model", c("raw_vs_model_summary.txt", "raw_vs_model_cells.csv",
                                    "period_sensitivity.csv", "cell_period_spread.csv")),
     file.path(F, "validate_cells", c("holdout_validation.csv", "holdout_cell_trends.csv")),
     file.path(D$scr, c("climate_check.csv", "climate_national_series.csv")),
     file.path(D$cal, c("calibration_cv_stats.csv", "calibration_offset_priors.csv",
                        "calibration_uncertainty.csv", "cleaning_log.csv"))), "tables")
# Table 1 / Table S2: fixed effects and hyperparameters, final and coarse mesh
for (m in c("final", "coarse")) for (f in c("inla_fixed_effects", "inla_hyperpar")) {
  src <- file.path(D[[m]], paste0(f, ".csv"))
  if (file.exists(src)) file.copy(src, file.path(D$paper, "tables", paste0(f, "_", m, "_mesh.csv")), overwrite = TRUE)
  else cat("  not found, skipped:", src, "\n")
}
cp(c(file.path(F, c("trend_map_1km.tif", "trend_components_1km.tif",
                    "ndvi_condition_mean_1km.tif", "ndvi_condition_sd_1km.tif")), CY), "data")

# software versions for the Methods (R version, package citations)
pk <- c("INLA", "fmesher", "sn", "data.table", "terra", "mgcv", "splines", "Matrix", "ggplot2", "magick", "geodata")
writeLines(c(R.version.string,
             sapply(pk, function(p) paste(p, tryCatch(as.character(packageVersion(p)), error = function(e) "-"))),
             "", capture.output(sessionInfo())), file.path(D$paper, "session_info.txt"))
file.copy(LOG, D$paper, overwrite = TRUE)
cat("\nAll done. Paper material is in", normalizePath(D$paper), "\n")
