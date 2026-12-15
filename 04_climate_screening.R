###########################################################################
# STEP 4 – Climate screening: which ERA5-Land variable explains the
#          year-to-year (weather) part of NDVI?
#
# Uses the NO-CLIMATE model (step 3 with CLIMATE <- FALSE). That model keeps the
# weather field w but has no temperature term, so all weather-driven NDVI is in w.
#
#   weather(y)  = Iceland-mean full NDVI(y) - Iceland-mean lasting condition(y)
#   for each national climate anomaly x(y) (mean over the sampled cells):
#     r            = cor(weather, x)
#     r_detrended  = cor(weather, resid(lm(x ~ year)))   (year-to-year part only,
#                                                         so shared trends can't inflate r)
# The variable with the highest |r_detrended| goes into the climate model.
#
# Inputs : NOCLIM_DIR/iceland_annual_mean.csv, iceland_condition_mean.csv (step 3)
#          CLIMATE_CSV (step 2, cell_year_climate.csv)
# Outputs: OUT_DIR/climate_check.csv, climate_check.png, climate_national_series.csv
# Packages: data.table
###########################################################################
suppressPackageStartupMessages(library(data.table))

# ------------------------------ SETTINGS ---------------------------------
NOCLIM_DIR  <- "published_version/03_noclimate_coarse"
CLIMATE_CSV <- "published_version/02_climate/cell_year_climate.csv"
OUT_DIR     <- "published_version/04_climate_screening"
YEARS       <- 1990:2025
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ------------------------------ DATA -------------------------------------
wx <- merge(fread(file.path(NOCLIM_DIR, "iceland_annual_mean.csv"))[, .(year, full = mean)],
            fread(file.path(NOCLIM_DIR, "iceland_condition_mean.csv"))[, .(year, cond = mean)],
            by = "year")
wx[, weather := full - cond]

cl   <- fread(CLIMATE_CSV)
vars <- grep("_anom$", names(cl), value = TRUE)
nat  <- cl[year %in% YEARS, lapply(.SD, mean, na.rm = TRUE), by = year, .SDcols = vars][order(year)]
fwrite(nat, file.path(OUT_DIR, "climate_national_series.csv"))

miss <- setdiff(YEARS, nat[!is.na(t_jja_anom)]$year)
if (length(miss)) stop("Climate missing for years: ", paste(miss, collapse = ", "),
                       " - fix the ERA5 export before screening")

chk <- merge(wx, nat, by = "year")
cat("Years in the screening:", nrow(chk), "(", paste(range(chk$year), collapse = "-"), ")\n")

# ------------------------------ CORRELATIONS -----------------------------
res <- rbindlist(lapply(vars, function(v) {
  x <- chk[[v]]; ok <- is.finite(x)
  if (sum(ok) < 10) return(NULL)
  d <- resid(lm(x[ok] ~ chk$year[ok]))
  ct <- cor.test(chk$weather[ok], d)
  data.table(variable = v, n_years = sum(ok),
             r_weather = cor(chk$weather[ok], x[ok]),
             r_weather_detrended = unname(ct$estimate), p_detrended = ct$p.value,
             trend_per_decade = 10 * coef(lm(x[ok] ~ chk$year[ok]))[[2]])
}))
res <- res[order(-abs(r_weather_detrended))]
fwrite(res, file.path(OUT_DIR, "climate_check.csv"))
cat("\nNational climate anomalies vs the no-climate model's weather component:\n")
print(res, digits = 2)
cat("\nBest (detrended):", res$variable[1], "\n")

# ------------------------------ FIGURE -----------------------------------
best <- res$variable[1]
png(file.path(OUT_DIR, "climate_check.png"), 1800, 950, res = 200)
par(mar = c(4.2, 4.6, 2.6, 4.6), las = 1)
plot(chk$year, chk$weather, type = "o", pch = 16, col = "#2e7d3b", bty = "u",
     xlab = "Year", ylab = "NDVI weather component (full - condition)",
     main = sprintf("Iceland-wide NDVI weather component vs %s (r = %.2f; detrended %.2f)",
                    best, res$r_weather[1], res$r_weather_detrended[1]), font.main = 1, cex.main = 0.9)
abline(h = 0, col = "grey80")
par(new = TRUE)
plot(chk$year, chk[[best]], type = "o", pch = 1, col = "#b2182b", axes = FALSE, xlab = "", ylab = "")
axis(4, col = "#b2182b", col.axis = "#b2182b"); mtext(best, side = 4, line = 3.2, col = "#b2182b", las = 0)
dev.off()
cat("Wrote", OUT_DIR, "\n")
