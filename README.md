# Separating weather from persistent greening in Iceland, 1990–2025

R code for:

> [Author(s)]. [Year]. Separating weather from persistent greening: a Bayesian space-time analysis of 36 years of Landsat NDVI in Iceland. *International Journal of Remote Sensing*. [DOI]

The scripts turn Landsat NDVI and ERA5-Land climate data extracted for 5,000 random 1 km cells into a Bayesian space-time model (R-INLA, SPDE). The model separates lasting vegetation change from year-to-year weather and from differences between Landsat sensors. The scripts also produce every figure, table and number in the paper.

The input data are archived on Zenodo: **[Zenodo DOI]**.

## Scripts

Run them in this order. `00_run_all.R` runs them all.

| Script | What it does |
|---|---|
| `00_run_all.R` | Runs the whole analysis, in order, into `published_version/` |
| `01_clean_calibrate_annual.R` | Screens the Landsat cell-scene values and calibrates Landsat 5, 8 and 9 to Landsat 7 (GAMs). Fits a seasonal curve per cell to give one NDVI value per cell and year (at 13 August) with its standard error |
| `02_prepare_climate.R` | ERA5-Land summer climate per cell and year, as anomalies from each cell's 1990–2025 mean |
| `03_INLA_climate.R` | The space-time model in R-INLA: terrain, trends, spatial fields, year-to-year weather field, sensor offsets and summer temperature. Also writes the 1 km maps and the holdout validation |
| `04_climate_screening.R` | Correlates each climate variable with the weather component of a model without climate, to choose the climate covariate |
| `05_paper_numbers.R` | Trend components, credible intervals, national curves and the early-1990s test |
| `06_raw_vs_model_trends.R` | Per-cell Theil–Sen trends of the raw data compared with the model, across 36 start/end periods |
| `07_publication_figures.R` | Figures 1–7 and S1–S3 |
| `08_animate_ndvi.R` | Animations S1–S3 (annual 1 km maps, 1990–2025) |
| `09_window_refits.R` | Robustness check: compares the model refitted without 1990–1995 or without 2021–2025 with the full-record fit and the raw trends (Figure S4) |

`03_INLA_climate.R` is run seven times by `00_run_all.R`:

1. Without climate, on a coarse mesh (for step 4).
2. With climate on the coarse mesh.
3. On the fine mesh with the fast approximation.
4. On the fine mesh with the full approximation (the results in the paper).
5. With 10% of cells withheld, for validation.
6. On the fine mesh (fast approximation) without 1990–1995, and without 2021–2025 (for step 9).

Each fit starts from the previous fit's hyperparameters.

## Data

Download the Zenodo archive and put its files in a folder `data/` next to the scripts:

```
data/
  iceland_cells_1km.csv            sampled 1 km cells (id, ISN93 x/y, lon/lat, land fraction)
  iceland_lsat_1km_*.csv           Landsat C2 L2 cell-scene means (Earth Engine export)
  era5land_climate_*.csv           ERA5-Land summer climate per cell and year (Earth Engine export)
  projected_DEM_50m.tif            50 m DEM, ISN93 / EPSG:3057  [DEM source]
  GrazingLands/...                 optional: grazing areas, outlined in the animations
```

- `data/dem_1km.tif` and a 250 m copy of the DEM for Figure 1 are made on the first run.
- The outline of Iceland for Figure 1 is downloaded from GADM by the `geodata` package. To use your own outline, set `ICELAND_SHP` in `07_publication_figures.R`.
- The Earth Engine extraction scripts are [in the Zenodo archive / location].

## Running

1. Open `iceland-ndvi-greening.Rproj` in RStudio, or `setwd()` to this folder.
2. Install the packages (below).
3. Run:

```r
source("00_run_all.R")
```

Outputs go to `published_version/`. Everything used in the manuscript is copied to `published_version/paper/`:

- `figures/` – figures
- `tables/` – tables and numbers
- `data/` – 1 km trend maps (GeoTIFF) and the cell-year NDVI table
- `animations/` – Animations S1–S3
- `session_info.txt` – R and package versions

**Restarting.** The run can be stopped and restarted. Finished steps are skipped. To rerun a step, add its label to `REDO`.

**Pausing.** Set `STOP_AFTER <- "screening"` to stop after the climate screening.

**Choice of climate variable.** If the screening picks a variable other than June–August temperature, the run pauses so you can set `CLIM_VAR`.

**Run time.** About 2–3 days on a 16-core workstation with 64 GB RAM, mostly the three fine-mesh fits. Each step's time is logged in `published_version/_run/run_log.txt`.

## Requirements

- R ≥ 4.3
- CRAN packages: `data.table`, `terra`, `mgcv`, `ggplot2`, `Matrix`, `fmesher`, `sn`, `magick`, `geodata` (`splines` is part of base R)
- R-INLA (version 25.10.19 was used):

```r
install.packages(c("data.table", "terra", "mgcv", "ggplot2", "Matrix", "fmesher", "sn", "magick", "geodata"))
install.packages("INLA", repos = c(getOption("repos"), INLA = "https://inla.r-inla-download.org/R/stable"),
                 dep = TRUE)
```

## Citation and licence

If you use this code, please cite the paper above. [Licence, e.g. MIT]
