# Summer flounder distance from shore analysis

Workflow for seasonal associations between observed cross-shore distribution and environmental conditions during emigration (June 1–December 31, 2024) and immigration (January 1–July 1, 2025).

## Setup

Use R (reference run: R 4.5.3) and install the following packages once:

```r
install.packages(c("dplyr", "lubridate", "sf", "ncdf4", "data.table",
                   "mgcv", "nlme", "ggplot2", "patchwork"))
```

`sf` and `ncdf4` may require system libraries on Linux. PDF export uses the Cairo graphics device (`capabilities("cairo")`). The reference session information is included for version tracking, not as a dependency lockfile.

## Required inputs

Place `cross_shore_analysis.R` and all input files directly in the same R working directory. 

| File | Purpose |
| --- | --- |
| `det_env.rds` | Original detection and environmental records, migration classifications, tag metadata. |
| `shoreline_2.shp` | Shoreline geometry for distance calculation. |
| `shoreline_2.shx` | Shapefile index. |
| `shoreline_2.dbf` | Shapefile attributes. |
| `shoreline_2.prj` | Shapefile coordinate reference system. |
| `ocean_mask_used.gpkg` | Ocean mask for habitat-side and spatial checks. |
| `roms_ocean_grid.csv` | Doppio grid coordinates. |
| `master_receiver_environment_daily.csv` | Receiver daily bottom temperature and location metadata. |
| `doppio_forecast_daily.csv` | Cached Doppio daily bottom temperature. |
| `salinity_cell_day_cache_summary.csv` | Cached Doppio daily bottom salinity. |
| `thermal_connectivity_model_ready.csv` | Historical cohort and endpoint consistency audit; required by preparation even though not a primary inclusion rule. |

## Run

Start a fresh R session, set the working directory to the flat input folder, and run the single script:

```r
source("cross_shore_analysis.R")
```

The script runs preparation, fitting, diagnostics and figure creation in sequence. Results remain in memory and no output files are written automatically. 
```r
figure_1
figure_2
preview_manuscript_figure(figure_2)
export_manuscript_pdfs()
```
