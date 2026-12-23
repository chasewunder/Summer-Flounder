# Summer flounder migration — reproducibility

Download and extract this repository from GitHub. Set the R working directory to the extracted folder containing the two scripts.

## Reproduce the manuscript

```r
install.packages(c("tidyverse", "glmmTMB", "patchwork", "flextable", "officer"))
# Default: cached; no new bootstrap fits
source("02_analysis.R")
```

The script refits the six candidate discrete-time survival GLMMs per migration period, repeats fish-grouped cross-validation and predictive diagnostics, and reuses the archived 2,000-replicate individual-level bootstrap. It exports `results/cached/Figure_7.pdf`, `Figure_8.pdf`, `manuscript_tables.docx`, and numerical results. The archived uncertainty estimates are not independently recomputed in cached mode.

## Optional: reproduce data preparation

```r
install.packages(c("readxl", "suncalc"))
source("01_format_data.R")
```

The five inputs are in `raw_data/`: `det_env.rds`, `env_output.rds`, `sf_tagging_metadata.csv`, `station_lookup.xlsx`, and `20m_bottom_temp_2025.csv`. Prepared inputs are in `data/`. The formatting script preserves existing prepared files if their regenerated values agree numerically, to retain the bootstrap checksums. If they differ, inspect the `_rebuilt.csv` file rather than overwriting the archived input.

## Optional: independently rerun the bootstrap

```r
Sys.setenv(SF_MODE = "full")
source("02_analysis.R")
Sys.unsetenv("SF_MODE")
```

Full mode performs 8,000 attempted bootstrap fits and writes to `results/full/` and `cache_rebuilt/`, leaving the original `cache/` unchanged. The original manifest, bootstrap summaries and four prepared data files are retained byte-for-byte. The compatibility checksum binds this refactored script to that archived manifest; cached mode also checks the refitted coefficients, random-effect SDs and prediction grids. Do not edit the analysis script or data before reproducing archived results.

## Data and interpretation

The emigration risk set contains 61 fish and 5,226 fish-days (June–December 2024); immigration contains 41 fish and 5,342 fish-days (January 1–July 1, 2025). The prediction calendars extend to the respective window endpoints; risk sets stop at each observed event. `presence` indicates an event on its date in fitting data; calendar records retain cumulative event status. `animal_id`, `release_location`, `length_mm`, `date`, `entry_date`, `event_date`, `classification`, and `immigration_inlet` identify individuals, covariates and event history. `photoperiod` is sunrise-to-sunset hours; `bay_temp_mean` and `bottom_temp_20m_c` are degrees Celsius. The latter is specific to the eventual immigration inlet.

The bootstrap resamples fish within tagging locations, with fixed environmental calendars and scaling. P50 is the median predicted environmental condition among events within the prediction window, not a 50% daily hazard. Inference is restricted to confirmed migrants; shared temporal exposure and residual serial dependence are not eliminated by the bootstrap or Holm adjustment. See `provenance/` for upstream processing and the original computational environment.

The condensed scripts and new PDF/Word exports have not yet been executed in R. The original full analysis and cached reproduction were completed before refactoring.
