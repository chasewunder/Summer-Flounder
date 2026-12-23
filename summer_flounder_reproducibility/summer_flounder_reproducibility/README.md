# Summer flounder Emigration / Immigration Analysis

Download and extract this repository from GitHub. Set the R working directory to the extracted folder containing the two scripts.

## Reproduce the manuscript

```r
install.packages(c("tidyverse", "glmmTMB", "patchwork", "flextable", "officer"))
# Default: cached; no new bootstrap fits
source("02_analysis.R")
```

The script refits the six candidate discrete-time survival GLMMs per migration period, repeats fish-grouped cross-validation and predictive diagnostics, and reuses the archived 2,000-replicate individual-level bootstrap. It exports `results/cached/Figure_7.pdf`, `Figure_8.pdf`, `manuscript_tables.docx`, and numerical results. The archived estimates are not recomputed in cached mode.

## Optional: reproduce data preparation

```r
install.packages(c("readxl", "suncalc"))
source("01_format_data.R")
```

The five inputs are in `raw_data/`: `det_env.rds`, `env_output.rds`, `sf_tagging_metadata.csv`, `station_lookup.xlsx`, and `20m_bottom_temp_2025.csv`. Prepared inputs are in `data/`. 
## Optional: independently rerun the bootstrap

```r
Sys.setenv(SF_MODE = "full")
source("02_analysis.R")
Sys.unsetenv("SF_MODE")
```

Full mode performs 8,000 attempted bootstrap fits and writes to `results/full/` and `cache_rebuilt/`, leaving the original `cache/` unchanged.
