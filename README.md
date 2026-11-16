# Real-Time Multi-Stream Water Quality Monitoring

Monitoring water quality from a continuously logging buoy in the Brisbane River, Australia,
using the CSB-EWMA control chart for multiple binary streams.

The data are 30,894 records from 4 August 2023 to 27 June 2024, covering pH, dissolved oxygen,
turbidity, salinity, specific conductance, temperature, chlorophyll, and water speed and direction.

## Repository layout

```
01-initial-analysis/        first version of the work, used for the JSM and FTC 2026 posters
02-dissertation-analysis/   revised version supporting the dissertation
```

### 01-initial-analysis

The original scripts, kept for reference.

| File | Description |
|---|---|
| `water_quality_monitoring.R` | first end-to-end monitoring script |
| `data_cleaning_and_imputation.R` | first cleaning and imputation pipeline |
| `csb_ewma_detection_summary.csv` | detection summary produced by that script |
| `CSB_EWMA_derivation.pdf` | derivation notes |

### 02-dissertation-analysis

Revised version supporting *CSB-EWMA: An Adaptive Control Chart for Binary Monitoring*
(Chapter 6). The dissolved oxygen saturation step now uses the full Garcia-Gordon (1992)
equation including salinity, which changes the in-control rate for that stream and the
signal times reported in the chapter.

| File | Description |
|---|---|
| `csda_reproduction.R` | full analysis: data checks, stream selection, Phase I/II split, simulation study, monitoring, post hoc identification |
| `chapter6_from_clean_data.R` | shorter script covering the Chapter 6 tables only |
| `data/brisbane_water_quality.csv` | raw sensor export |
| `data/df_imp_checkpoint.csv` | cleaned and imputed data used by both scripts |
| `output/` | tables, figures and the console log from the last run |

## Running it

Requires R 4.3 or later and the `csbewma` package, version 1.2.0 or later.

```r
install.packages(c("csbewma", "dplyr", "tidyr", "readr", "lubridate", "ggplot2"))

setwd("02-dissertation-analysis")   # then the data path below resolves
source("csda_reproduction.R")
```

The script reads the two files in `data/`, writes its tables and figures to the working
directory, and saves the full console output to `csda_reproduction_log.txt`. It takes a few
minutes, mostly in the 2,000-replication simulation study.

## Package

`csbewma` on CRAN: https://cran.r-project.org/package=csbewma
Source: https://github.com/fmurital/csbewma_R_package
