# Real-Time Multi-Stream Water Quality Monitoring

CSB-EWMA monitoring of six selected water-quality variables in Brisbane River buoy data (30,894 source records, August 2023–June 2024). This repository preserves the successive application workflows without conflating their binary definitions.

| Stage | Content |
|---|---|
| [01-initial-analysis](01-initial-analysis/) | Initial poster-era analysis |
| [02-percentile-band-analysis](02-percentile-band-analysis/) | Index to the November 2026 workflow, scripts, data and saved results |
| [03-median-based-dissertation-analysis](03-median-based-dissertation-analysis/) | December median-based workflow: source and output recovery status |
| [04-posthoc-methodology](04-posthoc-methodology/) | December tail-extension script and link to original SEBT study |

The original [02-dissertation-analysis](02-dissertation-analysis/) directory remains at its existing path so that data and output links, working directories and historical references continue to work. It implements the **November percentile-band workflow**, not the later median-based analysis.

## November workflow

Phase I 1st/99th percentile bands define a binary indicator for observations outside the bands. The revised dissolved oxygen saturation computation uses the full Garcia–Gordon (1992) equation with salinity. See the [archived output](02-dissertation-analysis/output/) and the [reproduction script](02-dissertation-analysis/csda_reproduction.R).

Requires R 4.3+, csbewma 1.2.0+, dplyr, tidyr, readr, lubridate, ggplot2. From repository root:
```r
setwd("02-dissertation-analysis")
source("csda_reproduction.R")
```
This runs the existing workflow, including simulations, and writes results to its working directory. The historical saved outputs are available without rerunning it.

## December workflow

The later dissertation describes median-based binary indicators and two-sided attribution. This is a distinct analysis. The corresponding final source and saved output files have not yet been located in the repository; the November results must not be used as a reproduction of this version.

Related: [csbewma package](https://github.com/fmurital/csbewma_R_package), [SEBT post-hoc study](https://github.com/fmurital/Sequential-Exact-Binomial-Tests-SEBT-), [ARL robustness](https://github.com/fmurital/CSB-EWMA-ARL-Robustness-Testing).
