###############################################################################
# csda_reproduction.R
#
# Complete, self-contained reproduction script for the CSDA application paper
#   "Exact-Variance EWMA Monitoring of Multiple Binomial Streams"
#   (Brisbane River water-quality application, Paper 2 of the three-paper set)
#
# WHAT THIS SCRIPT DOES
#   Every number, table and figure in the manuscript is produced here, in order,
#   from two input files and nothing else. Running it end to end re-creates the
#   manuscript's Sections 3 (simulation study) and 5 (real-data application)
#   from scratch.
#
# INPUTS (both public, from the project's own GitHub repository
#   github.com/fmurital/Development-of-a-Real-Time-Multi-Stream-Water-Quality-Monitoring-System)
#   data/brisbane_water_quality.csv  raw sensor export, 30,894 rows x 20 columns
#   data/df_imp_checkpoint.csv       the same data after cleaning and imputation
#                               (identical in content to df_imp_checkpoint.rds;
#                                Part 1 verifies that it preserves every
#                                observed raw value exactly)
#
# REQUIREMENTS
#   R >= 4.3, csbewma >= 1.2.0 (vector p0 support is required), dplyr, tidyr,
#   readr, lubridate, ggplot2.
#   Install csbewma from CRAN:        install.packages("csbewma")
#   or from source:                   remotes::install_github("fmurital/csbewma_R_package")
#
# OUTPUTS (written to the working directory)
#   csda_reproduction_log.txt            full console transcript
#   tab_phase1_summary.csv               Phase I five-number summary (Table 3)
#   tab_correlations.csv                 correlation matrix of the six streams
#   tab_signal_times.csv                 signal times by (lambda, L)   (Table 5)
#   tab_posthoc_fullphase2.csv           post hoc, all four corrections (Table 6)
#   tab_simstudy_operating.csv           simulation operating characteristics (Table 4)
#   fig_simulation_chart.png             Figure 1, illustrative simulated chart
#   fig_correlation_heatmap.png          Figure 2, correlation structure
#   fig_brisbane_chart.png               Figure 3, Brisbane chart at the optimal pair
#
# REPRODUCIBILITY
#   Every random draw is preceded by an explicit set.seed(). The stochastic
#   parts are Part 4 (simulation study) and Part 5 (in-control characterisation);
#   Parts 1, 2, 3, 6 and 7 are deterministic functions of the input data and
#   contain no randomness at all.
#
# NOTE ON THE DICHOTOMISATION DIRECTION
#   Throughout, x = 1 means "outside the Phase I operating band" (an exceedance)
#   and x = 0 means "inside". Do not invert this: the post hoc test is an
#   upper-tail binomial test, so the coding direction determines what the test
#   is actually testing for.
###############################################################################

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(lubridate)
  library(ggplot2); library(csbewma)
})

con <- file("csda_reproduction_log.txt", open = "wt"); sink(con, split = TRUE)
options(width = 140)

hdr <- function(x) cat("\n\n", strrep("=", 78), "\n", x, "\n", strrep("=", 78), "\n", sep = "")

hdr("PART 0.  Environment")
cat("R version   :", R.version.string, "\n")
cat("csbewma     :", as.character(packageVersion("csbewma")), "\n")
cat("run date    :", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n")

###############################################################################
# PART 1.  Load the data and verify the cleaned file against the raw export
#
# The manuscript states that the cleaned checkpoint preserves every observed
# raw value and only fills gaps. Part 1 proves that rather than assuming it:
# for each measurement column we compare the checkpoint against the raw export
# at exactly the positions where the raw export is non-missing. All ten
# differences must be zero.
###############################################################################
hdr("PART 1.  Data integrity")

raw <- read_csv("data/brisbane_water_quality.csv", show_col_types = FALSE)
imp <- read_csv("data/df_imp_checkpoint.csv", show_col_types = FALSE)

cat("raw export        :", nrow(raw), "rows x", ncol(raw), "columns\n")
qcols <- grep("\\[quality\\]", names(raw), value = TRUE)
cat("quality-flag cols :", length(qcols), "\n")
cat("measurement cols  :", ncol(raw) - 2L - length(qcols),
    "(excluding Timestamp and Record number)\n")

raw2 <- raw %>% select(-all_of(qcols)) %>% arrange(`Record number`)
imp  <- imp  %>% arrange(`Record number`)

cat("duplicate record numbers :", sum(duplicated(raw2$`Record number`)), "\n")
cat("duplicate timestamps     :", sum(duplicated(raw2$Timestamp)), "\n")
cat("record numbers form a complete increasing sequence :",
    all(diff(raw2$`Record number`) == 1), "\n")
cat("timestamp range  :", format(min(raw2$Timestamp)), "to", format(max(raw2$Timestamp)), "\n")
cat("span (days)      :",
    round(as.numeric(difftime(max(raw2$Timestamp), min(raw2$Timestamp), units = "days")), 2), "\n")

# Sampling interval. The series is not on a single cadence: it switches part way
# through, which the manuscript states explicitly rather than describing the
# series as uniformly 30-minute.
gaps <- as.numeric(diff(raw2$Timestamp), units = "mins")
cat("\nmodal sampling intervals (minutes):\n"); print(head(sort(table(gaps), decreasing = TRUE), 4))
cat("first 10-minute interval occurs at :", format(raw2$Timestamp[which(gaps == 10)[1]]), "\n")

cat("\nmissingness in the raw export (%):\n")
print(round(100 * colMeans(is.na(raw2)), 3))

cat("\ncheckpoint vs raw at observed positions (all differences must be 0):\n")
for (v in setdiff(names(raw2), c("Timestamp", "Record number"))) {
  ok <- !is.na(raw2[[v]])
  cat(sprintf("  %-32s n_observed=%6d  max_abs_diff=%g\n",
              v, sum(ok), max(abs(raw2[[v]][ok] - imp[[v]][ok]))))
}

###############################################################################
# PART 2.  Variable selection for independent streams
#
# The chart assumes the monitored streams are mutually independent. Candidate
# variables are screened on pairwise absolute Pearson correlation, computed on
# the completed (imputed) data so that the screen uses the same values the chart
# will later see.
###############################################################################
hdr("PART 2.  Correlation screen and stream selection")

all_vars <- c("Dissolved Oxygen (%Saturation)", "Average Water Direction",
              "Average Water Speed", "Dissolved Oxygen", "Chlorophyll",
              "Temperature", "Turbidity", "Salinity", "pH", "Specific Conductance")
C_all <- cor(imp[, all_vars])
cat("correlation matrix, completed data, n =", nrow(imp), "\n")
print(round(C_all, 3))

vars6 <- c("pH", "Dissolved Oxygen (%Saturation)", "Turbidity",
           "Salinity", "Average Water Speed", "Average Water Direction")
C6 <- cor(imp[, vars6])
cat("\nretained streams:\n"); print(round(C6, 3))
cat("largest absolute off-diagonal correlation among retained streams :",
    round(max(abs(C6[upper.tri(C6)])), 3), "\n")
cat("excluded pairs that drove the exclusions:\n")
cat("  DO% vs DO concentration :", round(C_all["Dissolved Oxygen (%Saturation)", "Dissolved Oxygen"], 3), "\n")
cat("  pH vs Temperature       :", round(C_all["pH", "Temperature"], 3), "\n")
cat("  Salinity vs Spec. Cond. :", round(C_all["Salinity", "Specific Conductance"], 3), "\n")
write.csv(round(C6, 4), "tab_correlations.csv")

# Figure 2: correlation heatmap over the wider candidate set.
hm <- as.data.frame(as.table(C_all)); names(hm) <- c("x", "y", "r")
hm$x <- factor(hm$x, levels = all_vars); hm$y <- factor(hm$y, levels = rev(all_vars))
g_corr <- ggplot(hm, aes(x, y, fill = r)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", r)), size = 2.9) +
  scale_fill_gradient2(low = "#D6604D", mid = "white", high = "#4393C3",
                       limits = c(-1, 1), name = "Correlation") +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())
ggsave("fig_correlation_heatmap.png", g_corr, width = 7.6, height = 5.2, dpi = 300, bg = "white")

###############################################################################
# PART 3.  Phase I / Phase II split, operating bands, and p0
#
# Phase I  = calendar year 2023 (the in-control reference period)
# Phase II = calendar year 2024 (the monitoring period)
# For each stream the 1st and 99th Phase I percentiles define the operating
# band. p0i is the proportion of Phase I observations already outside that
# stream's own band, so the six streams do not share a single p0.
###############################################################################
hdr("PART 3.  Phase I / Phase II design")

dat <- imp %>%
  mutate(Timestamp = as.POSIXct(Timestamp, tz = "UTC")) %>%
  select(Timestamp, `Record number`, all_of(vars6)) %>%
  drop_na() %>%
  arrange(Timestamp)

ph1 <- dat %>% filter(year(Timestamp) == 2023)
ph2 <- dat %>% filter(year(Timestamp) == 2024)
cat("Phase I  n =", nrow(ph1), " range", format(min(ph1$Timestamp)), "to", format(max(ph1$Timestamp)), "\n")
cat("Phase II n =", nrow(ph2), " range", format(min(ph2$Timestamp)), "to", format(max(ph2$Timestamp)), "\n")

# Table 3: Phase I five-number summary.
ph1_summary <- t(sapply(vars6, function(v) c(
  Min = min(ph1[[v]]), Q1 = unname(quantile(ph1[[v]], .25)),
  Median = median(ph1[[v]]), Q3 = unname(quantile(ph1[[v]], .75)),
  Max = max(ph1[[v]]))))
cat("\nPhase I five-number summary (Table 3):\n"); print(round(ph1_summary, 2))
write.csv(round(ph1_summary, 2), "tab_phase1_summary.csv")

bands <- t(sapply(vars6, function(v) quantile(ph1[[v]], c(.01, .99))))
cat("\nPhase I 1st/99th percentile operating bands:\n"); print(round(bands, 4))

# x = 1 if OUTSIDE the band. Do not invert.
to_binary <- function(d) sapply(vars6, function(v)
  as.integer(d[[v]] < bands[v, 1] | d[[v]] > bands[v, 2]))

p0_vec <- colMeans(to_binary(ph1))
cat("\np0 (Phase I exceedance rate per stream):\n"); print(round(p0_vec, 5))
cat("mean p0 =", round(mean(p0_vec), 6), "   sum p0 =", round(sum(p0_vec), 6), "\n")

bin_matrix <- t(to_binary(ph2))
rownames(bin_matrix) <- c("pH", "DO_Sat", "Turbidity", "Salinity", "Speed", "Direction")
cat("Phase II binary matrix:", nrow(bin_matrix), "streams x", ncol(bin_matrix), "time points\n")

###############################################################################
# PART 4.  Simulation study with known out-of-control streams
#
# Before the chart is applied to data whose true state is unknown, it is run on
# data whose true state is known by construction: k = 10 streams over 200 time
# points, with streams 1, 2 and 3 shifted from p0 = 0.5 to p1, and the other
# seven left in control.
#
# Part 4a is a single illustrative replication (fixed seed) used for Figure 1.
# Part 4b replicates the whole experiment 2000 times, which is what the
# manuscript reports: a single replication cannot distinguish a property of the
# method from an accident of one random draw.
###############################################################################
hdr("PART 4.  Simulation study with known shifts")

K_SIM <- 10; N_SIM <- 200; SHIFTED <- 1:3
LAMBDA_SIM <- 0.2; L_SIM <- 1.4          # pair targeting ARL0 ~ 370

make_sim <- function(p1, k = K_SIM, n = N_SIM, shifted = SHIFTED) {
  B <- matrix(rbinom(k * n, 1, 0.5), nrow = k, ncol = n)
  for (i in shifted) B[i, ] <- rbinom(n, 1, p1)
  B
}

cat("design: k =", K_SIM, "streams, n =", N_SIM, "time points, streams",
    paste(SHIFTED, collapse = ", "), "shifted; lambda =", LAMBDA_SIM, ", L =", L_SIM, "\n")

## --- 4a. Illustrative single replications -----------------------------------
for (p1 in c(0.58, 0.65)) {
  set.seed(2026)
  B <- make_sim(p1)
  r <- suppressMessages(csb_ewma(B, lambda = LAMBDA_SIM, L = L_SIM,
                                 posthoc_method = "BH", alpha = 0.05))
  cat(sprintf("\n-- illustrative run, p1 = %.2f (delta = %.2f), seed 2026 --\n", p1, p1 - 0.5))
  cat("   signal time T_sig =", r$signal_time, "\n")
  cat("   flagged at the signal time (BH):",
      ifelse(any(r$flagged$flagged),
             paste(r$flagged$stream[r$flagged$flagged], collapse = ", "), "none"), "\n")
}

# Figure 1 uses a replication whose signal time equals the median of the
# replicated study in Part 4c (T_sig = 18 at delta = 0.08), so that the figure
# shows typical behaviour rather than an unusually early or late draw. Seed 52
# was selected for that property alone; nothing else about the run was screened.
set.seed(52)
B_fig <- make_sim(0.58)
r_fig <- suppressMessages(csb_ewma(B_fig, lambda = LAMBDA_SIM, L = L_SIM,
                                   posthoc_method = "BH", alpha = 0.05))
cat("\nFigure 1 replication (seed 52): T_sig =", r_fig$signal_time,
    "; exceedance counts in the first", r_fig$signal_time, "points:\n")
print(setNames(rowSums(B_fig[, 1:r_fig$signal_time]), paste0("stream", 1:K_SIM)))
ggsave("fig_simulation_chart.png", plot_csb_ewma_direct(r_fig, title = NULL),
       width = 7.2, height = 4.4, dpi = 300, bg = "white")


## --- 4b. Minimum attainable p-value at a small signal time -------------------
# With p0 = 0.5 the smallest one-sided p-value a stream can attain at T_sig = n
# is 0.5^n, reached only when every one of its n observations is an exceedance.
# Once that bound exceeds alpha no correction can flag anything, whatever the
# data show.
cat("\nminimum attainable one-sided p-value at p0 = 0.5:\n")
for (n in 3:7) cat(sprintf("   T_sig = %d :  p_min = %.5f  %s\n", n, 0.5^n,
                           ifelse(0.5^n > 0.05, "-> attribution impossible for any method", "")))

## --- 4c. Replicated operating characteristics --------------------------------
# For each shift size, 2000 independent replications. For every replication we
# record the signal time, whether any stream was flagged using only the data up
# to the signal, and which streams were flagged when all 200 points are used.
N_REP <- 2000
run_study <- function(p1, n_rep = N_REP, seed = 99) {
  set.seed(seed)
  out <- vector("list", n_rep)
  for (b in seq_len(n_rep)) {
    B <- make_sim(p1)
    r <- suppressMessages(csb_ewma(B, lambda = LAMBDA_SIM, L = L_SIM,
                                   posthoc_method = "BH", alpha = 0.05))
    at_sig <- if (!is.null(r$flagged)) sum(r$flagged$flagged) else 0L
    full <- lapply(c("raw", "bonferroni", "holm", "BH"), function(m) {
      f <- suppressMessages(identify_ooc(B, p0 = 0.5, alpha = 0.05, method = m))
      fl <- f$stream[f$flagged]
      c(tp = sum(fl %in% SHIFTED), fp = sum(!fl %in% SHIFTED),
        all3 = as.integer(all(SHIFTED %in% fl)))
    })
    names(full) <- c("raw", "bonferroni", "holm", "BH")
    out[[b]] <- list(T_sig = if (isTRUE(r$signal_detected)) r$signal_time else NA_integer_,
                     at_sig = at_sig, full = full)
  }
  out
}

sim_rows <- list()
for (p1 in c(0.58, 0.65)) {
  cat(sprintf("\n-- replicated study, p1 = %.2f (delta = %.2f), %d replications --\n",
              p1, p1 - 0.5, N_REP))
  res <- run_study(p1)
  Ts <- sapply(res, `[[`, "T_sig")
  cat("   replications that signalled within", N_SIM, "points:",
      sprintf("%.1f%%", 100 * mean(!is.na(Ts))), "\n")
  cat("   signal time (signalling runs only): median", median(Ts, na.rm = TRUE),
      " mean", round(mean(Ts, na.rm = TRUE), 2),
      " 5th-95th pct", paste(quantile(Ts, c(.05, .95), na.rm = TRUE), collapse = "-"), "\n")
  cat("   replications flagging at least one stream at the signal time:",
      sprintf("%.1f%%", 100 * mean(sapply(res, `[[`, "at_sig") > 0)), "\n")
  for (m in c("raw", "bonferroni", "holm", "BH")) {
    tp   <- sapply(res, function(z) z$full[[m]]["tp"])
    fp   <- sapply(res, function(z) z$full[[m]]["fp"])
    all3 <- sapply(res, function(z) z$full[[m]]["all3"])
    cat(sprintf("   full history, %-11s sensitivity %.3f   mean false positives %.3f   all three found %.1f%%\n",
                m, mean(tp) / length(SHIFTED), mean(fp), 100 * mean(all3)))
    sim_rows[[length(sim_rows) + 1]] <- data.frame(
      delta = p1 - 0.5, method = m,
      pct_signalled = 100 * mean(!is.na(Ts)),
      median_Tsig = median(Ts, na.rm = TRUE),
      pct_flagged_at_signal = 100 * mean(sapply(res, `[[`, "at_sig") > 0),
      sensitivity_full = mean(tp) / length(SHIFTED),
      mean_false_positives_full = mean(fp),
      pct_all_three_full = 100 * mean(all3))
  }
}
sim_tab <- do.call(rbind, sim_rows)
write.csv(sim_tab, "tab_simstudy_operating.csv", row.names = FALSE)
cat("\nTable 4 (simulation operating characteristics) written.\n")

###############################################################################
# PART 5.  In-control behaviour at the application's own configuration
#
# The ARL0 figures published with the chart's design parameters are for k = 10
# streams at p0 = 0.5. The Brisbane application runs six streams at p0i near
# 0.02, which is a different operating regime. This part characterises the
# in-control run-length behaviour at the configuration actually used, so the
# early signal in Part 6 can be interpreted correctly.
#
# Implementation note: run_csb_ewma() is called for each replication so that the
# simulated chart is the same code path as the applied chart, not a re-write.
###############################################################################
hdr("PART 5.  In-control behaviour at the application configuration")

incontrol_rl <- function(lambda, L, p0, k, n_rep, t_max, seed = 4242) {
  set.seed(seed)
  vc <- precompute_variance(lambda, max_t = t_max, converge_t = 500)
  rl <- integer(n_rep); side <- character(n_rep)
  for (b in seq_len(n_rep)) {
    B <- matrix(rbinom(k * t_max, 1, rep(p0, t_max)), nrow = k)
    r <- suppressMessages(run_csb_ewma(B, lambda, L, vc, max_time = t_max, p0 = p0))
    if (isTRUE(r$signal_detected)) {
      rl[b]   <- r$signal_time
      side[b] <- if (tail(r$r_history, 1) < 0) "lower" else "upper"
    } else { rl[b] <- t_max; side[b] <- "none" }
  }
  list(rl = rl, side = side)
}

ic <- incontrol_rl(0.175, 1.375, p0_vec, k = 6, n_rep = 2000, t_max = 1000)
cat("configuration: k = 6, p0 = Phase I vector, lambda = 0.175, L = 1.375, 2000 replications,\n")
cat("               runs censored at t_max = 1000\n")
cat("median in-control run length      :", median(ic$rl), "\n")
cat("P(signal within first 18 points)  :", round(mean(ic$rl <= 18), 3), "\n")
cat("P(signal within first 30 points)  :", round(mean(ic$rl <= 30), 3), "\n")
cat("proportion censored at t_max      :", round(mean(ic$rl == 1000), 3), "\n")
cat("side of the crossing:\n"); print(round(prop.table(table(ic$side)), 3))
cat("\nP(zero exceedances in 18 points across all six streams, independence) =",
    round(prod((1 - p0_vec)^18), 4), "\n")

###############################################################################
# PART 6.  Monitoring the Phase II series (Table 5)
#
# The chart is run on the Phase II binary matrix at each of the eighteen
# optimal (lambda, L) pairs. Deterministic: no randomness here.
###############################################################################
hdr("PART 6.  Monitoring results")

opt <- data.frame(
  lambda = c(0.175, 0.200, 0.350, 0.400, 0.550, 0.650, 0.725, 0.800, 0.900,
             0.150, 0.200, 0.300, 0.450, 0.525, 0.650, 0.700, 0.850, 0.925),
  L      = c(1.375, 1.400, 1.500, 1.525, 1.575, 1.625, 1.650, 1.675, 1.700,
             1.525, 1.575, 1.650, 1.725, 1.750, 1.800, 1.800, 1.875, 1.875),
  ARL0_target = c(rep(370, 9), rep(500, 9)))
opt$T_sig <- NA_integer_; opt$side <- NA_character_; opt$n_flagged_at_signal <- NA_integer_
for (i in seq_len(nrow(opt))) {
  r <- suppressMessages(csb_ewma(bin_matrix, lambda = opt$lambda[i], L = opt$L[i], p0 = p0_vec))
  opt$T_sig[i] <- r$signal_time
  opt$side[i]  <- if (tail(r$r_history, 1) < tail(r$LCL_history, 1)) "lower" else "upper"
  opt$n_flagged_at_signal[i] <- if (!is.null(r$flagged)) sum(r$flagged$flagged) else 0L
}
print(opt, row.names = FALSE)
write.csv(opt, "tab_signal_times.csv", row.names = FALSE)
cat("\nsignal-time range:", min(opt$T_sig), "to", max(opt$T_sig), "\n")

# Headline chart and the evidence behind it.
res <- suppressMessages(csb_ewma(bin_matrix, lambda = 0.175, L = 1.375, p0 = p0_vec,
                                 posthoc_method = "BH", alpha = 0.05))
Ts <- res$signal_time
cat("\nheadline pair lambda = 0.175, L = 1.375 -> T_sig =", Ts, "\n")
cat("r_t at the signal :", round(tail(res$r_history, 1), 4),
    "   LCL :", round(tail(res$LCL_history, 1), 4),
    "   UCL :", round(tail(res$UCL_history, 1), 4), "\n")
cat("exceedances observed per stream in the first", Ts, "points:\n")
print(rowSums(bin_matrix[, 1:Ts]))
cat("total observed :", sum(bin_matrix[, 1:Ts]),
    "   expected under the null :", round(Ts * sum(p0_vec), 3), "\n")
cat("expected per stream :", paste(round(Ts * p0_vec, 3), collapse = ", "), "\n")
cat("mean expected per stream :", round(Ts * mean(p0_vec), 3), "\n")
cat("first exceedance anywhere in Phase II occurs at t =", which(colSums(bin_matrix) > 0)[1], "\n")
cat("exceedances needed in", Ts, "points to reach p <= 0.05 at p0 = 0.0195 :",
    which(sapply(1:5, function(x) 1 - pbinom(x - 1, Ts, mean(p0_vec))) <= 0.05)[1], "\n")

g_bris <- plot_csb_ewma_direct(res, title = NULL)
ggsave("fig_brisbane_chart.png", g_bris, width = 7.2, height = 4.4, dpi = 300, bg = "white")

###############################################################################
# PART 7.  Post hoc identification on the full Phase II history (Table 6)
#
# At the signal time no stream can be flagged (Part 6 shows why). The diagnostic
# post hoc step therefore uses the complete Phase II record, which is legitimate
# here because the river and the sensors continue regardless of the chart state.
###############################################################################
hdr("PART 7.  Post hoc identification")

cat("at the signal time, T_sig =", Ts, ":\n"); print(res$flagged)

ph_list <- list()
for (m in c("raw", "bonferroni", "holm", "BH")) {
  f <- suppressMessages(identify_ooc(bin_matrix, p0 = p0_vec, alpha = 0.05, method = m))
  cat("\n-- full Phase II history, method =", m, "--\n"); print(f)
  ph_list[[m]] <- f[order(f$stream), c("stream", "proportion", "p_value", "adjusted_p_value", "flagged")]
}
posthoc_tab <- data.frame(
  stream     = rownames(bin_matrix),
  p0         = round(p0_vec, 5),
  proportion = round(ph_list$raw$proportion, 5),
  raw        = signif(ph_list$raw$p_value, 4),
  bonferroni = signif(ph_list$bonferroni$adjusted_p_value, 4),
  holm       = signif(ph_list$holm$adjusted_p_value, 4),
  BH         = signif(ph_list$BH$adjusted_p_value, 4),
  flagged_BH = ph_list$BH$flagged)
cat("\nTable 6:\n"); print(posthoc_tab, row.names = FALSE)
write.csv(posthoc_tab, "tab_posthoc_fullphase2.csv", row.names = FALSE)

# Robustness of the post hoc conclusion to the charting parameters. The binary
# matrix does not depend on (lambda, L), so the full-history result cannot
# either; this check confirms that and records the later signal time.
r_cons <- suppressMessages(csb_ewma(bin_matrix, lambda = 0.9, L = 1.7, p0 = p0_vec))
cat("\nconservative pair lambda = 0.9, L = 1.7 -> T_sig =", r_cons$signal_time,
    "; full-history post hoc is unchanged by construction\n")

hdr("PART 8.  Session information")
print(sessionInfo())
sink(); close(con)
cat("done. see csda_reproduction_log.txt\n")
