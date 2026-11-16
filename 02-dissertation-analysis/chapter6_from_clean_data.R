###############################################################################
# Chapter 6 reproduction script (Appendix E material)
# CSB-EWMA applied to the Brisbane River water quality data
#
# This version starts from the ALREADY-CLEANED, ALREADY-IMPUTED dataset
# (df_imp_checkpoint.rds) and does NOT re-run the Kalman / MICE-CART
# imputation pipeline. If you need to reproduce the cleaning step itself
# from the raw CSV, see june6_monitoring_script_trimmed.R in this same
# folder instead -- that script does the cleaning AND this analysis.
#
# Requires:
#   - the csbewma package, version >= 1.2.0 (for vector-valued p0 support)
#   - df_imp_checkpoint.rds sitting in the working directory
#
# Produces:
#   - console output reproducing every number in Chapter 6, Sections 6.4.1-
#     6.4.4 (p0 vector, Table 6.5, Table 6.6), also saved to
#     chapter6_reproduction_output.txt
#   - Figure_6_3_CSB_EWMA_lambda0.175_L1.375.png, the corrected Figure 6.3
###############################################################################

library(dplyr)
library(tidyr)
library(readr)
library(lubridate)
library(ggplot2)
library(csbewma)

# Tee all console output to a log file as well, so it can be read back
# without re-running the script.
log_con <- file("chapter6_reproduction_output.txt", open = "wt")
sink(log_con, split = TRUE)

cat("csbewma package version in use:", as.character(packageVersion("csbewma")), "\n")

# -----------------------------------------------------------------------------
# 1. Load the already-cleaned data and keep only the six monitored variables
# -----------------------------------------------------------------------------
df_imp <- readRDS("df_imp_checkpoint.rds")

col_timestamp     <- "Timestamp"
col_record_number <- "Record number"
col_pH            <- "pH"
col_do_sat        <- "Dissolved Oxygen (%Saturation)"
col_turbidity     <- "Turbidity"
col_salinity      <- "Salinity"
col_speed         <- "Average Water Speed"
col_direction     <- "Average Water Direction"

df_cleaned <- df_imp %>%
  mutate(Timestamp = as.POSIXct(Timestamp, tz = "UTC")) %>%
  select(Timestamp, all_of(col_record_number), all_of(col_pH), all_of(col_do_sat),
         all_of(col_turbidity), all_of(col_salinity), all_of(col_speed), all_of(col_direction)) %>%
  drop_na()

# -----------------------------------------------------------------------------
# 2. Phase I (2023, reference) / Phase II (2024, monitoring) split
#    -- Section 6.4.1
# -----------------------------------------------------------------------------
df_2023 <- df_cleaned %>% filter(year(Timestamp) == 2023)
df_2024 <- df_cleaned %>% filter(year(Timestamp) == 2024)

cat("\n[Step 1] Phase I (2023) records:", nrow(df_2023), "\n")
cat("[Step 1] Phase II (2024) records:", nrow(df_2024), "\n")

# -----------------------------------------------------------------------------
# 3. 1st / 99th empirical percentile "normal operating band" from Phase I,
#    computed separately for each of the six streams -- Section 6.4.1
# -----------------------------------------------------------------------------
calculate_percentiles <- function(df) {
  df %>%
    summarise(
      pH_1st        = quantile(.data[[col_pH]], 0.01, na.rm = TRUE),
      pH_99th       = quantile(.data[[col_pH]], 0.99, na.rm = TRUE),
      DO_Sat_1st    = quantile(.data[[col_do_sat]], 0.01, na.rm = TRUE),
      DO_Sat_99th   = quantile(.data[[col_do_sat]], 0.99, na.rm = TRUE),
      Turbidity_1st  = quantile(.data[[col_turbidity]], 0.01, na.rm = TRUE),
      Turbidity_99th = quantile(.data[[col_turbidity]], 0.99, na.rm = TRUE),
      Salinity_1st  = quantile(.data[[col_salinity]], 0.01, na.rm = TRUE),
      Salinity_99th = quantile(.data[[col_salinity]], 0.99, na.rm = TRUE),
      Speed_1st     = quantile(.data[[col_speed]], 0.01, na.rm = TRUE),
      Speed_99th    = quantile(.data[[col_speed]], 0.99, na.rm = TRUE),
      Direction_1st  = quantile(.data[[col_direction]], 0.01, na.rm = TRUE),
      Direction_99th = quantile(.data[[col_direction]], 0.99, na.rm = TRUE)
    )
}
percentiles_2023 <- calculate_percentiles(df_2023)

cat("\n[Step 2] Phase I 1st/99th percentile bands (the 'normal' region per stream):\n")
print(percentiles_2023)

# -----------------------------------------------------------------------------
# 4. Binary transform: x = 1 if OUTSIDE the 1st/99th band, 0 if inside
#    (dissertation Section 6.4.1 encoding -- do not flip this)
# -----------------------------------------------------------------------------
convert_to_binary <- function(x, min_val, max_val) ifelse(x < min_val | x > max_val, 1L, 0L)

df_2023_binary <- df_2023 %>%
  mutate(
    x_pH        = convert_to_binary(pH, percentiles_2023$pH_1st, percentiles_2023$pH_99th),
    x_DO_Sat    = convert_to_binary(`Dissolved Oxygen (%Saturation)`, percentiles_2023$DO_Sat_1st, percentiles_2023$DO_Sat_99th),
    x_Turbidity = convert_to_binary(Turbidity, percentiles_2023$Turbidity_1st, percentiles_2023$Turbidity_99th),
    x_Salinity  = convert_to_binary(Salinity, percentiles_2023$Salinity_1st, percentiles_2023$Salinity_99th),
    x_Speed     = convert_to_binary(`Average Water Speed`, percentiles_2023$Speed_1st, percentiles_2023$Speed_99th),
    x_Direction = convert_to_binary(`Average Water Direction`, percentiles_2023$Direction_1st, percentiles_2023$Direction_99th)
  )

# -----------------------------------------------------------------------------
# 5. p0 vector: Phase I exceedance rate per stream.
#    Order MUST stay (pH, DO_Sat, Turbidity, Salinity, Speed, Direction) --
#    this is the order used throughout Table 6.6 and the equation in 6.4.1.
# -----------------------------------------------------------------------------
p0_vec <- df_2023_binary %>%
  summarise(
    p0_pH        = mean(x_pH, na.rm = TRUE),
    p0_DO_Sat    = mean(x_DO_Sat, na.rm = TRUE),
    p0_Turbidity = mean(x_Turbidity, na.rm = TRUE),
    p0_Salinity  = mean(x_Salinity, na.rm = TRUE),
    p0_Speed     = mean(x_Speed, na.rm = TRUE),
    p0_Direction = mean(x_Direction, na.rm = TRUE)
  ) %>% as.numeric()

cat("\n[Step 3] p0_vec (Phase I, order: pH, DO_Sat, Turbidity, Salinity, Speed, Direction):\n")
print(p0_vec)

# -----------------------------------------------------------------------------
# 6. Apply the SAME Phase I cutoffs to Phase II and build the 6 x n binary
#    matrix that csb_ewma() expects (one row per stream)
# -----------------------------------------------------------------------------
df_2024_binary <- df_2024 %>%
  mutate(
    x_pH        = convert_to_binary(.data[[col_pH]], percentiles_2023$pH_1st, percentiles_2023$pH_99th),
    x_DO_Sat    = convert_to_binary(.data[[col_do_sat]], percentiles_2023$DO_Sat_1st, percentiles_2023$DO_Sat_99th),
    x_Turbidity = convert_to_binary(.data[[col_turbidity]], percentiles_2023$Turbidity_1st, percentiles_2023$Turbidity_99th),
    x_Salinity  = convert_to_binary(.data[[col_salinity]], percentiles_2023$Salinity_1st, percentiles_2023$Salinity_99th),
    x_Speed     = convert_to_binary(.data[[col_speed]], percentiles_2023$Speed_1st, percentiles_2023$Speed_99th),
    x_Direction = convert_to_binary(.data[[col_direction]], percentiles_2023$Direction_1st, percentiles_2023$Direction_99th)
  ) %>%
  arrange(Timestamp)

bin_matrix <- df_2024_binary %>%
  select(x_pH, x_DO_Sat, x_Turbidity, x_Salinity, x_Speed, x_Direction) %>%
  as.matrix() %>% t()
rownames(bin_matrix) <- c("pH", "DO_Sat", "Turbidity", "Salinity", "Speed", "Direction")

cat("\n[Step 4] bin_matrix dimensions (streams x Phase II time points):", dim(bin_matrix), "\n")

# -----------------------------------------------------------------------------
# 7. Headline chart: lambda = 0.175, L = 1.375 (Figure 6.3 / first row of
#    Table 6.5). This is the exact call that produces the corrected signal
#    time of t = 18.
# -----------------------------------------------------------------------------
result <- csb_ewma(data = bin_matrix, lambda = 0.175, L = 1.375, p0 = p0_vec,
                    max_time = NULL, posthoc_method = "BH", alpha = 0.05)

cat("\n[Step 5] Headline chart result (lambda = 0.175, L = 1.375):\n")
print(result)

fig6_3 <- plot(result)
ggsave("Figure_6_3_CSB_EWMA_lambda0.175_L1.375.png", plot = fig6_3,
       width = 8, height = 5, dpi = 300)
cat("\n[Step 5] Saved corrected Figure 6.3 to Figure_6_3_CSB_EWMA_lambda0.175_L1.375.png\n")

# -----------------------------------------------------------------------------
# 8. Table 6.5: signal time for every optimal (lambda, L) pair from Chapter 4,
#    Table 4.3.2, re-run against the corrected p0_vec
# -----------------------------------------------------------------------------
optimal_combinations <- data.frame(
  lambda = c(0.175, 0.2, 0.35, 0.4, 0.55, 0.65, 0.725, 0.8, 0.9,
             0.15, 0.2, 0.3, 0.45, 0.525, 0.65, 0.7, 0.85, 0.925),
  L = c(1.375, 1.4, 1.5, 1.525, 1.575, 1.625, 1.65, 1.675, 1.7,
        1.525, 1.575, 1.65, 1.725, 1.75, 1.8, 1.8, 1.875, 1.875),
  ARL0_target = c(rep(370, 9), rep(500, 9))
)

results <- data.frame()
for (i in seq_len(nrow(optimal_combinations))) {
  lam   <- optimal_combinations$lambda[i]
  L_val <- optimal_combinations$L[i]
  r_i <- csb_ewma(data = bin_matrix, lambda = lam, L = L_val, p0 = p0_vec,
                   max_time = NULL, posthoc_method = "BH", alpha = 0.05)
  results <- rbind(results, data.frame(
    lambda      = lam,
    L           = L_val,
    ARL0_target = optimal_combinations$ARL0_target[i],
    signal_time = ifelse(r_i$signal_detected, r_i$signal_time, NA)
  ))
}

cat("\n[Step 6] Table 6.5 -- signal time across the full (lambda, L) grid:\n")
print(results[order(results$ARL0_target, results$lambda), ], row.names = FALSE)

# -----------------------------------------------------------------------------
# 9. Table 6.6: post-hoc identification on the full Phase II history, using
#    all four multiple-testing corrections -- Section 6.4.3
# -----------------------------------------------------------------------------
cat("\n[Step 7] Table 6.6 -- post-hoc identification, full Phase II history:\n")
for (m in c("raw", "bonferroni", "holm", "BH")) {
  cat(sprintf("\n--- method = %s ---\n", m))
  print(identify_ooc(bin_matrix, p0 = p0_vec, alpha = 0.05, method = m))
}

cat("\nDone. See Figure_6_3_CSB_EWMA_lambda0.175_L1.375.png for the corrected chart\n")
cat("and chapter6_reproduction_output.txt for this full console log.\n")

sink()
close(log_con)
