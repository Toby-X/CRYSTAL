# ============================================================================
# 1. USER SETTINGS -- edit these values in an interactive R session.
# ============================================================================
OUTPUT_DIRECTORY <- "output/figures/generated/simulation/parameter_estimation_and_comparison/ACDM_comparison/K10_16/mmle_analyze_crystal_mmle_2identity_results"
RESULTS_FILE <- "output/simulation/parameter_estimation_and_comparison/ACDM_comparison/K10_16.rds"

# ============================================================================
# 2. SETUP -- use reproducibility_materials as the working directory.
# ============================================================================
dir.create(OUTPUT_DIRECTORY, recursive = TRUE, showWarnings = FALSE)


# -- Local data generation / execution support --

finite_mean <- function(values) {
  values <- values[is.finite(values)]
  if (length(values) == 0L) NA_real_ else mean(values)
}

# -- End local support --
# ============================================================================
# 3. EXPERIMENT / ANALYSIS -- preserve the paper's settings and seed rules.
# ============================================================================


metrics_file <- normalizePath(RESULTS_FILE, mustWork = TRUE)
if (!file.exists(metrics_file)) {
  stop("Missing combined metrics file: ", metrics_file)
}

metrics <- readRDS(metrics_file)
required_columns <- c(
  "K", "crystal_success", "mmle_success", "crystal_time", "mmle_time",
  "A_CRYSTAL_err", "A_mmle_err", "Theta_CRYSTAL_err", "Theta_mmle_err",
  "Q_CRYSTAL_err", "A_CRYSTAL_exact", "A_mmle_exact"
)
missing_columns <- setdiff(required_columns, names(metrics))
if (length(missing_columns) > 0L) {
  stop("Missing columns: ", paste(missing_columns, collapse = ", "))
}


summaries <- lapply(sort(unique(metrics$K)), function(K) {
  current <- metrics[metrics$K == K, , drop = FALSE]
  crystal_time <- finite_mean(current$crystal_time)
  mmle_time <- finite_mean(current$mmle_time)
  crystal_requested <- any(is.finite(current$crystal_time))
  mmle_requested <- any(is.finite(current$mmle_time))
  data.frame(
    K = K,
    repetitions = nrow(current),
    CRYSTAL_time_seconds = crystal_time,
    MMLE_time_seconds = mmle_time,
    MMLE_to_CRYSTAL_time_ratio = mmle_time / crystal_time,
    CRYSTAL_A_MAE = finite_mean(current$A_CRYSTAL_err),
    MMLE_A_MAE = finite_mean(current$A_mmle_err),
    CRYSTAL_Theta_MAE = finite_mean(current$Theta_CRYSTAL_err),
    MMLE_Theta_MAE = finite_mean(current$Theta_mmle_err),
    CRYSTAL_Q_MAE = finite_mean(current$Q_CRYSTAL_err),
    CRYSTAL_A_exact_replicates = if (crystal_requested) {
      sum(current$A_CRYSTAL_exact %in% TRUE)
    } else {
      NA_integer_
    },
    MMLE_A_exact_replicates = if (mmle_requested) {
      sum(current$A_mmle_exact %in% TRUE)
    } else {
      NA_integer_
    },
    CRYSTAL_successful_fits = if (crystal_requested) {
      sum(current$crystal_success %in% TRUE)
    } else {
      NA_integer_
    },
    MMLE_successful_fits = if (mmle_requested) {
      sum(current$mmle_success %in% TRUE)
    } else {
      NA_integer_
    },
    stringsAsFactors = FALSE
  )
})
summary_table <- do.call(rbind, summaries)

output_file <- file.path(OUTPUT_DIRECTORY, "manuscript_comparison_summary.csv")
utils::write.csv(summary_table, output_file, row.names = FALSE)

display_table <- summary_table
numeric_columns <- names(display_table)[vapply(display_table, is.numeric, logical(1))]
display_table[numeric_columns] <- lapply(
  display_table[numeric_columns],
  function(values) signif(values, 6L)
)
print(display_table, row.names = FALSE)
cat("\nWrote manuscript summary to:\n", output_file, "\n", sep = "")
