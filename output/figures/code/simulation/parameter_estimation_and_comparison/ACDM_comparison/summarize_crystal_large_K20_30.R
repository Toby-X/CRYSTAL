# ============================================================================
# 1. USER SETTINGS -- edit these values in an interactive R session.
# ============================================================================
OUTPUT_DIRECTORY <- "output/figures/generated/simulation/parameter_estimation_and_comparison/ACDM_comparison/K20_30/large_K_analyze_crystal_2identity_K20_25_30_results"
RESULTS_FILE <- "output/simulation/parameter_estimation_and_comparison/ACDM_comparison/K20_30.rds"

# ============================================================================
# 2. SETUP -- use reproducibility_materials as the working directory.
# ============================================================================
dir.create(OUTPUT_DIRECTORY, recursive = TRUE, showWarnings = FALSE)

# ============================================================================
# 3. EXPERIMENT / ANALYSIS -- preserve the paper's settings and seed rules.
# ============================================================================


metrics_file <- normalizePath(RESULTS_FILE, mustWork = TRUE)
if (!file.exists(metrics_file)) {
  stop("Missing combined metrics file: ", metrics_file)
}

metrics <- readRDS(metrics_file)
required_columns <- c(
  "K", "crystal_success", "crystal_time", "A_CRYSTAL_err",
  "Theta_CRYSTAL_err", "Q_CRYSTAL_err", "A_CRYSTAL_exact"
)
missing_columns <- setdiff(required_columns, names(metrics))
if (length(missing_columns) > 0L) {
  stop("Missing columns: ", paste(missing_columns, collapse = ", "))
}

finite_summary <- function(values) {
  values <- values[is.finite(values)]
  if (length(values) == 0L) {
    return(c(mean = NA_real_, sd = NA_real_))
  }
  c(
    mean = mean(values),
    sd = if (length(values) > 1L) stats::sd(values) else NA_real_
  )
}

summaries <- lapply(sort(unique(metrics$K)), function(K) {
  current <- metrics[metrics$K == K, , drop = FALSE]
  time_summary <- finite_summary(current$crystal_time)
  A_summary <- finite_summary(current$A_CRYSTAL_err)
  Theta_summary <- finite_summary(current$Theta_CRYSTAL_err)
  Q_summary <- finite_summary(current$Q_CRYSTAL_err)
  data.frame(
    K = K,
    repetitions = nrow(current),
    successful_fits = sum(current$crystal_success %in% TRUE),
    time_mean_seconds = unname(time_summary[["mean"]]),
    time_sd_seconds = unname(time_summary[["sd"]]),
    A_MAE_mean = unname(A_summary[["mean"]]),
    A_MAE_sd = unname(A_summary[["sd"]]),
    Theta_MAE_mean = unname(Theta_summary[["mean"]]),
    Theta_MAE_sd = unname(Theta_summary[["sd"]]),
    Q_MAE_mean = unname(Q_summary[["mean"]]),
    Q_MAE_sd = unname(Q_summary[["sd"]]),
    A_exact_replicates = sum(current$A_CRYSTAL_exact %in% TRUE),
    stringsAsFactors = FALSE
  )
})
summary_table <- do.call(rbind, summaries)

expected_K <- c(20L, 25L, 30L)
if (!identical(summary_table$K, expected_K)) {
  stop("Expected completed settings K = ", paste(expected_K, collapse = ", "), ".")
}

output_file <- file.path(OUTPUT_DIRECTORY, "manuscript_crystal_summary.csv")
utils::write.csv(summary_table, output_file, row.names = FALSE)

display_table <- summary_table
numeric_columns <- names(display_table)[vapply(display_table, is.numeric, logical(1))]
display_table[numeric_columns] <- lapply(
  display_table[numeric_columns],
  function(values) signif(values, 6L)
)
print(display_table, row.names = FALSE)
cat("\nWrote manuscript summaries to:\n", output_file, "\n", sep = "")
