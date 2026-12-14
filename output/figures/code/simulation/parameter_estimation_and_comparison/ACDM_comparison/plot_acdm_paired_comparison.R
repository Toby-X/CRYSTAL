# ============================================================================
# 1. USER SETTINGS -- edit these values in an interactive R session.
# ============================================================================
OUTPUT_DIRECTORY <- "output/figures/generated/simulation/parameter_estimation_and_comparison/ACDM_comparison/mmle_analyze_paired_boxplots_tables"
RESULTS_FILE <- "output/simulation/parameter_estimation_and_comparison/ACDM_comparison/K10_16.rds"
DUPLICATE_CRYSTAL_FILE <- NULL

# ============================================================================
# 2. SETUP -- use reproducibility_materials as the working directory.
# ============================================================================
dir.create(OUTPUT_DIRECTORY, recursive = TRUE, showWarnings = FALSE)

# ============================================================================
# 3. EXPERIMENT / ANALYSIS -- preserve the paper's settings and seed rules.
# ============================================================================


# Analyze the matched two-identity CRYSTAL and ACDM/MMLE results.

results_file <- normalizePath(RESULTS_FILE, mustWork = TRUE)
duplicate_crystal_file <- DUPLICATE_CRYSTAL_FILE
if (!is.null(duplicate_crystal_file) && file.exists(duplicate_crystal_file)) {
  duplicate_crystal_file <- normalizePath(duplicate_crystal_file, mustWork = TRUE)
} else {
  duplicate_crystal_file <- NULL
}
output_directory <- normalizePath(OUTPUT_DIRECTORY, mustWork = FALSE)
dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)

required_packages <- c("cowplot", "ggplot2")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1L), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("Install the required package(s): ", paste(missing_packages, collapse = ", "))
}

run_files <- c(CRYSTAL = results_file, ACDM = results_file)
run_data <- lapply(run_files, readRDS)
for (method in names(run_data)) {
  metrics <- run_data[[method]]
  if (anyDuplicated(metrics[c("K", "repetition")])) {
    stop("Duplicate K/repetition keys in ", run_files[[method]])
  }
  repetition_counts <- table(metrics$K)
  if (length(unique(as.integer(repetition_counts))) != 1L) {
    stop("Unequal repetition counts across K values in ", run_files[[method]])
  }
}
crystal_run <- list(metrics = run_data$CRYSTAL)
acdm_run <- list(metrics = run_data$ACDM)

key_columns <- c("K", "repetition", "seed")
if (!identical(crystal_run$metrics[key_columns], acdm_run$metrics[key_columns])) {
  stop("CRYSTAL and ACDM result rows do not have identical K/repetition/seed keys.")
}
if (!all(crystal_run$metrics$crystal_success)) stop("At least one CRYSTAL fit failed.")
if (!all(acdm_run$metrics$mmle_success)) stop("At least one ACDM/MMLE fit failed.")

crystal_data <- data.frame(
  K = crystal_run$metrics$K,
  repetition = crystal_run$metrics$repetition,
  seed = crystal_run$metrics$seed,
  Method = "CRYSTAL",
  runtime_seconds = crystal_run$metrics$crystal_time,
  A_MAE = crystal_run$metrics$A_CRYSTAL_err,
  Theta_MAE = crystal_run$metrics$Theta_CRYSTAL_err,
  Q_MAE = crystal_run$metrics$Q_CRYSTAL_err,
  A_exact = crystal_run$metrics$A_CRYSTAL_exact,
  stringsAsFactors = FALSE
)
acdm_data <- data.frame(
  K = acdm_run$metrics$K,
  repetition = acdm_run$metrics$repetition,
  seed = acdm_run$metrics$seed,
  Method = "ACDM/MMLE",
  runtime_seconds = acdm_run$metrics$mmle_time,
  A_MAE = acdm_run$metrics$A_mmle_err,
  Theta_MAE = acdm_run$metrics$Theta_mmle_err,
  Q_MAE = NA_real_,
  A_exact = acdm_run$metrics$A_mmle_exact,
  stringsAsFactors = FALSE
)
combined_data <- rbind(crystal_data, acdm_data)
K_levels <- sort(unique(combined_data$K))
crystal_data$K_factor <- factor(crystal_data$K, levels = K_levels)
acdm_data$K_factor <- factor(acdm_data$K, levels = K_levels)
combined_data$K_factor <- factor(combined_data$K, levels = K_levels)
combined_data$Theta_MAE_x1000 <- 1000 * combined_data$Theta_MAE

utils::write.csv(
  combined_data,
  file.path(output_directory, "boxplot_data.csv"),
  row.names = FALSE
)

finite_summary <- function(values) {
  values <- values[is.finite(values)]
  if (!length(values)) {
    return(c(
      count = 0, mean = NA, sd = NA, median = NA, q25 = NA, q75 = NA,
      minimum = NA, maximum = NA
    ))
  }
  c(
    count = length(values),
    mean = mean(values),
    sd = if (length(values) > 1L) stats::sd(values) else NA_real_,
    median = stats::median(values),
    q25 = unname(stats::quantile(values, 0.25)),
    q75 = unname(stats::quantile(values, 0.75)),
    minimum = min(values),
    maximum = max(values)
  )
}

metric_names <- c("runtime_seconds", "A_MAE", "Theta_MAE", "Q_MAE")
distribution_rows <- list()
row_index <- 1L
for (method in unique(combined_data$Method)) {
  for (K in sort(unique(combined_data$K))) {
    current <- combined_data[combined_data$Method == method & combined_data$K == K, ]
    for (metric in metric_names) {
      summary_values <- finite_summary(current[[metric]])
      distribution_rows[[row_index]] <- data.frame(
        Method = method,
        K = K,
        metric = metric,
        as.list(summary_values),
        stringsAsFactors = FALSE
      )
      row_index <- row_index + 1L
    }
  }
}
distribution_summary <- do.call(rbind, distribution_rows)
utils::write.csv(
  distribution_summary,
  file.path(output_directory, "distribution_summary.csv"),
  row.names = FALSE
)

comparison_rows <- lapply(sort(unique(combined_data$K)), function(K) {
  crystal <- crystal_data[crystal_data$K == K, ]
  acdm <- acdm_data[acdm_data$K == K, ]
  data.frame(
    K = K,
    replicates = nrow(crystal),
    CRYSTAL_time_mean = mean(crystal$runtime_seconds),
    CRYSTAL_time_sd = stats::sd(crystal$runtime_seconds),
    ACDM_time_mean = mean(acdm$runtime_seconds),
    ACDM_time_sd = stats::sd(acdm$runtime_seconds),
    ACDM_to_CRYSTAL_time_ratio = mean(acdm$runtime_seconds) / mean(crystal$runtime_seconds),
    CRYSTAL_A_MAE_mean = mean(crystal$A_MAE),
    ACDM_A_MAE_mean = mean(acdm$A_MAE),
    CRYSTAL_A_exact_replicates = sum(crystal$A_exact),
    ACDM_A_exact_replicates = sum(acdm$A_exact),
    CRYSTAL_Theta_MAE_mean = mean(crystal$Theta_MAE),
    CRYSTAL_Theta_MAE_sd = stats::sd(crystal$Theta_MAE),
    ACDM_Theta_MAE_mean = mean(acdm$Theta_MAE),
    ACDM_Theta_MAE_sd = stats::sd(acdm$Theta_MAE),
    CRYSTAL_to_ACDM_Theta_ratio = mean(crystal$Theta_MAE) / mean(acdm$Theta_MAE),
    CRYSTAL_Theta_error_higher_replicates = sum(crystal$Theta_MAE > acdm$Theta_MAE),
    CRYSTAL_Q_MAE_mean = mean(crystal$Q_MAE),
    CRYSTAL_Q_MAE_sd = stats::sd(crystal$Q_MAE),
    stringsAsFactors = FALSE
  )
})
comparison_summary <- do.call(rbind, comparison_rows)
utils::write.csv(
  comparison_summary,
  file.path(output_directory, "comparison_summary.csv"),
  row.names = FALSE
)

if (!is.null(duplicate_crystal_file)) {
  duplicate_metrics <- readRDS(duplicate_crystal_file)
  if (anyDuplicated(duplicate_metrics[c("K", "repetition")])) {
    stop("Duplicate K/repetition keys in ", duplicate_crystal_file)
  }
  duplicate_run <- list(metrics = duplicate_metrics)
  if (!identical(
    crystal_run$metrics[key_columns],
    duplicate_run$metrics[key_columns]
  )) {
    stop("Duplicate CRYSTAL run has different replicate keys.")
  }
  reproducibility_rows <- lapply(sort(unique(crystal_data$K)), function(K) {
    current <- crystal_run$metrics$K == K
    duplicate <- duplicate_run$metrics$K == K
    data.frame(
      K = K,
      selected_run_time_mean = mean(crystal_run$metrics$crystal_time[current]),
      duplicate_run_time_mean = mean(duplicate_run$metrics$crystal_time[duplicate]),
      relative_mean_difference = (
        mean(duplicate_run$metrics$crystal_time[duplicate]) /
          mean(crystal_run$metrics$crystal_time[current]) - 1
      ),
      replicate_runtime_correlation = stats::cor(
        crystal_run$metrics$crystal_time[current],
        duplicate_run$metrics$crystal_time[duplicate]
      ),
      A_MAE_identical = identical(
        crystal_run$metrics$A_CRYSTAL_err[current],
        duplicate_run$metrics$A_CRYSTAL_err[duplicate]
      ),
      Q_MAE_identical = identical(
        crystal_run$metrics$Q_CRYSTAL_err[current],
        duplicate_run$metrics$Q_CRYSTAL_err[duplicate]
      ),
      Theta_MAE_max_absolute_difference = max(abs(
        crystal_run$metrics$Theta_CRYSTAL_err[current] -
          duplicate_run$metrics$Theta_CRYSTAL_err[duplicate]
      )),
      stringsAsFactors = FALSE
    )
  })
  utils::write.csv(
    do.call(rbind, reproducibility_rows),
    file.path(output_directory, "crystal_runtime_reproducibility.csv"),
    row.names = FALSE
  )
}

# Publication plotting constants from PLOTTING_STYLE.md and the executable
# reference plot_recent_linear_general_theta_simulations.R.
FIGURE_WIDTH_IN <- 12
PANEL_HEIGHT_TO_WIDTH <- 5 / 6
BASE_TITLE_SIZE_PT <- 28
BASE_AXIS_TITLE_SIZE_PT <- 20
BASE_AXIS_TEXT_SIZE_PT <- 14
SET1_BLUE <- "#377EB8"

figure_height <- function(row_count, column_count) {
  FIGURE_WIDTH_IN * row_count / column_count * PANEL_HEIGHT_TO_WIDTH
}

plot_theme <- ggplot2::theme_minimal(base_size = 18) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(
      hjust = 0.5,
      size = BASE_TITLE_SIZE_PT,
      face = "bold",
      margin = ggplot2::margin(b = 8)
    ),
    axis.title.x = ggplot2::element_text(
      size = BASE_AXIS_TITLE_SIZE_PT,
      face = "bold"
    ),
    axis.title.y = ggplot2::element_text(size = BASE_AXIS_TITLE_SIZE_PT),
    axis.text.x = ggplot2::element_text(size = BASE_AXIS_TEXT_SIZE_PT),
    axis.text.y = ggplot2::element_text(size = BASE_AXIS_TEXT_SIZE_PT),
    panel.grid.major = ggplot2::element_line(colour = "grey88", linewidth = 0.5),
    panel.grid.minor = ggplot2::element_blank(),
    panel.border = ggplot2::element_blank(),
    legend.position = "none",
    plot.margin = ggplot2::margin(10, 14, 10, 16)
  )

metric_limits <- function(values, include_zero) {
  values <- values[is.finite(values)]
  if (!length(values)) stop("A requested metric has no finite values.")
  if (isTRUE(include_zero)) {
    upper <- max(values)
    return(if (upper == 0) c(0, 1e-4) else c(0, upper * 1.08))
  }
  limits <- range(values)
  span <- diff(limits)
  padding <- if (span > 0) 0.10 * span else max(1e-4, abs(limits[[1L]]) * 0.05)
  c(max(0, limits[[1L]] - padding), limits[[2L]] + padding)
}

make_boxplot <- function(data, metric, title, y_title, include_zero = TRUE) {
  ggplot2::ggplot(data, ggplot2::aes(x = K_factor, y = .data[[metric]])) +
    ggplot2::geom_boxplot(
      width = 0.66,
      linewidth = 0.75,
      outlier.size = 1.5,
      outlier.alpha = 0.65,
      fill = SET1_BLUE
    ) +
    ggplot2::scale_y_continuous(
      limits = metric_limits(data[[metric]], include_zero),
      expand = ggplot2::expansion(mult = c(0.02, 0.05))
    ) +
    ggplot2::labs(x = expression(K), y = y_title, title = title) +
    plot_theme
}

crystal_panels <- list(
  make_boxplot(crystal_data, "runtime_seconds", "Runtime", "Seconds"),
  make_boxplot(crystal_data, "A_MAE", expression(hat(A)), "MAE"),
  make_boxplot(
    transform(crystal_data, Theta_MAE_x1000 = 1000 * Theta_MAE),
    "Theta_MAE_x1000", expression(hat(Theta)),
    expression("MAE (" * 10^{
      -3
    } * ")"),
    include_zero = FALSE
  )
)
acdm_panels <- list(
  make_boxplot(acdm_data, "runtime_seconds", NULL, "Seconds"),
  make_boxplot(acdm_data, "A_MAE", NULL, "MAE"),
  make_boxplot(
    transform(acdm_data, Theta_MAE_x1000 = 1000 * Theta_MAE),
    "Theta_MAE_x1000", NULL,
    expression("MAE (" * 10^{
      -3
    } * ")"),
    include_zero = FALSE
  )
)

crystal_row <- cowplot::plot_grid(
  plotlist = crystal_panels,
  nrow = 1L,
  ncol = 3L,
  align = "hv",
  axis = "tblr"
)
acdm_row <- cowplot::plot_grid(
  plotlist = acdm_panels,
  nrow = 1L,
  ncol = 3L,
  align = "hv",
  axis = "tblr"
)
add_method_label <- function(row_plot, label) {
  cowplot::ggdraw() +
    cowplot::draw_plot(row_plot, x = 0.045, y = 0, width = 0.955, height = 1) +
    cowplot::draw_label(
      label,
      x = 0.014,
      y = 0.5,
      angle = 90,
      size = BASE_AXIS_TITLE_SIZE_PT,
      fontface = "bold"
    )
}
comparison_figure <- cowplot::plot_grid(
  add_method_label(crystal_row, "CRYSTAL"),
  add_method_label(acdm_row, "ACDM/MMLE"),
  nrow = 2L,
  ncol = 1L,
  align = "v",
  axis = "lr"
)
comparison_figure_path <- file.path(
  output_directory,
  "crystal_acdm_2identity_runtime_A_Theta_boxplots.pdf"
)
ggplot2::ggsave(
  comparison_figure_path,
  comparison_figure,
  device = grDevices::pdf,
  width = FIGURE_WIDTH_IN,
  height = figure_height(2, 3),
  units = "in",
  limitsize = FALSE,
  useDingbats = FALSE
)

q_plot <- make_boxplot(
  crystal_data,
  "Q_MAE",
  expression("CRYSTAL " * hat(Q)),
  "MAE",
  include_zero = TRUE
)
q_figure_path <- file.path(output_directory, "crystal_2identity_Q_MAE_boxplot.pdf")
ggplot2::ggsave(
  q_figure_path,
  q_plot,
  device = grDevices::pdf,
  width = 6,
  height = 5,
  units = "in",
  limitsize = FALSE,
  useDingbats = FALSE
)

writeLines(
  c(
    paste0("Combined CRYSTAL and ACDM source: ", results_file),
    paste0("Output: ", output_directory),
    paste0("Rows analyzed: ", nrow(combined_data)),
    paste0("All CRYSTAL fits successful: ", all(crystal_run$metrics$crystal_success)),
    paste0("All ACDM fits successful: ", all(acdm_run$metrics$mmle_success)),
    paste0("Matched K/repetition/seed keys: TRUE")
  ),
  file.path(output_directory, "analysis_manifest.txt")
)

message("Analysis written to: ", output_directory)
message("Comparison figure: ", comparison_figure_path)
message("Q figure: ", q_figure_path)
