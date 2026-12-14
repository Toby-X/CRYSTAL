# ============================================================================
# 1. USER SETTINGS -- edit these values in an interactive R session.
# ============================================================================
OUTPUT_DIRECTORY <- "output/figures/generated/simulation/parameter_estimation_and_comparison/weak_signal/weak_signal_analyze_weak_signal_no_intercept"
RESULTS_FILE <- "output/simulation/parameter_estimation_and_comparison/weak_signal/poisson_without_intercept.rds"

# ============================================================================
# 2. SETUP -- use reproducibility_materials as the working directory.
# ============================================================================
dir.create(OUTPUT_DIRECTORY, recursive = TRUE, showWarnings = FALSE)

# ============================================================================
# 3. EXPERIMENT / ANALYSIS -- preserve the paper's settings and seed rules.
# ============================================================================

# This figure reports theta_jk = X_jk / s, where X_jk is exponential and s is
# 1, 2, 5, or 10.

metrics_file <- normalizePath(RESULTS_FILE, mustWork = TRUE)
if (!file.exists(metrics_file)) {
  stop("Missing ", metrics_file, ". Run the simulation first.")
}

required_packages <- c("cowplot", "ggplot2")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1L), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("Install the required package(s): ", paste(missing_packages, collapse = ", "))
}

expected_divisors <- c(1, 2, 5, 10)

metrics <- readRDS(metrics_file)
required_columns <- c(
  "theta_scale", "success", "repetition", "A_entry_error",
  "A_row_error", "Theta_RMSE", "Theta_relative_RMSE"
)
missing_columns <- setdiff(required_columns, names(metrics))
if (length(missing_columns)) {
  stop("Missing metrics: ", paste(missing_columns, collapse = ", "))
}

metrics <- metrics[metrics$success, required_columns, drop = FALSE]
metrics$divisor_s <- as.numeric(metrics$theta_scale)
metrics$divisor_factor <- factor(
  metrics$divisor_s,
  levels = expected_divisors,
  labels = as.character(expected_divisors)
)

boxplot_data_path <- file.path(OUTPUT_DIRECTORY, "theta_divisor_boxplot_data.csv")
utils::write.csv(metrics, boxplot_data_path, row.names = FALSE)

# Publication plotting constants follow PLOTTING_STYLE.md.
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

zero_based_limits <- function(values) {
  values <- values[is.finite(values)]
  if (!length(values)) stop("A requested metric has no finite values.")
  upper <- max(values)
  if (upper == 0) c(0, 1e-4) else c(0, upper * 1.08)
}

make_boxplot <- function(data, metric, title, y_title) {
  ggplot2::ggplot(
    data,
    ggplot2::aes(x = divisor_factor, y = .data[[metric]])
  ) +
    ggplot2::geom_boxplot(
      width = 0.66,
      linewidth = 0.75,
      outlier.size = 1.5,
      outlier.alpha = 0.65,
      fill = SET1_BLUE
    ) +
    ggplot2::scale_y_continuous(
      limits = zero_based_limits(data[[metric]]),
      expand = ggplot2::expansion(mult = c(0.02, 0.05))
    ) +
    ggplot2::labs(x = expression(s), y = y_title, title = title) +
    plot_theme
}

absolute_panels <- list(
  make_boxplot(metrics, "A_entry_error", expression(bold(A)), "MAE"),
  make_boxplot(metrics, "Theta_RMSE", expression(Theta), "RMSE")
)
diagnostic_panels <- list(
  make_boxplot(metrics, "A_row_error", expression(bold(A)), "Row error"),
  make_boxplot(metrics, "Theta_relative_RMSE", expression(Theta), "Relative RMSE")
)
requested_panels <- list(
  make_boxplot(metrics, "A_entry_error", expression(bold(A)), "MAE"),
  make_boxplot(metrics, "Theta_relative_RMSE", expression(Theta), "Relative RMSE")
)

absolute_figure <- cowplot::plot_grid(
  plotlist = absolute_panels,
  nrow = 1L,
  ncol = 2L,
  align = "hv",
  axis = "tblr"
)
diagnostic_figure <- cowplot::plot_grid(
  plotlist = diagnostic_panels,
  nrow = 1L,
  ncol = 2L,
  align = "hv",
  axis = "tblr"
)
requested_figure <- cowplot::plot_grid(
  plotlist = requested_panels,
  nrow = 1L,
  ncol = 2L,
  align = "hv",
  axis = "tblr"
)

figure_directory <- file.path(OUTPUT_DIRECTORY, "figures")
dir.create(figure_directory, recursive = TRUE, showWarnings = FALSE)
absolute_pdf <- file.path(
  figure_directory,
  "poisson_dense_no_intercept_theta_divisor_K15_absolute_boxplots.pdf"
)
diagnostic_pdf <- file.path(
  figure_directory,
  "poisson_dense_no_intercept_theta_divisor_K15_diagnostic_boxplots.pdf"
)
requested_pdf <- file.path(
  figure_directory,
  "poisson_dense_no_intercept_theta_divisor_K15_A_MAE_relative_Theta_RMSE_boxplots.pdf"
)

save_figure <- function(figure, pdf_path) {
  png_path <- sub("[.]pdf$", ".png", pdf_path)
  ggplot2::ggsave(
    filename = pdf_path,
    plot = figure,
    device = grDevices::pdf,
    width = FIGURE_WIDTH_IN,
    height = figure_height(1, 2),
    units = "in",
    limitsize = FALSE,
    useDingbats = FALSE
  )
  ggplot2::ggsave(
    filename = png_path,
    plot = figure,
    width = FIGURE_WIDTH_IN,
    height = figure_height(1, 2),
    units = "in",
    dpi = 180,
    limitsize = FALSE
  )
  c(pdf = pdf_path, png = png_path)
}

absolute_paths <- save_figure(absolute_figure, absolute_pdf)
diagnostic_paths <- save_figure(diagnostic_figure, diagnostic_pdf)
requested_paths <- save_figure(requested_figure, requested_pdf)

cat("Wrote ", paste(absolute_paths, collapse = " and "), "\n", sep = "")
cat("Wrote ", paste(diagnostic_paths, collapse = " and "), "\n", sep = "")
cat("Wrote ", paste(requested_paths, collapse = " and "), "\n", sep = "")
