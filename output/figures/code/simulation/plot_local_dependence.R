# ============================================================================
# 1. USER SETTINGS -- edit these values in an interactive R session.
# ============================================================================
OUTPUT_DIRECTORY <- "output/figures/generated/simulation/local_dependence/plot_selected_bernoulli_blockwise_local_dependence_simulations"

# ============================================================================
# 2. SETUP -- use reproducibility_materials as the working directory.
# ============================================================================
dir.create(OUTPUT_DIRECTORY, recursive = TRUE, showWarnings = FALSE)

# ============================================================================
# 3. EXPERIMENT / ANALYSIS -- preserve the paper's settings and seed rules.
# ============================================================================


# Publication-style boxplots for the selected block-dependent Bernoulli
# simulations. Styling and PDF export settings are copied from
# plot_recent_linear_general_theta_simulations.R; only the data sources and
# requested slices differ.
#
# Outputs:
#   * a 1 x 4 without-intercept figure:
#       - varying N = J at fixed K = 20;
#       - varying K at fixed N = J = 1000.
#   * a 2 x 3 with-intercept figure:
#       - varying N = J at fixed K = 12, excluding N = J = 500;
#       - varying K at fixed N = J = 1500.

required_packages <- c("cowplot", "ggplot2")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1L), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("Install the required package(s): ", paste(missing_packages, collapse = ", "))
}

results_directory <- "output/simulation"
output_directory <- OUTPUT_DIRECTORY
dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)

suite_directory <- file.path(results_directory, "local_dependence")
without_path <- file.path(suite_directory, "without_intercept.rds")
with_path <- file.path(suite_directory, "with_intercept.rds")
if (any(!file.exists(c(without_path, with_path)))) {
  stop("Missing result file(s): ", paste(c(without_path, with_path)[!file.exists(c(without_path, with_path))], collapse = ", "))
}
without_all <- readRDS(without_path)
with_all <- readRDS(with_path)
result_sets <- list(without_intercept = without_all, with_intercept = with_all)
for (regime in names(result_sets)) {
  metrics <- result_sets[[regime]]
  row.names(metrics) <- NULL
  metrics$aspect_ratio <- ifelse(
    metrics$N == metrics$J, "N_eq_J",
    ifelse(metrics$J == 5L * metrics$N, "J_eq_5N", "N_eq_5J")
  )
  required_columns <- c("N", "J", "K", "repetition", "success", "A_entry_error", "Theta_MAE")
  if (regime == "with_intercept") required_columns <- c(required_columns, "d_RMSE")
  absent <- setdiff(required_columns, names(metrics))
  if (length(absent)) stop("Missing column(s): ", paste(absent, collapse = ", "))
  if (any(!metrics$success)) stop("At least one selected result set contains failures.")
  if (any(table(interaction(metrics$N, metrics$J, metrics$K, drop = TRUE)) != 100L)) {
    stop("Expected 100 successful replications in every setting.")
  }
  result_sets[[regime]] <- metrics
}
without_all <- result_sets$without_intercept
with_all <- result_sets$with_intercept

without_N <- without_all[
  without_all$aspect_ratio == "N_eq_J" & without_all$K == 20L, ,
  drop = FALSE
]
without_K <- without_all[
  without_all$aspect_ratio == "N_eq_J" &
    without_all$N == 1000L & without_all$J == 1000L, ,
  drop = FALSE
]
with_N <- with_all[
  with_all$aspect_ratio == "N_eq_J" &
    with_all$K == 12L & with_all$N != 500L, ,
  drop = FALSE
]
with_K <- with_all[
  with_all$aspect_ratio == "N_eq_J" &
    with_all$N == 1500L & with_all$J == 1500L, ,
  drop = FALSE
]

selected_slices <- list(without_N = without_N, without_K = without_K, with_N = with_N, with_K = with_K)
slice_specs <- list(
  without_N = list(grouping = "N", levels = c(500L, 1000L, 1500L, 2000L)),
  without_K = list(grouping = "K", levels = c(20L, 25L, 30L)),
  with_N = list(grouping = "N", levels = c(1000L, 1500L, 2000L, 4000L)),
  with_K = list(grouping = "K", levels = c(10L, 12L, 15L))
)
for (slice_name in names(selected_slices)) {
  data <- selected_slices[[slice_name]]
  specification <- slice_specs[[slice_name]]
  observed_levels <- sort(unique(data[[specification$grouping]]))
  if (!identical(observed_levels, specification$levels)) {
    stop(slice_name, " has unexpected settings: ", paste(observed_levels, collapse = ", "))
  }
  if (any(table(data[[specification$grouping]]) != 100L)) {
    stop(slice_name, " does not have 100 rows per setting.")
  }
}

without_N$setting <- factor(
  without_N$N,
  levels = c(500L, 1000L, 1500L, 2000L),
  labels = c("500", "1k", "1.5k", "2k")
)
without_K$setting <- factor(
  without_K$K,
  levels = c(20L, 25L, 30L),
  labels = c("20", "25", "30")
)
with_N$setting <- factor(
  with_N$N,
  levels = c(1000L, 1500L, 2000L, 4000L),
  labels = c("1k", "1.5k", "2k", "4k")
)
with_K$setting <- factor(
  with_K$K,
  levels = c(10L, 12L, 15L),
  labels = c("10", "12", "15")
)

# The constants, theme, boxplot geometry, scales, composite layout, and PDF
# settings below are unchanged from plot_recent_linear_general_theta_simulations.R.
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
    axis.title.y = ggplot2::element_text(
      size = BASE_AXIS_TITLE_SIZE_PT
    ),
    axis.text.x = ggplot2::element_text(size = BASE_AXIS_TEXT_SIZE_PT),
    axis.text.y = ggplot2::element_text(size = BASE_AXIS_TEXT_SIZE_PT),
    panel.grid.major = ggplot2::element_line(
      colour = "grey88",
      linewidth = 0.5
    ),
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

make_boxplot <- function(data, metric, title, x_title, y_title,
                         include_zero = TRUE) {
  ggplot2::ggplot(
    data,
    ggplot2::aes(x = setting, y = .data[[metric]])
  ) +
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
    ggplot2::labs(x = x_title, y = y_title, title = title) +
    plot_theme
}

without_intercept_panels <- list(
  make_boxplot(
    without_N, "A_entry_error", expression(bold(A)), expression(N),
    "MAE"
  ),
  make_boxplot(
    without_N, "Theta_MAE", expression(Theta), expression(N),
    "MAE"
  ),
  make_boxplot(
    without_K, "A_entry_error", expression(bold(A)), expression(K),
    "MAE"
  ),
  make_boxplot(
    without_K, "Theta_MAE", expression(Theta), expression(K),
    "MAE",
    include_zero = FALSE
  )
)

# Match the approved compact 1 x 4 response-letter template without changing
# the companion 2 x 3 figure's publication typography.
without_intercept_compact_theme <- ggplot2::theme(
  plot.title = ggplot2::element_text(size = 25),
  axis.title.x = ggplot2::element_text(size = 18),
  axis.title.y = ggplot2::element_text(size = 18),
  axis.text.x = ggplot2::element_text(size = 13),
  axis.text.y = ggplot2::element_text(size = 13),
  plot.margin = ggplot2::margin(10, 6, 10, 8)
)
without_intercept_panels <- lapply(
  without_intercept_panels,
  function(panel) panel + without_intercept_compact_theme
)

with_intercept_panels <- list(
  make_boxplot(
    with_N, "d_RMSE", expression(bold(d)), expression(N),
    "RMSE",
    include_zero = FALSE
  ),
  make_boxplot(
    with_N, "A_entry_error", expression(bold(A)), expression(N),
    "MAE"
  ),
  make_boxplot(
    with_N, "Theta_MAE", expression(Theta), expression(N),
    "MAE",
    include_zero = FALSE
  ),
  make_boxplot(
    with_K, "d_RMSE", NULL, expression(K),
    "RMSE",
    include_zero = FALSE
  ),
  make_boxplot(
    with_K, "A_entry_error", NULL, expression(K),
    "MAE"
  ),
  make_boxplot(
    with_K, "Theta_MAE", NULL, expression(K),
    "MAE",
    include_zero = FALSE
  )
)

without_intercept_figure <- cowplot::plot_grid(
  plotlist = without_intercept_panels,
  nrow = 1L,
  ncol = 4L,
  align = "hv",
  axis = "tblr"
)
with_intercept_figure <- cowplot::plot_grid(
  plotlist = with_intercept_panels,
  nrow = 2L,
  ncol = 3L,
  align = "hv",
  axis = "tblr"
)

without_intercept_path <- file.path(
  output_directory,
  "bernoulli_blockwise_without_intercept_selected_1x4_boxplots.pdf"
)
with_intercept_path <- file.path(
  output_directory,
  "bernoulli_blockwise_with_intercept_selected_2x3_boxplots.pdf"
)

ggplot2::ggsave(
  without_intercept_path,
  without_intercept_figure,
  device = grDevices::pdf,
  width = FIGURE_WIDTH_IN,
  height = figure_height(1, 4),
  units = "in",
  limitsize = FALSE,
  useDingbats = FALSE
)
ggplot2::ggsave(
  with_intercept_path,
  with_intercept_figure,
  device = grDevices::pdf,
  width = FIGURE_WIDTH_IN,
  height = figure_height(2, 3),
  units = "in",
  limitsize = FALSE,
  useDingbats = FALSE
)

message("Saved: ", without_intercept_path)
message("Saved: ", with_intercept_path)
