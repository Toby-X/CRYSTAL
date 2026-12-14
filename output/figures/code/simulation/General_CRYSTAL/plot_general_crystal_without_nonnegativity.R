# ============================================================================
# 1. USER SETTINGS -- edit these values in an interactive R session.
# ============================================================================
OUTPUT_DIRECTORY <- "output/figures/generated/simulation/General_CRYSTAL/without_nonnegativity/plot_recent_linear_general_theta_simulations"

# ============================================================================
# 2. SETUP -- use reproducibility_materials as the working directory.
# ============================================================================
dir.create(OUTPUT_DIRECTORY, recursive = TRUE, showWarnings = FALSE)

# ============================================================================
# 3. EXPERIMENT / ANALYSIS -- preserve the paper's settings and seed rules.
# ============================================================================

# Manuscript-style boxplots for the newest linear general-Theta simulations.
#
# Data-generating settings:
#   * raw Theta entries: N(0, 3^2);
#   * intercept entries (with-intercept suites): N(0, 1);
#   * exactly two copies of the K x K identity matrix in A;
#   * Gaussian observation noise with variance 1.
#
# Outputs:
#   * a 1 x 4 no-intercept figure (A and Theta; varying N and varying K);
#   * a 2 x 3 with-intercept figure (d, A, and Theta; varying N and varying K).
#
# K = 40 is intentionally excluded to match the figure specification used in
# the supplement. In the with-intercept figure, the d- and Theta-RMSE panels
# use local y-axis ranges instead of starting at zero. The varying-K Theta panel
# in the no-intercept figure also uses a local y-axis range.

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

suite_directory <- file.path(results_directory, "General_CRYSTAL", "without_nonnegativity")
suite_files <- c(
  no_N = file.path(suite_directory, "without_intercept_vary_N.rds"),
  no_K = file.path(suite_directory, "without_intercept_vary_K.rds"),
  with_N = file.path(suite_directory, "with_intercept_vary_N.rds"),
  with_K = file.path(suite_directory, "with_intercept_vary_K.rds")
)
if (any(!file.exists(suite_files))) {
  stop("Missing result file(s): ", paste(suite_files[!file.exists(suite_files)], collapse = ", "))
}

suite_data <- lapply(suite_files, readRDS)
suite_specs <- list(
  no_N = list(regime = "no_intercept", design = "vary_N", settings = c(500L, 1000L, 2000L, 5000L), labels = c("500", "1k", "2k", "5k")),
  no_K = list(regime = "no_intercept", design = "vary_K", settings = c(10L, 20L, 30L), labels = c("10", "20", "30")),
  with_N = list(regime = "with_intercept", design = "vary_N", settings = c(500L, 1000L, 2000L, 5000L), labels = c("500", "1k", "2k", "5k")),
  with_K = list(regime = "with_intercept", design = "vary_K", settings = c(10L, 20L, 30L), labels = c("10", "20", "30"))
)

for (suite_name in names(suite_data)) {
  metrics <- suite_data[[suite_name]]
  specification <- suite_specs[[suite_name]]
  required_columns <- c("N", "J", "K", "repetition", "success", "A_entry_error", "Theta_RMSE")
  if (specification$regime == "with_intercept") {
    required_columns <- c(required_columns, "intercept_RMSE")
  }
  absent <- setdiff(required_columns, names(metrics))
  if (length(absent)) {
    stop("Missing column(s) in ", suite_files[[suite_name]], ": ", paste(absent, collapse = ", "))
  }

  if (specification$design == "vary_N") {
    metrics <- metrics[
      metrics$N %in% specification$settings & metrics$J == metrics$N & metrics$K == 15L, ,
      drop = FALSE
    ]
  } else {
    metrics <- metrics[
      metrics$N == 1000L & metrics$J == 1000L & metrics$K %in% specification$settings, ,
      drop = FALSE
    ]
  }
  metrics$success <- toupper(as.character(metrics$success)) %in% c("TRUE", "T", "1")
  if (any(!metrics$success)) {
    warning(sum(!metrics$success), " unsuccessful replication(s) omitted from ", suite_files[[suite_name]])
  }
  metrics <- metrics[metrics$success, required_columns, drop = FALSE]
  if (!nrow(metrics)) stop("No successful replications in: ", suite_files[[suite_name]])
  counts <- table(if (specification$design == "vary_N") metrics$N else metrics$K)
  if (!identical(as.integer(names(counts)), specification$settings) || any(counts != 100L)) {
    warning("Expected 100 successful replications for every selected setting in ", suite_files[[suite_name]])
  }
  metrics$regime <- specification$regime
  metrics$design <- specification$design
  grouping <- if (specification$design == "vary_N") metrics$N else metrics$K
  metrics$setting <- factor(grouping, levels = specification$settings, labels = specification$labels)
  suite_data[[suite_name]] <- metrics
}

no_N <- suite_data$no_N
no_K <- suite_data$no_K
with_N <- suite_data$with_N
with_K <- suite_data$with_K

# Use the same source width and typography for every composite figure. When
# The manuscript includes the PDFs at the same width, so their effective text
# sizes are therefore identical. Height adapts to nrow/ncol while retaining a
# 6:5 panel aspect ratio.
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

no_intercept_panels <- list(
  make_boxplot(
    no_N, "A_entry_error", expression(bold(A)), expression(N),
    "MAE"
  ),
  make_boxplot(
    no_N, "Theta_RMSE", expression(Theta), expression(N),
    "RMSE"
  ),
  make_boxplot(
    no_K, "A_entry_error", expression(bold(A)), expression(K),
    "MAE"
  ),
  make_boxplot(
    no_K, "Theta_RMSE", expression(Theta), expression(K),
    "RMSE",
    include_zero = FALSE
  )
)

# The 1 x 4 layout needs slightly more compact typography and horizontal
# spacing than the standard multi-row layout. Keep this override local so the
# companion 2 x 3 figure retains the accepted publication settings.
no_intercept_compact_theme <- ggplot2::theme(
  plot.title = ggplot2::element_text(size = 25),
  axis.title.x = ggplot2::element_text(size = 18),
  axis.title.y = ggplot2::element_text(size = 18),
  axis.text.x = ggplot2::element_text(size = 13),
  axis.text.y = ggplot2::element_text(size = 13),
  plot.margin = ggplot2::margin(10, 6, 10, 8)
)
no_intercept_panels <- lapply(
  no_intercept_panels,
  function(panel) panel + no_intercept_compact_theme
)

with_intercept_panels <- list(
  make_boxplot(
    with_N, "intercept_RMSE", expression(bold(d)), expression(N),
    "RMSE",
    include_zero = FALSE
  ),
  make_boxplot(
    with_N, "A_entry_error", expression(bold(A)), expression(N),
    "MAE"
  ),
  make_boxplot(
    with_N, "Theta_RMSE", expression(Theta), expression(N),
    "RMSE",
    include_zero = FALSE
  ),
  make_boxplot(
    with_K, "intercept_RMSE", NULL, expression(K),
    "RMSE",
    include_zero = FALSE
  ),
  make_boxplot(
    with_K, "A_entry_error", NULL, expression(K),
    "MAE"
  ),
  make_boxplot(
    with_K, "Theta_RMSE", NULL, expression(K),
    "RMSE",
    include_zero = FALSE
  )
)

no_intercept_figure <- cowplot::plot_grid(
  plotlist = no_intercept_panels,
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

no_intercept_path <- file.path(
  output_directory,
  "linear_general_theta_no_intercept_1x4_boxplots_thetasd3.pdf"
)
with_intercept_path <- file.path(
  output_directory,
  "linear_general_theta_with_intercept_2x3_boxplots_dsd1_thetasd3.pdf"
)

ggplot2::ggsave(
  no_intercept_path,
  no_intercept_figure,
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

plot_data_pieces <- list(
  transform(no_N, plot_suite = "no_intercept_vary_N"),
  transform(no_K, plot_suite = "no_intercept_vary_K"),
  transform(with_N, plot_suite = "with_intercept_vary_N"),
  transform(with_K, plot_suite = "with_intercept_vary_K")
)
plot_data_columns <- unique(unlist(lapply(plot_data_pieces, names), use.names = FALSE))
plot_data_pieces <- lapply(plot_data_pieces, function(piece) {
  for (column in setdiff(plot_data_columns, names(piece))) piece[[column]] <- NA
  piece[, plot_data_columns, drop = FALSE]
})
all_plot_data <- do.call(rbind, plot_data_pieces)
utils::write.csv(
  all_plot_data,
  file.path(output_directory, "linear_general_theta_boxplot_data.csv"),
  row.names = FALSE
)

message("Saved: ", no_intercept_path)
message("Saved: ", with_intercept_path)
