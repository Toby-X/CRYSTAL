# ============================================================================
# 1. USER SETTINGS -- edit these values in an interactive R session.
# ============================================================================
OUTPUT_DIRECTORY <- "output/figures/generated/simulation/parameter_estimation_and_comparison/correlated_loadings/plot_poisson_rho03_both_regimes_combined_N_K"

# ============================================================================
# 2. SETUP -- use reproducibility_materials as the working directory.
# ============================================================================
dir.create(OUTPUT_DIRECTORY, recursive = TRUE, showWarnings = FALSE)

# ============================================================================
# 3. EXPERIMENT / ANALYSIS -- preserve the paper's settings and seed rules.
# ============================================================================


# Combined publication-style boxplots for the rho = 0.3 Poisson simulations.
# Outputs:
#   * a 1 x 4 no-intercept figure (A and Theta; varying N and varying K);
#   * a 2 x 3 with-intercept figure (d, A, and Theta; varying N and varying K).

required_packages <- c("cowplot", "ggplot2")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1L), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("Install the required package(s): ", paste(missing_packages, collapse = ", "))
}

results_directory <- "output/simulation"

suite_directory <- file.path(
  results_directory,
  "parameter_estimation_and_comparison",
  "correlated_loadings"
)
suite_paths <- list(
  vary_N = file.path(suite_directory, c("without_intercept_vary_N.rds", "with_intercept_vary_N.rds")),
  vary_K = file.path(suite_directory, c("without_intercept_vary_K.rds", "with_intercept_vary_K.rds"))
)
output_directory <- OUTPUT_DIRECTORY
dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)

required_columns <- c(
  "regime", "N", "J", "K", "target_rho", "repetition", "success",
  "A_entry_error", "Theta_RMSE", "d_RMSE"
)
base_required_columns <- setdiff(required_columns, "d_RMSE")

suite_data <- list(vary_N = suite_paths$vary_N, vary_K = suite_paths$vary_K)
for (design in names(suite_data)) {
  paths <- suite_data[[design]]
  if (any(!file.exists(paths))) {
    stop("Missing result file(s): ", paste(paths[!file.exists(paths)], collapse = ", "))
  }
  pieces <- lapply(paths, function(path) {
    rows <- readRDS(path)
    piece_required_columns <- base_required_columns
    if (any(rows$regime == "with_intercept")) {
      piece_required_columns <- required_columns
    }
    absent_columns <- setdiff(piece_required_columns, names(rows))
    if (length(absent_columns)) {
      stop("Missing metric column(s) in ", path, ": ", paste(absent_columns, collapse = ", "))
    }
    if (!"d_RMSE" %in% names(rows)) rows$d_RMSE <- NA_real_
    rows[, required_columns, drop = FALSE]
  })
  metrics <- do.call(rbind, pieces)
  metrics$success <- toupper(as.character(metrics$success)) %in% c("TRUE", "T", "1")
  if (any(!metrics$success)) {
    warning(sum(!metrics$success), " unsuccessful replication(s) omitted from ", paste(paths, collapse = ", "))
  }
  metrics <- metrics[metrics$success, , drop = FALSE]
  if (!nrow(metrics)) stop("No successful replications in: ", paste(paths, collapse = ", "))
  stopifnot(
    all(metrics$N == metrics$J),
    all(abs(metrics$target_rho - 0.3) < 1e-12),
    identical(sort(unique(metrics$regime)), c("no_intercept", "with_intercept"))
  )

  if (design == "vary_N") {
    settings <- c(1000L, 1500L, 2000L, 5000L)
    stopifnot(nrow(metrics) == 800L, all(metrics$K == 15L), identical(sort(unique(as.integer(metrics$N))), settings))
    counts <- table(metrics$regime, metrics$N)
    metrics$setting <- factor(metrics$N, levels = settings, labels = c("1k", "1.5k", "2k", "5k"))
  } else {
    settings <- c(10L, 15L, 20L)
    stopifnot(nrow(metrics) == 600L, all(metrics$N == 2000L), identical(sort(unique(as.integer(metrics$K))), settings))
    counts <- table(metrics$regime, metrics$K)
    metrics$setting <- factor(metrics$K, levels = settings, labels = as.character(settings))
  }
  if (any(counts != 100L)) {
    stop("Expected exactly 100 successful replications per regime and setting in ", paste(paths, collapse = ", "))
  }
  metrics$design <- design
  suite_data[[design]] <- metrics
}

vary_N <- suite_data$vary_N
vary_K <- suite_data$vary_K

no_N <- vary_N[vary_N$regime == "no_intercept", , drop = FALSE]
no_K <- vary_K[vary_K$regime == "no_intercept", , drop = FALSE]
with_N <- vary_N[vary_N$regime == "with_intercept", , drop = FALSE]
with_K <- vary_K[vary_K$regime == "with_intercept", , drop = FALSE]

if (any(!is.na(c(no_N$d_RMSE, no_K$d_RMSE)))) {
  stop("No-intercept d_RMSE values should all be NA.")
}
if (any(!is.finite(c(with_N$d_RMSE, with_K$d_RMSE)))) {
  stop("With-intercept d_RMSE values must all be finite.")
}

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
  padding <- if (span > 0) {
    0.10 * span
  } else {
    max(1e-4, abs(limits[[1L]]) * 0.05)
  }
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
    "MAE",
    include_zero = TRUE
  ),
  make_boxplot(
    no_N, "Theta_RMSE", expression(Theta), expression(N),
    "RMSE",
    include_zero = TRUE
  ),
  make_boxplot(
    no_K, "A_entry_error", expression(bold(A)), expression(K),
    "MAE",
    include_zero = TRUE
  ),
  make_boxplot(
    no_K, "Theta_RMSE", expression(Theta), expression(K),
    "RMSE",
    include_zero = FALSE
  )
)

# Match the approved compact 1 x 4 response-letter template without changing
# the companion 2 x 3 figure's publication typography.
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
    with_N, "d_RMSE", expression(bold(d)), expression(N),
    "RMSE",
    include_zero = FALSE
  ),
  make_boxplot(
    with_N, "A_entry_error", expression(bold(A)), expression(N),
    "MAE",
    include_zero = TRUE
  ),
  make_boxplot(
    with_N, "Theta_RMSE", expression(Theta), expression(N),
    "RMSE",
    include_zero = FALSE
  ),
  make_boxplot(
    with_K, "d_RMSE", NULL, expression(K),
    "RMSE",
    include_zero = FALSE
  ),
  make_boxplot(
    with_K, "A_entry_error", NULL, expression(K),
    "MAE",
    include_zero = TRUE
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
  "poisson_rho03_no_intercept_combined_vary_N_K_1x4_boxplots.pdf"
)
with_intercept_path <- file.path(
  output_directory,
  "poisson_rho03_with_intercept_combined_vary_N_K_2x3_boxplots.pdf"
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

plot_data_columns <- unique(c(names(vary_N), names(vary_K)))
plot_data_pieces <- lapply(list(vary_N, vary_K), function(piece) {
  for (column in setdiff(plot_data_columns, names(piece))) piece[[column]] <- NA
  piece[, plot_data_columns, drop = FALSE]
})
utils::write.csv(
  do.call(rbind, plot_data_pieces),
  file.path(output_directory, "poisson_rho03_combined_vary_N_K_boxplot_data.csv"),
  row.names = FALSE
)

message("Saved: ", no_intercept_path)
message("Saved: ", with_intercept_path)
