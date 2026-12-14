# Run interactively with reproducibility_materials as the working directory.

# ============================================================================
# 1. USER SETTINGS
# ============================================================================
INPUT_FILE <- "output/simulation/parameter_estimation_and_comparison/bernoulli_parameter_estimation.rds"
OUTPUT_DIRECTORY <- "output/figures/generated/simulation/parameter_estimation_and_comparison/bernoulli"

# ============================================================================
# 2. SETUP AND SAVED-RESULT INPUT
# ============================================================================
required_packages <- c("cowplot", "ggplot2")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1L), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("Install the required package(s): ", paste(missing_packages, collapse = ", "))
}
if (!file.exists(INPUT_FILE)) stop("Missing result file: ", INPUT_FILE)
dir.create(OUTPUT_DIRECTORY, recursive = TRUE, showWarnings = FALSE)

metrics <- readRDS(INPUT_FILE)
required_columns <- c(
  "N", "J", "K", "repetition", "success", "A_MAE", "Q_MAE", "Theta_MAE"
)
absent <- setdiff(required_columns, names(metrics))
if (length(absent)) {
  stop("Missing column(s) in ", INPUT_FILE, ": ", paste(absent, collapse = ", "))
}
metrics$success <- toupper(as.character(metrics$success)) %in% c("TRUE", "T", "1")
if (any(!metrics$success)) stop("The plotting input contains failed replications.")
if (anyDuplicated(metrics[c("N", "J", "K", "repetition")])) {
  stop("Duplicate N/J/K/repetition keys in ", INPUT_FILE)
}
if (nrow(metrics) != 3600L || any(table(interaction(metrics$N, metrics$J, metrics$K, drop = TRUE)) != 100L)) {
  stop("Expected 36 settings with 100 replications per setting.")
}
metrics$aspect_ratio <- ifelse(
  metrics$N == metrics$J,
  "N_eq_J",
  ifelse(metrics$J == 5L * metrics$N, "J_eq_5N", "N_eq_5J")
)

# ============================================================================
# 3. ORIGINAL MANUSCRIPT PLOT HELPERS
# ============================================================================
BASE_TITLE_SIZE_PT <- 28
BASE_AXIS_TITLE_SIZE_PT <- 20
BASE_AXIS_TEXT_SIZE_PT <- 14
SET1 <- c("20" = "#E41A1C", "25" = "#377EB8", "30" = "#4DAF4A")

plot_theme <- ggplot2::theme_minimal(base_size = 18) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(
      hjust = 0.5, size = BASE_TITLE_SIZE_PT, face = "bold",
      margin = ggplot2::margin(b = 8)
    ),
    axis.title.x = ggplot2::element_text(size = BASE_AXIS_TITLE_SIZE_PT, face = "bold"),
    axis.title.y = ggplot2::element_text(size = BASE_AXIS_TITLE_SIZE_PT),
    axis.text.x = ggplot2::element_text(size = BASE_AXIS_TEXT_SIZE_PT),
    axis.text.y = ggplot2::element_text(size = BASE_AXIS_TEXT_SIZE_PT),
    panel.grid.major = ggplot2::element_line(colour = "grey88", linewidth = 0.5),
    panel.grid.minor = ggplot2::element_blank(),
    panel.border = ggplot2::element_blank(),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.title = ggplot2::element_text(size = 16),
    legend.text = ggplot2::element_text(size = 14),
    legend.key.width = grid::unit(1.3, "cm"),
    plot.margin = ggplot2::margin(10, 14, 10, 16)
  )

dimension_labels <- function(values) {
  vapply(values, function(value) {
    if (value %% 1000 == 0) {
      return(paste0(value / 1000, "k"))
    }
    if (value > 1000) {
      return(paste0(format(value / 1000, trim = TRUE), "k"))
    }
    as.character(value)
  }, character(1L))
}

prepare_data <- function(data, x_column) {
  x_values <- sort(unique(data[[x_column]]))
  data$setting <- factor(data[[x_column]], levels = x_values, labels = dimension_labels(x_values))
  data$K_factor <- factor(data$K, levels = sort(unique(data$K)))
  data
}

zero_based_limits <- function(values) {
  upper <- max(values[is.finite(values)])
  if (upper == 0) c(0, 1e-4) else c(0, upper * 1.08)
}

local_limits <- function(lower, upper) {
  bounds <- range(c(lower, upper)[is.finite(c(lower, upper))])
  span <- diff(bounds)
  padding <- if (span > 0) 0.10 * span else max(1e-4, abs(bounds[[1L]]) * 0.05)
  c(max(0, bounds[[1L]] - padding), bounds[[2L]] + padding)
}

summarize_metric <- function(data, metric) {
  pieces <- split(data, interaction(data$setting, data$K_factor, drop = TRUE))
  result <- do.call(rbind, lapply(pieces, function(piece) {
    values <- piece[[metric]][is.finite(piece[[metric]])]
    data.frame(
      setting = piece$setting[[1L]], K_factor = piece$K_factor[[1L]],
      mean = mean(values),
      q25 = stats::quantile(values, 0.25, names = FALSE),
      q75 = stats::quantile(values, 0.75, names = FALSE)
    )
  }))
  result$setting <- factor(result$setting, levels = levels(data$setting))
  result$K_factor <- factor(result$K_factor, levels = levels(data$K_factor))
  row.names(result) <- NULL
  result
}

make_A_boxplot <- function(data, x_title) {
  ggplot2::ggplot(data, ggplot2::aes(x = setting, y = A_MAE, fill = K_factor)) +
    ggplot2::geom_boxplot(
      width = 0.66, linewidth = 0.75, outlier.size = 1.5, outlier.alpha = 0.65,
      position = ggplot2::position_dodge2(width = 0.72, preserve = "single")
    ) +
    ggplot2::scale_fill_manual(values = SET1[levels(data$K_factor)], drop = FALSE) +
    ggplot2::scale_y_continuous(
      limits = zero_based_limits(data$A_MAE),
      expand = ggplot2::expansion(mult = c(0.02, 0.05))
    ) +
    ggplot2::labs(x = x_title, y = "MAE", title = expression(bold(A)), fill = expression(K)) +
    plot_theme
}

make_summary_line <- function(data, metric, title, x_title) {
  summary <- summarize_metric(data, metric)
  dodge <- ggplot2::position_dodge(width = 0.44)
  ggplot2::ggplot(
    summary,
    ggplot2::aes(x = setting, y = mean, color = K_factor, group = K_factor)
  ) +
    ggplot2::geom_line(linewidth = 1.15, linetype = "dashed", position = dodge) +
    ggplot2::geom_errorbar(
      ggplot2::aes(ymin = q25, ymax = q75),
      width = 0.24, linewidth = 0.8,
      position = dodge
    ) +
    ggplot2::scale_color_manual(values = SET1[levels(data$K_factor)], drop = FALSE) +
    ggplot2::coord_cartesian(ylim = local_limits(summary$q25, summary$q75)) +
    ggplot2::labs(x = x_title, y = "", title = title, color = expression(K)) +
    plot_theme
}

assemble_figure <- function(panels, legend_source) {
  legend <- cowplot::get_legend(
    legend_source + ggplot2::theme(legend.position = "bottom", legend.justification = "center")
  )
  panels <- lapply(panels, function(panel) panel + ggplot2::theme(legend.position = "none"))
  body <- cowplot::plot_grid(plotlist = panels, nrow = 1L, ncol = 3L, align = "hv", axis = "tblr")
  cowplot::plot_grid(body, legend, ncol = 1L, rel_heights = c(1, 0.19))
}

save_aspect_figure <- function(data, x_column, x_title, filename) {
  data <- prepare_data(data, x_column)
  p_A <- make_A_boxplot(data, x_title)
  figure <- assemble_figure(
    list(
      p_A,
      make_summary_line(data, "Theta_MAE", expression(Theta), x_title),
      make_summary_line(data, "Q_MAE", expression(bold(Q)), x_title)
    ),
    p_A
  )
  ggplot2::ggsave(
    file.path(OUTPUT_DIRECTORY, filename), figure,
    device = grDevices::pdf,
    width = 12, height = 4, units = "in", limitsize = FALSE, useDingbats = FALSE
  )
}

# ============================================================================
# 4. FIGURES
# ============================================================================
save_aspect_figure(
  metrics[metrics$aspect_ratio == "N_eq_J", , drop = FALSE],
  "N", expression(N), "sparse_all_dashed_2identity.pdf"
)
save_aspect_figure(
  metrics[metrics$aspect_ratio == "J_eq_5N", , drop = FALSE],
  "N", expression(N), "sim_sparse_5NJ_2identity.pdf"
)
save_aspect_figure(
  metrics[metrics$aspect_ratio == "N_eq_5J", , drop = FALSE],
  "J", expression(J), "sim_sparse_N5J_2identity.pdf"
)
