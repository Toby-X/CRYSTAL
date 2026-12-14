# Run interactively with reproducibility_materials as the working directory.

# ============================================================================
# 1. USER SETTINGS
# ============================================================================
INPUT_FILE <- "output/simulation/parameter_estimation_and_comparison/poisson/sparse_with_intercept.rds"
OUTPUT_DIRECTORY <- "output/figures/generated/simulation/parameter_estimation_and_comparison/poisson/sparse_with_intercept"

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
required_columns <- c("N", "J", "K", "repetition", "success", "d_MAE", "A_MAE", "Q_MAE")
absent <- setdiff(required_columns, names(metrics))
if (length(absent)) stop("Missing column(s) in ", INPUT_FILE, ": ", paste(absent, collapse = ", "))
theta_column <- if ("Theta_RMSE" %in% names(metrics)) {
  "Theta_RMSE"
} else if ("Theta_MAE" %in% names(metrics)) {
  "Theta_MAE"
} else {
  stop("Missing Theta_RMSE or Theta_MAE in ", INPUT_FILE)
}
metrics$success <- toupper(as.character(metrics$success)) %in% c("TRUE", "T", "1")
if (any(!metrics$success)) stop("The plotting input contains failed replications.")
if (anyDuplicated(metrics[c("N", "J", "K", "repetition")])) stop("Duplicate result keys in ", INPUT_FILE)
if (nrow(metrics) != 1200L || any(metrics$N != metrics$J) ||
  any(table(interaction(metrics$N, metrics$J, metrics$K, drop = TRUE)) != 100L)) {
  stop("Expected 12 balanced settings with 100 replications per setting.")
}

# ============================================================================
# 3. ORIGINAL MANUSCRIPT PLOT HELPERS
# ============================================================================
BASE_TITLE_SIZE_PT <- 28
BASE_AXIS_TITLE_SIZE_PT <- 20
BASE_AXIS_TEXT_SIZE_PT <- 14
SET1 <- c("10" = "#E41A1C", "12" = "#377EB8", "15" = "#4DAF4A")

plot_theme <- ggplot2::theme_minimal(base_size = 18) + ggplot2::theme(
  plot.title = ggplot2::element_text(hjust = 0.5, size = BASE_TITLE_SIZE_PT, face = "bold", margin = ggplot2::margin(b = 8)),
  axis.title.x = ggplot2::element_text(size = BASE_AXIS_TITLE_SIZE_PT, face = "bold"),
  axis.title.y = ggplot2::element_text(size = BASE_AXIS_TITLE_SIZE_PT),
  axis.text.x = ggplot2::element_text(size = BASE_AXIS_TEXT_SIZE_PT),
  axis.text.y = ggplot2::element_text(size = BASE_AXIS_TEXT_SIZE_PT),
  panel.grid.major = ggplot2::element_line(colour = "grey88", linewidth = 0.5),
  panel.grid.minor = ggplot2::element_blank(), panel.border = ggplot2::element_blank(),
  legend.position = "bottom", legend.direction = "horizontal",
  legend.title = ggplot2::element_text(size = 16), legend.text = ggplot2::element_text(size = 14),
  legend.key.width = grid::unit(1.3, "cm"), plot.margin = ggplot2::margin(10, 14, 10, 16)
)

metrics$setting <- factor(metrics$N, levels = sort(unique(metrics$N)), labels = c("500", "1k", "1.5k", "2k"))
metrics$K_factor <- factor(metrics$K, levels = sort(unique(metrics$K)))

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

summarize_metric <- function(metric) {
  pieces <- split(metrics, interaction(metrics$setting, metrics$K_factor, drop = TRUE))
  result <- do.call(rbind, lapply(pieces, function(piece) {
    values <- piece[[metric]][is.finite(piece[[metric]])]
    data.frame(
      setting = piece$setting[[1L]], K_factor = piece$K_factor[[1L]], mean = mean(values),
      q25 = stats::quantile(values, 0.25, names = FALSE), q75 = stats::quantile(values, 0.75, names = FALSE)
    )
  }))
  result$setting <- factor(result$setting, levels = levels(metrics$setting))
  result$K_factor <- factor(result$K_factor, levels = levels(metrics$K_factor))
  result
}

make_summary_line <- function(metric, title, x_title = expression(N), y_title = "") {
  summary <- summarize_metric(metric)
  dodge <- ggplot2::position_dodge(width = 0.44)
  ggplot2::ggplot(summary, ggplot2::aes(x = setting, y = mean, color = K_factor, group = K_factor)) +
    ggplot2::geom_line(linewidth = 1.15, linetype = "dashed", position = dodge) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = q25, ymax = q75), width = 0.24, linewidth = 0.8, position = dodge) +
    ggplot2::scale_color_manual(values = SET1[levels(metrics$K_factor)], drop = FALSE) +
    ggplot2::coord_cartesian(ylim = local_limits(summary$q25, summary$q75)) +
    ggplot2::labs(x = x_title, y = y_title, title = title, color = expression(K)) +
    plot_theme
}

# ============================================================================
# 4. FIGURE
# ============================================================================
p_d <- make_summary_line("d_MAE", expression(bold(d)), "", "MAE")
p_A <- ggplot2::ggplot(metrics, ggplot2::aes(x = setting, y = A_MAE, fill = K_factor)) +
  ggplot2::geom_boxplot(
    width = 0.66, linewidth = 0.75, outlier.size = 1.5, outlier.alpha = 0.65,
    position = ggplot2::position_dodge2(width = 0.72, preserve = "single")
  ) +
  ggplot2::scale_fill_manual(values = SET1[levels(metrics$K_factor)], drop = FALSE) +
  ggplot2::scale_y_continuous(limits = zero_based_limits(metrics$A_MAE), expand = ggplot2::expansion(mult = c(0.02, 0.05))) +
  ggplot2::labs(x = "", y = "", title = expression(bold(A)), fill = expression(K)) +
  plot_theme
p_Theta <- make_summary_line(
  theta_column, expression(Theta), expression(N),
  if (identical(theta_column, "Theta_RMSE")) "RMSE" else "MAE"
)
p_Q <- make_summary_line("Q_MAE", expression(bold(Q)), expression(N), "")

legend <- cowplot::get_legend(p_d + ggplot2::theme(legend.position = "bottom", legend.justification = "center"))
panels <- lapply(list(p_d, p_A, p_Theta, p_Q), function(panel) panel + ggplot2::theme(legend.position = "none"))
body <- cowplot::plot_grid(plotlist = panels, nrow = 2L, ncol = 2L, align = "hv", axis = "tblr")
figure <- cowplot::plot_grid(body, legend, ncol = 1L, rel_heights = c(1, 0.10))
ggplot2::ggsave(
  file.path(OUTPUT_DIRECTORY, "Sim_sparse_int_2identity.pdf"), figure,
  device = grDevices::pdf, width = 7, height = 6, units = "in",
  limitsize = FALSE, useDingbats = FALSE
)
