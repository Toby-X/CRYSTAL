# ============================================================================
# 1. USER SETTINGS -- edit these values in an interactive R session.
# ============================================================================
OUTPUT_DIRECTORY <- "output/figures/generated/simulation/General_CRYSTAL/IBP_comparison/plot_ibp_crystal_k3_theta_iid_n01_supp_style"
INPUT_PATH <- "output/figures/generated/simulation/General_CRYSTAL/IBP_comparison/analysis/available_successful_replication_data.csv"

# ============================================================================
# 2. SETUP -- use reproducibility_materials as the working directory.
# ============================================================================
dir.create(OUTPUT_DIRECTORY, recursive = TRUE, showWarnings = FALSE)

# ============================================================================
# 3. EXPERIMENT / ANALYSIS -- preserve the paper's settings and seed rules.
# ============================================================================


# Reproduce the one-row, three-column IBP--CRYSTAL comparison used in the
# current supplement, using the updated iid N(0,1) Theta simulation results.

required_packages <- c("ggplot2", "patchwork")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1L), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("Install the required package(s): ", paste(missing_packages, collapse = ", "))
}

input_path <- INPUT_PATH
output_directory <- OUTPUT_DIRECTORY
dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)
if (!file.exists(input_path)) {
  stop("Missing ", input_path, ". Run analyze_ibp_crystal_k3_theta_iid_n01.R first.")
}

wide <- utils::read.csv(input_path, stringsAsFactors = FALSE, check.names = FALSE)
needed <- c(
  "method", "N", "success", "elapsed_seconds",
  "Z_entry_error_padded", "Theta_RMSE_padded"
)
missing_columns <- setdiff(needed, names(wide))
if (length(missing_columns)) {
  stop("Missing column(s): ", paste(missing_columns, collapse = ", "))
}
wide$success <- toupper(as.character(wide$success)) %in% c("TRUE", "T", "1")
wide <- wide[wide$success, , drop = FALSE]
if (!nrow(wide)) stop("No successful replications are available.")
wide$method <- factor(wide$method, levels = c("CRYSTAL", "IBP"))
wide$N_factor <- factor(
  wide$N,
  levels = c(200L, 500L, 1000L, 1500L),
  labels = c("200", "500", "1000", "1500")
)

time_data <- data.frame(
  method = wide$method,
  N_factor = wide$N_factor,
  value = log10(wide$elapsed_seconds),
  stringsAsFactors = FALSE
)
a_data <- data.frame(
  method = wide$method,
  N_factor = wide$N_factor,
  value = wide$Z_entry_error_padded,
  stringsAsFactors = FALSE
)
theta_data <- data.frame(
  method = wide$method,
  N_factor = wide$N_factor,
  value = wide$Theta_RMSE_padded,
  stringsAsFactors = FALSE
)

# These controls match the figure currently referenced in the supplement.
base_text_size <- 26
axis_title_size <- 26
axis_text_size <- 16
legend_text_size <- 24
plot_title_size <- 28
plot_width_inches <- 16
plot_height_inches <- 4.8

x_axis_label <- "N"
time_title <- "Computation time"
a_title <- "A"
theta_title <- "Theta"
time_y_label <- "Time (log10 seconds)"
a_y_label <- "Padded MAE"
theta_y_label <- "Padded RMSE"

comparison_theme <- ggplot2::theme_minimal(base_size = base_text_size) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(
      size = plot_title_size,
      face = "bold",
      hjust = 0.5
    ),
    axis.title.x = ggplot2::element_text(size = axis_title_size),
    axis.title.y = ggplot2::element_text(size = axis_title_size),
    axis.text.x = ggplot2::element_text(size = axis_text_size),
    axis.text.y = ggplot2::element_text(size = axis_text_size),
    panel.grid.minor = ggplot2::element_blank(),
    legend.position = "bottom",
    legend.title = ggplot2::element_blank(),
    legend.text = ggplot2::element_text(size = legend_text_size),
    legend.margin = ggplot2::margin(t = 2, b = 0),
    plot.margin = ggplot2::margin(4, 8, 4, 8)
  )

make_panel <- function(panel_data, panel_title, y_label) {
  ggplot2::ggplot(
    panel_data,
    ggplot2::aes(x = N_factor, y = value, fill = method)
  ) +
    ggplot2::geom_boxplot(
      position = ggplot2::position_dodge(width = 0.76),
      width = 0.64,
      linewidth = 0.45,
      outlier.size = 0.9,
      outlier.alpha = 0.55
    ) +
    ggplot2::scale_fill_brewer(palette = "Set1", drop = FALSE) +
    ggplot2::scale_x_discrete(drop = FALSE) +
    ggplot2::labs(
      title = panel_title,
      x = x_axis_label,
      y = y_label,
      fill = NULL
    ) +
    comparison_theme
}

time_plot <- make_panel(time_data, time_title, time_y_label)
a_plot <- make_panel(a_data, a_title, a_y_label)
theta_plot <- make_panel(theta_data, theta_title, theta_y_label)

comparison_plot <- patchwork::wrap_plots(
  time_plot,
  a_plot,
  theta_plot,
  nrow = 1L,
  guides = "collect"
) & ggplot2::theme(legend.position = "bottom")

pdf_path <- file.path(
  output_directory,
  "ibp_crystal_linear_gaussian_comparison_iid_theta.pdf"
)
ggplot2::ggsave(
  filename = pdf_path,
  plot = comparison_plot,
  device = grDevices::pdf,
  width = plot_width_inches,
  height = plot_height_inches,
  units = "in",
  limitsize = FALSE,
  useDingbats = FALSE
)

message("Saved: ", pdf_path)
