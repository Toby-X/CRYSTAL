# Constants and theme copied from plot_recent_linear_general_theta_simulations.R.
local({
  required_packages <- "ggplot2"
  missing_packages <- required_packages[
    !vapply(required_packages, requireNamespace, logical(1L), quietly = TRUE)
  ]
  if (length(missing_packages)) {
    stop("Install the required package(s): ", paste(missing_packages, collapse = ", "))
  }
})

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
