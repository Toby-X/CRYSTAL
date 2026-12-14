# ============================================================================
# 1. USER SETTINGS: run from the reproducibility_materials directory.
# ============================================================================
INPUT_DIRECTORY <- "output/simulation/Inference"
OUTPUT_DIRECTORY <- "output/figures/generated/simulation/Inference/small_N"

# ============================================================================
# 2. SETUP: load saved results; this script does not run simulations.
# ============================================================================
required_packages <- c("ggplot2","patchwork")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1L), quietly = TRUE)]
if (length(missing_packages)) stop("Missing R packages: ", paste(missing_packages, collapse = ", "))
library(ggplot2)
figure_directory <- OUTPUT_DIRECTORY
dir.create(figure_directory, recursive = TRUE, showWarnings = FALSE)

# ============================================================================
# 3. FIGURES: original QQ constants, themes, geometry and PDF settings.
# ============================================================================
library(patchwork)
p_values <- readRDS(file.path(INPUT_DIRECTORY, "small_N.rds"))
qq_theme <- theme_minimal() + theme(
  axis.title.x = element_text(size = 16),
  axis.title.y = element_text(size = 16),
  axis.text.x = element_text(size = 12),
  axis.text.y = element_text(size = 12),
  plot.title = element_text(size = 18, hjust = 0.5)
)

make_qq <- function(values, title) {
  data <- data.frame(p_value = values[is.finite(values)])
  ggplot(data) +
    stat_qq(aes(sample = p_value), distribution = qunif, size = 1) +
    annotate(
      "segment", x = 0, y = 0, xend = 1, yend = 1,
      color = "#344D8B", linetype = "dashed", linewidth = 1.25
    ) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
    labs(
      title = title,
      x = "Theoretical Quantiles",
      y = "Empirical Quantiles"
    ) +
    qq_theme
}

for (sample_size in sort(unique(p_values$N))) {
  replicate_results <- p_values[p_values$N == sample_size, , drop = FALSE]
  single_entry_plot <- make_qq(
    replicate_results$two_1,
    "Single Entry"
  )
  multiple_entries_plot <- make_qq(
    replicate_results$one_1,
    "Multiple Entries"
  )
  ggsave(
    file.path(figure_directory, sprintf("pois_N%d_single_entry.pdf", sample_size)),
    single_entry_plot, width = 5.5, height = 5, device = grDevices::pdf, units = "in",
    limitsize = FALSE, useDingbats = FALSE
  )
  ggsave(
    file.path(figure_directory, sprintf("pois_N%d_multiple_entries.pdf", sample_size)),
    multiple_entries_plot, width = 5.5, height = 5, device = grDevices::pdf, units = "in",
    limitsize = FALSE, useDingbats = FALSE
  )
  combined_plot <- single_entry_plot + multiple_entries_plot + plot_layout(ncol = 2)
  ggsave(
    file.path(figure_directory, sprintf("pois_N%d_null_qq.pdf", sample_size)),
    combined_plot, width = 11, height = 5, device = grDevices::pdf, units = "in",
    limitsize = FALSE, useDingbats = FALSE
  )
  ggsave(
    file.path(figure_directory, sprintf("pois_N%d_null_qq.png", sample_size)),
    combined_plot, width = 11, height = 5, dpi = 180, device = grDevices::png
  )
  
}
