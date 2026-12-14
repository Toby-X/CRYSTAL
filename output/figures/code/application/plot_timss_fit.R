# Run interactively with reproducibility_materials as the working directory.
INPUT_DIRECTORY <- "output/application/timss"
OUTPUT_DIRECTORY <- "output/figures/generated/application/timss"
dir.create(OUTPUT_DIRECTORY, recursive = TRUE, showWarnings = FALSE)
required_packages <- c("ggplot2", "scales")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1L), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("Install the required package(s): ", paste(missing_packages, collapse = ", "))
}
library(ggplot2)
list2env(readRDS(file.path(INPUT_DIRECTORY, "fit_results.rds")), envir = environment())
grDevices::pdf(file.path(OUTPUT_DIRECTORY, "reported_fit_figures.pdf"), width = 12, height = 10, useDingbats = FALSE)
# Original run.R lines 457–472.
.figure <- {
  ggplot(scatter_df, aes(A_row_sum, R_row_sum)) +
    # Add alpha for transparency to see point density
    geom_jitter(width = 0, height = 0.4, alpha = 0.3) +
    xlab("Number of Abilities") +
    ylab("Number of questions answered correctly") +
    ggtitle("A") +
    theme_minimal() +
    theme(
      axis.title.x = element_text(size = 14),
      axis.title.y = element_text(size = 14),
      axis.text.x = element_text(size = 12),
      axis.text.y = element_text(size = 12),
      legend.title = element_blank(),
      legend.text = element_text(size = 12),
      plot.title = element_text(size = 16, hjust = 0.5)
    )
}
if (inherits(.figure, "ggplot") || inherits(.figure, "patchwork")) print(.figure)


# Original run.R lines 489–507.
.figure <- {
  ggplot(Theta.df2, aes(Profile, Questions)) +
    geom_raster(aes(fill = value)) +
    geom_text(aes(label = round(value, 3))) +
    xlab("") +
    ylab("") +
    labs(title = "Theta") +
    scale_fill_distiller(palette = "Reds", direction = 1) +
    theme(
      axis.title.x = element_text(size = 14),
      axis.title.y = element_text(size = 14),
      axis.text.x = element_text(size = 12),
      axis.text.y = element_text(size = 12),
      legend.title = element_blank(),
      legend.text = element_text(size = 12),
      plot.title = element_text(size = 16, hjust = 0.5),
      axis.ticks = element_blank(),
      panel.background = element_blank(),
      legend.position = "none"
    )
}
if (inherits(.figure, "ggplot") || inherits(.figure, "patchwork")) print(.figure)


# Original run.R lines 677–702.
.figure <- {
  ggplot(summary_df, aes(x = attribute, y = proportion, fill = country)) +
    # Create the bars, with position="dodge" to place them side-by-side
    geom_bar(stat = "identity", position = position_dodge(width = 0.9)) +

    # Add the error bars, also dodged to align with the bars
    geom_errorbar(
      aes(ymin = lower_ci, ymax = upper_ci),
      width = 0.4,
      position = position_dodge(width = 0.9)
    ) +

    # Improve aesthetics
    scale_y_continuous(labels = scales::percent_format(), limits = c(0, 1.05)) +
    labs(
      title = "Attributes across Countries",
      x = "K Attribute",
      y = "Proportion",
      fill = "Country" # Label for the legend
    ) +
    theme_minimal(base_size = 14) +
    scale_fill_brewer(palette = "Set1") +
    theme(
      axis.title.x = element_blank(),
      axis.title.y = element_text(size = 16),
      plot.title = element_text(size = 18, hjust = 0.5),
    )
}
if (inherits(.figure, "ggplot") || inherits(.figure, "patchwork")) print(.figure)


grDevices::dev.off()
