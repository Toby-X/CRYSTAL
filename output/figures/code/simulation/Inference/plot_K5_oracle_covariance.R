# ============================================================================
# 1. USER SETTINGS: run from the reproducibility_materials directory.
# ============================================================================
INPUT_DIRECTORY <- "output/simulation/Inference/K5"
OUTPUT_DIRECTORY <- "output/figures/generated/simulation/Inference/K5/oracle_covariance"

# ============================================================================
# 2. SETUP: load saved results; this script does not run simulations.
# ============================================================================
required_packages <- c("ggplot2")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1L), quietly = TRUE)]
if (length(missing_packages)) stop("Missing R packages: ", paste(missing_packages, collapse = ", "))
library(ggplot2)
figure_directory <- OUTPUT_DIRECTORY
dir.create(figure_directory, recursive = TRUE, showWarnings = FALSE)

# ============================================================================
# 3. FIGURES: original QQ constants, themes, geometry and PDF settings.
# ============================================================================
sample_size <- 500L
p_values <- readRDS(file.path(INPUT_DIRECTORY, "oracle_covariance.rds"))
result <- p_values[p_values$N == sample_size, , drop = FALSE]
if (!nrow(result)) stop("Requested sample size is absent from the saved results.")

plot_specification <- data.frame(
  test = c(
    "one_zero", "two_zeros", "three_zeros", "four_zeros"
  ),
  column = c(
    "p_four_factor_1zero_null",
    "p_three_factor_2zero_null",
    "p_two_factor_3zero_null",
    "p_one_factor_4zero_null"
  ),
  title = c(
    "1 entry: null = 0.4",
    "2 entries: null = 0.4",
    "3 entries: null = 0.4",
    "4 entries: null = 0.4"
  ),
  stringsAsFactors = FALSE
)

if (!all(plot_specification$column %in% names(result))) {
  stop("Missing original p-value columns in the simulation output.")
}

plot_rows <- lapply(seq_len(nrow(plot_specification)), function(i) {
  p_values <- result[[plot_specification$column[i]]]
  p_values <- p_values[is.finite(p_values)]
  if (length(p_values) == 0L) {
    return(NULL)
  }
  data.frame(
    test = plot_specification$test[i],
    title = plot_specification$title[i],
    p_value = p_values
  )
})
plot_rows <- Filter(Negate(is.null), plot_rows)
if (length(plot_rows) == 0L) {
  stop("No finite p-values were found in the recorded results.")
}
plot_data <- do.call(rbind, plot_rows)

qq_theme <- ggplot2::theme_minimal() +
  ggplot2::theme(
    axis.title.x = ggplot2::element_text(size = 14),
    axis.title.y = ggplot2::element_text(size = 14),
    axis.text.x = ggplot2::element_text(size = 11),
    axis.text.y = ggplot2::element_text(size = 11),
    plot.title = ggplot2::element_text(size = 15, hjust = 0.5)
  )

make_qq_plot <- function(data, title = NULL) {
  ggplot2::ggplot(data) +
    ggplot2::stat_qq(
      ggplot2::aes(sample = p_value),
      distribution = stats::qunif,
      size = 1
    ) +
    ggplot2::annotate(
      "segment", x = 0, y = 0, xend = 1, yend = 1,
      color = "#344D8B", linetype = "dashed", linewidth = 1.0
    ) +
    ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
    ggplot2::labs(
      title = title,
      x = "Theoretical Uniform(0,1) quantiles",
      y = "Empirical p-value quantiles"
    ) +
    qq_theme
}

dir.create(figure_directory, recursive = TRUE, showWarnings = FALSE)

# Individual plots, analogous to the two separate plots in Inf_Theta_pois.R.
for (test_name in plot_specification$test) {
  one_test <- plot_data[plot_data$test == test_name, , drop = FALSE]
  title <- unique(one_test$title)
  ggplot2::ggsave(
    filename = file.path(figure_directory, paste0("qq_", test_name, ".pdf")),
    plot = make_qq_plot(one_test, title),
    width = 6,
    height = 5, device = grDevices::pdf, units = "in",
    limitsize = FALSE, useDingbats = FALSE
  )
}

# Combined 2x2 figure.
combined_plot <- ggplot2::ggplot(plot_data) +
  ggplot2::stat_qq(
    ggplot2::aes(sample = p_value),
    distribution = stats::qunif,
    size = 0.8
  ) +
  ggplot2::annotate(
    "segment", x = 0, y = 0, xend = 1, yend = 1,
    color = "#344D8B", linetype = "dashed", linewidth = 0.9
  ) +
  ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
  ggplot2::facet_wrap(~title, ncol = 2) +
  ggplot2::labs(
    x = "Theoretical Uniform(0,1) quantiles",
    y = "Empirical p-value quantiles"
  ) +
  qq_theme

ggplot2::ggsave(
  filename = file.path(figure_directory, "null_pvalue_qq.pdf"),
  plot = combined_plot,
  width = 11,
  height = 9, device = grDevices::pdf, units = "in",
  limitsize = FALSE, useDingbats = FALSE
)

cat("QQ plots written to: ", figure_directory, "\n", sep = "")
