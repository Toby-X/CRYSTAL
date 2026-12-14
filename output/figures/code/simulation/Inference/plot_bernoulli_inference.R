# ============================================================================
# 1. USER SETTINGS: run from the reproducibility_materials directory.
# ============================================================================
INPUT_DIRECTORY <- "output/simulation/Inference"
OUTPUT_DIRECTORY <- "output/figures/generated/simulation/Inference/bernoulli"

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
p_values <- readRDS(file.path(INPUT_DIRECTORY, "bernoulli.rds"))
p_value_columns <- c("one_1", "two_1", "power_0", "power_d1")
p_values[p_value_columns] <- lapply(p_values[p_value_columns], function(x) as.numeric(unlist(x)))
N_values <- sort(unique(p_values$N))

if (2000L %in% N_values) {
  res_N2000_K3_df <- p_values[p_values$N == 2000L, , drop = FALSE]
  if (!"one_1" %in% names(res_N2000_K3_df) || !any(is.finite(res_N2000_K3_df$one_1))) stop("Missing finite joint-null p-values.")
  plot <- ggplot(res_N2000_K3_df)+
    stat_qq(aes(sample = one_1), distribution = qunif, size=1) +
    geom_segment(aes(x = 0, y = 0, xend = 1, yend = 1),
                 color = "#344D8B", linetype = "dashed", lwd = 1.25) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1))+
    labs(title = "N = 2000") +
    xlab("Theoretical Quantiles") +
    ylab("Empirical Quantiles") +
    theme_minimal() +
    theme(
      axis.title.x = element_text(size = 16),
      axis.title.y = element_text(size = 16),
      axis.text.x = element_text(size = 12),
      axis.text.y = element_text(size = 12),
      legend.title = element_text(size = 14),
      legend.text = element_text(size = 12),
      plot.title = element_text(size = 18, hjust = .5)
    )
  ggsave(file.path(figure_directory, "null_qq_1.pdf"), plot,
         width = 6, height = 6, device = grDevices::pdf, units = "in",
         limitsize = FALSE, useDingbats = FALSE)
}

if (500L %in% N_values) {
  res_N500_K3_df <- p_values[p_values$N == 500L, , drop = FALSE]
  if (!"one_1" %in% names(res_N500_K3_df) || !any(is.finite(res_N500_K3_df$one_1))) stop("Missing finite joint-null p-values.")
  plot <- ggplot(res_N500_K3_df)+
    stat_qq(aes(sample = one_1), distribution = qunif, size=1) +
    geom_segment(aes(x = 0, y = 0, xend = 1, yend = 1),
                 color = "#344D8B", linetype = "dashed", lwd = 1.25) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1))+
    labs(title = "N = 500") +
    xlab("Theoretical Quantiles") +
    ylab("Empirical Quantiles") +
    theme_minimal() +
    theme(
      axis.title.x = element_text(size = 16),
      axis.title.y = element_text(size = 16),
      axis.text.x = element_text(size = 12),
      axis.text.y = element_text(size = 12),
      legend.title = element_text(size = 14),
      legend.text = element_text(size = 12),
      plot.title = element_text(size = 18, hjust = .5)
    )
  ggsave(file.path(figure_directory, "null_qq_2.pdf"), plot,
         width = 6, height = 6, device = grDevices::pdf, units = "in",
         limitsize = FALSE, useDingbats = FALSE)
}
