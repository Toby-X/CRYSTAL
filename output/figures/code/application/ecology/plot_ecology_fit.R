# Run interactively with reproducibility_materials as the working directory.
INPUT_DIRECTORY <- "output/application/ecology"
OUTPUT_DIRECTORY <- "output/figures/generated/application/ecology"
dir.create(OUTPUT_DIRECTORY, recursive = TRUE, showWarnings = FALSE)
required_packages <- c("ggplot2", "ggpubr", "pheatmap")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1L), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("Install the required package(s): ", paste(missing_packages, collapse = ", "))
}
library(ggplot2)
library(ggpubr)
list2env(readRDS(file.path(INPUT_DIRECTORY, "fit_results.rds")), envir = environment())
grDevices::pdf(file.path(OUTPUT_DIRECTORY, "reported_fit_figures.pdf"), width = 12, height = 10, useDingbats = FALSE)
# Original run.R lines 203–205.
.figure <- {
  pheatmap::pheatmap(cry_2008$A,
    treeheight_row = 0, treeheight_col = 0,
    cluster_rows = T, cluster_cols = F, scale = "none",
    main = "A"
  )
}
if (inherits(.figure, "ggplot") || inherits(.figure, "patchwork")) print(.figure)


# Original run.R lines 264–282.
.figure <- {
  l1 <- ggplot() +
    geom_point(aes(x = dat_2008$x_coarse, y = dat_2008$y_coarse, col = factor(Q[, 1])),
      size = 4
    ) +
    ggtitle("Attribute 1") +
    ylab("y") +
    xlab("x") +
    theme(
      axis.title.x = element_blank(),
      axis.title.y = element_blank(),
      axis.text.x = element_blank(),
      axis.text.y = element_blank(),
      legend.title = element_blank(),
      legend.text = element_text(size = 12),
      plot.title = element_text(size = 16, hjust = 0.5),
      panel.background = element_blank(),
      axis.ticks = element_blank()
    ) +
    scale_color_manual(values = c("#D3D3D3", "#A30000"))
}


# Original run.R lines 284–302.
.figure <- {
  l2 <- ggplot() +
    geom_point(aes(x = dat_2008$x_coarse, y = dat_2008$y_coarse, col = factor(Q[, 2])),
      size = 4
    ) +
    ggtitle("Attribute 2") +
    ylab("y") +
    xlab("x") +
    theme(
      axis.title.x = element_blank(),
      axis.title.y = element_blank(),
      axis.text.x = element_blank(),
      axis.text.y = element_blank(),
      legend.title = element_blank(),
      legend.text = element_text(size = 12),
      plot.title = element_text(size = 16, hjust = 0.5),
      panel.background = element_blank(),
      axis.ticks = element_blank()
    ) +
    scale_color_manual(values = c("#D3D3D3", "#A30000"))
}


# Original run.R lines 304–322.
.figure <- {
  l3 <- ggplot() +
    geom_point(aes(x = dat_2008$x_coarse, y = dat_2008$y_coarse, col = factor(Q[, 3])),
      size = 4
    ) +
    ggtitle("Attribute 3") +
    ylab("y") +
    xlab("x") +
    theme(
      axis.title.x = element_blank(),
      axis.title.y = element_blank(),
      axis.text.x = element_blank(),
      axis.text.y = element_blank(),
      legend.title = element_blank(),
      legend.text = element_text(size = 12),
      plot.title = element_text(size = 16, hjust = 0.5),
      panel.background = element_blank(),
      axis.ticks = element_blank()
    ) +
    scale_color_manual(values = c("#D3D3D3", "#A30000"))
}


# Original run.R lines 324–342.
.figure <- {
  l4 <- ggplot() +
    geom_point(aes(x = dat_2008$x_coarse, y = dat_2008$y_coarse, col = factor(Q[, 4])),
      size = 4
    ) +
    ggtitle("Attribute 4") +
    ylab("y") +
    xlab("x") +
    theme(
      axis.title.x = element_blank(),
      axis.title.y = element_blank(),
      axis.text.x = element_blank(),
      axis.text.y = element_blank(),
      legend.title = element_blank(),
      legend.text = element_text(size = 12),
      plot.title = element_text(size = 16, hjust = 0.5),
      panel.background = element_blank(),
      axis.ticks = element_blank()
    ) +
    scale_color_manual(values = c("#D3D3D3", "#A30000"))
}


# Original run.R lines 344–345.
.figure <- {
  combined_l <- ggarrange(l1, l2, l3, l4,
    ncol = 2, nrow = 2,
    common.legend = T, legend = "bottom", align = "hv"
  )
}


# Original run.R lines 347–348.
.figure <- {
  annotate_figure(combined_l,
    top = text_grob("Observed Location", face = "bold", size = 20)
  )
}
if (inherits(.figure, "ggplot") || inherits(.figure, "patchwork")) print(.figure)


# Original run.R lines 625–633.
.figure <- {
  p_A <- ggplot() +
    geom_point(aes(x = A_sum, y = sp_obs), size = 2) +
    xlab("Number of Attributes") +
    ylab("Observed Times for Each Species") +
    theme_minimal() +
    theme(
      axis.title = element_text(size = 14),
      axis.text = element_text(size = 12)
    )
}


# Original run.R lines 637–645.
.figure <- {
  p_Q <- ggplot() +
    geom_point(aes(x = Q_sum, y = loc_obs), size = 2) +
    xlab("Number of Attributes") +
    ylab("Observed Times for Each Location") +
    theme_minimal() +
    theme(
      axis.title = element_text(size = 14),
      axis.text = element_text(size = 12)
    )
}


# Original run.R lines 647–647.
.figure <- {
  ggarrange(p_A, p_Q, ncol = 2, nrow = 1, align = "hv")
}
if (inherits(.figure, "ggplot") || inherits(.figure, "patchwork")) print(.figure)


grDevices::dev.off()
