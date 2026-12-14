# Analyze the paired K=3, N=J grid after changing Theta generation to direct
# iid N(0,1) entries without sign orientation toward 1_J.
# Run interactively with reproducibility_materials as the working directory.

required_packages <- c("cowplot", "ggplot2")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1L), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("Install the required package(s): ", paste(missing_packages, collapse = ", "))
}

input_root <- "output/simulation/General_CRYSTAL/IBP_comparison"
simulation_files <- c(
  CRYSTAL = file.path(input_root, "crystal.rds"),
  IBP = file.path(input_root, "ibp_sampler.rds")
)
results_directory <- "output/figures/generated/simulation/General_CRYSTAL/IBP_comparison/analysis"
dir.create(results_directory, recursive = TRUE, showWarnings = FALSE)

methods <- c("CRYSTAL", "IBP")
sizes <- c(200L, 500L, 1000L, 1500L)
expected_repetitions <- 100L


required <- c(
  "N", "J", "K", "repetition", "seed", "success", "elapsed_seconds",
  "inferred_K", "Z_entry_error_padded", "Z_row_error_padded",
  "Theta_RMSE_padded", "R_star_RMSE", "exact_structure_recovery"
)
completion_rows <- list()
available_metrics <- list()
for (method in methods) {
  metrics_path <- simulation_files[[method]]
  if (file.exists(metrics_path)) {
    method_metrics <- readRDS(metrics_path)
    # Accept result files created before the manuscript-notation cleanup.
    if (!("R_star_RMSE" %in% names(method_metrics)) && "mean_RMSE" %in% names(method_metrics)) {
      names(method_metrics)[names(method_metrics) == "mean_RMSE"] <- "R_star_RMSE"
    }
    absent <- setdiff(required, names(method_metrics))
    if (length(absent)) stop("Missing column(s) in ", metrics_path, ": ", paste(absent, collapse = ", "))
    method_metrics$success <- toupper(as.character(method_metrics$success)) %in% c("TRUE", "T", "1")
  }

  for (N in sizes) {
    if (!file.exists(metrics_path)) {
      current <- NULL
      successful <- 0L
      recorded <- 0L
      state <- "not_uploaded"
    } else {
      current <- method_metrics[
        method_metrics$N == N & method_metrics$J == N & method_metrics$K == 3L, ,
        drop = FALSE
      ]
      if (anyDuplicated(current$repetition)) stop("Duplicate repetitions in: ", metrics_path)
      expected_seed <- 20260815L + 1000L * N + 100000L * 3L + current$repetition
      if (!all(current$seed == expected_seed)) stop("Unexpected replication seed in: ", metrics_path)
      current$method <- method
      current$N_factor <- factor(current$N, levels = sizes, labels = c("200", "500", "1k", "1.5k"))
      successful <- sum(current$success)
      recorded <- nrow(current)
      state <- if (recorded == expected_repetitions && all(current$success)) "finished" else "incomplete"
      available_metrics[[length(available_metrics) + 1L]] <- current
    }
    completion_rows[[length(completion_rows) + 1L]] <- data.frame(
      method = method,
      N = N,
      expected = expected_repetitions,
      recorded = recorded,
      successful = successful,
      unsuccessful = recorded - successful,
      missing = expected_repetitions - recorded,
      percent_successful = 100 * successful / expected_repetitions,
      state = state,
      stringsAsFactors = FALSE
    )
  }
}
completion <- do.call(rbind, completion_rows)
if (!length(available_metrics)) stop("No IBP-comparison result files were found.")
metric_columns <- unique(unlist(lapply(available_metrics, names), use.names = FALSE))
available_metrics <- lapply(available_metrics, function(piece) {
  for (column in setdiff(metric_columns, names(piece))) piece[[column]] <- NA
  piece[, metric_columns, drop = FALSE]
})
metrics <- do.call(rbind, available_metrics)
row.names(metrics) <- NULL
metrics <- metrics[metrics$success, , drop = FALSE]

summarize_vector <- function(x) {
  x <- x[is.finite(x)]
  c(
    count = length(x),
    mean = mean(x),
    sd = if (length(x) > 1L) stats::sd(x) else NA_real_,
    median = stats::median(x),
    q25 = as.numeric(stats::quantile(x, 0.25)),
    q75 = as.numeric(stats::quantile(x, 0.75)),
    minimum = min(x),
    maximum = max(x)
  )
}

main_metrics <- c(
  elapsed_seconds = "Computation time (seconds)",
  Z_entry_error_padded = "Padded A entrywise error",
  Z_row_error_padded = "Padded A rowwise error",
  Theta_RMSE_padded = "Padded Theta RMSE",
  R_star_RMSE = "Population matrix R* RMSE"
)

summary_rows <- list()
row_index <- 0L
for (method in methods) {
  for (N in sizes) {
    subset <- metrics[metrics$method == method & metrics$N == N, , drop = FALSE]
    if (!nrow(subset)) next
    for (metric in names(main_metrics)) {
      row_index <- row_index + 1L
      statistics <- summarize_vector(subset[[metric]])
      summary_rows[[row_index]] <- data.frame(
        method = method,
        N = N,
        metric = metric,
        metric_label = unname(main_metrics[[metric]]),
        as.list(statistics),
        stringsAsFactors = FALSE,
        check.names = FALSE
      )
    }
  }
}
performance_summary <- do.call(rbind, summary_rows)
row.names(performance_summary) <- NULL

display_rows <- lapply(split(performance_summary, interaction(
  performance_summary$method,
  performance_summary$N,
  drop = TRUE
)), function(piece) {
  value <- function(metric, statistic) {
    piece[piece$metric == metric, statistic][[1L]]
  }
  format_iqr <- function(metric, digits) {
    sprintf(
      paste0("%.", digits, "f [%.", digits, "f, %.", digits, "f]"),
      value(metric, "median"), value(metric, "q25"), value(metric, "q75")
    )
  }
  data.frame(
    method = piece$method[[1L]],
    N = piece$N[[1L]],
    successful = value("elapsed_seconds", "count"),
    time_seconds_median_IQR = format_iqr("elapsed_seconds", 3L),
    A_entry_error_median_IQR = format_iqr("Z_entry_error_padded", 4L),
    A_row_error_median_IQR = format_iqr("Z_row_error_padded", 4L),
    Theta_RMSE_median_IQR = format_iqr("Theta_RMSE_padded", 4L),
    R_star_RMSE_median_IQR = format_iqr("R_star_RMSE", 4L),
    stringsAsFactors = FALSE
  )
})
performance_table <- do.call(rbind, display_rows)
row.names(performance_table) <- NULL
performance_table <- performance_table[order(match(performance_table$method, methods), performance_table$N), ]

ibp_metrics <- metrics[metrics$method == "IBP", , drop = FALSE]
ibp_k_distribution <- if (nrow(ibp_metrics)) {
  counts <- table(factor(ibp_metrics$inferred_K, levels = 0:6))
  data.frame(
    inferred_K = as.integer(names(counts)),
    count = as.integer(counts),
    percent = 100 * as.integer(counts) / sum(counts),
    stringsAsFactors = FALSE
  )
} else {
  data.frame(inferred_K = integer(), count = integer(), percent = numeric())
}

ibp_k_distribution_by_N <- if (nrow(ibp_metrics)) {
  do.call(rbind, lapply(sizes, function(N) {
    piece <- ibp_metrics[ibp_metrics$N == N, , drop = FALSE]
    counts <- table(factor(piece$inferred_K, levels = 0:6))
    data.frame(
      N = N,
      inferred_K = as.integer(names(counts)),
      count = as.integer(counts),
      percent = 100 * as.integer(counts) / nrow(piece),
      stringsAsFactors = FALSE
    )
  }))
} else {
  data.frame(N = integer(), inferred_K = integer(), count = integer(), percent = numeric())
}

ibp_group_summary <- function(group_variable) {
  do.call(rbind, lapply(sizes, function(N) {
    size_piece <- ibp_metrics[ibp_metrics$N == N, , drop = FALSE]
    groups <- sort(unique(size_piece[[group_variable]]))
    do.call(rbind, lapply(groups, function(group) {
      piece <- size_piece[size_piece[[group_variable]] == group, , drop = FALSE]
      data.frame(
        N = N,
        grouping = group_variable,
        group = group,
        count = nrow(piece),
        A_entry_error_mean = mean(piece$Z_entry_error_padded),
        A_entry_error_median = median(piece$Z_entry_error_padded),
        Theta_RMSE_mean = mean(piece$Theta_RMSE_padded),
        Theta_RMSE_median = median(piece$Theta_RMSE_padded),
        R_star_RMSE_mean = mean(piece$R_star_RMSE),
        R_star_RMSE_median = median(piece$R_star_RMSE),
        elapsed_seconds_mean = mean(piece$elapsed_seconds),
        elapsed_seconds_median = median(piece$elapsed_seconds),
        stringsAsFactors = FALSE
      )
    }))
  }))
}
ibp_conditional_performance <- if (nrow(ibp_metrics)) {
  rbind(
    ibp_group_summary("inferred_K"),
    ibp_group_summary("exact_structure_recovery")
  )
} else {
  data.frame()
}

paired <- merge(
  metrics[metrics$method == "CRYSTAL", ],
  metrics[metrics$method == "IBP", ],
  by = c("N", "J", "K", "repetition", "seed"),
  suffixes = c("_CRYSTAL", "_IBP")
)
if (nrow(paired) != length(sizes) * expected_repetitions) {
  stop("Expected 400 paired replications but found ", nrow(paired), ".")
}
paired_metrics <- c(
  "elapsed_seconds", "Z_entry_error_padded", "Z_row_error_padded",
  "Theta_RMSE_padded", "R_star_RMSE"
)
paired_summary <- do.call(rbind, lapply(sizes, function(N) {
  size_piece <- paired[paired$N == N, , drop = FALSE]
  do.call(rbind, lapply(paired_metrics, function(metric) {
    crystal <- size_piece[[paste0(metric, "_CRYSTAL")]]
    ibp <- size_piece[[paste0(metric, "_IBP")]]
    data.frame(
      N = N,
      metric = metric,
      pairs = length(crystal),
      CRYSTAL_mean = mean(crystal),
      CRYSTAL_median = median(crystal),
      IBP_mean = mean(ibp),
      IBP_median = median(ibp),
      median_paired_difference_IBP_minus_CRYSTAL = median(ibp - crystal),
      ratio_of_medians_IBP_over_CRYSTAL = if (median(crystal) == 0) NA_real_ else median(ibp) / median(crystal),
      stringsAsFactors = FALSE
    )
  }))
}))
paired_1500 <- paired[paired$N == 1500L, , drop = FALSE]
paired_summary_1500 <- paired_summary[paired_summary$N == 1500L, , drop = FALSE]

utils::write.csv(completion, file.path(results_directory, "completion_table.csv"), row.names = FALSE)
utils::write.csv(performance_summary, file.path(results_directory, "performance_summary.csv"), row.names = FALSE)
utils::write.csv(performance_table, file.path(results_directory, "performance_table_median_IQR.csv"), row.names = FALSE)
utils::write.csv(ibp_k_distribution, file.path(results_directory, "ibp_inferred_K_distribution.csv"), row.names = FALSE)
utils::write.csv(ibp_k_distribution_by_N, file.path(results_directory, "ibp_inferred_K_distribution_by_N.csv"), row.names = FALSE)
utils::write.csv(ibp_conditional_performance, file.path(results_directory, "ibp_conditional_performance.csv"), row.names = FALSE)
utils::write.csv(paired_summary, file.path(results_directory, "paired_summary_by_N.csv"), row.names = FALSE)
utils::write.csv(paired, file.path(results_directory, "paired_replication_data.csv"), row.names = FALSE)
utils::write.csv(paired_summary_1500, file.path(results_directory, "paired_N1500_summary.csv"), row.names = FALSE)
utils::write.csv(paired_1500, file.path(results_directory, "paired_N1500_replication_data.csv"), row.names = FALSE)
utils::write.csv(metrics, file.path(results_directory, "available_successful_replication_data.csv"), row.names = FALSE)

# Publication plotting constants copied from plot_recent_linear_general_theta_simulations.R.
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
    panel.grid.major = ggplot2::element_line(colour = "grey88", linewidth = 0.5),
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
  padding <- if (span > 0) 0.10 * span else max(1e-4, abs(limits[[1L]]) * 0.05)
  c(limits[[1L]] - padding, limits[[2L]] + padding)
}

plot_data <- metrics
plot_data$log10_elapsed_seconds <- log10(plot_data$elapsed_seconds)
global_limits <- list(
  log10_elapsed_seconds = metric_limits(plot_data$log10_elapsed_seconds, FALSE),
  Z_entry_error_padded = metric_limits(plot_data$Z_entry_error_padded, TRUE),
  Theta_RMSE_padded = metric_limits(plot_data$Theta_RMSE_padded, TRUE)
)

make_boxplot <- function(data, metric, title, x_title, y_title) {
  ggplot2::ggplot(data, ggplot2::aes(x = N_factor, y = .data[[metric]])) +
    ggplot2::geom_boxplot(
      width = 0.66,
      linewidth = 0.75,
      outlier.size = 1.5,
      outlier.alpha = 0.65,
      fill = SET1_BLUE
    ) +
    ggplot2::scale_x_discrete(drop = FALSE) +
    ggplot2::scale_y_continuous(
      limits = global_limits[[metric]],
      expand = ggplot2::expansion(mult = c(0.02, 0.05))
    ) +
    ggplot2::labs(x = x_title, y = y_title, title = title) +
    plot_theme
}

crystal_plot_data <- plot_data[plot_data$method == "CRYSTAL", , drop = FALSE]
ibp_plot_data <- plot_data[plot_data$method == "IBP", , drop = FALSE]
panels <- list(
  make_boxplot(
    crystal_plot_data, "log10_elapsed_seconds", "Computation time",
    "N (CRYSTAL)", "Time (log10 seconds)"
  ),
  make_boxplot(
    crystal_plot_data, "Z_entry_error_padded", expression(bold(A)),
    "N (CRYSTAL)", "Padded MAE"
  ),
  make_boxplot(
    crystal_plot_data, "Theta_RMSE_padded", expression(Theta),
    "N (CRYSTAL)", "Padded RMSE"
  ),
  make_boxplot(
    ibp_plot_data, "log10_elapsed_seconds", NULL,
    "N (IBP)", "Time (log10 seconds)"
  ),
  make_boxplot(
    ibp_plot_data, "Z_entry_error_padded", NULL,
    "N (IBP)", "Padded MAE"
  ),
  make_boxplot(
    ibp_plot_data, "Theta_RMSE_padded", NULL,
    "N (IBP)", "Padded RMSE"
  )
)

comparison_figure <- cowplot::plot_grid(
  plotlist = panels,
  nrow = 2L,
  ncol = 3L,
  align = "hv",
  axis = "tblr"
)
pdf_path <- file.path(results_directory, "ibp_crystal_k3_theta_iid_n01_boxplots.pdf")
ggplot2::ggsave(
  pdf_path,
  comparison_figure,
  device = grDevices::pdf,
  width = FIGURE_WIDTH_IN,
  height = figure_height(2, 3),
  units = "in",
  limitsize = FALSE,
  useDingbats = FALSE
)

message("Saved analysis to: ", results_directory)
message("Saved figure: ", pdf_path)
