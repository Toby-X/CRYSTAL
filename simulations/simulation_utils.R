# Shared simulation utilities for both lightweight code tests and the paper-scale
# experiment scripts ported from the raw CRYSTAL repository.

generate_membership_matrix <- function(n, k, anchor_repeats = 5L, member_probability = 0.5) {
  anchor_block <- matrix(rep(diag(k), anchor_repeats), ncol = k, byrow = TRUE)
  if (n < nrow(anchor_block)) {
    stop("n must be at least anchor_repeats * k so that anchor rows can be embedded.")
  }

  if (n == nrow(anchor_block)) {
    membership <- anchor_block
  } else {
    random_block <- matrix(rbinom((n - nrow(anchor_block)) * k, 1, member_probability), ncol = k)
    membership <- rbind(anchor_block, random_block)
  }

  zero_rows <- which(rowSums(membership) == 0)
  if (length(zero_rows) > 0) {
    membership[zero_rows, ] <- t(rmultinom(length(zero_rows), 1, rep(1 / k, k)))
  }

  membership
}

generate_q_matrix <- function(j, k, shuffle_rows = TRUE) {
  identity_q <- diag(k)

  forward_overlap <- identity_q
  forward_overlap[row(forward_overlap) - col(forward_overlap) == -1] <- 1
  forward_overlap[k, 1] <- 1

  backward_overlap <- forward_overlap
  backward_overlap[row(backward_overlap) - col(backward_overlap) == 1] <- 1
  backward_overlap[1, k] <- 1

  q_pool <- rbind(
    do.call(rbind, replicate(ceiling(j / k / 2), identity_q, simplify = FALSE)),
    do.call(rbind, replicate(ceiling(j / k / 4), forward_overlap, simplify = FALSE)),
    do.call(rbind, replicate(ceiling(j / k / 4), backward_overlap, simplify = FALSE))
  )

  if (shuffle_rows) {
    q_pool[sample(seq_len(nrow(q_pool)), j), , drop = FALSE]
  } else {
    q_pool[seq_len(j), , drop = FALSE]
  }
}

generate_binary_theta <- function(q_matrix, signal = 0.8) {
  q_sums <- rowSums(q_matrix)
  t(vapply(seq_len(nrow(q_matrix)), function(item_index) {
    signal / q_sums[item_index] * q_matrix[item_index, ]
  }, numeric(ncol(q_matrix))))
}

generate_poisson_dense_theta <- function(j, k) {
  matrix(rexp(j * k), nrow = j)
}

generate_poisson_sparse_theta <- function(q_matrix, shift = 1.5) {
  t(vapply(seq_len(nrow(q_matrix)), function(item_index) {
    (rexp(ncol(q_matrix)) + shift) * q_matrix[item_index, ]
  }, numeric(ncol(q_matrix))))
}

generate_binary_crystal_data <- function(n, j, k, signal = 0.8, anchor_repeats = 5L, shuffle_q = TRUE) {
  membership <- generate_membership_matrix(n, k, anchor_repeats = anchor_repeats)
  q_matrix <- generate_q_matrix(j, k, shuffle_rows = shuffle_q)
  theta <- generate_binary_theta(q_matrix, signal = signal)
  response_probability <- membership %*% t(theta)
  response <- matrix(rbinom(n * j, 1, response_probability), nrow = n)

  list(R = response, Q = q_matrix, Theta = theta, A = membership)
}

generate_poisson_dense_crystal_data <- function(n, j, k, anchor_repeats = 5L) {
  membership <- generate_membership_matrix(n, k, anchor_repeats = anchor_repeats)
  theta <- generate_poisson_dense_theta(j, k)
  rate_matrix <- membership %*% t(theta)
  response <- matrix(stats::rpois(n * j, rate_matrix), nrow = n)

  list(R = response, Theta = theta, A = membership)
}

generate_poisson_sparse_crystal_data <- function(n, j, k, anchor_repeats = 5L, shift = 1.5, shuffle_q = TRUE) {
  membership <- generate_membership_matrix(n, k, anchor_repeats = anchor_repeats)
  q_matrix <- generate_q_matrix(j, k, shuffle_rows = shuffle_q)
  theta <- generate_poisson_sparse_theta(q_matrix, shift = shift)
  rate_matrix <- membership %*% t(theta)
  response <- matrix(stats::rpois(n * j, rate_matrix), nrow = n)

  list(R = response, Q = q_matrix, Theta = theta, A = membership)
}

evaluate_binary_recovery <- function(fit, truth) {
  permutation <- match_latent_columns(fit$A, truth$A)

  list(
    A_err = mean(fit$A[, permutation] != truth$A),
    Q_err = if (is.null(fit$Q)) NA_real_ else mean(fit$Q[, permutation] != truth$Q),
    Theta_err = mean(abs(fit$Theta[, permutation] - truth$Theta))
  )
}

evaluate_poisson_recovery <- function(fit, truth) {
  permutation <- match_latent_columns(fit$A, truth$A)

  list(
    A_err = mean(fit$A[, permutation] != truth$A),
    Theta_err = mean(abs(fit$Theta[, permutation] - truth$Theta))
  )
}

run_binary_recovery_once <- function(seed, n, j, k, method = c("dense", "sparse", "sparse_baseline"), signal = 0.8) {
  method <- match.arg(method)
  set.seed(seed)

  truth <- generate_binary_crystal_data(n = n, j = j, k = k, signal = signal)
  fit <- switch(
    method,
    dense = crystal_binary(truth$R, k = k),
    sparse = crystal_binary_sparse(truth$R, k = k),
    sparse_baseline = crystal_binary_sparse_baseline(truth$R, k = k)
  )

  c(
    list(seed = seed, n = n, j = j, k = k, method = method),
    evaluate_binary_recovery(fit, truth)
  )
}

run_poisson_recovery_once <- function(seed, n, j, k, method = c("dense", "sparse", "sparse_baseline")) {
  method <- match.arg(method)
  set.seed(seed)

  truth <- generate_poisson_dense_crystal_data(n = n, j = j, k = k)
  fit <- switch(
    method,
    dense = crystal_poisson(truth$R, k = k),
    sparse = crystal_poisson_sparse(truth$R, k = k),
    sparse_baseline = crystal_poisson_sparse_baseline(truth$R, k = k)
  )

  c(
    list(seed = seed, n = n, j = j, k = k, method = method),
    evaluate_poisson_recovery(fit, truth)
  )
}

run_poisson_sparse_recovery_once <- function(seed, n, j, k, method = c("sparse", "sparse_baseline"), shift = 1.5) {
  method <- match.arg(method)
  set.seed(seed)

  truth <- generate_poisson_sparse_crystal_data(n = n, j = j, k = k, shift = shift)
  fit <- switch(
    method,
    sparse = crystal_poisson_sparse(truth$R, k = k),
    sparse_baseline = crystal_poisson_sparse_baseline(truth$R, k = k)
  )

  c(
    list(seed = seed, n = n, j = j, k = k, method = method),
    evaluate_binary_recovery(fit, truth)
  )
}

delta_to_theta <- function(delta_list, q_matrix) {
  theta <- q_matrix
  q_indices <- which(q_matrix == 1, arr.ind = TRUE)
  cumulative_sums <- t(apply(q_matrix, 1, cumsum))
  delta_indices <- cumulative_sums[cbind(q_indices[, 1], q_indices[, 2])] + 1
  theta[q_indices] <- sapply(seq_len(nrow(q_indices)), function(index) {
    delta_list[[q_indices[index, 1]]][delta_indices[index]]
  })

  theta
}

run_acdm_comparison_once <- function(seed, n, j, k, signal = 0.8) {
  if (!requireNamespace("GDINA", quietly = TRUE)) {
    stop("Package 'GDINA' is required for the ACDM comparison scripts.")
  }

  set.seed(seed)
  truth <- generate_binary_crystal_data(n = n, j = j, k = k, signal = signal)

  crystal_time <- system.time({
    crystal_fit <- crystal_binary_sparse_baseline(truth$R, k = k)
  })[["elapsed"]]

  acdm_time <- system.time({
    acdm_fit <- GDINA::GDINA(dat = truth$R, Q = truth$Q, model = "ACDM")
  })[["elapsed"]]

  crystal_permutation <- match_latent_columns(crystal_fit$A, truth$A)
  acdm_membership <- GDINA::personparm(acdm_fit)
  acdm_theta <- delta_to_theta(stats::coef(acdm_fit, what = "delta"), truth$Q)
  acdm_permutation <- match_latent_columns(acdm_membership, truth$A)

  list(
    seed = seed,
    n = n,
    j = j,
    k = k,
    crystal_time = crystal_time,
    acdm_time = acdm_time,
    A_crystal_err = mean(abs(crystal_fit$A[, crystal_permutation] - truth$A)),
    Q_crystal_err = mean(abs(crystal_fit$Q[, crystal_permutation] - truth$Q)),
    Theta_crystal_err = mean(abs(crystal_fit$Theta[, crystal_permutation] - truth$Theta)),
    A_acdm_err = mean(abs(acdm_membership[, acdm_permutation] - truth$A)),
    Theta_acdm_err = mean(abs(acdm_theta[, acdm_permutation] - truth$Theta))
  )
}

run_crystal_timing_once <- function(seed, n, j, k, signal = 0.8) {
  set.seed(seed)
  truth <- generate_binary_crystal_data(n = n, j = j, k = k, signal = signal)

  crystal_time <- system.time({
    crystal_fit <- crystal_binary_sparse_baseline(truth$R, k = k)
  })[["elapsed"]]

  crystal_permutation <- match_latent_columns(crystal_fit$A, truth$A)
  list(
    seed = seed,
    n = n,
    j = j,
    k = k,
    crystal_time = crystal_time,
    A_crystal_err = mean(abs(crystal_fit$A[, crystal_permutation] - truth$A)),
    Q_crystal_err = mean(abs(crystal_fit$Q[, crystal_permutation] - truth$Q)),
    Theta_crystal_err = mean(abs(crystal_fit$Theta[, crystal_permutation] - truth$Theta))
  )
}

parse_paper_run_args <- function(default_replications = 100L) {
  args <- commandArgs(trailingOnly = TRUE)

  read_scalar_arg <- function(flag, default = NULL, as_integer = FALSE) {
    prefix <- paste0("--", flag, "=")
    value <- args[startsWith(args, prefix)]
    if (length(value) == 0) {
      return(default)
    }

    value <- sub(prefix, "", value[1], fixed = TRUE)
    if (as_integer) {
      as.integer(value)
    } else {
      value
    }
  }

  list(
    replications = read_scalar_arg("replications", default = default_replications, as_integer = TRUE),
    limit = read_scalar_arg("limit", default = NA_integer_, as_integer = TRUE),
    output_dir = read_scalar_arg("output-dir", default = NULL, as_integer = FALSE)
  )
}

coerce_record_to_data_frame <- function(record) {
  data.frame(
    lapply(record, function(value) {
      if (length(value) == 1) {
        value
      } else {
        I(list(value))
      }
    }),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

summarise_simulation_results <- function(results, grouping_columns = c("scenario", "n", "j", "k")) {
  grouping_columns <- intersect(grouping_columns, names(results))
  metric_columns <- setdiff(
    names(results)[vapply(results, is.numeric, logical(1))],
    c("seed", grouping_columns)
  )

  group_index <- interaction(results[grouping_columns], drop = TRUE, lex.order = TRUE)
  split_results <- split(results, group_index)

  do.call(rbind, lapply(split_results, function(group_frame) {
    group_summary <- group_frame[1, grouping_columns, drop = FALSE]
    for (metric_name in metric_columns) {
      metric_values <- group_frame[[metric_name]]
      group_summary[[paste0(metric_name, "_mean")]] <- mean(metric_values, na.rm = TRUE)
      group_summary[[paste0(metric_name, "_q25")]] <- stats::quantile(metric_values, 0.25, na.rm = TRUE)
      group_summary[[paste0(metric_name, "_q75")]] <- stats::quantile(metric_values, 0.75, na.rm = TRUE)
    }
    group_summary
  }))
}

run_named_scenario_grid <- function(
  scenario_grid,
  simulate_once,
  replications = 100L,
  limit = NA_integer_,
  output_dir = NULL,
  output_stem = "simulation_results"
) {
  if (!is.na(limit)) {
    scenario_grid <- utils::head(scenario_grid, limit)
  }

  scenario_results <- lapply(seq_len(nrow(scenario_grid)), function(row_index) {
    config <- as.list(scenario_grid[row_index, , drop = FALSE])
    replicate_frames <- lapply(seq_len(replications), function(seed) {
      record <- simulate_once(seed, config)
      record$seed <- seed
      for (field_name in names(config)) {
        record[[field_name]] <- config[[field_name]]
      }
      coerce_record_to_data_frame(record)
    })

    do.call(rbind, replicate_frames)
  })

  results <- do.call(rbind, scenario_results)
  summary_table <- summarise_simulation_results(results)

  if (!is.null(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    saveRDS(
      list(results = results, summary = summary_table, scenarios = scenario_grid),
      file.path(output_dir, paste0(output_stem, ".rds"))
    )
    utils::write.csv(summary_table, file.path(output_dir, paste0(output_stem, "_summary.csv")), row.names = FALSE)
  }

  list(results = results, summary = summary_table, scenarios = scenario_grid)
}
