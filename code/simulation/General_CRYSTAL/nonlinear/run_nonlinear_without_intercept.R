#!/usr/bin/env Rscript

# ============================================================================
# 1. USER SETTINGS: edit these controls before running
# ============================================================================

# One worker per independent replication. Keep numerical-library threads at one.
# Edit USE_MULTICORE and N_CORES below to control parallel execution.
# Run with Rscript. Sourcing this file loads its support functions only.
if (sys.nframe() == 0L) {
  USE_MULTICORE <- FALSE
  N_CORES <- 4L
  OUTPUT_DIRECTORY <- "output/simulation/General_CRYSTAL/nonlinear"

  # ============================================================================
  # 2. SETUP: use the working directory and apply the core settings
  # ============================================================================

  # Run from the reproducibility_materials directory.
  PROJECT_ROOT <- getwd()
  # -- Execution settings: apply the controls at the top of this script. --

  N_WORKERS <- if (isTRUE(USE_MULTICORE)) as.integer(N_CORES) else 1L

  # foreach uses local socket workers on every operating system.
  required_packages <- c("foreach", "doSNOW", "RSpectra", "clue")
  missing_packages <- required_packages[
    !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
  ]
  if (length(missing_packages)) {
    stop("Missing required R packages: ", paste(missing_packages, collapse = ", "))
  }
  suppressPackageStartupMessages(library(foreach))
  simulation_cluster <- NULL
  if (USE_MULTICORE) {
    simulation_cluster <- parallel::makePSOCKcluster(N_WORKERS)
    invisible(parallel::clusterCall(simulation_cluster, function(project_root, library_paths) {
      setwd(project_root)
      .libPaths(library_paths)
      Sys.setenv(
        OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1,
        MKL_NUM_THREADS = 1, VECLIB_MAXIMUM_THREADS = 1
      )
      NULL
    }, PROJECT_ROOT, .libPaths()))
    doSNOW::registerDoSNOW(simulation_cluster)
  } else {
    foreach::registerDoSEQ()
  }


  Sys.setenv(OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1, MKL_NUM_THREADS = 1, VECLIB_MAXIMUM_THREADS = 1)
  {
    dir.create(OUTPUT_DIRECTORY, recursive = TRUE, showWarnings = FALSE)
  }
}
source("code/utils.R")

# ============================================================================
# 3. DATA GENERATION
# ============================================================================
generate_general_theta <- function(
  J,
  K,
  mu = 0,
  sigma = 1,
  return_diagnostics = FALSE
) {
  J <- as.integer(J)
  K <- as.integer(K)

  mu_input <- as.numeric(mu)
  mu <- rep(mu_input, length.out = J)
  if (is.matrix(sigma)) {
    sigma_variance <- diag(sigma)
    sigma_sd <- sqrt(sigma_variance)
  } else {
    sigma_input <- as.numeric(sigma)
    sigma_sd <- rep(sigma_input, length.out = J)
  }

  # Each column is an independent N(mu, diag(sigma^2)) draw. The
  # no-intercept model does not require a prespecified orientation.
  Theta <- matrix(rnorm(J * K), nrow = J, ncol = K)
  Theta <- sweep(Theta, 1L, sigma_sd, "*")
  Theta <- sweep(Theta, 1L, mu, "+")

  if (isTRUE(return_diagnostics)) {
    return(list(
      Theta = Theta,
      mu = mu,
      sigma = if (is.matrix(sigma)) sigma else sigma_sd,
      sigma_sd = sigma_sd
    ))
  }

  Theta
}

generate_theta_sparsity_Q <- function(J, K) {
  J <- as.integer(J)
  K <- as.integer(K)

  # floor at cumulative boundaries assigns every row exactly once and gives
  # block sizes differing from the requested proportions by at most one row.
  boundaries <- as.integer(floor(c(0, 3 / 4, 7 / 8, 1) * J))
  block_sizes <- diff(boundaries)
  active_counts <- c(1L, 2L, 3L)
  Q <- matrix(0L, nrow = J, ncol = K)

  for (block in seq_along(block_sizes)) {
    block_size <- block_sizes[block]
    if (block_size == 0L) {
      next
    }
    rows <- seq.int(boundaries[block] + 1L, boundaries[block + 1L])
    local_index <- seq_len(block_size)
    diagonal_start <- (local_index - 1L) %% K + 1L
    for (offset in 0:(active_counts[block] - 1L)) {
      active_column <- (diagonal_start - 1L + offset) %% K + 1L
      Q[cbind(rows, active_column)] <- 1L
    }
  }

  storage.mode(Q) <- "integer"
  attr(Q, "block_boundaries") <- boundaries
  attr(Q, "block_sizes") <- block_sizes
  attr(Q, "active_counts") <- active_counts
  Q
}

apply_theta_sparsity <- function(
  theta_normal,
  Q,
  theta_scale = 1
) {
  theta_normal <- as.matrix(theta_normal)
  Q <- as.matrix(Q)

  theta_scale * Q * theta_normal
}

generate_exact_identity_membership <- function(
  n,
  k,
  identity_copies,
  membership_probability,
  forced_zero_count = 0L,
  retain_random_zero_rows = FALSE
) {
  n <- as.integer(n)
  k <- as.integer(k)
  identity_copies <- as.integer(identity_copies)
  forced_zero_count <- as.integer(forced_zero_count)
  pure_row_count <- identity_copies * k

  A <- matrix(
    stats::rbinom(n * k, size = 1L, prob = membership_probability),
    nrow = n,
    ncol = k
  )
  zero_rows <- seq_len(forced_zero_count)
  if (length(zero_rows) > 0L) {
    A[zero_rows, ] <- 0L
  }
  pure_rows <- forced_zero_count + seq_len(pure_row_count)
  remaining_rows <- setdiff(seq_len(n), c(zero_rows, pure_rows))

  # Remove all accidental singleton profiles. This makes the number of full
  # identity blocks exactly `identity_copies`, rather than merely guaranteeing
  # that many while retaining random pure rows.
  remaining_sums <- rowSums(A[remaining_rows, , drop = FALSE])
  singleton_rows <- remaining_rows[remaining_sums == 1L]
  if (length(singleton_rows) > 0L) {
    active_feature <- max.col(
      A[singleton_rows, , drop = FALSE],
      ties.method = "first"
    )
    A[cbind(singleton_rows, active_feature %% k + 1L)] <- 1L
  }

  accidental_zero_rows <- remaining_rows[remaining_sums == 0L]
  if (!isTRUE(retain_random_zero_rows) && length(accidental_zero_rows) > 0L) {
    # Use a fixed overlapping profile, not a singleton, so exact pure-profile
    # counts are preserved in the strict no-intercept design.
    A[accidental_zero_rows, 1:2] <- 1L
  }

  A[pure_rows, ] <- do.call(
    rbind,
    replicate(identity_copies, diag(k), simplify = FALSE)
  )
  storage.mode(A) <- "integer"

  A
}

# ============================================================================
# 4. REPLICATION, FITTING AND ERROR EVALUATION
# ============================================================================
run_general_theta_nonlinear_simulation <- function(config) {
  source("code/CRYSTAL_general.R")
  source("code/CRYSTAL_nonlinear.R")
  source("code/utils.R")
  # Export sourced methods and shared constants to the socket workers.
  worker_names <- ls(.GlobalEnv, all.names = TRUE)
  worker_exports <- worker_names[vapply(mget(worker_names, .GlobalEnv), is.function, logical(1)) |
    grepl("^[A-Z][A-Z0-9_]*$", worker_names)]
  rows <- foreach::foreach(
    repetition = seq_len(config$repetitions), .export = worker_exports, .noexport = worker_exports,
    .packages = sub("^package:", "", grep("^package:", search(), value = TRUE))
  ) %dopar% {
    run_one_repetition(repetition, config)
  }
  do.call(rbind, rows)
}

# ============================================================================
# 6. EXECUTION SUPPORT
# ============================================================================

metric_template <- function(config, repetition, seed) {
  data.frame(
    N = config$N,
    J = config$J,
    K = config$K,
    repetition = repetition,
    seed = seed,
    success = FALSE,
    A_entry_error = NA_real_,
    Theta_RMSE = NA_real_,
    stringsAsFactors = FALSE
  )
}

run_one_repetition <- function(repetition, config) {
  seed <- as.integer(
    config$base_seed + config$N * 1000L + repetition +
      0L
  )
  metric <- metric_template(config, repetition, seed)


  result <- tryCatch(
    {
      set.seed(seed)
      forced_zero_count <- 0L
      A_star <- generate_exact_identity_membership(
        n = config$N,
        k = config$K,
        identity_copies = config$identity_copies,
        membership_probability = config$membership_probability,
        forced_zero_count = forced_zero_count,
        retain_random_zero_rows = FALSE
      )
      Q <- generate_theta_sparsity_Q(config$J, config$K)
      Theta_normal <- generate_general_theta(
        J = config$J,
        K = config$K,
        mu = config$theta_mean,
        sigma = config$theta_sd
      )
      Theta_star <- apply_theta_sparsity(
        theta_normal = Theta_normal,
        Q = Q,
        theta_scale = config$theta_scale
      )

      eta_star <- A_star %*% t(Theta_star)
      R_star <- stats::plogis(eta_star)
      R <- matrix(
        stats::rbinom(
          config$N * config$J,
          size = 1L,
          prob = as.vector(R_star)
        ),
        nrow = config$N,
        ncol = config$J
      )
      fit <- CRYSTAL_nonlinear_no_intercept(
        R = R,
        k = config$K,
        g = config$link,
        link_clip = config$link_clip,
        score_epsilon = config$score_epsilon
      )

      alignment <- align_columns_hungarian(fit$A, A_star)
      permutation <- alignment$permutation
      A_estimate <- alignment$aligned
      Theta_estimate <- fit$Theta[, permutation, drop = FALSE]
      A_difference <- A_estimate != A_star

      metric$success <- TRUE
      metric$A_entry_error <- mean(A_difference)
      metric$Theta_RMSE <- sqrt(mean((Theta_estimate - Theta_star)^2))
      metric
    },
    error = function(error) {
      metric
    }
  )


  result
}

# ============================================================================
# 8. EXECUTION: generate data, fit methods, evaluate and save
# ============================================================================
if (sys.nframe() == 0L) {
  # Simulation: strict no-intercept nonlinear logistic-Bernoulli
  # general-Theta model, K = 15 and structured sparse Theta x 3.
  # Requested size grid: N = J = 500, 1000, 2000, 5000.
  code_directory <- PROJECT_ROOT
  # Data generation and support functions are defined above.
  size_grid <- c(500L, 1000L, 2000L, 5000L)
  # One result row per replication; collect every declared grid setting.
  all_settings <- vector("list", length(size_grid))

  for (setting_index in seq_along(size_grid)) {
    current_size <- size_grid[[setting_index]]
    config <- list(
      experiment = "nonlinear_logit_bernoulli_general_theta_without_intercept_K15",
      N = current_size,
      J = current_size,
      K = 15L,
      repetitions = 100L,
      workers = N_WORKERS,
      base_seed = 20260814L,
      identity_copies = 2L,
      membership_probability = 0.45,
      zero_profile_fraction = 0,
      theta_mean = 0,
      theta_sd = 1,
      theta_scale = 3,
      theta_sparsity = "structured_Q_3_4_1_8_1_8",
      link = "logit",
      link_clip = 1e-04,
      score_epsilon = 1e-08
    )
    output_root <- OUTPUT_DIRECTORY

    all_settings[[setting_index]] <- run_general_theta_nonlinear_simulation(config)
  }
  all_metrics <- do.call(rbind, all_settings)
  all_metrics <- all_metrics[order(
    all_metrics$N, all_metrics$J, all_metrics$K,
    all_metrics$repetition
  ), , drop = FALSE]
  rownames(all_metrics) <- NULL
  dir.create(OUTPUT_DIRECTORY, recursive = TRUE, showWarnings = FALSE)
  RESULT_COLUMNS <- c(
    "N",
    "J",
    "K",
    "repetition",
    "seed",
    "success",
    "A_entry_error",
    "Theta_RMSE"
  )
  all_metrics <- all_metrics[, RESULT_COLUMNS, drop = FALSE]
  saveRDS(all_metrics, file.path(OUTPUT_DIRECTORY, "without_intercept.rds"))
}


if (sys.nframe() == 0L && !is.null(simulation_cluster)) {
  parallel::stopCluster(simulation_cluster)
  foreach::registerDoSEQ()
}
