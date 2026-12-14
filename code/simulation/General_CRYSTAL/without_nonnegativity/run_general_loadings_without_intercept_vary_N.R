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
  OUTPUT_DIRECTORY <- "output/simulation/General_CRYSTAL/without_nonnegativity"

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
      raw_Theta = Theta,
      mu = mu,
      sigma = if (is.matrix(sigma)) sigma else sigma_sd,
      sigma_sd = sigma_sd
    ))
  }

  Theta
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

  pure_counts <- vapply(seq_len(k), function(feature) {
    sum(rowSums(A) == 1L & A[, feature] == 1L)
  }, integer(1))

  A
}

# ============================================================================
# 4. REPLICATION, FITTING AND ERROR EVALUATION
# ============================================================================
run_general_theta_simulation <- function(config) {
  source("code/CRYSTAL_general.R")
  source("code/utils.R")
  # Export sourced methods and shared constants to the socket workers.
  worker_names <- ls(.GlobalEnv, all.names = TRUE)
  worker_exports <- worker_names[vapply(mget(worker_names, .GlobalEnv), is.function, logical(1)) |
    grepl("^[A-Z][A-Z0-9_]*$", worker_names)]
  warmup_numerics(config)
  repetition_chunks <- parallel::splitIndices(config$repetitions, config$workers)
  chunks <- foreach::foreach(
    repetitions = repetition_chunks, .export = worker_exports, .noexport = worker_exports,
    .packages = sub("^package:", "", grep("^package:", search(), value = TRUE))
  ) %dopar% {
    run_repetition_chunk(repetitions, config)
  }
  do.call(rbind, unlist(chunks, recursive = FALSE))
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

repetition_seed <- function(config, repetition) {
  as.integer(
    config$base_seed + config$N * 1000L + config$K * 100000L +
      repetition
  )
}

run_one_repetition <- function(repetition, config) {
  seed <- repetition_seed(config, repetition)
  metric <- metric_template(config, repetition, seed)


  result <- tryCatch(
    {
      set.seed(seed)
      generated_parameters <- generate_general_theta(
        J = config$J,
        K = config$K,
        mu = config$theta_mean,
        sigma = config$theta_sd,
        return_diagnostics = TRUE
      )
      Theta_star <- generated_parameters$Theta
      forced_zero_count <- 0L
      A_star <- generate_exact_identity_membership(
        n = config$N,
        k = config$K,
        identity_copies = config$identity_copies,
        membership_probability = config$membership_probability,
        forced_zero_count = forced_zero_count,
        retain_random_zero_rows = FALSE
      )

      R_star <- A_star %*% t(Theta_star)
      R <- R_star + matrix(
        stats::rnorm(
          config$N * config$J,
          mean = config$noise_mean,
          sd = config$noise_sd
        ),
        nrow = config$N,
        ncol = config$J
      )
      fit <- CRYSTAL_general_Theta(
        R = R,
        k = config$K,
        score_epsilon = config$score_epsilon,
        include_intercept = FALSE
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

warmup_numerics <- function(config) {
  warmup_n <- max(32L, 2L * as.integer(config$K) + 4L)
  warmup_rank <- min(as.integer(config$K), warmup_n - 1L)
  set.seed(910000L + as.integer(config$K))
  warmup_matrix <- matrix(stats::rnorm(warmup_n * warmup_n), nrow = warmup_n)
  invisible(RSpectra::svds(warmup_matrix, warmup_rank))
  invisible(stats::density(warmup_matrix[, 1L], n = 512L))
  invisible(stats::kmeans(warmup_matrix[, 1L, drop = FALSE], centers = 2L, nstart = 1L))
  invisible(clue::solve_LSAP(matrix(stats::runif(16L), nrow = 4L), maximum = FALSE))
  invisible(NULL)
}

run_repetition_chunk <- function(repetitions, config) {
  warmup_numerics(config)
  tryCatch(
    lapply(repetitions, run_one_repetition,
      config = config
    ),
    error = function(error) {
      lapply(repetitions, function(repetition) {
        seed <- repetition_seed(config, repetition)
        metric_template(config, repetition, seed)
      })
    }
  )
}

# ============================================================================
# 7. HYPER-PARAMETERS
# ============================================================================
# ============================================================================
# 8. EXECUTION: generate data, fit methods, evaluate and save
# ============================================================================
if (sys.nframe() == 0L) {
  # Simulation: strict no-intercept linear general-Theta model.
  # K = 15 and N = J varies over 500, 1000, 2000, and 5000.
  code_directory <- PROJECT_ROOT
  # Data generation and support functions are defined above.
  size_grid <- c(500L, 1000L, 2000L, 5000L)
  # One result row per replication; collect every declared grid setting.
  all_settings <- vector("list", length(size_grid))

  for (setting_index in seq_along(size_grid)) {
    current_size <- size_grid[[setting_index]]

    config <- list(
      experiment = "linear_general_theta_no_intercept_fixed_K15_thetasd3",
      N = current_size,
      J = current_size,
      K = 15L,
      repetitions = 100L,
      workers = N_WORKERS,
      base_seed = 20260820L,
      identity_copies = 2L,
      membership_probability = 0.45,
      zero_profile_fraction = 0,
      theta_mean = 0,
      theta_sd = 3,
      noise_mean = 0,
      noise_sd = 1,
      score_epsilon = 1e-08
    )

    output_root <- OUTPUT_DIRECTORY

    all_settings[[setting_index]] <- run_general_theta_simulation(config)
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
  saveRDS(all_metrics, file.path(OUTPUT_DIRECTORY, "without_intercept_vary_N.rds"))
}


if (sys.nframe() == 0L && !is.null(simulation_cluster)) {
  parallel::stopCluster(simulation_cluster)
  foreach::registerDoSEQ()
}
