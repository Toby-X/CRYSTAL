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
  OUTPUT_DIRECTORY <- "output/simulation/parameter_estimation_and_comparison/weak_signal"

  # ============================================================================
  # 2. SETUP: use the working directory and apply the core settings
  # ============================================================================

  # Run from the reproducibility_materials directory.
  PROJECT_ROOT <- getwd()
  # -- Execution settings: apply the controls at the top of this script. --

  N_WORKERS <- if (isTRUE(USE_MULTICORE)) as.integer(N_CORES) else 1L

  # foreach uses local socket workers on every operating system.
  required_packages <- c("foreach", "doSNOW", "MASS", "RSpectra", "clue")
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
# 8. EXECUTION: generate data, fit methods, evaluate and save
# ============================================================================
if (sys.nframe() == 0L) {
  # Dense-loading Poisson simulation without an intercept and with decreasing loading
  # replication separately.
  code_directory <- PROJECT_ROOT
  source("code/simulation/parameter_estimation_and_comparison/weak_signal/CRYSTAL_poisson.R")

  N_FIXED <- 1000L
  J_FIXED <- 1000L
  K_FIXED <- 15L
  SVD_RANK_FIXED <- K_FIXED
  THETA_SCALES <- c(1, 2, 5, 10)
  IDENTITY_COPIES <- 2L
  MEMBERSHIP_PROBABILITY <- 0.5
  BASE_SEED_DEFAULT <- 20260828L

  build_simulation_grid <- function() {
    data.frame(
      array_index = seq_along(THETA_SCALES),
      N = N_FIXED,
      J = J_FIXED,
      K = K_FIXED,
      requested_rank = SVD_RANK_FIXED,
      theta_scale = THETA_SCALES,
      identity_copies = IDENTITY_COPIES,
      stringsAsFactors = FALSE
    )
  }

  generate_A_no_intercept <- function(
    N,
    K,
    identity_copies = IDENTITY_COPIES,
    membership_probability = MEMBERSHIP_PROBABILITY
  ) {
    identity_rows <- do.call(
      rbind,
      replicate(identity_copies, diag(K), simplify = FALSE)
    )
    reserved_row_count <- nrow(identity_rows)

    random_row_count <- N - reserved_row_count
    random_rows <- matrix(
      rbinom(random_row_count * K, 1L, membership_probability),
      nrow = random_row_count,
      ncol = K
    )

    A <- rbind(identity_rows, random_rows)

    # This matches the existing intercept-free Poisson convention:
    # an all-zero profile would generate a deterministic all-zero response row,
    # so accidental zero profiles are replaced by uniformly selected pure rows.
    zero_rows <- which(rowSums(A) == 0L)
    if (length(zero_rows) > 0L) {
      replacement_attributes <- sample.int(K, length(zero_rows), replace = TRUE)
      A[zero_rows, ] <- 0L
      A[cbind(zero_rows, replacement_attributes)] <- 1L
    }

    attr(A, "accidental_zero_rows_replaced") <- length(zero_rows)
    A
  }

  generate_dense_theta <- function(J, K, theta_scale) {
    matrix(
      rexp(J * K, rate = 1),
      nrow = J,
      ncol = K
    ) / theta_scale
  }

  generate_poisson_data <- function(setting) {
    N <- setting$N[[1L]]
    J <- setting$J[[1L]]
    K <- setting$K[[1L]]
    theta_scale <- setting$theta_scale[[1L]]

    A <- generate_A_no_intercept(
      N = N,
      K = K,
      identity_copies = setting$identity_copies[[1L]]
    )
    Theta <- generate_dense_theta(J, K, theta_scale)
    R_star <- tcrossprod(A, Theta)


    R <- matrix(
      rpois(N * J, lambda = as.vector(R_star)),
      nrow = N,
      ncol = J
    )

    list(
      R = R,
      A = A,
      Theta = Theta,
      R_star = R_star,
      accidental_zero_rows_replaced =
        as.integer(attr(A, "accidental_zero_rows_replaced"))
    )
  }

  metric_template <- function(setting, repetition, seed) {
    data.frame(
      N = setting$N,
      J = setting$J,
      K = setting$K,
      theta_scale = setting$theta_scale,
      repetition = repetition,
      seed = seed,
      success = FALSE,
      A_entry_error = NA_real_,
      A_row_error = NA_real_,
      Theta_RMSE = NA_real_,
      Theta_relative_RMSE = NA_real_,
      stringsAsFactors = FALSE
    )
  }

  run_one_replication <- function(
    repetition,
    setting,
    base_seed
  ) {
    seed <- as.integer(base_seed + setting$array_index[[1L]] * 10000L + repetition)
    metric <- metric_template(setting, repetition, seed)

    metric <- tryCatch(
      {
        set.seed(seed)
        generated <- generate_poisson_data(setting)

        fit <- CRYSTAL_weak_signal_fixed_rank(
          generated$R,
          K = setting$K[[1L]],
          rank = setting$requested_rank[[1L]]
        )

        aligned_A <- align_columns_hungarian(fit$A, generated$A)
        A_estimate <- aligned_A$aligned
        Theta_estimate <- fit$Theta[, aligned_A$permutation, drop = FALSE]
        A_entry_error <- mean(A_estimate != generated$A)
        theta_difference <- Theta_estimate - generated$Theta
        theta_rmse <- sqrt(mean(theta_difference^2))

        data.frame(
          N = setting$N,
          J = setting$J,
          K = setting$K,
          theta_scale = setting$theta_scale,
          repetition = repetition,
          seed = seed,
          success = TRUE,
          A_entry_error = A_entry_error,
          A_row_error = mean(rowSums(A_estimate != generated$A) > 0L),
          Theta_RMSE = theta_rmse,
          Theta_relative_RMSE = theta_rmse /
            sqrt(mean(generated$Theta^2)),
          stringsAsFactors = FALSE
        )
      },
      error = function(error) {
        metric
      }
    )


    metric
  }

  simulation_grid <- build_simulation_grid()

  repetitions <- 100L
  workers <- N_WORKERS
  workers <- min(workers, repetitions)

  base_seed <- BASE_SEED_DEFAULT
  output_directory <- normalizePath(
    OUTPUT_DIRECTORY,
    mustWork = FALSE
  )
  dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)

  all_settings <- vector("list", nrow(simulation_grid))

  for (array_index in seq_len(nrow(simulation_grid))) {
    setting <- simulation_grid[array_index, , drop = FALSE]
    scale_label <- format(setting$theta_scale[[1L]], scientific = FALSE, trim = TRUE)
    setting_directory <- file.path(
      output_directory,
      sprintf(
        "setting_%02d_theta_scale_%s_N%d_J%d_K%d",
        array_index,
        scale_label,
        setting$N[[1L]],
        setting$J[[1L]],
        setting$K[[1L]]
      )
    )

    # Export the sourced methods and shared constants to socket workers.
    worker_names <- ls(.GlobalEnv, all.names = TRUE)
    worker_exports <- worker_names[vapply(mget(worker_names, .GlobalEnv), is.function, logical(1)) |
      grepl("^[A-Z][A-Z0-9_]*$", worker_names)]
    results <- foreach::foreach(
      repetition = seq_len(repetitions), .export = worker_exports, .noexport = worker_exports,
      .packages = sub("^package:", "", grep("^package:", search(), value = TRUE))
    ) %dopar% {
      run_one_replication(repetition, setting, base_seed)
    }
    metrics <- do.call(rbind, results)
    metrics <- metrics[order(metrics$repetition), , drop = FALSE]

    all_settings[[array_index]] <- metrics
  }
  all_metrics <- do.call(rbind, all_settings)
  rownames(all_metrics) <- NULL
  dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)
  RESULT_COLUMNS <- c(
    "N",
    "J",
    "K",
    "theta_scale",
    "repetition",
    "seed",
    "success",
    "A_entry_error",
    "A_row_error",
    "Theta_RMSE",
    "Theta_relative_RMSE"
  )
  all_metrics <- all_metrics[, RESULT_COLUMNS, drop = FALSE]
  saveRDS(all_metrics, file.path(output_directory, "poisson_without_intercept.rds"))
}


if (sys.nframe() == 0L && !is.null(simulation_cluster)) {
  parallel::stopCluster(simulation_cluster)
  foreach::registerDoSEQ()
}
