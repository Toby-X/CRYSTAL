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
  OUTPUT_DIRECTORY <- "output/simulation/parameter_estimation_and_comparison/correlated_loadings"

  # ============================================================================
  # 2. SETUP: use the working directory and apply the core settings
  # ============================================================================

  # Run from the reproducibility_materials directory.
  PROJECT_ROOT <- getwd()
  # -- Execution settings: apply the controls at the top of this script. --

  N_WORKERS <- if (isTRUE(USE_MULTICORE)) as.integer(N_CORES) else 1L

  # foreach uses local socket workers on every operating system.
  required_packages <- c("foreach", "doSNOW", "RSpectra", "clue", "MASS")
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
generate_correlated_theta <- function(J, K, rho) {
  common_factor <- stats::rexp(J, rate = 1)
  individual_factor <- matrix(
    stats::rexp(J * K, rate = 1),
    nrow = J,
    ncol = K
  )
  sqrt(rho) * common_factor + sqrt(1 - rho) * individual_factor
}

generate_A_with_intercept <- function(
  N,
  K,
  zero_profile_count = ceiling(N / (2 * (K + 1))),
  identity_copies = ceiling(N / (3 * K)),
  membership_probability = 0.5
) {
  zero_rows <- matrix(0L, nrow = zero_profile_count, ncol = K)
  identity_rows <- do.call(
    rbind,
    replicate(identity_copies, diag(K), simplify = FALSE)
  )
  reserved_rows <- nrow(zero_rows) + nrow(identity_rows)

  random_row_count <- N - reserved_rows
  random_rows <- matrix(
    stats::rbinom(
      random_row_count * K,
      size = 1L,
      prob = membership_probability
    ),
    nrow = random_row_count,
    ncol = K
  )

  # Retain naturally occurring all-zero rows in the random block, as in the
  # preceding with-intercept simulations.
  rbind(zero_rows, identity_rows, random_rows)
}

generate_orthogonal_intercept <- function(
  Theta,
  intercept_mean = 0.5,
  intercept_half_width = 0.45
) {
  Theta <- as.matrix(Theta)
  J <- nrow(Theta)


  raw_direction <- sample(rep(c(-1, 1), length.out = J), size = J)
  augmented_theta <- cbind(intercept = 1, Theta)
  orthogonal_direction <- as.numeric(
    qr.resid(qr(augmented_theta), raw_direction)
  )

  maximum_absolute_entry <- max(abs(orthogonal_direction))
  orthogonal_direction <- orthogonal_direction / maximum_absolute_entry

  d <- intercept_mean + intercept_half_width * orthogonal_direction
  d
}

generate_data <- function(
  N,
  J,
  K,
  rho,
  regime,
  intercept_mean = 0.5,
  intercept_half_width = 0.45
) {
  A <- {
    generate_A_with_intercept(N, K)
  }
  Theta <- generate_correlated_theta(J, K, rho)
  d <- {
    generate_orthogonal_intercept(
      Theta,
      intercept_mean = intercept_mean,
      intercept_half_width = intercept_half_width
    )
  }

  R_star <- tcrossprod(A, Theta) +
    matrix(d, nrow = N, ncol = J, byrow = TRUE)

  R <- matrix(
    stats::rpois(N * J, lambda = as.vector(R_star)),
    nrow = N,
    ncol = J
  )
  list(
    R = R,
    A = A,
    Theta = Theta,
    d = d
  )
}

# ============================================================================
# 4. REPLICATION, FITTING AND ERROR EVALUATION
# ============================================================================
# ============================================================================
# 8. EXECUTION: generate data, fit methods, evaluate and save
# ============================================================================
if (sys.nframe() == 0L) {
  # N = J = 2000 is fixed, K is in {10, 15, 20}, and both the no-intercept and
  # with-intercept regimes are run. The with-intercept regime uses the updated
  # orthogonal-intercept generator and the original adaptive rank rule. Each

  Sys.setenv(
    OMP_NUM_THREADS = "1",
    OPENBLAS_NUM_THREADS = "1",
    MKL_NUM_THREADS = "1",
    VECLIB_MAXIMUM_THREADS = "1",
    NUMEXPR_NUM_THREADS = "1"
  )
  code_directory <- PROJECT_ROOT
  source("code/simulation/parameter_estimation_and_comparison/correlated_loadings/CRYSTAL_poisson.R")
  # Data generation and support functions are defined above.
  TARGET_RHO <- 0.3
  N_FIXED <- 2000L
  K_VALUES <- c(10L, 15L, 20L)
  INTERCEPT_MEAN <- 0.5
  INTERCEPT_HALF_WIDTH <- 0.45
  BASE_SEED_DEFAULT <- 202608300L

  build_simulation_grid <- function() {
    grid <- expand.grid(
      K = K_VALUES,
      regime = "with_intercept",
      KEEP.OUT.ATTRS = FALSE,
      stringsAsFactors = FALSE
    )
    grid$N <- N_FIXED
    grid$J <- N_FIXED
    grid$rho <- TARGET_RHO
    grid <- grid[, c("regime", "N", "J", "K", "rho")]
    rownames(grid) <- NULL
    grid
  }

  generate_poisson_data <- function(setting) {
    generate_data(
      N = as.integer(setting$N[[1L]]),
      J = as.integer(setting$J[[1L]]),
      K = as.integer(setting$K[[1L]]),
      rho = as.numeric(setting$rho[[1L]]),
      regime = as.character(setting$regime[[1L]]),
      intercept_mean = INTERCEPT_MEAN,
      intercept_half_width = INTERCEPT_HALF_WIDTH
    )
  }

  metric_template <- function(setting, repetition, seed) {
    data.frame(
      regime = setting$regime,
      N = setting$N,
      J = setting$J,
      K = setting$K,
      target_rho = setting$rho,
      repetition = repetition,
      seed = seed,
      success = FALSE,
      A_entry_error = NA_real_,
      Theta_RMSE = NA_real_,
      d_RMSE = NA_real_,
      stringsAsFactors = FALSE
    )
  }

  run_one_replication <- function(
    repetition,
    setting,
    base_seed
  ) {
    seed <- as.integer(base_seed + setting$seed_index * 10000L + repetition)
    metric <- metric_template(setting, repetition, seed)

    metric <- tryCatch(
      {
        set.seed(seed)
        generated <- generate_poisson_data(setting)

        with_intercept <- identical(setting$regime[[1L]], "with_intercept")
        fit <- {
          CRYSTAL_correlated_int(
            generated$R,
            K = setting$K[[1L]]
          )
        }

        retained_rank <- {
          as.integer(fit$retained_rank)
        }
        relative_gap <- {
          as.numeric(fit$relative_gap)
        }
        expected_rank <- if (relative_gap <= 0.5) {
          setting$K[[1L]] + 1L
        } else {
          setting$K[[1L]]
        }

        aligned_A <- align_columns_hungarian(fit$A, generated$A)
        A_estimate <- aligned_A$aligned
        Theta_estimate <- fit$Theta[, aligned_A$permutation, drop = FALSE]
        A_entry_error <- mean(A_estimate != generated$A)
        estimated_zero_profile <- {
          as.logical(fit$zero_profile)
        }

        data.frame(
          regime = setting$regime,
          N = setting$N,
          J = setting$J,
          K = setting$K,
          target_rho = setting$rho,
          repetition = repetition,
          seed = seed,
          success = TRUE,
          A_entry_error = A_entry_error,
          Theta_RMSE = sqrt(mean((Theta_estimate - generated$Theta)^2)),
          d_RMSE = {
            sqrt(mean((fit$d - generated$d)^2))
          },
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

  default_output <- OUTPUT_DIRECTORY
  output_root <- normalizePath(
    OUTPUT_DIRECTORY,
    mustWork = FALSE
  )

  all_settings <- vector("list", nrow(simulation_grid))

  for (array_index in seq_len(nrow(simulation_grid))) {
    setting <- simulation_grid[array_index, , drop = FALSE]
    # Original combined-grid row: no-intercept settings precede intercept settings.
    setting$seed_index <- array_index + nrow(simulation_grid)
    setting_name <- sprintf(
      "setting_%s_N%d_J%d_K%d_rho03",
      setting$regime,
      setting$N,
      setting$J,
      setting$K
    )
    setting_directory <- file.path(output_root, setting_name)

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
  dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
  RESULT_COLUMNS <- c(
    "regime",
    "N",
    "J",
    "K",
    "target_rho",
    "repetition",
    "seed",
    "success",
    "A_entry_error",
    "Theta_RMSE",
    "d_RMSE"
  )
  all_metrics <- all_metrics[, RESULT_COLUMNS, drop = FALSE]
  saveRDS(all_metrics, file.path(output_root, "with_intercept_vary_K.rds"))
}


if (sys.nframe() == 0L && !is.null(simulation_cluster)) {
  parallel::stopCluster(simulation_cluster)
  foreach::registerDoSEQ()
}
