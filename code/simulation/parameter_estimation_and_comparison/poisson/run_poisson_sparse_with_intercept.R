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
  OUTPUT_DIRECTORY <- "output/simulation/parameter_estimation_and_comparison/poisson"
  EXPERIMENT <- "poisson_intercept_sparse"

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
# 3. DATA GENERATION
# ============================================================================
generate_Q_sparse <- function(J, K) {
  one_attribute <- diag(1, K, K)
  two_attribute <- one_attribute
  two_attribute[row(two_attribute) - col(two_attribute) == -1L] <- 1
  two_attribute[K, 1L] <- 1
  three_attribute <- two_attribute
  three_attribute[row(three_attribute) - col(three_attribute) == 1L] <- 1
  three_attribute[1L, K] <- 1

  q_one <- do.call(rbind, replicate(
    ceiling(J / K / 2), one_attribute,
    simplify = FALSE
  ))
  q_two <- do.call(rbind, replicate(
    ceiling(J / K / 4), two_attribute,
    simplify = FALSE
  ))
  q_three <- do.call(rbind, replicate(
    ceiling(J / K / 4), three_attribute,
    simplify = FALSE
  ))
  candidate <- rbind(q_one, q_two, q_three)
  Q <- candidate[sample(seq_len(nrow(candidate)), J), , drop = FALSE]
  storage.mode(Q) <- "integer"
  Q
}

generate_theta_poisson_sparse <- function(
  J,
  K,
  Q,
  shift = POISSON_THETA_SHIFT
) {
  # Both the unused draw and K exponentials per item reproduce the legacy code.
  Theta <- matrix(stats::runif(J * K), nrow = J)
  assign_theta <- function(j) (stats::rexp(K) + shift) * Q[j, ]
  Theta <- t(vapply(seq_len(J), assign_theta, numeric(K)))
  Theta
}

generate_A_with_intercept <- function(
  N,
  K,
  identity_copies = IDENTITY_COPIES,
  probability = MEMBERSHIP_PROBABILITY
) {
  zero_count <- ceiling(N / (2 * (K + 1)))
  zero_rows <- matrix(0L, nrow = zero_count, ncol = K)
  identity <- diag(1, K, K)
  planted <- matrix(rep(identity, identity_copies), ncol = K, byrow = TRUE)
  remaining_count <- N - nrow(zero_rows) - nrow(planted)
  remaining <- matrix(
    stats::rbinom(remaining_count * K, 1L, probability),
    ncol = K
  )
  A <- rbind(zero_rows, planted, remaining)
  storage.mode(A) <- "integer"
  A
}

generate_data <- function(experiment, N, J, K) {
  A <- generate_A_with_intercept(N, K)

  d <- rep(INTERCEPT, J)
  Q <- generate_Q_sparse(J, K)
  Theta <- generate_theta_poisson_sparse(J, K, Q)
  R_star <- A %*% t(Theta) +
    matrix(rep(d, N), nrow = N, byrow = TRUE)
  R <- matrix(stats::rpois(N * J, R_star), nrow = N)
  R[is.na(R)] <- 1

  list(R = R, A = A, Q = Q, Theta = Theta, d = d, R_star = R_star)
}

# ============================================================================
# 4. REPLICATION, FITTING AND ERROR EVALUATION
# ============================================================================
setting_grid <- function(experiment) {
  k_values <- {
    c(10L, 12L, 15L)
  }
  base_grid <- expand.grid(
    minimum_dimension = c(500L, 1000L, 1500L, 2000L),
    K = k_values,
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  grid <- data.frame(
    experiment = experiment,
    aspect_ratio = "N_eq_J",
    minimum_dimension = base_grid$minimum_dimension,
    N = base_grid$minimum_dimension,
    J = base_grid$minimum_dimension,
    K = base_grid$K,
    stringsAsFactors = FALSE
  )
  grid$identity_copies <- IDENTITY_COPIES
  grid$repetitions <- NA_integer_
  grid[, c(
    "experiment",
    "N", "J", "K", "identity_copies", "repetitions"
  )]
}

seed <- function(experiment, repetition) {
  as.integer(repetition^2)
}

empty_metric <- function(setting, repetition, seed) {
  data.frame(
    N = setting$N[[1L]],
    J = setting$J[[1L]],
    K = setting$K[[1L]],
    repetition = repetition,
    seed = seed,
    success = FALSE,
    A_MAE = NA_real_,
    Q_MAE = NA_real_,
    d_MAE = NA_real_,
    Theta_MAE = NA_real_,
    stringsAsFactors = FALSE
  )
}

run_replication <- function(setting, repetition) {
  experiment <- setting$experiment[[1L]]
  N <- setting$N[[1L]]
  J <- setting$J[[1L]]
  K <- setting$K[[1L]]
  seed <- seed(experiment, repetition)
  set.seed(seed)

  tryCatch(
    {
      generated <- generate_data(experiment, N, J, K)

      fit <- {
        CRYSTAL_poisson_int(sparse = TRUE, generated$R, K)
      }

      permutation <- hungarian_column_permutation(fit$A, generated$A)
      A_MAE <- mean(abs(fit$A[, permutation, drop = FALSE] - generated$A))
      Theta_MAE <- mean(abs(
        fit$Theta[, permutation, drop = FALSE] - generated$Theta
      ))
      Q_MAE <- if (is.null(generated$Q)) {
        NA_real_
      } else {
        mean(abs(fit$Q[, permutation, drop = FALSE] - generated$Q))
      }
      d_MAE <- if (is.null(generated$d)) {
        NA_real_
      } else {
        mean(abs(fit$d - generated$d))
      }

      data.frame(
        N = N,
        J = J,
        K = K,
        repetition = repetition,
        seed = seed,
        success = TRUE,
        A_MAE = A_MAE,
        Q_MAE = Q_MAE,
        d_MAE = d_MAE,
        Theta_MAE = Theta_MAE,
        stringsAsFactors = FALSE
      )
    },
    error = function(error) {
      empty_metric(setting, repetition, seed)
    }
  )
}

# ============================================================================
# 5. RESULT I/O AND SUMMARIES
# ============================================================================
# 5. RESULT I/O

# ============================================================================
# 7. HYPER-PARAMETERS
# ============================================================================
IDENTITY_COPIES <- 2L

MEMBERSHIP_PROBABILITY <- 0.5

POISSON_THETA_SHIFT <- 1.5

INTERCEPT <- 0.5

# ============================================================================
# 8. EXECUTION: generate data, fit methods, evaluate and save
# ============================================================================
if (sys.nframe() == 0L) {
  bundle_directory <- PROJECT_ROOT
  # Data generation and support functions are defined above.
  experiment <- EXPERIMENT

  source("code/CRYSTAL_poisson.R")

  grid <- setting_grid(experiment)

  repetitions <- 100L
  workers <- min(repetitions, N_WORKERS)

  output_default <- OUTPUT_DIRECTORY
  output_root <- normalizePath(
    output_default,
    mustWork = FALSE
  )
  dir.create(output_root, recursive = TRUE, showWarnings = FALSE)

  all_settings <- vector("list", nrow(grid))
  for (array_index in seq_len(nrow(grid))) {
    setting <- grid[array_index, , drop = FALSE]
    setting$repetitions <- repetitions
    setting_directory <- output_root

    replication_indices <- seq_len(repetitions)
    # Export the sourced methods and shared constants to socket workers.
    worker_names <- ls(.GlobalEnv, all.names = TRUE)
    worker_exports <- worker_names[vapply(mget(worker_names, .GlobalEnv), is.function, logical(1)) |
      grepl("^[A-Z][A-Z0-9_]*$", worker_names)]
    results <- foreach::foreach(
      repetition = replication_indices, .export = worker_exports, .noexport = worker_exports,
      .packages = sub("^package:", "", grep("^package:", search(), value = TRUE))
    ) %dopar% {
      run_replication(setting, repetition)
    }
    metrics <- do.call(rbind, results)
    metrics <- metrics[order(metrics$repetition), , drop = FALSE]
    all_settings[[array_index]] <- metrics
  }
  all_metrics <- do.call(rbind, all_settings)
  rownames(all_metrics) <- NULL
  RESULT_COLUMNS <- c(
    "N",
    "J",
    "K",
    "repetition",
    "seed",
    "success",
    "d_MAE",
    "A_MAE",
    "Q_MAE",
    "Theta_MAE"
  )
  all_metrics <- all_metrics[, RESULT_COLUMNS, drop = FALSE]
  saveRDS(all_metrics, file.path(output_root, "sparse_with_intercept.rds"))
}


if (sys.nframe() == 0L && !is.null(simulation_cluster)) {
  parallel::stopCluster(simulation_cluster)
  foreach::registerDoSEQ()
}
