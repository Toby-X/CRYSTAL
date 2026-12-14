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
  OUTPUT_DIRECTORY <- "output/simulation/General_CRYSTAL/IBP_comparison"

  # ============================================================================
  # 2. SETUP: use the working directory and apply the core settings
  # ============================================================================

  # Run from the reproducibility_materials directory.
  PROJECT_ROOT <- getwd()
  # -- Execution settings: apply the controls at the top of this script. --

  N_WORKERS <- if (isTRUE(USE_MULTICORE)) as.integer(N_CORES) else 1L

  # foreach uses local socket workers on every operating system.
  required_packages <- c("foreach", "doSNOW", "clue", "RSpectra")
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

# Match the unequal feature counts produced in this IBP comparison.
align_unequal_feature_matrices <- function(Z_estimate, Z_truth, Theta_estimate, Theta_star) {
  Z_estimate <- as.matrix(Z_estimate)
  Z_truth <- as.matrix(Z_truth)
  Theta_estimate <- as.matrix(Theta_estimate)
  Theta_star <- as.matrix(Theta_star)
  K_truth <- ncol(Z_truth)
  K_estimate <- ncol(Z_estimate)
  K_padded <- max(K_truth, K_estimate)
  Zt <- cbind(Z_truth, matrix(0L, nrow(Z_truth), K_padded - K_truth))
  Ze <- cbind(Z_estimate, matrix(0L, nrow(Z_estimate), K_padded - K_estimate))
  Tt <- cbind(Theta_star, matrix(0, nrow(Theta_star), K_padded - K_truth))
  Te <- cbind(Theta_estimate, matrix(0, nrow(Theta_estimate), K_padded - K_estimate))
  cost <- matrix(0, K_padded, K_padded)
  for (truth_feature in seq_len(K_padded)) {
    for (estimate_feature in seq_len(K_padded)) {
      cost[truth_feature, estimate_feature] <- mean(
        abs(Zt[, truth_feature] - Ze[, estimate_feature])
      )
    }
  }
  assignment <- as.integer(clue::solve_LSAP(cost, maximum = FALSE))
  Ze_aligned <- Ze[, assignment, drop = FALSE]
  Te_aligned <- Te[, assignment, drop = FALSE]
  list(
    Z_truth = Zt,
    Z_estimate = Ze_aligned,
    Theta_star = Tt,
    Theta_estimate = Te_aligned,
    assignment = assignment,
    matched_to_real_estimate = assignment[seq_len(K_truth)] <= K_estimate,
    K_padded = K_padded
  )
}


# ============================================================================
# 3. DATA GENERATION
# ============================================================================
generate_membership_no_zeros <- function(n, k, pure_profile_repeats, membership_probability) {
  A <- matrix(
    stats::rbinom(n * k, size = 1L, prob = membership_probability),
    nrow = n,
    ncol = k
  )
  pure_rows <- seq_len(pure_profile_repeats * k)
  A[pure_rows, ] <- do.call(
    rbind,
    replicate(pure_profile_repeats, diag(k), simplify = FALSE)
  )
  zero_rows <- which(rowSums(A) == 0L)
  if (length(zero_rows)) A[zero_rows, 1L] <- 1L
  storage.mode(A) <- "integer"
  colnames(A) <- sprintf("feature_%d", seq_len(k))
  A
}

# ============================================================================
# 4. REPLICATION, FITTING AND ERROR EVALUATION
# ============================================================================
simulate_paired_data <- function(config, seed) {
  set.seed(seed)
  Z <- generate_membership_no_zeros(
    n = config$N,
    k = config$K,
    pure_profile_repeats = config$pure_profile_repeats,
    membership_probability = config$membership_probability
  )
  # Direct iid Gaussian entries, matching the paired IBP generator exactly.
  # No whole-column sign flip or prespecified direction is used.
  Theta <- matrix(
    stats::rnorm(
      config$J * config$K,
      mean = config$theta_mean,
      sd = config$theta_sd
    ),
    nrow = config$J,
    ncol = config$K
  )
  rownames(Theta) <- sprintf("item_%d", seq_len(config$J))
  colnames(Theta) <- colnames(Z)
  R_star <- Z %*% t(Theta)
  noise <- matrix(
    stats::rnorm(config$N * config$J, mean = config$noise_mean, sd = config$noise_sd),
    nrow = config$N,
    ncol = config$J
  )
  R <- R_star + noise
  colnames(R) <- rownames(Theta)
  list(
    R = R,
    Y = R,
    Z = Z,
    Theta = Theta,
    R_star = R_star,
    noise = noise
  )
}

compute_structure_metrics <- function(alignment, K_truth, K_estimate) {
  difference <- alignment$Z_estimate != alignment$Z_truth
  list(
    Z_entry_error_padded = mean(difference),
    Z_row_error_padded = mean(rowSums(difference) > 0L),
    exact_structure_recovery = as.integer(
      K_truth == K_estimate && !any(difference)
    )
  )
}

run_crystal_simulation <- function(config) {
  source("code/CRYSTAL_general.R")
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
# 5. RESULT I/O
# ============================================================================
# ============================================================================
# 6. EXECUTION SUPPORT
# ============================================================================

repetition_seed <- function(config, repetition) {
  as.integer(config$base_seed + config$N * 1000L + config$K * 100000L + repetition)
}

metric_template <- function(config, repetition, seed) {
  data.frame(
    N = config$N,
    J = config$J,
    K = config$K,
    repetition = repetition,
    seed = seed,
    success = FALSE,
    elapsed_seconds = NA_real_,
    inferred_K = NA_integer_,
    Z_entry_error_padded = NA_real_,
    Z_row_error_padded = NA_real_,
    exact_structure_recovery = FALSE,
    Theta_RMSE_padded = NA_real_,
    R_star_RMSE = NA_real_,
    stringsAsFactors = FALSE
  )
}

run_one_repetition <- function(repetition, config) {
  seed <- repetition_seed(config, repetition)
  metric <- metric_template(config, repetition, seed)


  data <- NULL
  result <- tryCatch(
    {
      data <- simulate_paired_data(config, seed)
      start_time <- proc.time()[["elapsed"]]
      # Only include_intercept is set explicitly. All other algorithm controls
      # are the defaults of the bundled general-Theta implementation.
      fit <- CRYSTAL_general_Theta(
        R = data$R,
        k = config$K,
        include_intercept = FALSE
      )
      elapsed_seconds <- proc.time()[["elapsed"]] - start_time
      alignment <- align_unequal_feature_matrices(
        fit$A, data$Z, fit$Theta, data$Theta
      )
      structure <- compute_structure_metrics(alignment, config$K, ncol(fit$A))
      theta_difference <- alignment$Theta_estimate - alignment$Theta_star
      R_star_hat <- fit$A %*% t(fit$Theta)
      metric$success <- TRUE
      metric$elapsed_seconds <- elapsed_seconds
      metric$inferred_K <- fit$K0
      for (name in names(structure)) metric[[name]] <- structure[[name]]
      metric$Theta_RMSE_padded <- sqrt(mean(theta_difference^2))

      metric$R_star_RMSE <- sqrt(mean((R_star_hat - data$R_star)^2))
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
  code_directory <- PROJECT_ROOT
  # Data generation and support functions are defined above.
  size_grid <- c(200L, 500L, 1000L, 1500L)
  # One result row per replication; collect every declared grid setting.
  all_settings <- vector("list", length(size_grid))

  for (setting_index in seq_along(size_grid)) {
    current_size <- size_grid[[setting_index]]
    config <- list(
      experiment = "crystal_general_theta_strict_no_intercept_paired_ibp_grid_theta_iid_N01",
      N = current_size,
      J = current_size,
      K = 3L,
      repetitions = 100L,
      workers = N_WORKERS,
      base_seed = 20260815L,
      pure_profile_repeats = 10L,
      membership_probability = 0.45,
      theta_mean = 0,
      theta_sd = 1,
      noise_mean = 0,
      noise_sd = 1,
      include_intercept = FALSE,
      algorithm = "CRYSTAL_general_Theta_default_controls_include_intercept_FALSE"
    )

    output_root <- OUTPUT_DIRECTORY
    all_settings[[setting_index]] <- run_crystal_simulation(config)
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
    "elapsed_seconds",
    "inferred_K",
    "Z_entry_error_padded",
    "Z_row_error_padded",
    "exact_structure_recovery",
    "Theta_RMSE_padded",
    "R_star_RMSE"
  )
  all_metrics <- all_metrics[, RESULT_COLUMNS, drop = FALSE]
  saveRDS(all_metrics, file.path(OUTPUT_DIRECTORY, "crystal.rds"))
}


if (sys.nframe() == 0L && !is.null(simulation_cluster)) {
  parallel::stopCluster(simulation_cluster)
  foreach::registerDoSEQ()
}
