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
  required_packages <- c("foreach", "doSNOW", "clue", "RcppGSLExample")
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

# Match unequal feature counts for the compiled IBP baseline.
align_unequal_feature_matrices_ibp_comparison <- function(Z_estimate, Z_truth, Theta_estimate, Theta_star,
                                                          complement_invariant = FALSE) {
  Z_estimate <- as.matrix(Z_estimate)
  Z_truth <- as.matrix(Z_truth)
  Theta_estimate <- as.matrix(Theta_estimate)
  Theta_star <- as.matrix(Theta_star)
  N <- nrow(Z_truth)
  J <- nrow(Theta_star)
  K_truth <- ncol(Z_truth)
  K_estimate <- ncol(Z_estimate)
  K_padded <- max(K_truth, K_estimate)
  Zt <- cbind(Z_truth, matrix(0L, N, K_padded - K_truth))
  Ze <- cbind(Z_estimate, matrix(0L, N, K_padded - K_estimate))
  Tt <- cbind(Theta_star, matrix(0, J, K_padded - K_truth))
  Te <- cbind(Theta_estimate, matrix(0, J, K_padded - K_estimate))
  cost <- matrix(0, K_padded, K_padded)
  for (truth_feature in seq_len(K_padded)) {
    for (estimate_feature in seq_len(K_padded)) {
      direct <- mean(abs(Zt[, truth_feature] - Ze[, estimate_feature]))
      if (isTRUE(complement_invariant) && truth_feature <= K_truth && estimate_feature <= K_estimate) {
        complement <- mean(abs(Zt[, truth_feature] - (1L - Ze[, estimate_feature])))
        cost[truth_feature, estimate_feature] <- min(direct, complement)
      } else {
        cost[truth_feature, estimate_feature] <- direct
      }
    }
  }
  assignment <- as.integer(clue::solve_LSAP(cost, maximum = FALSE))
  Ze_aligned <- Ze[, assignment, drop = FALSE]
  Te_aligned <- Te[, assignment, drop = FALSE]
  complemented <- rep(FALSE, K_padded)
  if (isTRUE(complement_invariant)) {
    for (truth_feature in seq_len(K_truth)) {
      estimate_feature <- assignment[truth_feature]
      if (estimate_feature <= K_estimate) {
        direct <- mean(abs(Z_truth[, truth_feature] - Z_estimate[, estimate_feature]))
        complement <- mean(abs(Z_truth[, truth_feature] - (1L - Z_estimate[, estimate_feature])))
        if (complement < direct) {
          Ze_aligned[, truth_feature] <- 1L - Ze_aligned[, truth_feature]
          complemented[truth_feature] <- TRUE
        }
      }
    }
  }
  matched <- assignment[seq_len(K_truth)] <= K_estimate
  matched_hamming <- vapply(seq_len(K_truth), function(feature) {
    mean(abs(Zt[, feature] - Ze_aligned[, feature]))
  }, numeric(1))
  list(
    Z_truth = Zt, Z_estimate = Ze_aligned,
    Theta_star = Tt, Theta_estimate = Te_aligned,
    assignment = assignment, complemented = complemented,
    matched_to_real_estimate = matched, matched_hamming = matched_hamming,
    K_padded = K_padded
  )
}


# ============================================================================
# 3. DATA GENERATION
# ============================================================================
generate_membership_no_zeros <- function(n, k, pure_profile_repeats, membership_probability) {
  A <- matrix(stats::rbinom(n * k, 1L, membership_probability), nrow = n, ncol = k)
  pure_rows <- seq_len(pure_profile_repeats * k)
  A[pure_rows, ] <- do.call(
    rbind, replicate(pure_profile_repeats, diag(k), simplify = FALSE)
  )
  zero_rows <- which(rowSums(A) == 0L)
  if (length(zero_rows)) A[zero_rows, 1L] <- 1L
  storage.mode(A) <- "integer"
  colnames(A) <- sprintf("feature_%d", seq_len(k))
  A
}

generate_iid_theta <- function(J, K, mu = 0, sigma = 1) {
  # Direct iid Gaussian entries. No whole-column sign flip is applied.
  matrix(
    stats::rnorm(J * K, mean = mu, sd = sigma),
    nrow = J,
    ncol = K
  )
}

# ============================================================================
# 4. REPLICATION, FITTING AND ERROR EVALUATION
# ============================================================================
simulate_ibp_data <- function(config, seed) {
  set.seed(seed)
  Z <- generate_membership_no_zeros(
    n = config$N, k = config$K,
    pure_profile_repeats = config$pure_profile_repeats,
    membership_probability = config$membership_probability
  )
  Theta <- generate_iid_theta(
    config$J,
    config$K,
    config$theta_mean,
    config$theta_sd
  )
  rownames(Theta) <- sprintf("item_%d", seq_len(config$J))
  colnames(Theta) <- colnames(Z)
  R_star <- Z %*% t(Theta)
  noise <- matrix(stats::rnorm(config$N * config$J, config$noise_mean, config$noise_sd),
    nrow = config$N, ncol = config$J
  )
  R <- R_star + noise
  colnames(R) <- rownames(Theta)
  initial_Z <- matrix(
    stats::rbinom(config$N * config$initial_features, 1L, config$initial_probability),
    nrow = config$N, ncol = config$initial_features
  )
  if (!any(initial_Z == 1L)) initial_Z[1L, 1L] <- 1L
  list(
    R = R, Z = Z, Theta = Theta,
    R_star = R_star, noise = noise, initial_Z = initial_Z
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

run_ibp_simulation <- function(config) {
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


  result <- tryCatch(
    {
      data <- simulate_ibp_data(config, seed)
      start_time <- proc.time()[["elapsed"]]
      fit <- fit_ibp_linear_gaussian(
        R = data$R, alpha = config$alpha_fixed,
        sigma_theta = config$theta_sd, sigma_noise = config$noise_sd,
        iterations = config$iterations, max_features = config$max_features,
        initial_Z = data$initial_Z, glfm_observation_variance = config$glfm_observation_variance,
        direct_gaussian = TRUE, sample_alpha = FALSE,
        alpha_prior_shape = 1, alpha_prior_rate = 1,
        sample_loading_variance = TRUE,
        loading_variance_prior_shape = 1, loading_variance_prior_rate = 1,
        noise_variance_prior_shape = 1, noise_variance_prior_rate = 1,
        theta_draw = FALSE, initialization_seed = seed + 100000L
      )
      elapsed_seconds <- proc.time()[["elapsed"]] - start_time
      strict <- align_unequal_feature_matrices_ibp_comparison(fit$Z, data$Z, fit$Theta, data$Theta, FALSE)
      complement <- align_unequal_feature_matrices_ibp_comparison(fit$Z, data$Z, fit$Theta, data$Theta, TRUE)
      glfm <- align_unequal_feature_matrices_ibp_comparison(fit$Z, data$Z, fit$Theta_glfm_draw, data$Theta, FALSE)
      structure <- compute_structure_metrics(strict, config$K, fit$K)
      theta_difference <- strict$Theta_estimate - strict$Theta_star
      R_star_hat <- fit$Z %*% t(fit$Theta)
      glfm_R_star_hat <- sweep(
        fit$Z %*% t(fit$Theta_glfm_draw), 2L,
        fit$glfm_item_offset, "+"
      )
      metric$success <- TRUE
      metric$elapsed_seconds <- elapsed_seconds
      metric$inferred_K <- fit$K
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
  source("code/simulation/General_CRYSTAL/IBP_comparison/IBP.R")

  size_grid <- c(200L, 500L, 1000L, 1500L)
  # One result row per replication; collect every declared grid setting.
  all_settings <- vector("list", length(size_grid))

  for (setting_index in seq_along(size_grid)) {
    current_size <- size_grid[[setting_index]]
    current_k <- 3L

    iterations <- 1000L
    max_features <- as.character(2L * current_k)

    config <- list(
      experiment = "ibp_linear_gaussian_fixed_alpha_strict_no_intercept_theta_iid_N01",
      N = current_size,
      J = current_size,
      K = current_k,
      repetitions = 100L,
      workers = N_WORKERS,
      base_seed = 20260815L,
      theta_mean = 0,
      theta_sd = 1,
      noise_mean = 0,
      noise_sd = 1,
      membership_probability = 0.45,
      pure_profile_repeats = 10L,
      initial_features = 1L,
      initial_probability = 0.5,
      alpha_fixed = current_k / sum(1 / seq_len(current_size)),
      alpha_rule = "fixed initial alpha = K*/H_N; alpha sampling disabled",
      iterations = iterations,
      max_features = max_features,
      direct_gaussian = TRUE,
      preprocessing = "no centering/rescaling; Y=X",
      sample_alpha = FALSE,
      sample_loading_variance = TRUE,
      loading_variance_prior_shape = 1,
      loading_variance_prior_rate = 1,
      noise_variance_prior_shape = 1,
      noise_variance_prior_rate = 1,
      glfm_observation_variance = 0.01
    )

    output_root <- OUTPUT_DIRECTORY
    all_settings[[setting_index]] <- run_ibp_simulation(config)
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
  saveRDS(all_metrics, file.path(OUTPUT_DIRECTORY, "ibp_sampler.rds"))
}


if (sys.nframe() == 0L && !is.null(simulation_cluster)) {
  parallel::stopCluster(simulation_cluster)
  foreach::registerDoSEQ()
}
