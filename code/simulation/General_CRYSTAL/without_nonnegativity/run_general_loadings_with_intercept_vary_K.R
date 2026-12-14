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
  required_packages <- c("foreach", "doSNOW", "RSpectra", "clue", "dbscan")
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
  b,
  mu = 0,
  sigma = 1,
  return_diagnostics = FALSE
) {
  J <- as.integer(J)
  K <- as.integer(K)
  b <- as.numeric(b)

  mu_input <- as.numeric(mu)
  mu <- rep(mu_input, length.out = J)
  if (is.matrix(sigma)) {
    sigma_variance <- diag(sigma)
    sigma_sd <- sqrt(sigma_variance)
  } else {
    sigma_input <- as.numeric(sigma)
    sigma_sd <- rep(sigma_input, length.out = J)
  }

  # Matrix-wise generation: each column is an independent N(mu, diag(sigma^2))
  # draw.  The sign multiplier is computed for all K columns at once.
  raw_theta <- matrix(rnorm(J * K), nrow = J, ncol = K)
  raw_theta <- sweep(raw_theta, 1L, sigma_sd, "*")
  raw_theta <- sweep(raw_theta, 1L, mu, "+")
  raw_projection <- as.numeric(crossprod(b, raw_theta))
  signs <- ifelse(raw_projection < 0, -1, 1)
  oriented_theta <- sweep(raw_theta, 2L, signs, "*")
  oriented_projection <- as.numeric(crossprod(b, oriented_theta))


  if (isTRUE(return_diagnostics)) {
    return(list(
      Theta = oriented_theta,
      raw_Theta = raw_theta,
      raw_projection = raw_projection,
      signs = signs,
      projection = oriented_projection,
      mu = mu,
      sigma = if (is.matrix(sigma)) sigma else sigma_sd,
      sigma_sd = sigma_sd,
      b = b
    ))
  }

  oriented_theta
}

generate_d_oriented_general_theta <- function(
  J,
  K,
  d_mu = 0,
  d_sigma = 1,
  theta_mu = 0,
  theta_sigma = 1,
  return_diagnostics = FALSE
) {
  normal_parameters <- function(mu, sigma, j, prefix) {
    mu <- as.numeric(mu)
    if (is.matrix(sigma)) {
      diagonal <- diag(diag(sigma))
      standard_deviation <- sqrt(diag(sigma))
    } else {
      sigma <- as.numeric(sigma)
      standard_deviation <- rep(sigma, length.out = j)
    }
    list(mean = rep(mu, length.out = j), sd = standard_deviation)
  }

  J <- as.integer(J)
  K <- as.integer(K)

  d_parameters <- normal_parameters(
    mu = d_mu,
    sigma = d_sigma,
    j = J,
    prefix = "d"
  )
  theta_parameters <- normal_parameters(
    mu = theta_mu,
    sigma = theta_sigma,
    j = J,
    prefix = "theta"
  )

  # The order is deliberate: d must be realized before it is used as the
  # identifying direction for the independently generated Theta columns.
  d <- d_parameters$mean + d_parameters$sd * stats::rnorm(J)

  raw_theta <- matrix(stats::rnorm(J * K), nrow = J, ncol = K)
  raw_theta <- sweep(raw_theta, 1L, theta_parameters$sd, "*")
  raw_theta <- sweep(raw_theta, 1L, theta_parameters$mean, "+")
  raw_projection <- as.numeric(crossprod(d, raw_theta))
  orientation_sign <- ifelse(raw_projection < 0, -1, 1)
  Theta <- sweep(raw_theta, 2L, orientation_sign, "*")
  projection <- as.numeric(crossprod(d, Theta))


  result <- list(d = d, Theta = Theta)
  if (isTRUE(return_diagnostics)) {
    result$raw_Theta <- raw_theta
    result$raw_projection <- raw_projection
    result$signs <- orientation_sign
    result$projection <- projection
    result$d_mu <- d_parameters$mean
    result$d_sigma_sd <- d_parameters$sd
    result$theta_mu <- theta_parameters$mean
    result$theta_sigma_sd <- theta_parameters$sd
  }
  result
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
    intercept_RMSE = NA_real_,
    stringsAsFactors = FALSE
  )
}

repetition_seed <- function(config, repetition) {
  as.integer(
    config$base_seed + config$N * 1000L + config$K * 100000L +
      repetition + if (config$include_intercept) 100000000L else 0L
  )
}

run_one_repetition <- function(repetition, config) {
  seed <- repetition_seed(config, repetition)
  metric <- metric_template(config, repetition, seed)


  result <- tryCatch(
    {
      set.seed(seed)
      b <- rep(1 / sqrt(config$J), config$J)
      generated_parameters <- if (config$include_intercept) {
        generate_d_oriented_general_theta(
          J = config$J,
          K = config$K,
          d_mu = config$intercept_mean,
          d_sigma = config$intercept_sd,
          theta_mu = config$theta_mean,
          theta_sigma = config$theta_sd,
          return_diagnostics = TRUE
        )
      } else {
        generate_general_theta(
          J = config$J,
          K = config$K,
          b = b,
          mu = config$theta_mean,
          sigma = config$theta_sd,
          return_diagnostics = TRUE
        )
      }
      Theta_star <- generated_parameters$Theta
      d_star <- if (config$include_intercept) {
        generated_parameters$d
      } else {
        numeric(config$J)
      }

      forced_zero_count <- if (config$include_intercept) {
        as.integer(round(config$zero_profile_fraction * config$N))
      } else {
        0L
      }
      A_star <- generate_exact_identity_membership(
        n = config$N,
        k = config$K,
        identity_copies = config$identity_copies,
        membership_probability = config$membership_probability,
        forced_zero_count = forced_zero_count,
        retain_random_zero_rows = config$include_intercept
      )

      R_star <- A_star %*% t(Theta_star)
      if (config$include_intercept) {
        R_star <- sweep(R_star, 2L, d_star, "+")
      }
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
        include_intercept = TRUE
      )

      alignment <- align_columns_hungarian(fit$A, A_star)
      permutation <- alignment$permutation
      A_estimate <- alignment$aligned
      Theta_estimate <- fit$Theta[, permutation, drop = FALSE]
      A_difference <- A_estimate != A_star

      metric$success <- TRUE
      metric$A_entry_error <- mean(A_difference)
      metric$Theta_RMSE <- sqrt(mean((Theta_estimate - Theta_star)^2))
      metric$intercept_RMSE <- if (config$include_intercept) {
        sqrt(mean((fit$d - d_star)^2))
      } else {
        NA_real_
      }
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
  if (isTRUE(config$include_intercept)) {
    invisible(dbscan::hdbscan(warmup_matrix[, 1L, drop = FALSE], minPts = 5L))
  }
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
generate_l2_general_theta <- generate_d_oriented_general_theta

# ============================================================================
# 8. EXECUTION: generate data, fit methods, evaluate and save
# ============================================================================
if (sys.nframe() == 0L) {
  # Simulation: linear general-Theta K sweep with an intercept.
  # N = J = 1000 and K varies over 10, 20, and 30.
  code_directory <- PROJECT_ROOT
  # Data generation and support functions are defined above.
  k_grid <- c(10L, 20L, 30L)
  # One result row per replication; collect every declared grid setting.
  all_settings <- vector("list", length(k_grid))

  for (setting_index in seq_along(k_grid)) {
    current_k <- k_grid[[setting_index]]
    current_size <- 1000L

    config <- list(
      experiment = "linear_general_theta_new_intercept_fixed_N1000_dsd1_thetasd3",
      N = current_size,
      J = current_size,
      K = current_k,
      repetitions = 100L,
      workers = N_WORKERS,
      base_seed = 20260821L,
      include_intercept = TRUE,
      identity_copies = 2L,
      membership_probability = 0.45,
      zero_profile_fraction = 0.12,
      theta_mean = 0,
      theta_sd = 3,
      intercept_mean = 0,
      intercept_sd = 1,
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
    "Theta_RMSE",
    "intercept_RMSE"
  )
  all_metrics <- all_metrics[, RESULT_COLUMNS, drop = FALSE]
  saveRDS(all_metrics, file.path(OUTPUT_DIRECTORY, "with_intercept_vary_K.rds"))
}


if (sys.nframe() == 0L && !is.null(simulation_cluster)) {
  parallel::stopCluster(simulation_cluster)
  foreach::registerDoSEQ()
}
