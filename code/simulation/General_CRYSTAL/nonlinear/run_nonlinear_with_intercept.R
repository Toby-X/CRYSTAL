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

apply_theta_sparsity_and_orient <- function(
  theta_normal,
  Q,
  b,
  theta_scale = 1
) {
  theta_normal <- as.matrix(theta_normal)
  Q <- as.matrix(Q)
  b <- as.numeric(b)

  theta_sparse <- theta_scale * Q * theta_normal
  sparse_projection <- as.numeric(crossprod(b, theta_sparse))
  signs <- ifelse(sparse_projection < 0, -1, 1)
  theta_oriented <- sweep(theta_sparse, 2L, signs, "*")
  final_projection <- as.numeric(crossprod(b, theta_oriented))

  theta_oriented
}

generate_d_oriented_sparse_theta <- function(
  J,
  K,
  Q = NULL,
  d_mean = 0,
  d_sd = 1,
  theta_mean = 0,
  theta_sd = 1,
  theta_scale = 1,
  return_diagnostics = FALSE
) {
  J <- as.integer(J)
  K <- as.integer(K)
  expand_parameter <- function(value) {
    rep(as.numeric(value), length.out = J)
  }
  d_mean_vector <- expand_parameter(d_mean)
  d_sd_vector <- expand_parameter(d_sd)
  theta_mean_vector <- expand_parameter(theta_mean)
  theta_sd_vector <- expand_parameter(theta_sd)
  if (is.null(Q)) {
    Q <- matrix(1L, nrow = J, ncol = K)
  } else {
    Q <- as.matrix(Q)
  }

  d <- d_mean_vector + d_sd_vector * stats::rnorm(J)
  raw_theta <- matrix(stats::rnorm(J * K), nrow = J, ncol = K)
  raw_theta <- sweep(raw_theta, 1L, theta_sd_vector, "*")
  raw_theta <- sweep(raw_theta, 1L, theta_mean_vector, "+")
  sparse_theta <- theta_scale * Q * raw_theta
  raw_projection <- as.numeric(crossprod(d, sparse_theta))
  signs <- ifelse(raw_projection < 0, -1, 1)
  Theta <- sweep(sparse_theta, 2L, signs, "*")
  projection <- as.numeric(crossprod(d, Theta))

  result <- list(d = d, Theta = Theta, Q = Q)
  if (isTRUE(return_diagnostics)) {
    result$raw_Theta <- raw_theta
    result$sparse_Theta_before_orientation <- sparse_theta
    result$raw_projection <- raw_projection
    result$signs <- signs
    result$projection <- projection
    result$d_mean <- d_mean_vector
    result$d_sd <- d_sd_vector
    result$theta_mean <- theta_mean_vector
    result$theta_sd <- theta_sd_vector
    result$theta_scale <- theta_scale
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
run_general_theta_nonlinear_simulation <- function(config) {
  source("code/CRYSTAL_general.R")
  source("code/CRYSTAL_nonlinear.R")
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

run_one_repetition <- function(repetition, config) {
  seed <- as.integer(
    config$base_seed + config$N * 1000L + repetition +
      if (config$include_intercept) 100000000L else 0L
  )
  metric <- metric_template(config, repetition, seed)


  result <- tryCatch(
    {
      set.seed(seed)
      b <- rep(1 / sqrt(config$J), config$J)
      forced_zero_count <- if (config$include_intercept) {
        as.integer(round(config$zero_profile_fraction * config$N))
      } else {
        0L
      }
      Q <- generate_theta_sparsity_Q(config$J, config$K)
      generated_parameters <- if (config$include_intercept) {
        generate_d_oriented_sparse_theta(
          J = config$J,
          K = config$K,
          Q = Q,
          d_mean = config$intercept_mean,
          d_sd = config$intercept_sd,
          theta_mean = config$theta_mean,
          theta_sd = config$theta_sd,
          theta_scale = config$theta_scale,
          return_diagnostics = TRUE
        )
      } else {
        Theta_normal <- generate_general_theta(
          J = config$J,
          K = config$K,
          b = b,
          mu = config$theta_mean,
          sigma = config$theta_sd
        )
        list(
          d = numeric(config$J),
          Theta = apply_theta_sparsity_and_orient(
            theta_normal = Theta_normal,
            Q = Q,
            b = b,
            theta_scale = config$theta_scale
          ),
          projection = as.numeric(crossprod(b, Theta_normal))
        )
      }
      d_star <- generated_parameters$d
      Theta_star <- generated_parameters$Theta
      A_star <- generate_exact_identity_membership(
        n = config$N,
        k = config$K,
        identity_copies = config$identity_copies,
        membership_probability = config$membership_probability,
        forced_zero_count = forced_zero_count,
        retain_random_zero_rows = config$include_intercept
      )

      eta_star <- A_star %*% t(Theta_star)
      if (config$include_intercept) {
        eta_star <- sweep(eta_star, 2L, d_star, "+")
      }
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
      fit <- if (config$include_intercept) {
        CRYSTAL_nonlinear(
          R = R,
          k = config$K,
          g = config$link,
          link_clip = config$link_clip,
          score_epsilon = config$score_epsilon
        )
      } else {
        CRYSTAL_nonlinear_no_intercept(
          R = R,
          k = config$K,
          g = config$link,
          link_clip = config$link_clip,
          score_epsilon = config$score_epsilon
        )
      }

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
  warmup_rank <- min(as.integer(config$K) + 1L, warmup_n - 1L)
  set.seed(910000L + as.integer(config$K))
  warmup_matrix <- matrix(
    stats::rnorm(warmup_n * warmup_n),
    nrow = warmup_n
  )
  invisible(RSpectra::svds(warmup_matrix, warmup_rank))
  invisible(stats::density(warmup_matrix[, 1L], n = 512L))
  invisible(stats::kmeans(
    warmup_matrix[, 1L, drop = FALSE],
    centers = 2L,
    nstart = 1L
  ))
  warmup_clusters <- matrix(
    c(stats::rnorm(16L, -2, 0.05), stats::rnorm(16L, 2, 0.05)),
    ncol = 1L
  )
  invisible(dbscan::hdbscan(warmup_clusters, minPts = 4L))
  invisible(clue::solve_LSAP(
    matrix(stats::runif(16L), nrow = 4L),
    maximum = FALSE
  ))
  invisible(NULL)
}

run_repetition_chunk <- function(repetitions, config) {
  warmup_numerics(config)
  tryCatch(
    lapply(
      repetitions,
      run_one_repetition,
      config = config
    ),
    error = function(error) {
      lapply(repetitions, function(repetition) {
        seed <- as.integer(
          config$base_seed + config$N * 1000L + repetition +
            if (config$include_intercept) 100000000L else 0L
        )
        metric_template(config, repetition, seed)
      })
    }
  )
}

# ============================================================================
# 8. EXECUTION: generate data, fit methods, evaluate and save
# ============================================================================
if (sys.nframe() == 0L) {
  # Simulation: nonlinear logistic-Bernoulli general-Theta model with an
  # intercept, K = 10, and structured sparse Theta whose active entries are
  # generated from N(1, 2^2) before whole-column d-orientation.
  # Requested size grid: N = J = 2500, 5000, 7500.
  code_directory <- PROJECT_ROOT
  # Data generation and support functions are defined above.
  size_grid <- c(2500L, 5000L, 7500L)
  # One result row per replication; collect every declared grid setting.
  all_settings <- vector("list", length(size_grid))

  for (setting_index in seq_along(size_grid)) {
    current_size <- size_grid[[setting_index]]
    current_identity_copies <- 10L
    identity_label <- paste0("exact", current_identity_copies)

    config <- list(
      experiment = paste0(
        "nonlinear_logit_bernoulli_general_theta_with_intercept_K10_",
        identity_label
      ),
      N = current_size,
      J = current_size,
      K = 10L,
      repetitions = 100L,
      workers = N_WORKERS,
      base_seed = 20260814L,
      include_intercept = TRUE,
      identity_copies = current_identity_copies,
      membership_probability = 0.45,
      zero_profile_fraction = 0.12,
      theta_mean = 1,
      theta_sd = 2,
      theta_scale = 1,
      theta_sparsity = "structured_Q_3_4_1_8_1_8",
      intercept_mean = 0,
      intercept_sd = 0.5,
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
    "Theta_RMSE",
    "intercept_RMSE"
  )
  all_metrics <- all_metrics[, RESULT_COLUMNS, drop = FALSE]
  saveRDS(all_metrics, file.path(OUTPUT_DIRECTORY, "with_intercept.rds"))
}


if (sys.nframe() == 0L && !is.null(simulation_cluster)) {
  parallel::stopCluster(simulation_cluster)
  foreach::registerDoSEQ()
}
