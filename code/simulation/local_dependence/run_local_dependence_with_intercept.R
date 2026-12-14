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
  OUTPUT_DIRECTORY <- "output/simulation/local_dependence"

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
generate_current_sparse_Q <- function(J, K) {
  J <- as.integer(J)
  K <- as.integer(K)

  one_attribute <- diag(K)

  two_attributes <- one_attribute
  two_attributes[row(two_attributes) - col(two_attributes) == -1L] <- 1
  two_attributes[K, 1L] <- 1

  three_attributes <- two_attributes
  three_attributes[row(three_attributes) - col(three_attributes) == 1L] <- 1
  three_attributes[1L, K] <- 1

  candidate_Q <- rbind(
    do.call(rbind, replicate(ceiling(J / (2 * K)), one_attribute,
      simplify = FALSE
    )),
    do.call(rbind, replicate(ceiling(J / (4 * K)), two_attributes,
      simplify = FALSE
    )),
    do.call(rbind, replicate(ceiling(J / (4 * K)), three_attributes,
      simplify = FALSE
    ))
  )

  Q <- candidate_Q[sample.int(nrow(candidate_Q), J, replace = FALSE), ,
    drop = FALSE
  ]
  storage.mode(Q) <- "integer"
  Q
}

generate_current_A <- function(
  N,
  K,
  identity_copies = 5L,
  membership_probability = 0.5,
  zero_profile_count = NULL
) {
  N <- as.integer(N)
  K <- as.integer(K)
  identity_copies <- as.integer(identity_copies)

  if (is.null(zero_profile_count)) {
    # This matches the scale used by the existing sparse with-intercept
    # simulation and supplies the zero profiles needed to identify d.
    zero_profile_count <- ceiling(N / (2 * (K + 1L)))
  }
  zero_profile_count <- as.integer(zero_profile_count)

  identity_rows <- do.call(
    rbind,
    replicate(identity_copies, diag(K), simplify = FALSE)
  )
  prespecified_zero_rows <- matrix(0L, nrow = zero_profile_count, ncol = K)
  remaining_count <- N - zero_profile_count - nrow(identity_rows)
  random_rows <- matrix(
    stats::rbinom(
      remaining_count * K,
      size = 1L,
      prob = membership_probability
    ),
    nrow = remaining_count,
    ncol = K
  )

  # Preserve exactly the requested number of zero profiles: every accidental
  # null row in the Bernoulli portion is repaired to a standard basis vector.
  if (remaining_count > 0L) {
    random_zero_indices <- which(rowSums(random_rows) == 0L)
    if (length(random_zero_indices) > 0L) {
      active_attributes <- sample.int(
        K, length(random_zero_indices),
        replace = TRUE
      )
      random_rows[random_zero_indices, ] <- 0L
      random_rows[cbind(random_zero_indices, active_attributes)] <- 1L
    }
  }

  A <- rbind(prespecified_zero_rows, identity_rows, random_rows)
  storage.mode(A) <- "integer"
  A
}

generate_current_Theta <- function(Q, row_signal = 0.8) {
  Q <- as.matrix(Q)

  # Nonzero entries are equal within an item and sum to row_signal, exactly as
  # in the current sparse Bernoulli simulation.
  Theta <- row_signal * Q / rowSums(Q)
  storage.mode(Theta) <- "double"
  Theta
}

generate_section_5_2_responses <- function(
  R_star,
  block_size = 10L,
  rho = 0.5,
  return_latent_gaussian = FALSE
) {
  R_star <- as.matrix(R_star)
  storage.mode(R_star) <- "double"
  N <- nrow(R_star)
  J <- ncol(R_star)
  block_size <- as.integer(block_size)


  # Infinite qnorm values intentionally produce deterministic responses when
  # a Bernoulli R_star is exactly zero or one.
  threshold <- stats::qnorm(R_star)
  R <- matrix(0L, nrow = N, ncol = J)
  latent_gaussian <- if (isTRUE(return_latent_gaussian)) {
    matrix(NA_real_, nrow = N, ncol = J)
  } else {
    NULL
  }

  innovation_scale <- sqrt(1 - rho^2)
  block_starts <- seq.int(1L, J, by = block_size)

  for (block_start in block_starts) {
    block_end <- min(block_start + block_size - 1L, J)
    columns <- block_start:block_end
    width <- length(columns)

    # Independent innovations across blocks give a block-diagonal covariance;
    # the within-block recursion gives correlation rho^abs(j-j').
    innovations <- matrix(
      stats::rnorm(N * width),
      nrow = N,
      ncol = width
    )
    eta_block <- innovations
    if (width > 1L) {
      for (column_index in 2:width) {
        eta_block[, column_index] <-
          rho * eta_block[, column_index - 1L] +
          innovation_scale * innovations[, column_index]
      }
    }

    R[, columns] <- matrix(
      as.integer(eta_block < threshold[, columns, drop = FALSE]),
      nrow = N,
      ncol = width
    )
    if (isTRUE(return_latent_gaussian)) {
      latent_gaussian[, columns] <- eta_block
    }
  }

  list(
    R = R,
    latent_gaussian = latent_gaussian,
    block_id = rep(seq_along(block_starts),
      times = pmin(block_size, J - block_starts + 1L)
    ),
    rho = rho,
    block_size = block_size
  )
}

generate_section_5_2_data <- function(
  N = 3000L,
  J = 1000L,
  K = 10L,
  identity_copies = 5L,
  membership_probability = 0.5,
  zero_profile_count = NULL,
  row_signal = 0.8,
  intercept_lower = 0.05,
  intercept_upper = 0.15,
  block_size = 10L,
  rho = 0.5,
  seed = NULL,
  return_latent_gaussian = FALSE
) {
  if (!is.null(seed)) {
    set.seed(seed)
  }

  A <- generate_current_A(
    N = N,
    K = K,
    identity_copies = identity_copies,
    membership_probability = membership_probability,
    zero_profile_count = zero_profile_count
  )
  Q <- generate_current_sparse_Q(J = J, K = K)
  Theta <- generate_current_Theta(Q = Q, row_signal = row_signal)
  # Use the full requested range in every replication. Randomly permuting the
  # equally spaced values avoids associating intercept size with item order,
  # while keeping min(d) = 0.05, mean(d) = 0.10, and max(d) = 0.15 exactly.
  d <- sample(
    seq(
      from = as.numeric(intercept_lower),
      to = as.numeric(intercept_upper),
      length.out = J
    ),
    size = J,
    replace = FALSE
  )
  R_star <- sweep(A %*% t(Theta), 2L, d, "+")


  response_draw <- generate_section_5_2_responses(
    R_star = R_star,
    block_size = block_size,
    rho = rho,
    return_latent_gaussian = return_latent_gaussian
  )

  list(
    R = response_draw$R,
    R_star = R_star,
    A = A,
    Q = Q,
    Theta = Theta,
    d = d,
    zero_profile_count = sum(rowSums(A) == 0L),
    latent_gaussian = response_draw$latent_gaussian,
    block_id = response_draw$block_id,
    rho = response_draw$rho,
    block_size = response_draw$block_size
  )
}

# ============================================================================
# 8. EXECUTION: generate data, fit methods, evaluate and save
# ============================================================================
if (sys.nframe() == 0L) {
  # Section 5.2 block-dependent responses. The N/J/K grid, sparse Q, loading
  # signal, and dependence parameters match the corresponding no-intercept run;
  # K follows the repository's established with-intercept grid.
  code_directory <- PROJECT_ROOT
  source("code/simulation/local_dependence/CRYSTAL_bernoulli_with_intercept.R")
  # Data generation and support functions are defined above.
  build_simulation_grid <- function() {
    data.frame(
      N = c(1000L, 1500L, 2000L, 4000L, 1500L, 1500L),
      J = c(1000L, 1500L, 2000L, 4000L, 1500L, 1500L),
      K = c(12L, 12L, 12L, 12L, 10L, 15L),
      seed_index = c(5L, 8L, 11L, 14L, 7L, 9L)
    )
  }

  metric_template <- function(setting, repetition, seed) {
    data.frame(
      N = setting$N,
      J = setting$J,
      K = setting$K,
      repetition = repetition,
      seed = seed,
      success = FALSE,
      A_entry_error = NA_real_,
      Theta_MAE = NA_real_,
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
        generated <- generate_section_5_2_data(
          N = setting$N,
          J = setting$J,
          K = setting$K,
          identity_copies = 5L,
          membership_probability = 0.5,
          row_signal = 0.8,
          intercept_lower = 0.05,
          intercept_upper = 0.15,
          block_size = 10L,
          rho = 0.5,
          return_latent_gaussian = FALSE
        )

        fit <- CRYSTAL_local_dependence_int(
          sparse = TRUE,
          generated$R,
          setting$K,
          zero_cutoff_constant = 2
        )

        aligned_A <- align_columns_hungarian(fit$A, generated$A)
        column_order <- aligned_A$permutation
        A_estimate <- aligned_A$aligned
        Theta_estimate <- fit$Theta[, column_order, drop = FALSE]

        A_entry_error <- mean(A_estimate != generated$A)
        data.frame(
          N = setting$N,
          J = setting$J,
          K = setting$K,
          repetition = repetition,
          seed = seed,
          success = TRUE,
          A_entry_error = A_entry_error,
          Theta_MAE = mean(abs(Theta_estimate - generated$Theta)),
          d_RMSE = sqrt(mean((fit$d - generated$d)^2)),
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
  base_seed <- 20260825L

  default_output <- OUTPUT_DIRECTORY
  output_root <- normalizePath(
    OUTPUT_DIRECTORY,
    mustWork = FALSE
  )

  all_settings <- vector("list", nrow(simulation_grid))

  for (setting_row in seq_len(nrow(simulation_grid))) {
    setting <- simulation_grid[setting_row, , drop = FALSE]
    # Preserve the original grid seed on both serial and PSOCK workers.
    setting_name <- sprintf(
      "setting_N%d_J%d_K%d",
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

    all_settings[[setting_row]] <- metrics
  }
  all_metrics <- do.call(rbind, all_settings)
  rownames(all_metrics) <- NULL
  dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
  RESULT_COLUMNS <- c(
    "N",
    "J",
    "K",
    "repetition",
    "seed",
    "success",
    "A_entry_error",
    "Theta_MAE",
    "d_RMSE"
  )
  all_metrics <- all_metrics[, RESULT_COLUMNS, drop = FALSE]
  saveRDS(all_metrics, file.path(output_root, "with_intercept.rds"))
}


if (sys.nframe() == 0L && !is.null(simulation_cluster)) {
  parallel::stopCluster(simulation_cluster)
  foreach::registerDoSEQ()
}
