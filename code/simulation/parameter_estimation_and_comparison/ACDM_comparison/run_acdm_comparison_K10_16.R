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
  OUTPUT_DIRECTORY <- "output/simulation/parameter_estimation_and_comparison/ACDM_comparison"

  # ============================================================================
  # 2. SETUP: use the working directory and apply the core settings
  # ============================================================================

  # Run from the reproducibility_materials directory.
  PROJECT_ROOT <- getwd()
  # -- Execution settings: apply the controls at the top of this script. --

  N_WORKERS <- if (isTRUE(USE_MULTICORE)) as.integer(N_CORES) else 1L

  # foreach uses local socket workers on every operating system.
  required_packages <- c("foreach", "doSNOW", "RSpectra", "MASS", "GDINA", "clue")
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
  # Rerun the CRYSTAL-versus-MMLE simulation with two planted identity blocks.
  # Estimator timings exclude package loading, worker creation, data generation,
  # explicit garbage collection, and one untimed warm-up on every worker.
  code_directory <- PROJECT_ROOT

  source("code/CRYSTAL_bernoulli.R")

  workers <- N_WORKERS
  repetitions <- 100L

  output_default <- OUTPUT_DIRECTORY
  output_root <- normalizePath(
    output_default,
    mustWork = FALSE
  )
  dir.create(output_root, recursive = TRUE, showWarnings = FALSE)

  config <- list(
    experiment = paste0("crystal_mmle_acdm_two_identity_blocks_warmup_v1_", "both"),
    N = 3000L,
    J = 1000L,
    K_values = c(10L, 12L, 14L, 16L),
    repetitions = repetitions,
    workers = min(workers, repetitions),
    identity_copies = 2L,
    membership_probability = 0.5,
    theta_row_sum = 0.8,
    intercept = 0,
    mmle_model = "ACDM"
  )

  generate_A <- function(N, K, identity_copies = 2L, probability = 0.5) {
    planted <- do.call(rbind, replicate(identity_copies, diag(K), simplify = FALSE))
    remaining_n <- N - nrow(planted)
    remaining <- matrix(
      stats::rbinom(remaining_n * K, size = 1L, prob = probability),
      ncol = K
    )
    A <- rbind(planted, remaining)
    zero_rows <- which(rowSums(A) == 0L)
    if (length(zero_rows) > 0L) {
      replacement_attributes <- sample.int(K, length(zero_rows), replace = TRUE)
      A[zero_rows, ] <- 0
      A[cbind(zero_rows, replacement_attributes)] <- 1
    }
    storage.mode(A) <- "integer"
    A
  }

  generate_Q <- function(J, K) {
    one_attribute <- diag(K)

    two_attribute <- one_attribute
    two_attribute[row(two_attribute) - col(two_attribute) == -1L] <- 1
    two_attribute[K, 1L] <- 1

    three_attribute <- two_attribute
    three_attribute[row(three_attribute) - col(three_attribute) == 1L] <- 1
    three_attribute[1L, K] <- 1

    candidate_Q <- rbind(
      do.call(rbind, replicate(ceiling(J / K / 2), one_attribute, simplify = FALSE)),
      do.call(rbind, replicate(ceiling(J / K / 4), two_attribute, simplify = FALSE)),
      do.call(rbind, replicate(ceiling(J / K / 4), three_attribute, simplify = FALSE))
    )
    Q <- candidate_Q[sample.int(nrow(candidate_Q), J, replace = FALSE), , drop = FALSE]
    storage.mode(Q) <- "integer"
    Q
  }

  generate_Theta <- function(Q, row_sum = 0.8) {
    item_complexity <- rowSums(Q)
    Theta <- Q * (row_sum / item_complexity)
    storage.mode(Theta) <- "double"
    Theta
  }

  generate_data <- function(N, J, K, identity_copies, membership_probability, theta_row_sum) {
    A <- generate_A(N, K, identity_copies, membership_probability)
    Q <- generate_Q(J, K)
    Theta <- generate_Theta(Q, theta_row_sum)
    R_star <- A %*% t(Theta)
    R <- matrix(
      stats::rbinom(N * J, size = 1L, prob = as.vector(R_star)),
      nrow = N,
      ncol = J
    )
    list(R = R, A = A, Q = Q, Theta = Theta)
  }

  delta_to_Theta <- function(delta_list, Q) {
    Theta <- matrix(0, nrow(Q), ncol(Q))
    q_indices <- which(Q == 1L, arr.ind = TRUE)
    cumulative_sums <- t(apply(Q, 1L, cumsum))
    delta_indices <- cumulative_sums[cbind(q_indices[, 1L], q_indices[, 2L])] + 1L
    Theta[q_indices] <- vapply(seq_len(nrow(q_indices)), function(index) {
      delta_list[[q_indices[index, 1L]]][delta_indices[index]]
    }, numeric(1))
    Theta
  }

  elapsed_call <- function(expression) {
    start <- proc.time()[["elapsed"]]
    value <- tryCatch(
      list(success = TRUE, value = force(expression), error = NA_character_),
      error = function(error) {
        list(success = FALSE, value = NULL, error = conditionMessage(error))
      }
    )
    value$elapsed_seconds <- proc.time()[["elapsed"]] - start
    value
  }

  # This follows the newer simulation timing convention. It activates lazy-loaded
  # numerical code before timing without precomputing any full-size fit. In
  # particular, the GDINA warm-up uses K=2, so K-specific 2^K class construction
  # and all per-dataset EM initialization remain part of each recorded MMLE time.
  warm_up_numerics <- function(K) {
    set.seed(910000L + as.integer(K))

    {
      warmup_n <- max(40L, 2L * K + 8L)
      warmup_rank <- min(K, warmup_n - 1L)
      warmup_matrix <- matrix(stats::rnorm(warmup_n^2), nrow = warmup_n)
      invisible(RSpectra::svds(warmup_matrix, warmup_rank))
      invisible(MASS::ginv(crossprod(
        warmup_matrix[, seq_len(warmup_rank), drop = FALSE]
      )))

      # Exercise the complete CRYSTAL path at the reported K on a small problem.
      # The warm-up matrix is discarded and cannot precompute a reported fit.
      crystal_warmup <- generate_data(
        N = max(400L, 20L * K),
        J = max(200L, 10L * K),
        K = K,
        identity_copies = config$identity_copies,
        membership_probability = config$membership_probability,
        theta_row_sum = config$theta_row_sum
      )
      invisible(CRYSTAL_bernoulli(
        sparse = TRUE,
        crystal_warmup$R,
        K
      ))
    }

    {
      warmup_Q <- matrix(
        rep(c(1L, 0L, 0L, 1L, 1L, 1L), length.out = 24L * 2L),
        ncol = 2L,
        byrow = TRUE
      )
      warmup_A <- matrix(stats::rbinom(80L * 2L, 1L, 0.5), ncol = 2L)
      warmup_R_star <- 0.1 + warmup_A %*% t(0.3 * warmup_Q)
      warmup_R <- matrix(
        stats::rbinom(80L * 24L, 1L, as.vector(warmup_R_star)),
        nrow = 80L
      )
      invisible(suppressWarnings(GDINA::GDINA(
        dat = warmup_R,
        Q = warmup_Q,
        model = "ACDM",
        verbose = 0
      )))
    }
    invisible(NULL)
  }

  empty_metric <- function(K, repetition) {
    data.frame(
      N = config$N, J = config$J, K = K, repetition = repetition, seed = repetition, generation_seconds = NA_real_,
      crystal_success = FALSE, crystal_time = NA_real_, A_CRYSTAL_err = NA_real_,
      Q_CRYSTAL_err = NA_real_, Theta_CRYSTAL_err = NA_real_, A_CRYSTAL_exact = NA,
      mmle_success = FALSE, mmle_time = NA_real_, A_mmle_err = NA_real_,
      Theta_mmle_err = NA_real_, A_mmle_exact = NA, stringsAsFactors = FALSE
    )
  }

  run_one_repetition <- function(repetition, K) {
    metric <- empty_metric(K, repetition)
    set.seed(repetition)
    generation_start <- proc.time()[["elapsed"]]
    generated <- tryCatch(
      generate_data(
        config$N,
        config$J,
        K,
        config$identity_copies,
        config$membership_probability,
        config$theta_row_sum
      ),
      error = identity
    )
    metric$generation_seconds <- proc.time()[["elapsed"]] - generation_start
    if (inherits(generated, "error")) {} else {{
      # Garbage collection is deliberately outside the estimator timer.
      invisible(gc(verbose = FALSE))
      crystal_fit <- elapsed_call(CRYSTAL_bernoulli(
        sparse = TRUE,
        generated$R,
        K
      ))
      metric$crystal_success <- crystal_fit$success
      metric$crystal_time <- crystal_fit$elapsed_seconds
      if (crystal_fit$success) {
        crystal_permutation <- hungarian_column_permutation(crystal_fit$value$A, generated$A)
        crystal_A <- crystal_fit$value$A[, crystal_permutation, drop = FALSE]
        crystal_Q <- crystal_fit$value$Q[, crystal_permutation, drop = FALSE]
        crystal_Theta <- crystal_fit$value$Theta[, crystal_permutation, drop = FALSE]
        metric$A_CRYSTAL_err <- mean(abs(crystal_A - generated$A))
        metric$Q_CRYSTAL_err <- mean(abs(crystal_Q - generated$Q))
        metric$Theta_CRYSTAL_err <- mean(abs(crystal_Theta - generated$Theta))
        metric$A_CRYSTAL_exact <- !any(crystal_A != generated$A)
      }
      crystal_fit$value <- NULL
    }

    {
      invisible(gc(verbose = FALSE))
      mmle_fit <- elapsed_call(GDINA::GDINA(
        dat = generated$R,
        Q = generated$Q,
        model = config$mmle_model,
        verbose = 0
      ))
      metric$mmle_success <- mmle_fit$success
      metric$mmle_time <- mmle_fit$elapsed_seconds
      if (mmle_fit$success) {
        mmle_A_raw <- as.matrix(GDINA::personparm(mmle_fit$value))
        mmle_Theta_raw <- delta_to_Theta(
          stats::coef(mmle_fit$value, what = "delta"),
          generated$Q
        )
        mmle_permutation <- hungarian_column_permutation(mmle_A_raw, generated$A)
        mmle_A <- mmle_A_raw[, mmle_permutation, drop = FALSE]
        mmle_Theta <- mmle_Theta_raw[, mmle_permutation, drop = FALSE]
        metric$A_mmle_err <- mean(abs(mmle_A - generated$A))
        metric$Theta_mmle_err <- mean(abs(mmle_Theta - generated$Theta))
        metric$A_mmle_exact <- !any(mmle_A != generated$A)
      }
      mmle_fit$value <- NULL
    }}


    metric
  }

  run_worker_chunk <- function(repetitions, K) {
    warm_up_numerics(K)
    lapply(repetitions, function(repetition) {
      tryCatch(
        run_one_repetition(repetition, K),
        error = function(error) {
          metric <- empty_metric(K, repetition)
          metric
        }
      )
    })
  }

  invisible(lapply(config$K_values, warm_up_numerics))

  all_metrics <- list()
  for (K in config$K_values) {
    repetition_chunks <- parallel::splitIndices(config$repetitions, config$workers)

    # Export the sourced methods and shared constants to socket workers.
    worker_names <- ls(.GlobalEnv, all.names = TRUE)
    worker_exports <- worker_names[vapply(mget(worker_names, .GlobalEnv), is.function, logical(1)) |
      grepl("^[A-Z][A-Z0-9_]*$", worker_names)]
    worker_exports <- c(worker_exports, "config")
    chunk_results <- foreach::foreach(
      repetitions = repetition_chunks, .export = worker_exports, .noexport = worker_exports,
      .packages = sub("^package:", "", grep("^package:", search(), value = TRUE))
    ) %dopar% {
      run_worker_chunk(repetitions, K)
    }

    metrics <- do.call(rbind, unlist(chunk_results, recursive = FALSE))
    metrics <- metrics[order(metrics$repetition), , drop = FALSE]

    all_metrics[[as.character(K)]] <- metrics
  }

  combined_metrics <- do.call(rbind, all_metrics)
  rownames(combined_metrics) <- NULL
  RESULT_COLUMNS <- c(
    "N",
    "J",
    "K",
    "repetition",
    "seed",
    "generation_seconds",
    "crystal_success",
    "crystal_time",
    "A_CRYSTAL_err",
    "Q_CRYSTAL_err",
    "Theta_CRYSTAL_err",
    "A_CRYSTAL_exact",
    "mmle_success",
    "mmle_time",
    "A_mmle_err",
    "Theta_mmle_err",
    "A_mmle_exact"
  )
  combined_metrics <- combined_metrics[, RESULT_COLUMNS, drop = FALSE]
  saveRDS(combined_metrics, file.path(output_root, "K10_16.rds"))
}


if (sys.nframe() == 0L && !is.null(simulation_cluster)) {
  parallel::stopCluster(simulation_cluster)
  foreach::registerDoSEQ()
}
