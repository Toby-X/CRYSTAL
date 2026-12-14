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
  OUTPUT_DIRECTORY <- "output/simulation/Inference"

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

# ============================================================================
# 4. REPLICATION, FITTING AND ERROR EVALUATION
# ============================================================================
find_struc_run_inf_theta_pois_N200_fixed_design_2identity <- function(x, x0) all(x == x0)

# ============================================================================
# 8. EXECUTION: generate data, fit methods, evaluate and save
# ============================================================================
if (sys.nframe() == 0L) {
  # Fixed-design Poisson inference simulations at N = J = 100, 150, and 200.
  #
  # The design (A, Theta, and R_star) is generated once with design seed 1234.
  # The 1,000 repetitions redraw only R from the same Poisson mean matrix using
  # response seeds 1,...,1000. This follows the original Inf_Theta_pois.R setup,
  # with two copies of I_3 in A and the strict no-intercept CRYSTAL fit with sparse=TRUE.
  code_directory <- PROJECT_ROOT
  source("code/CRYSTAL_poisson.R")

  suppressPackageStartupMessages({})

  sample_sizes <- c(100L, 150L, 200L)
  K <- 3L
  repetitions <- as.integer(1000L)
  design_seed <- 1234L
  response_seeds <- seq_len(repetitions)
  identity_copies <- 2L
  alpha <- 0.05
  output_directory <- OUTPUT_DIRECTORY

  # DATA GENERATION: A_gen
  A_gen <- function(N, K, identity_copies = 2L) {
    I1 <- diag(1, K, K)
    identity_block <- matrix(rep(I1, identity_copies), ncol = K, byrow = TRUE)
    A_res <- matrix(
      stats::rbinom((N - nrow(identity_block)) * K, size = 1L, prob = 0.5),
      ncol = K
    )
    A <- rbind(identity_block, A_res)
    all_zeros <- which(rowSums(A) == 0L)
    if (length(all_zeros) > 0L) {
      A[all_zeros, ] <- t(stats::rmultinom(
        length(all_zeros),
        size = 1L, prob = rep(1 / K, K)
      ))
    }
    A
  }

  # DATA GENERATION: Theta_gen
  Theta_gen <- function(J, K) {
    assign_theta <- function(j) stats::rexp(K) + 0.2
    t(sapply(seq_len(J), assign_theta))
  }

  make_fixed_design <- function() {
    set.seed(design_seed)
    A <- A_gen(N, K, identity_copies)
    Theta <- Theta_gen(J, K)
    Theta[1, ] <- c(0.1, 0.4, 0.4)
    Theta[2, ] <- c(0.1, 0.3, 0.3)
    Theta[3, ] <- c(0.1, 0.3, 0.4)
    list(A = A, Theta = Theta, R_star = A %*% t(Theta))
  }

  run_one <- function(repetition, design) {
    A <- design$A
    R_star <- design$R_star
    seed <- response_seeds[repetition]

    result <- data.frame(
      repetition = repetition,
      seed = seed,
      A_exact = NA_integer_,
      A_entry_error = NA_real_,
      one_1 = NA_real_,
      two_1 = NA_real_,
      power_0 = NA_real_,
      power_d1 = NA_real_,
      fit_error = NA_character_,
      pvalue_error = NA_character_,
      stringsAsFactors = FALSE
    )

    fit <- tryCatch({
      set.seed(seed)
      R <- matrix(stats::rpois(N * J, R_star), nrow = N, ncol = J)
      list(
        R = R,
        crystal = CRYSTAL_poisson(R, K, sparse = TRUE),
        svd = RSpectra::svds(R, K)
      )
    }, error = function(error) error)

    if (inherits(fit, "error")) {
      result$fit_error <- conditionMessage(fit)
      return(result)
    }

    A_est <- matrix(as.numeric(fit$crystal$A > 0.5), nrow = N, ncol = K)
    permutation <- tryCatch(hungarian_column_permutation(A_est, A), error = function(error) error)
    if (inherits(permutation, "error")) {
      result$fit_error <- conditionMessage(permutation)
      return(result)
    }
    A_aligned <- A_est[, permutation, drop = FALSE]
    result$A_entry_error <- mean(A_aligned != A)
    result$A_exact <- as.integer(result$A_entry_error == 0)

    # The p-value cases are the same four cases in Inf_Theta_pois.R:
    # one_1 and two_1 are true-null tests; power_0 and power_d1 are alternatives.
    pvalues <- tryCatch({
      set_one_factor <- 1L
      set_two_factor <- c(1L, 3L)
      set_three_factor <- 2L
      svd <- fit$svd
      list(
        one_1 = p_Theta_stat_poisson(
          set_one_factor[1L], fit$R, svd$u, svd$d, svd$v,
          A_aligned, 2:K
        ),
        two_1 = p_Theta_stat_poisson(
          set_two_factor[1L], fit$R, svd$u, svd$d, svd$v,
          A_aligned, K
        ),
        power_0 = p_Theta_stat_poisson(
          set_three_factor[1L], fit$R, svd$u, svd$d, svd$v,
          A_aligned, 2:K
        ),
        power_d1 = p_Theta_stat_poisson(
          set_two_factor[2L], fit$R, svd$u, svd$d, svd$v,
          A_aligned, 2:K
        )
      )
    }, error = function(error) error)

    if (inherits(pvalues, "error")) {
      result$pvalue_error <- conditionMessage(pvalues)
    } else {
      result$one_1 <- as.numeric(pvalues$one_1)
      result$two_1 <- as.numeric(pvalues$two_1)
      result$power_0 <- as.numeric(pvalues$power_0)
      result$power_d1 <- as.numeric(pvalues$power_d1)
    }
    result
  }


  pvalue_columns <- c("one_1", "two_1", "power_0", "power_d1")
  all_sample_sizes <- vector("list", length(sample_sizes))
  for (sample_index in seq_along(sample_sizes)) {
    N <- sample_sizes[[sample_index]]
    J <- N
    design <- make_fixed_design()

    # Export the sourced methods and shared constants to socket workers.
    worker_names <- ls(.GlobalEnv, all.names = TRUE)
    worker_exports <- worker_names[vapply(mget(worker_names, .GlobalEnv), is.function, logical(1)) |
      grepl("^[A-Z][A-Z0-9_]*$", worker_names)]
    worker_exports <- c(worker_exports, "response_seeds")
    result_list <- foreach::foreach(
      repetition = seq_len(repetitions), .export = worker_exports, .noexport = worker_exports,
      .packages = sub("^package:", "", grep("^package:", search(), value = TRUE))
    ) %dopar% {
      run_one(repetition, design)
    }
    replicate_results <- do.call(rbind, result_list)

    all_sample_sizes[[sample_index]] <- data.frame(
      N = N,
      J = J,
      K = K,
      repetition = replicate_results$repetition,
      seed = replicate_results$seed,
      replicate_results[, pvalue_columns, drop = FALSE],
      check.names = FALSE
    )
  }
  p_values <- do.call(rbind, all_sample_sizes)
  rownames(p_values) <- NULL

  dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)
  saveRDS(p_values, file.path(output_directory, "small_N.rds"))
}


if (sys.nframe() == 0L && !is.null(simulation_cluster)) {
  parallel::stopCluster(simulation_cluster)
  foreach::registerDoSEQ()
}
