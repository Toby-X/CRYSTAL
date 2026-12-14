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
  OUTPUT_DIRECTORY <- "output/simulation/Inference/K5"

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
  source("code/simulation/Inference/K5/CRYSTAL_poisson_oracle_covariance.R")
  # Oracle-covariance joint-inference simulation for the K = 5 identity-mean
  # Poisson model.
  #
  # This repeats the plug-in-covariance experiment with only the covariance
  # matrix replaced by its population value based on true A and true means.
  # Defaults use the study N-grid and Monte Carlo count defined below.

  script_dir <- PROJECT_ROOT
  source("code/simulation/Inference/K5/CRYSTAL_poisson_oracle_covariance.R")

  suppressPackageStartupMessages({
    library(doSNOW)
    library(foreach)
  })

  config <- list(
    K = 5L,
    N_values = c(500L, 1000L, 2000L, 5000L),
    repetitions = 1000L,
    num_cores = N_WORKERS,
    design_seed = 1234L,
    response_seeds = NULL,
    theta_shift = 0.2,
    theta_exponential_rate = 1,
    theta_null = 0.4,
    theta_alternative = 0.3,
    A_bernoulli_probability = 0.5,
    pure_A_copies_per_factor = 5L,
    variance_floor = 1e-10,
    covariance_mode = "oracle_A_star_and_R_star",
    alpha = 0.05,
    output_directory = OUTPUT_DIRECTORY
  )
  config$response_seeds <- seq_len(config$repetitions)

  # This is the same A construction used in Inf_Theta_pois.R, generalized to K=5.
  generate_A <- function(N, K, pure_copies = 5L, probability = 0.5) {
    pure_rows <- matrix(rep(diag(K), pure_copies), ncol = K, byrow = TRUE)
    if (N < nrow(pure_rows)) {
      stop("N must be at least pure_copies * K = ", nrow(pure_rows), ".")
    }

    random_rows <- matrix(
      rbinom((N - nrow(pure_rows)) * K, size = 1L, prob = probability),
      ncol = K
    )
    A <- rbind(pure_rows, random_rows)

    zero_rows <- which(rowSums(A) == 0L)
    if (length(zero_rows) > 0L) {
      A[zero_rows, ] <- t(rmultinom(length(zero_rows), 1L, rep(1 / K, K)))
    }
    A
  }


  # Dense positive background loadings; the four explicit test rows are overwritten below.

  generate_theta <- function(J, K, shift = 0.2, exponential_rate = 1) {
    matrix(rexp(J * K, rate = exponential_rate) + shift, nrow = J, byrow = TRUE)
  }

  generate_fixed_design <- function(N, config) {
    set.seed(config$design_seed)
    J <- N
    A <- generate_A(
      N,
      config$K,
      pure_copies = config$pure_A_copies_per_factor,
      probability = config$A_bernoulli_probability
    )
    Theta <- generate_theta(J, config$K, config$theta_shift, config$theta_exponential_rate)
    Theta[1:4, ] <- rbind(c(0.1, 0.4, 0.4, 0.4, 0.4),
                          c(0.1, 0.3, 0.4, 0.4, 0.4),
                          c(0.1, 0.3, 0.3, 0.4, 0.4),
                          c(0.1, 0.1, 0.1, 0.1, 0.4))
    list(A = A, Theta = Theta, R_star = A %*% t(Theta))
  }


  # The numerator remains the same estimated Theta used in the plug-in run. The
  # oracle covariance uses true A and the true conditional Poisson means.

  make_test_specification <- function() {
    list(
      four_factor_1zero_null = list(item=4L, coordinates=5L, support_size=5L, null_is_true=TRUE),
      one_factor_4zero_null = list(item=1L, coordinates=2:5, support_size=5L, null_is_true=TRUE),
      two_factor_3zero_null = list(item=2L, coordinates=3:5, support_size=5L, null_is_true=TRUE),
      three_factor_2zero_null = list(item=3L, coordinates=4:5, support_size=5L, null_is_true=TRUE),
      two_factor_4entry_omnibus = list(item=2L, coordinates=2:5, support_size=5L, null_is_true=FALSE),
      three_factor_3entry_omnibus = list(item=3L, coordinates=3:5, support_size=5L, null_is_true=FALSE),
      three_factor_4entry_omnibus = list(item=3L, coordinates=2:5, support_size=5L, null_is_true=FALSE)
    )
  }

  single_repetition <- function(repetition_index, design, test_specification, config) {
    set.seed(config$response_seeds[repetition_index])
    N <- nrow(design$A)
    J <- nrow(design$Theta)
    K <- config$K
    R <- matrix(rpois(N * J, lambda = as.vector(design$R_star)), nrow = N)

    crystal_fit <- CRYSTAL_k5_oracle(sparse = TRUE, R, K)
    A_unaligned <- matrix(as.integer(crystal_fit$A > 0.5), nrow = N, ncol = K)
    alignment <- hungarian_column_permutation(A_unaligned, design$A)
    A_aligned <- A_unaligned[, alignment, drop = FALSE]
    theta_hat <- t(MASS::ginv(A_aligned) %*% R)

    result_template <- setNames(
      rep(NA_real_, length(test_specification)),
      paste0("p_", names(test_specification))
    )

    inference <- tryCatch(
      prepare_joint_inference_k5_oracle(
        R, RSpectra::svds(R, K), A_aligned,
        design$A, design$R_star, config$variance_floor
      ),
      error = function(error) NULL
    )

    if (is.null(inference)) {
      p_values <- result_template
      fit_ok <- 0
      minimum_pure_group_size <- 0
      negative_fitted_fraction <- NA_real_
    } else {
      p_values <- vapply(test_specification, function(test) {
        joint_p_value_k5_oracle(test$item, test$coordinates, inference)
      }, numeric(1L))
      names(p_values) <- names(result_template)
      fit_ok <- 1
      minimum_pure_group_size <- min(inference$pure_group_sizes)
      negative_fitted_fraction <- inference$negative_fitted_fraction
    }

    c(
      p_values,
      fit_ok = fit_ok,
      minimum_pure_group_size = minimum_pure_group_size,
      negative_fitted_fraction = negative_fitted_fraction,
      mad_A = mean(abs(A_aligned - design$A)),
      mad_theta = mean(abs(theta_hat - design$Theta))
    )
  }

  run_one_sample_size <- function(N, config) {
    design <- generate_fixed_design(N, config)
    test_specification <- make_test_specification()

    support_size_counts <- table(rowSums(design$Theta > 0))

    worker_names <- ls(.GlobalEnv, all.names = TRUE)
    worker_exports <- worker_names[vapply(mget(worker_names, .GlobalEnv), is.function, logical(1)) |
      grepl("^[A-Z][A-Z0-9_]*$", worker_names)]
    result <- foreach(
      repetition_index = seq_len(config$repetitions),
      .combine = rbind,
      .packages = c("RSpectra", "MASS", "clue"),
      .export = worker_exports
    ) %dopar% {
      single_repetition(repetition_index, design, test_specification, config)
    }

    if (is.null(dim(result))) {
      result <- as.data.frame(as.list(result), check.names = FALSE)
    } else {
      result <- as.data.frame(result)
    }

    list(
      result = result,
      test_specification = test_specification,
      support_size_counts = support_size_counts
    )
  }

  collect_p_values <- function(results_by_N, K) {
    rows <- lapply(names(results_by_N), function(N_name) {
      result <- results_by_N[[N_name]]$result
      p_value_columns <- grep("^p_", names(result), value = TRUE)
      data.frame(
        N = as.integer(sub("^N", "", N_name)),
        J = as.integer(sub("^N", "", N_name)),
        K = K,
        repetition = seq_len(nrow(result)),
        result[, p_value_columns, drop = FALSE],
        check.names = FALSE
      )
    })
    do.call(rbind, rows)
  }

  write_outputs <- function(results_by_N, config) {
    p_values <- collect_p_values(results_by_N, config$K)
    saveRDS(p_values, file.path(config$output_directory, "oracle_covariance.rds"))
  }

  main <- function() {
    dir.create(config$output_directory, recursive = TRUE, showWarnings = FALSE)
    results_by_N <- setNames(vector("list", length(config$N_values)), paste0("N", config$N_values))
    for (index in seq_along(config$N_values)) {
      N <- config$N_values[index]
      results_by_N[[index]] <- run_one_sample_size(N, config)
    }

    write_outputs(results_by_N, config)
    invisible(results_by_N)
  }

  if (sys.nframe() == 0L) {
    main()
  }
}


if (sys.nframe() == 0L && !is.null(simulation_cluster)) {
  parallel::stopCluster(simulation_cluster)
  foreach::registerDoSEQ()
}
