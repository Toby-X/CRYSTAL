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
  OUTPUT_DIRECTORY <- "output/simulation/interaction_misspecification"

  # ============================================================================
  # 2. SETUP: use the working directory and apply the core settings
  # ============================================================================

  # Run from the reproducibility_materials directory.
  PROJECT_ROOT <- getwd()
  # -- Execution settings: apply the controls at the top of this script. --

  N_WORKERS <- if (isTRUE(USE_MULTICORE)) as.integer(N_CORES) else 1L

  # foreach uses local socket workers on every operating system.
  required_packages <- c("foreach", "doSNOW", "RSpectra", "clue")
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
source("code/CRYSTAL_interactions.R")

# ============================================================================
# 3. DATA GENERATION
# ============================================================================
generate_example3_Q <- function(J, K, shuffle_rows = FALSE) {
  block_sizes <- as.integer(c(J / 2L, J / 4L, J / 4L))
  active_counts <- 1:3
  Q <- matrix(0L, nrow = J, ncol = K)
  first_row <- 1L
  for (block in seq_along(block_sizes)) {
    rows <- seq.int(first_row, length.out = block_sizes[block])
    starts <- (seq_along(rows) - 1L) %% K + 1L
    for (offset in 0:(active_counts[block] - 1L)) {
      columns <- (starts - 1L + offset) %% K + 1L
      Q[cbind(rows, columns)] <- 1L
    }
    first_row <- first_row + block_sizes[block]
  }
  if (shuffle_rows) {
    Q <- Q[sample.int(J), , drop = FALSE]
  }
  storage.mode(Q) <- "integer"
  attr(Q, "block_sizes") <- block_sizes
  attr(Q, "active_counts") <- active_counts
  Q
}

generate_crystal_membership_no_intercept <- function(
  N,
  K,
  identity_copies = 2L,
  membership_probability = 0.5
) {
  pure_rows <- do.call(
    rbind,
    replicate(identity_copies, diag(K), simplify = FALSE)
  )
  random_row_count <- N - nrow(pure_rows)
  random_rows <- matrix(
    stats::rbinom(random_row_count * K, 1L, membership_probability),
    nrow = random_row_count,
    ncol = K
  )
  A <- rbind(pure_rows, random_rows)
  zero_rows <- which(rowSums(A) == 0L)
  if (length(zero_rows) > 0L) {
    replacement_columns <- sample.int(K, length(zero_rows), replace = TRUE)
    A[cbind(zero_rows, replacement_columns)] <- 1L
  }
  storage.mode(A) <- "integer"
  A
}

generate_crystal_membership_with_intercept <- function(
  N,
  K,
  identity_copies = 2L,
  membership_probability = 0.5,
  zero_profile_count = NULL
) {
  if (is.null(zero_profile_count)) {
    zero_profile_count <- as.integer(ceiling(N / (2 * (K + 1))))
  }
  pure_row_count <- identity_copies * K

  zero_rows <- matrix(0L, nrow = zero_profile_count, ncol = K)
  pure_rows <- do.call(
    rbind,
    replicate(identity_copies, diag(K), simplify = FALSE)
  )
  random_row_count <- N - zero_profile_count - pure_row_count
  random_rows <- matrix(
    stats::rbinom(random_row_count * K, 1L, membership_probability),
    nrow = random_row_count,
    ncol = K
  )
  A <- rbind(zero_rows, pure_rows, random_rows)
  storage.mode(A) <- "integer"
  A
}

generate_example3_mu <- function(Q, theta0, theta1 = 0.8) {
  Q <- .check_binary_matrix(Q, "Q")

  lapply(seq_len(nrow(Q)), function(j) {
    active <- which(Q[j, ] == 1L)
    nonempty_subsets <- list()
    for (order in seq_along(active)) {
      combinations <- utils::combn(seq_along(active), order)
      nonempty_subsets <- c(
        nonempty_subsets,
        lapply(
          seq_len(ncol(combinations)),
          function(column) active[combinations[, column]]
        )
      )
    }
    common_effect <- (theta1 - theta0) / (2^length(active) - 1)
    coefficients <- c(theta0, rep(common_effect, length(nonempty_subsets)))
    names(coefficients) <- c(
      "(Intercept)",
      vapply(nonempty_subsets, paste, collapse = ":", FUN.VALUE = character(1L))
    )
    coefficients
  })
}

generate_identity_misspecification_no_intercept_data <- function(
  N,
  J,
  K,
  identity_copies = 2L,
  membership_probability = 0.5,
  theta1 = 0.8,
  shuffle_Q_rows = FALSE
) {
  A <- generate_crystal_membership_no_intercept(
    N,
    K,
    identity_copies,
    membership_probability
  )
  .assemble_identity_misspecification_data(
    A = A,
    J = J,
    K = K,
    theta0 = 0,
    theta1 = theta1,
    shuffle_Q_rows = shuffle_Q_rows,
    specification = list(
      include_intercept = FALSE,
      link = "identity",
      mu_empty = 0,
      theta1 = theta1,
      identity_copies = as.integer(identity_copies),
      membership_probability = membership_probability,
      zero_profile_rule = "random zero rows replaced by basis vectors"
    )
  )
}

generate_identity_misspecification_with_intercept_data <- function(
  N,
  J,
  K,
  identity_copies = 2L,
  membership_probability = 0.5,
  zero_profile_count = NULL,
  theta0 = 0.1,
  theta1 = 0.8,
  shuffle_Q_rows = FALSE
) {
  A <- generate_crystal_membership_with_intercept(
    N,
    K,
    identity_copies,
    membership_probability,
    zero_profile_count
  )
  .assemble_identity_misspecification_data(
    A = A,
    J = J,
    K = K,
    theta0 = theta0,
    theta1 = theta1,
    shuffle_Q_rows = shuffle_Q_rows,
    specification = list(
      include_intercept = TRUE,
      link = "identity",
      mu_empty = theta0,
      theta1 = theta1,
      identity_copies = as.integer(identity_copies),
      membership_probability = membership_probability,
      guaranteed_zero_profile_count = if (is.null(zero_profile_count)) {
        as.integer(ceiling(N / (2 * (K + 1))))
      } else {
        as.integer(zero_profile_count)
      },
      zero_profile_rule = "guaranteed and naturally occurring zero rows retained"
    )
  )
}

# ============================================================================
# 4. REPLICATION, FITTING AND ERROR EVALUATION
# ============================================================================
.check_binary_matrix <- function(value, name) {
  value <- as.matrix(value)
  storage.mode(value) <- "integer"
  value
}

identity_gdina_R_star <- function(A, Q, theta0, theta1 = 0.8) {
  A <- .check_binary_matrix(A, "A")
  Q <- .check_binary_matrix(Q, "Q")
  active_counts <- rowSums(Q)

  mastered_counts <- A %*% t(Q)
  contribution_fraction <- sweep(
    2^mastered_counts - 1,
    2L,
    2^active_counts - 1,
    "/"
  )
  R_star <- theta0 + (theta1 - theta0) * contribution_fraction
  R_star
}

.assemble_identity_misspecification_data <- function(
  A,
  J,
  K,
  theta0,
  theta1,
  shuffle_Q_rows,
  specification
) {
  Q <- generate_example3_Q(J, K, shuffle_Q_rows)
  mu <- generate_example3_mu(Q, theta0, theta1)
  R_star <- identity_gdina_R_star(A, Q, theta0, theta1)
  common_effect <- (theta1 - theta0) / (2^rowSums(Q) - 1)
  Theta_main <- Q * common_effect
  d <- rep(theta0, J)
  R_star_additive <- tcrossprod(rep(1, nrow(A)), d) +
    A %*% t(Theta_main)
  R <- matrix(
    stats::rbinom(length(R_star), 1L, as.vector(R_star)),
    nrow = nrow(A),
    ncol = J
  )
  list(
    R = R,
    R_star = R_star,
    A = A,
    Q = Q,
    d = d,
    Theta = Theta_main,
    mu = mu,
    R_star_additive = R_star_additive,
    interaction_contribution = R_star - R_star_additive,
    specification = specification
  )
}

run_identity_interaction_simulation <- function(config) {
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

repetition_seed <- function(config, repetition) {
  regime_offset <- if (config$include_intercept) 100000000L else 0L
  as.integer(
    config$base_seed + regime_offset + config$N * 1000L + repetition
  )
}

metric_template <- function(config, repetition, seed) {
  data.frame(
    N = config$N,
    J = config$J,
    K = config$K,
    repetition = repetition,
    seed = seed,
    success = FALSE,
    A_entry_MAE = NA_real_,
    Theta_full_RMSE = NA_real_,
    intercept_RMSE = NA_real_,
    stringsAsFactors = FALSE
  )
}

error_metrics <- function(estimate, truth) {
  difference <- estimate - truth
  c(
    MAE = mean(abs(difference)),
    RMSE = sqrt(mean(difference^2))
  )
}

align_interaction_fit <- function(fit, A_star, truth_subsets) {
  alignment <- align_columns_hungarian(fit$A, A_star)
  permutation <- alignment$permutation
  inverse_permutation <- match(seq_len(ncol(A_star)), permutation)
  subsets_in_truth_labels <- lapply(
    fit$effect_subsets,
    function(subset) sort(inverse_permutation[subset])
  )
  names_in_truth_labels <- vapply(
    subsets_in_truth_labels,
    paste,
    collapse = ":",
    FUN.VALUE = character(1L)
  )
  effect_column_order <- match(names(truth_subsets), names_in_truth_labels)
  list(
    A = alignment$aligned,
    permutation = permutation,
    Theta = fit$Theta[, effect_column_order, drop = FALSE]
  )
}

run_one_identity_repetition <- function(
  repetition,
  config
) {
  seed <- repetition_seed(config, repetition)
  metric <- metric_template(config, repetition, seed)
  result <- tryCatch(
    {
      set.seed(seed)
      generated <- if (config$include_intercept) {
        generate_identity_misspecification_with_intercept_data(
          N = config$N,
          J = config$J,
          K = config$K,
          identity_copies = config$identity_copies,
          membership_probability = config$membership_probability,
          zero_profile_count = config$zero_profile_count,
          theta0 = config$theta0,
          theta1 = config$theta1,
          shuffle_Q_rows = config$shuffle_Q_rows
        )
      } else {
        generate_identity_misspecification_no_intercept_data(
          N = config$N,
          J = config$J,
          K = config$K,
          identity_copies = config$identity_copies,
          membership_probability = config$membership_probability,
          theta1 = config$theta1,
          shuffle_Q_rows = config$shuffle_Q_rows
        )
      }

      fit <- if (config$include_intercept) {
        CRYSTAL_int_with_full_interaction_theta(
          R = generated$R,
          K = config$K,
          max_order = config$max_order,
          rank_deficiency = config$rank_deficiency,
          zero_profile_constant = if (is.null(config$zero_profile_constant)) {
            2
          } else {
            config$zero_profile_constant
          }
        )
      } else {
        CRYSTAL_with_full_interaction_theta(
          R = generated$R,
          K = config$K,
          max_order = config$max_order,
          rank_deficiency = config$rank_deficiency
        )
      }
      truth_subsets <- enumerate_interaction_subsets(
        config$K,
        max_order = config$max_order
      )
      Theta_star <- true_interaction_coefficients(
        generated$Q,
        truth_subsets,
        theta0 = config$theta0,
        theta1 = config$theta1
      )
      aligned <- align_interaction_fit(fit, generated$A, truth_subsets)
      A_difference <- aligned$A != generated$A
      full_error <- error_metrics(aligned$Theta, Theta_star)
      intercept_error <- if (config$include_intercept) {
        error_metrics(fit$d, generated$d)
      } else {
        c(MAE = NA_real_, RMSE = NA_real_)
      }

      metric$success <- TRUE

      metric$A_entry_MAE <- mean(abs(A_difference))
      metric$Theta_full_RMSE <- full_error[["RMSE"]]
      metric$intercept_RMSE <- intercept_error[["RMSE"]]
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
}

run_repetition_chunk <- function(repetitions, config) {
  warmup_numerics(config)
  lapply(
    repetitions,
    run_one_identity_repetition,
    config = config
  )
}

# ============================================================================
# 8. EXECUTION: generate data, fit methods, evaluate and save
# ============================================================================
if (sys.nframe() == 0L) {
  driver_directory <- PROJECT_ROOT
  # Data generation and support functions are defined above.
  allowed_sizes <- c(500L, 1000L, 2000L, 5000L)
  # One result row per replication; collect every declared grid setting.
  all_settings <- vector("list", length(allowed_sizes))

  for (setting_index in seq_along(allowed_sizes)) {
    size <- allowed_sizes[[setting_index]]
    zero_profile_constant <- 1.1825
    theta0 <- 0.1
    project_directory <- driver_directory
    output_root <- file.path(
      project_directory,
      "results",
      "identity_interaction_with_intercept_K5_theta01_tuned_c1p1825_all_sizes"
    )

    config <- list(
      N = size,
      J = size,
      K = 5L,
      repetitions = 100L,
      workers = N_WORKERS,
      include_intercept = TRUE,
      identity_copies = 2L,
      membership_probability = 0.5,
      zero_profile_count = as.integer(ceiling(size / (2 * (5L + 1L)))),
      theta0 = theta0,
      theta1 = 0.8,
      shuffle_Q_rows = FALSE,
      zero_profile_constant = zero_profile_constant,
      max_order = 3L,
      rank_deficiency = "minimum_norm",
      base_seed = 20260816L,
      q_estimation = FALSE
    )

    all_settings[[setting_index]] <- run_identity_interaction_simulation(config)
  }
  all_metrics <- do.call(rbind, all_settings)
  all_metrics <- all_metrics[order(
    all_metrics$N, all_metrics$J, all_metrics$K,
    all_metrics$repetition
  ), , drop = FALSE]
  rownames(all_metrics) <- NULL
  dir.create(OUTPUT_DIRECTORY, recursive = TRUE, showWarnings = FALSE)
  # The size sweep and the dedicated N=500/N=5000 runs share one result file.
  # Replace only the settings computed by this invocation; retain the other sizes.
  result_file <- file.path(OUTPUT_DIRECTORY, "with_intercept_vary_N.rds")
  if (file.exists(result_file)) {
    previous_results <- readRDS(result_file)
    previous_keys <- paste(previous_results$N, previous_results$J, previous_results$K)
    current_keys <- paste(all_metrics$N, all_metrics$J, all_metrics$K)
    previous_results <- previous_results[!previous_keys %in% current_keys, , drop = FALSE]
    result_columns <- union(names(previous_results), names(all_metrics))
    for (column in setdiff(result_columns, names(previous_results))) previous_results[[column]] <- rep(NA, nrow(previous_results))
    for (column in setdiff(result_columns, names(all_metrics))) all_metrics[[column]] <- rep(NA, nrow(all_metrics))
    all_metrics <- rbind(
      previous_results[, result_columns, drop = FALSE],
      all_metrics[, result_columns, drop = FALSE]
    )
  }
  all_metrics <- all_metrics[all_metrics$N %in% c(500L, 1000L, 2000L, 5000L) &
    all_metrics$J == all_metrics$N & all_metrics$K == 5L, , drop = FALSE]
  all_metrics <- all_metrics[order(all_metrics$N, all_metrics$repetition), , drop = FALSE]
  rownames(all_metrics) <- NULL
  RESULT_COLUMNS <- c(
    "N",
    "J",
    "K",
    "repetition",
    "seed",
    "success",
    "A_entry_MAE",
    "Theta_full_RMSE",
    "intercept_RMSE"
  )
  all_metrics <- all_metrics[, RESULT_COLUMNS, drop = FALSE]
  saveRDS(all_metrics, result_file)
}


if (sys.nframe() == 0L && !is.null(simulation_cluster)) {
  parallel::stopCluster(simulation_cluster)
  foreach::registerDoSEQ()
}
