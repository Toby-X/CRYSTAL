# Shared CRYSTAL_interactions.R
# Run from the package root: source("code/CRYSTAL_interactions.R").
source("code/utils.R")
source("code/CRYSTAL_bernoulli.R")

# Full, unthresholded main-and-interaction estimation after CRYSTAL A recovery.
# No function in this file estimates or returns a Q-matrix.

.interaction_check_binary_matrix <- function(value, name) {
  value <- as.matrix(value)
  if (length(dim(value)) != 2L || anyNA(value) ||
    any(!is.finite(value)) || any(!value %in% c(0, 1))) {
    stop(name, " must be a finite binary matrix.")
  }
  storage.mode(value) <- "integer"
  value
}

.interaction_check_response <- function(R) {
  R <- as.matrix(R)
  if (length(dim(R)) != 2L || anyNA(R) ||
    any(!is.finite(R))) {
    stop("response must be a finite matrix.")
  }
  R
}

enumerate_interaction_subsets <- function(K, max_order = min(3L, K)) {
  if (length(K) != 1L || is.na(K) || K < 1L || K != as.integer(K)) {
    stop("K must be a positive integer.")
  }
  K <- as.integer(K)
  if (length(max_order) != 1L || is.na(max_order) || max_order < 1L ||
    max_order > K || max_order != as.integer(max_order)) {
    stop("max_order must be an integer between 1 and K.")
  }
  subsets <- list()
  for (order in seq_len(as.integer(max_order))) {
    combinations <- utils::combn(K, order)
    subsets <- c(
      subsets,
      lapply(seq_len(ncol(combinations)), function(column) {
        as.integer(combinations[, column])
      })
    )
  }
  names(subsets) <- vapply(
    subsets,
    paste,
    collapse = ":",
    FUN.VALUE = character(1L)
  )
  subsets
}

build_interaction_design <- function(A, max_order = min(3L, ncol(A))) {
  A <- .interaction_check_binary_matrix(A, "A")
  subsets <- enumerate_interaction_subsets(ncol(A), max_order)
  design <- vapply(subsets, function(subset) {
    if (length(subset) == 1L) {
      as.numeric(A[, subset])
    } else {
      apply(A[, subset, drop = FALSE], 1L, prod)
    }
  }, numeric(nrow(A)))
  design <- matrix(
    design,
    nrow = nrow(A),
    ncol = length(subsets),
    dimnames = list(NULL, names(subsets))
  )
  attr(design, "effect_subsets") <- subsets
  attr(design, "effect_orders") <- lengths(subsets)
  design
}

# Estimate all requested nonempty coefficients (by default orders 1, 2, and
# 3). If include_intercept=TRUE, an intercept is estimated jointly; otherwise
# it is fixed at zero. Every coefficient is retained. P-values are descriptive
# and never trigger selection or zeroing.
estimate_full_interaction_theta <- function(
  R,
  A,
  include_intercept = FALSE,
  max_order = min(3L, ncol(A)),
  rank_deficiency = c("error", "minimum_norm")
) {
  R <- .interaction_check_response(R)
  A <- .interaction_check_binary_matrix(A, "A")
  if (nrow(R) != nrow(A)) {
    stop("response and A must have the same number of rows.")
  }
  if (length(include_intercept) != 1L || !is.logical(include_intercept) ||
    is.na(include_intercept)) {
    stop("include_intercept must be TRUE or FALSE.")
  }
  rank_deficiency <- match.arg(rank_deficiency)

  N <- nrow(R)
  J <- ncol(R)
  interaction_design <- build_interaction_design(A, max_order)
  effect_subsets <- attr(interaction_design, "effect_subsets")
  effect_orders <- attr(interaction_design, "effect_orders")
  regression_design <- if (include_intercept) {
    cbind("(Intercept)" = 1, interaction_design)
  } else {
    interaction_design
  }
  parameter_count <- ncol(regression_design)
  design_svd <- svd(
    regression_design,
    nu = parameter_count,
    nv = parameter_count
  )
  singular_tolerance <- max(dim(regression_design)) *
    max(design_svd$d) * .Machine$double.eps
  estimable_singular_values <- design_svd$d > singular_tolerance
  design_rank <- sum(estimable_singular_values)
  if (design_rank < parameter_count && rank_deficiency == "error") {
    stop(
      "The full regression design is rank-deficient: rank ",
      design_rank,
      " < ",
      parameter_count,
      ". The observed A profiles do not identify every requested parameter."
    )
  }
  if (N <= parameter_count) {
    stop("N must exceed the number of regression parameters.")
  }

  inverse_singular_values <- numeric(length(design_svd$d))
  inverse_singular_values[estimable_singular_values] <-
    1 / design_svd$d[estimable_singular_values]
  design_pseudoinverse <- design_svd$v %*% sweep(
    t(design_svd$u),
    1L,
    inverse_singular_values,
    "*"
  )
  coefficient_by_parameter <- design_pseudoinverse %*% R
  residual <- R - regression_design %*% coefficient_by_parameter

  standard_error_by_parameter <- matrix(
    NA_real_,
    nrow = parameter_count,
    ncol = J,
    dimnames = list(colnames(regression_design), colnames(R))
  )
  hc1_scale <- N / (N - design_rank)
  for (item in seq_len(J)) {
    weighted_pseudoinverse <- sweep(
      design_pseudoinverse,
      2L,
      residual[, item]^2,
      "*"
    )
    covariance <- hc1_scale * weighted_pseudoinverse %*%
      t(design_pseudoinverse)
    standard_error_by_parameter[, item] <- sqrt(pmax(diag(covariance), 0))
  }

  zero_standard_error <- standard_error_by_parameter <= .Machine$double.eps
  z_by_parameter <- coefficient_by_parameter / standard_error_by_parameter
  z_by_parameter[zero_standard_error & coefficient_by_parameter == 0] <- 0
  nonzero_with_zero_se <- zero_standard_error & coefficient_by_parameter != 0
  z_by_parameter[nonzero_with_zero_se] <-
    sign(coefficient_by_parameter[nonzero_with_zero_se]) * Inf
  p_value_by_parameter <- 2 * stats::pnorm(-abs(z_by_parameter))

  if (include_intercept) {
    d <- as.numeric(coefficient_by_parameter[1L, ])
    d_standard_errors <- as.numeric(standard_error_by_parameter[1L, ])
    d_p_values <- as.numeric(p_value_by_parameter[1L, ])
    effect_rows <- seq.int(2L, parameter_count)
  } else {
    d <- numeric(J)
    d_standard_errors <- rep(NA_real_, J)
    d_p_values <- rep(NA_real_, J)
    effect_rows <- seq_len(parameter_count)
  }

  Theta_full <- t(coefficient_by_parameter[effect_rows, , drop = FALSE])
  standard_errors <- t(standard_error_by_parameter[effect_rows, , drop = FALSE])
  p_values <- t(p_value_by_parameter[effect_rows, , drop = FALSE])
  colnames(Theta_full) <- colnames(interaction_design)
  colnames(standard_errors) <- colnames(interaction_design)
  colnames(p_values) <- colnames(interaction_design)
  main_effect_columns <- which(effect_orders == 1L)
  Theta_main <- Theta_full[, main_effect_columns, drop = FALSE]
  colnames(Theta_main) <- paste0("A", seq_len(ncol(A)))

  list(
    d = d,
    Theta_full = Theta_full,
    Theta_main = Theta_main,
    d_standard_errors = d_standard_errors,
    standard_errors = standard_errors,
    d_p_values = d_p_values,
    p_values = p_values,
    R_star_hat = regression_design %*% coefficient_by_parameter,
    residual = residual,
    interaction_design = interaction_design,
    regression_design = regression_design,
    effect_subsets = effect_subsets,
    effect_orders = effect_orders,
    include_intercept = include_intercept,
    design_rank = design_rank,
    parameter_count = parameter_count,
    full_column_rank = design_rank == parameter_count,
    rank_deficiency = rank_deficiency,
    singular_tolerance = singular_tolerance
  )
}

# A-only portion of the original no-intercept sparse CRYSTAL fit. It stops before
# .Theta.est.sparse and therefore never constructs sparse Theta or Q.
CRYSTAL_A <- function(R, K, membership_threshold = 0.5) {
  R <- .interaction_check_response(R)
  K <- as.integer(K)
  if (length(K) != 1L || is.na(K) || K < 1L || K > min(dim(R))) {
    stop("K must be a positive integer no larger than the response dimensions.")
  }
  if (!exists(".bernoulli_A_est0", mode = "function")) {
    stop("Source CRYSTAL.R before calling CRYSTAL_A().")
  }

  N <- nrow(R)
  J <- ncol(R)
  decomposition <- RSpectra::svds(R, K)
  if (all(decomposition$u[, 1L] <= 1e-14)) {
    decomposition$u <- -decomposition$u
    decomposition$v <- -decomposition$v
  }
  rate <- 1 / sqrt(N * J)
  threshold_A <- 1 / 4 * decomposition$d[K]^(-2)
  zero_profiles <- decomposition$u[, 1L] <=
    -threshold_A * stats::qnorm(rate)
  membership_fit <- .bernoulli_A_est0(
    decomposition$u,
    zero_profiles,
    membership_threshold
  )
  list(A = membership_fit$A, S = membership_fit$S)
}

# A-only portion of the previous CRYSTAL_int implementation. It preserves its
# K-versus-K+1 rank rule, zero-profile detection, centering, and .A.est0 step,
# then stops before the original d/Theta regression.
CRYSTAL_A_int <- function(
  R,
  K,
  membership_threshold = 0.5,
  zero_profile_constant = 2
) {
  R <- .interaction_check_response(R)
  K <- as.integer(K)
  if (length(K) != 1L || is.na(K) || K < 1L ||
    K + 1L > min(dim(R))) {
    stop("K+1 must not exceed the response dimensions.")
  }
  if (!exists(".bernoulli_A_est0", mode = "function") ||
    !exists(".bernoulli_var_U1", mode = "function")) {
    stop("Source CRYSTAL.R before calling CRYSTAL_A_int().")
  }
  if (length(zero_profile_constant) != 1L ||
    !is.finite(zero_profile_constant) || zero_profile_constant < 0) {
    stop("zero_profile_constant must be a finite nonnegative scalar.")
  }

  N <- nrow(R)
  J <- ncol(R)
  diagnostic <- RSpectra::svds(R, K + 1L)
  K0 <- if ((diagnostic$d[K] - diagnostic$d[K + 1L]) <=
    diagnostic$d[K] / 2) {
    K + 1L
  } else {
    K
  }
  decomposition <- RSpectra::svds(R, K0)
  if (all(decomposition$u[, 1L] <= 1e-14)) {
    decomposition$u <- -decomposition$u
    decomposition$v <- -decomposition$v
  }

  R_hat <- decomposition$u %*%
    diag(decomposition$d, nrow = K0) %*% t(decomposition$v)
  minimum_index <- which.min(decomposition$u[, 1L])
  variance_estimate <- .bernoulli_var_U1(
    R_hat,
    decomposition$v,
    decomposition$d,
    minimum_index
  )
  zero_profiles <- decomposition$u[, 1L] <=
    decomposition$u[minimum_index, 1L] +
      zero_profile_constant * sqrt(variance_estimate) * log(max(N, J))
  if (!any(zero_profiles) || all(zero_profiles)) {
    stop("The intercept first stage failed to isolate a proper zero-profile group.")
  }
  centered_u <- sweep(
    decomposition$u,
    2L,
    colMeans(decomposition$u[zero_profiles, , drop = FALSE]),
    "-"
  )
  membership_fit <- .bernoulli_A_est0(
    centered_u,
    zero_profiles,
    membership_threshold,
    K
  )
  list(
    A = membership_fit$A,
    S = membership_fit$S,
    zero_profiles = zero_profiles,
    K0 = K0
  )
}

CRYSTAL_with_full_interaction_theta <- function(
  R,
  K,
  membership_threshold = 0.5,
  max_order = min(3L, K),
  rank_deficiency = c("error", "minimum_norm")
) {
  rank_deficiency <- match.arg(rank_deficiency)
  first_stage <- CRYSTAL_A(R, K, membership_threshold)
  second_stage <- estimate_full_interaction_theta(
    R,
    first_stage$A,
    include_intercept = FALSE,
    max_order = max_order,
    rank_deficiency = rank_deficiency
  )
  list(
    d = second_stage$d,
    A = first_stage$A,
    Theta = second_stage$Theta_full,
    Theta_main = second_stage$Theta_main,
    d_standard_errors = second_stage$d_standard_errors,
    standard_errors = second_stage$standard_errors,
    d_p_values = second_stage$d_p_values,
    p_values = second_stage$p_values,
    R_star_hat = second_stage$R_star_hat,
    effect_subsets = second_stage$effect_subsets,
    effect_orders = second_stage$effect_orders,
    design_rank = second_stage$design_rank,
    parameter_count = second_stage$parameter_count,
    full_column_rank = second_stage$full_column_rank,
    rank_deficiency = second_stage$rank_deficiency,
    S = first_stage$S,
    interaction_stage = second_stage
  )
}

CRYSTAL_int_with_full_interaction_theta <- function(
  R,
  K,
  membership_threshold = 0.5,
  max_order = min(3L, K),
  rank_deficiency = c("error", "minimum_norm"),
  zero_profile_constant = 2
) {
  rank_deficiency <- match.arg(rank_deficiency)
  first_stage <- CRYSTAL_A_int(
    R,
    K,
    membership_threshold,
    zero_profile_constant
  )
  second_stage <- estimate_full_interaction_theta(
    R,
    first_stage$A,
    include_intercept = TRUE,
    max_order = max_order,
    rank_deficiency = rank_deficiency
  )
  list(
    d = second_stage$d,
    A = first_stage$A,
    Theta = second_stage$Theta_full,
    Theta_main = second_stage$Theta_main,
    d_standard_errors = second_stage$d_standard_errors,
    standard_errors = second_stage$standard_errors,
    d_p_values = second_stage$d_p_values,
    p_values = second_stage$p_values,
    R_star_hat = second_stage$R_star_hat,
    effect_subsets = second_stage$effect_subsets,
    effect_orders = second_stage$effect_orders,
    design_rank = second_stage$design_rank,
    parameter_count = second_stage$parameter_count,
    full_column_rank = second_stage$full_column_rank,
    rank_deficiency = second_stage$rank_deficiency,
    S = first_stage$S,
    zero_profiles = first_stage$zero_profiles,
    K0 = first_stage$K0,
    interaction_stage = second_stage
  )
}

# Simulation-evaluation helper only. Q is truth input, never an estimate.
true_interaction_coefficients <- function(
  Q,
  effect_subsets,
  theta0,
  theta1 = 0.8
) {
  Q <- .interaction_check_binary_matrix(Q, "Q")
  coefficients <- matrix(
    0,
    nrow = nrow(Q),
    ncol = length(effect_subsets),
    dimnames = list(NULL, names(effect_subsets))
  )
  active_counts <- rowSums(Q)
  common_effect <- (theta1 - theta0) / (2^active_counts - 1)
  for (effect in seq_along(effect_subsets)) {
    subset <- effect_subsets[[effect]]
    active <- rowSums(Q[, subset, drop = FALSE]) == length(subset)
    coefficients[active, effect] <- common_effect[active]
  }
  coefficients
}
