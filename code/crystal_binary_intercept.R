# Intercept-aware binary estimators are kept separate from the default binary
# path because the raw code uses a different spectral decomposition and returns
# an item-specific intercept vector `d` in addition to the overlap structure.
binary_first_component_variance <- function(estimated_response, right_singular_vectors, singular_values, row_index) {
  inverse_singular_values <- diag(1 / singular_values, nrow = length(singular_values), ncol = length(singular_values))
  covariance_row <- estimated_response[row_index, ] * (1 - estimated_response[row_index, ])
  scaled_v <- right_singular_vectors %*% inverse_singular_values
  covariance_matrix <- t(scaled_v) %*% diag(covariance_row) %*% scaled_v

  covariance_matrix[1, 1]
}

binary_intercept_rank <- function(response, k, svd_sign_tolerance = 1e-14, spectral_gap_ratio = 0.5) {
  max_rank <- min(nrow(response), ncol(response)) - 1L
  if (max_rank <= k) {
    return(k)
  }

  diagnostic_fit <- fix_svd_sign(RSpectra::svds(response, k + 1L), tol = svd_sign_tolerance)
  if ((diagnostic_fit$d[k] - diagnostic_fit$d[k + 1L]) < spectral_gap_ratio * diagnostic_fit$d[k]) {
    k + 1L
  } else {
    k
  }
}

prepare_binary_intercept_fit <- function(
  response,
  k,
  svd_sign_tolerance = 1e-14,
  spectral_gap_ratio = 0.5,
  intercept_zero_row_variance_scale = 2
) {
  rank_used <- binary_intercept_rank(
    response = response,
    k = k,
    svd_sign_tolerance = svd_sign_tolerance,
    spectral_gap_ratio = spectral_gap_ratio
  )
  svd_fit <- fix_svd_sign(RSpectra::svds(response, rank_used), tol = svd_sign_tolerance)

  estimated_response <- svd_fit$u %*% diag(svd_fit$d) %*% t(svd_fit$v)
  row_with_smallest_signal <- which.min(svd_fit$u[, 1])
  variance_estimate <- binary_first_component_variance(
    estimated_response = estimated_response,
    right_singular_vectors = svd_fit$v,
    singular_values = svd_fit$d,
    row_index = row_with_smallest_signal
  )
  zero_row_cutoff <- svd_fit$u[row_with_smallest_signal, 1] +
    intercept_zero_row_variance_scale * sqrt(pmax(variance_estimate, 0)) * log(max(nrow(response), ncol(response)))
  zero_rows <- svd_fit$u[, 1] <= zero_row_cutoff

  # The raw code assumes at least one all-zero profile row. When the cutoff is
  # too conservative on a small example, keep the weakest row as the fallback.
  if (!any(zero_rows)) {
    zero_rows[row_with_smallest_signal] <- TRUE
  }

  intercept <- colMeans(estimated_response[zero_rows, , drop = FALSE])
  centered_u <- sweep(svd_fit$u, 2, colMeans(svd_fit$u[zero_rows, , drop = FALSE]), "-")
  residual_response <- sweep(estimated_response, 2, intercept, "-")
  residual_response[residual_response < 0] <- 0

  list(
    svd_fit = svd_fit,
    rank_used = rank_used,
    estimated_response = estimated_response,
    zero_rows = zero_rows,
    d = intercept,
    centered_u = centered_u,
    residual_response = residual_response
  )
}

crystal_binary_intercept_sparse <- function(response, k, threshold = 0.5) {
  response <- as.matrix(response)

  intercept_fit <- prepare_binary_intercept_fit(response, k)
  residual_svd <- fix_svd_sign(RSpectra::svds(intercept_fit$residual_response, k), tol = 1e-14)

  membership_fit <- binary_estimate_membership_sparse(
    U = residual_svd$u,
    singular_values = residual_svd$d,
    right_singular_vectors = residual_svd$v,
    zero_rows = intercept_fit$zero_rows,
    threshold = threshold,
    prune_tolerance = 1e-7,
    distance_cutoff_scale = 50,
    psd_eigen_floor = 1e-3
  )

  theta <- binary_theta_sparse(
    response = response,
    U_est = residual_svd$u,
    singular_values = residual_svd$d,
    right_singular_vectors = residual_svd$v,
    membership = membership_fit$A,
    anchor_rows = membership_fit$S,
    theta_threshold_scale = 1
  )

  list(
    d = intercept_fit$d,
    A = membership_fit$A,
    Q = theta > 0,
    Theta = theta,
    S = membership_fit$S,
    zero_rows = intercept_fit$zero_rows
  )
}

crystal_binary_intercept_sparse_baseline <- function(response, k, threshold = 0.5) {
  response <- as.matrix(response)

  intercept_fit <- prepare_binary_intercept_fit(response, k)
  membership_fit <- binary_estimate_membership_baseline(
    U = intercept_fit$centered_u,
    zero_rows = intercept_fit$zero_rows,
    k = k,
    threshold = threshold,
    prune_tolerance = 1e-7,
    normalization_epsilon = 1e-7
  )

  theta <- binary_theta_sparse(
    response = response,
    U_est = intercept_fit$centered_u,
    singular_values = intercept_fit$svd_fit$d,
    right_singular_vectors = intercept_fit$svd_fit$v,
    membership = membership_fit$A,
    anchor_rows = membership_fit$S,
    theta_threshold_scale = 1
  )

  list(
    d = intercept_fit$d,
    A = membership_fit$A,
    Q = theta > 0,
    Theta = theta,
    S = membership_fit$S,
    zero_rows = intercept_fit$zero_rows
  )
}

crystal_binary_intercept <- function(response, k, threshold = 0.5) {
  response <- as.matrix(response)

  intercept_fit <- prepare_binary_intercept_fit(response, k)
  membership_fit <- binary_estimate_membership_baseline(
    U = intercept_fit$centered_u,
    zero_rows = intercept_fit$zero_rows,
    k = k,
    threshold = threshold,
    prune_tolerance = 1e-7,
    normalization_epsilon = 1e-7
  )

  membership_with_intercept <- cbind(1, membership_fit$A)
  theta_with_intercept <- binary_theta_dense(response, membership_with_intercept)

  list(
    d = theta_with_intercept[, 1],
    A = membership_fit$A,
    Theta = theta_with_intercept[, -1, drop = FALSE],
    S = membership_fit$S,
    zero_rows = intercept_fit$zero_rows
  )
}

crystal_binary_intercept_constrained <- function(response, k, threshold = 0.5) {
  response <- as.matrix(response)

  intercept_fit <- prepare_binary_intercept_fit(response, k)
  membership_fit <- binary_estimate_membership_baseline(
    U = intercept_fit$centered_u,
    zero_rows = intercept_fit$zero_rows,
    k = k,
    threshold = threshold,
    prune_tolerance = 1e-7,
    normalization_epsilon = 1e-7
  )

  membership_with_intercept <- cbind(1, membership_fit$A)
  theta_with_intercept <- binary_theta_dense_constrained(response, membership_with_intercept)

  list(
    d = theta_with_intercept[, 1],
    A = membership_fit$A,
    Theta = theta_with_intercept[, -1, drop = FALSE],
    S = membership_fit$S,
    zero_rows = intercept_fit$zero_rows
  )
}

crystal_binary_intercept_known_q <- function(response, k, q_matrix, threshold = 0.5, nonnegative = FALSE) {
  response <- as.matrix(response)
  q_matrix <- as.matrix(q_matrix)

  if (ncol(q_matrix) != k) {
    stop("q_matrix must have k columns.")
  }

  intercept_fit <- prepare_binary_intercept_fit(response, k)
  membership_fit <- binary_estimate_membership_baseline(
    U = intercept_fit$centered_u,
    zero_rows = intercept_fit$zero_rows,
    k = k,
    threshold = threshold,
    prune_tolerance = 1e-7,
    normalization_epsilon = 1e-7
  )

  membership_with_intercept <- cbind(1, membership_fit$A)
  q_with_intercept <- cbind(1, q_matrix)
  theta_with_intercept <- binary_theta_with_known_q(
    response = response,
    membership = membership_with_intercept,
    q_matrix = q_with_intercept,
    nonnegative = nonnegative
  )

  list(
    d = theta_with_intercept[, 1],
    A = membership_fit$A,
    Q = q_matrix,
    Theta = theta_with_intercept[, -1, drop = FALSE],
    S = membership_fit$S,
    zero_rows = intercept_fit$zero_rows
  )
}

crystal_binary_intercept_known_q_constrained <- function(response, k, q_matrix, threshold = 0.5) {
  crystal_binary_intercept_known_q(
    response = response,
    k = k,
    q_matrix = q_matrix,
    threshold = threshold,
    nonnegative = TRUE
  )
}
