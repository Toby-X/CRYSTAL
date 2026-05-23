# The Poisson variant mirrors the binary estimator but uses Poisson variances,
# so the local covariance structure is driven by the estimated rate itself.
poisson_anchor_covariance_inverse <- function(U_est, singular_values, right_singular_vectors, anchor_rows) {
  k <- ncol(U_est)
  estimated_response <- U_est %*% diag(singular_values) %*% t(right_singular_vectors)
  response_at_anchors <- estimated_response[anchor_rows, , drop = FALSE]
  scaled_v <- right_singular_vectors %*% diag(1 / singular_values)

  covariance_inverse <- array(NA_real_, dim = c(k, k, k))
  for (anchor_index in seq_len(k)) {
    covariance_row <- response_at_anchors[anchor_index, ]
    covariance_inverse[anchor_index, , ] <-
      safe_solve(t(scaled_v) %*% diag(covariance_row) %*% scaled_v)
  }

  covariance_inverse
}

poisson_estimate_membership_sparse <- function(
  U,
  singular_values,
  right_singular_vectors,
  zero_rows,
  threshold = 0.5,
  prune_tolerance = 1e-7,
  distance_cutoff_scale = 50,
  psd_eigen_floor = 1e-3
) {
  k <- ncol(U)
  n_rows <- nrow(U)
  n_items <- nrow(right_singular_vectors)

  active_u <- U[!zero_rows, , drop = FALSE]
  active_indices <- which(!zero_rows)
  anchor_rows_local <- sort(score_anchors(active_u, k = k, prune_tolerance = prune_tolerance))
  anchor_rows_full <- active_indices[anchor_rows_local]

  covariance_inverse <- poisson_anchor_covariance_inverse(
    U_est = U,
    singular_values = singular_values,
    right_singular_vectors = right_singular_vectors,
    anchor_rows = anchor_rows_full
  )

  anchor_average <- t(vapply(seq_len(k), function(anchor_index) {
    projected_covariance <- project_to_psd(covariance_inverse[anchor_index, , ], eps = psd_eigen_floor)
    distances <- mahalanobis(
      active_u,
      center = active_u[anchor_rows_local[anchor_index], ],
      cov = projected_covariance,
      inverted = TRUE
    )

    close_rows <- abs(distances) <= distance_cutoff_scale * sqrt(log(max(n_rows, n_items)))
    if (sum(close_rows) == 1) {
      active_u[close_rows, ]
    } else {
      colMeans(active_u[close_rows, , drop = FALSE])
    }
  }, numeric(k)))

  mixed_membership <- active_u %*% safe_solve(anchor_average)
  membership <- matrix(0L, nrow = n_rows, ncol = k)
  membership[!zero_rows, ] <- matrix(as.integer(mixed_membership >= threshold), ncol = k)

  list(A = membership, S = anchor_rows_full)
}

poisson_estimate_membership_baseline <- function(U, zero_rows, k = ncol(U), threshold = 0.5, prune_tolerance = 1e-7) {
  n_rows <- nrow(U)

  active_u <- U[!zero_rows, , drop = FALSE]
  active_indices <- which(!zero_rows)
  anchor_rows_local <- sort(score_anchors(active_u, k = k, prune_tolerance = prune_tolerance))
  anchor_rows_full <- active_indices[anchor_rows_local]

  mixed_membership <- active_u %*% MASS::ginv(active_u[anchor_rows_local, , drop = FALSE])
  membership <- matrix(0L, nrow = n_rows, ncol = k)
  membership[!zero_rows, ] <- matrix(as.integer(mixed_membership >= threshold), ncol = k)

  list(A = membership, S = anchor_rows_full)
}

poisson_theta_variance <- function(U_est, singular_values, right_singular_vectors, anchor_rows) {
  estimated_response <- U_est %*% diag(singular_values) %*% t(right_singular_vectors)
  response_at_anchors <- estimated_response[anchor_rows, , drop = FALSE]
  anchor_u <- U_est[anchor_rows, , drop = FALSE]

  covariance_one <- response_at_anchors
  v_similarity <- right_singular_vectors %*% t(right_singular_vectors)
  covariance_term_one <- covariance_one %*% (v_similarity^2)

  u_similarity <- U_est %*% t(anchor_u)
  covariance_term_two <- t(u_similarity^2) %*% estimated_response

  t(covariance_term_one + covariance_term_two)
}

poisson_theta_dense <- function(response, membership) {
  membership_inverse <- MASS::ginv(membership)
  t(membership_inverse %*% response)
}

poisson_theta_sparse <- function(
  response,
  U_est,
  singular_values,
  right_singular_vectors,
  membership,
  anchor_rows,
  theta_threshold_scale = 2.5
) {
  theta <- t(MASS::ginv(membership) %*% response)

  # The original Poisson code used a slightly more conservative threshold.
  theta_variance <- poisson_theta_variance(U_est, singular_values, right_singular_vectors, anchor_rows)
  threshold <- theta_threshold_scale * sqrt(pmax(theta_variance, 0)) * sqrt(log(max(nrow(U_est), nrow(right_singular_vectors))))
  theta[theta < threshold] <- 0

  theta
}

crystal_poisson <- function(response, k, threshold = 0.5) {
  response <- as.matrix(response)

  svd_fit <- fix_svd_sign(RSpectra::svds(response, k), tol = 1e-14)
  zero_rows <- estimate_zero_rows(
    svd_fit$u,
    svd_fit$d,
    nrow(response),
    ncol(response),
    zero_row_scale = 0.25
  )

  membership_fit <- poisson_estimate_membership_baseline(
    U = svd_fit$u,
    zero_rows = zero_rows,
    k = k,
    threshold = threshold,
    prune_tolerance = 1e-7
  )

  theta <- poisson_theta_dense(response, membership_fit$A)

  list(
    A = membership_fit$A,
    Theta = theta,
    S = membership_fit$S,
    zero_rows = zero_rows
  )
}

crystal_poisson_sparse <- function(response, k, threshold = 0.5) {
  response <- as.matrix(response)

  svd_fit <- fix_svd_sign(RSpectra::svds(response, k), tol = 1e-14)
  zero_rows <- estimate_zero_rows(
    svd_fit$u,
    svd_fit$d,
    nrow(response),
    ncol(response),
    zero_row_scale = 0.25
  )

  membership_fit <- poisson_estimate_membership_sparse(
    U = svd_fit$u,
    singular_values = svd_fit$d,
    right_singular_vectors = svd_fit$v,
    zero_rows = zero_rows,
    threshold = threshold,
    prune_tolerance = 1e-7,
    distance_cutoff_scale = 50,
    psd_eigen_floor = 1e-3
  )

  theta <- poisson_theta_sparse(
    response = response,
    U_est = svd_fit$u,
    singular_values = svd_fit$d,
    right_singular_vectors = svd_fit$v,
    membership = membership_fit$A,
    anchor_rows = membership_fit$S,
    theta_threshold_scale = 2.5
  )

  list(
    A = membership_fit$A,
    Q = theta > 0,
    Theta = theta,
    S = membership_fit$S,
    zero_rows = zero_rows
  )
}

crystal_poisson_sparse_baseline <- function(response, k, threshold = 0.5) {
  response <- as.matrix(response)

  svd_fit <- fix_svd_sign(RSpectra::svds(response, k), tol = 1e-14)
  zero_rows <- estimate_zero_rows(
    svd_fit$u,
    svd_fit$d,
    nrow(response),
    ncol(response),
    zero_row_scale = 0.25
  )

  membership_fit <- poisson_estimate_membership_baseline(
    U = svd_fit$u,
    zero_rows = zero_rows,
    k = k,
    threshold = threshold,
    prune_tolerance = 1e-7
  )

  theta <- poisson_theta_sparse(
    response = response,
    U_est = svd_fit$u,
    singular_values = svd_fit$d,
    right_singular_vectors = svd_fit$v,
    membership = membership_fit$A,
    anchor_rows = membership_fit$S,
    theta_threshold_scale = 2.5
  )

  list(
    A = membership_fit$A,
    Q = theta > 0,
    Theta = theta,
    S = membership_fit$S,
    zero_rows = zero_rows
  )
}
