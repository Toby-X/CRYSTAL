# When Q is known from external subject-matter structure, each item is fit only
# on the latent dimensions that Q allows.
binary_theta_with_known_q <- function(response, membership, q_matrix, nonnegative = FALSE) {
  response <- as.matrix(response)
  membership <- as.matrix(membership)
  q_matrix <- as.matrix(q_matrix)

  if (ncol(response) != nrow(q_matrix)) {
    stop("The number of response columns must match the number of rows in q_matrix.")
  }
  if (ncol(membership) != ncol(q_matrix)) {
    stop("The number of latent dimensions in membership and q_matrix must match.")
  }

  theta <- t(vapply(seq_len(ncol(response)), function(item_index) {
    theta_row <- numeric(ncol(membership))
    active_dimensions <- q_matrix[item_index, ] == 1

    if (any(active_dimensions)) {
      membership_sub <- membership[, active_dimensions, drop = FALSE]
      response_column <- response[, item_index]

      if (nonnegative) {
        # The constrained option mirrors the raw code path that enforced
        # non-negative loadings through NNLS.
        theta_row[active_dimensions] <- nnls::nnls(membership_sub, response_column)$x
      } else {
        theta_row[active_dimensions] <- MASS::ginv(membership_sub) %*% response_column
      }
    }

    theta_row
  }, numeric(ncol(membership))))

  theta
}

crystal_binary_known_q <- function(response, k, q_matrix, threshold = 0.5, nonnegative = FALSE) {
  response <- as.matrix(response)
  q_matrix <- as.matrix(q_matrix)

  if (ncol(q_matrix) != k) {
    stop("q_matrix must have k columns.")
  }

  svd_fit <- fix_svd_sign(RSpectra::svds(response, k), tol = 1e-14)
  zero_rows <- estimate_zero_rows(
    svd_fit$u,
    svd_fit$d,
    nrow(response),
    ncol(response),
    zero_row_scale = 0.25
  )

  membership_fit <- binary_estimate_membership_baseline(
    U = svd_fit$u,
    zero_rows = zero_rows,
    k = k,
    threshold = threshold,
    prune_tolerance = 1e-7,
    normalization_epsilon = 1e-7
  )

  theta <- binary_theta_with_known_q(
    response = response,
    membership = membership_fit$A,
    q_matrix = q_matrix,
    nonnegative = nonnegative
  )

  list(
    A = membership_fit$A,
    Theta = theta,
    S = membership_fit$S,
    zero_rows = zero_rows
  )
}
