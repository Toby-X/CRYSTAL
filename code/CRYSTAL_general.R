# Shared CRYSTAL_general.R
# Run from the package root: source("code/CRYSTAL_general.R").
source("code/utils.R")

# CRYSTAL for an intercept model with a general (possibly signed) Theta matrix.
#
# Zero profiles are identified from the row norms of the rank-(K+1)
# reconstructed response matrix. The singular-value gap then selects K or K+1
# left singular vectors for centering, SCORE normalization, and vertex hunting.

# Simulation-specific loading generators are kept in the corresponding
# General_CRYSTAL runners.

.crystal_general_truncated_svd <- function(R, requested_rank) {
  max_rank <- min(nrow(R), ncol(R))
  if (requested_rank > max_rank) {
    stop("requested_rank cannot exceed min(nrow(response), ncol(response)).")
  }

  # RSpectra requires requested_rank < min(dim(response)).  Base R is also
  # useful for small test problems and for the boundary case of a full SVD.
  if (requested_rank < max_rank && requireNamespace("RSpectra", quietly = TRUE)) {
    fit <- RSpectra::svds(R, requested_rank)
  } else {
    fit <- svd(R, nu = requested_rank, nv = requested_rank)
    fit$u <- fit$u[, seq_len(requested_rank), drop = FALSE]
    fit$v <- fit$v[, seq_len(requested_rank), drop = FALSE]
    fit$d <- fit$d[seq_len(requested_rank)]
  }

  # Fix component signs deterministically.  This does not change the low-rank
  # reconstruction but makes returned diagnostics reproducible.
  for (component in seq_len(requested_rank)) {
    pivot <- which.max(abs(fit$u[, component]))
    if (fit$u[pivot, component] < 0) {
      fit$u[, component] <- -fit$u[, component]
      fit$v[, component] <- -fit$v[, component]
    }
  }

  fit
}

.crystal_general_find_zero_profiles <- function(row_l2_norm) {
  values <- as.numeric(row_l2_norm)
  if (!requireNamespace("dbscan", quietly = TRUE)) {
    stop("Package 'dbscan' is required for zero-profile detection.")
  }

  min_points <- max(5L, as.integer(floor(sqrt(length(values)))))
  clustering <- dbscan::hdbscan(
    matrix(values, ncol = 1L),
    minPts = min_points,
    cluster_selection_epsilon = 0
  )
  labels <- as.integer(clustering$cluster)
  cluster_ids <- sort(unique(labels[labels > 0L]))
  if (!length(cluster_ids)) {
    stop("HDBSCAN did not identify a non-noise row-norm cluster.")
  }

  centers <- vapply(cluster_ids, function(cluster_id) {
    mean(values[labels == cluster_id])
  }, numeric(1L))
  zero_cluster <- cluster_ids[which.min(centers)]
  zero_rows <- labels == zero_cluster
  if (!any(zero_rows) || all(zero_rows)) {
    stop("The smallest row-norm cluster does not define a proper subset.")
  }

  list(
    zero_rows = zero_rows,
    cutoff = max(values[zero_rows]),
    cluster_count = length(cluster_ids),
    zero_cluster = zero_cluster,
    centers = centers
  )
}


#' Fit the general-Theta CRYSTAL model using one truncated SVD
#'
#' The fitted mean structure is
#'   E(R) = 1 d^T + A Theta^T,
#' where A is binary and Theta may contain entries of either sign. With an
#' intercept, zero profiles are identified from the rank-(K+1) reconstruction.
#' The relative gap between the Kth and (K+1)st singular values selects the
#' rank-K or rank-(K+1) embedding used for centering, SCORE, and vertex hunting.
#'
#' @param response Numeric N by J response matrix.
#' @param k Number of latent binary features.
#' @param threshold Hard threshold for the continuous membership estimate.
#' @param score_epsilon Relative tolerance used to exclude unstable ordinary
#'   SCORE denominators from anchor selection.
#' @param include_intercept Whether to fit the intercept model. When FALSE, the
#'   spectral rank is fixed at k and the final least-squares fit omits the
#'   intercept entirely. Zero-profile clustering and intercept centering are
#'   also bypassed, so SCORE operates directly on the rank-k embedding.
#' @param return_reconstruction Whether to include the low-rank response
#'   reconstruction in the returned list.
#'
#' @return A list containing d, A, Theta, anchor indices, zero-profile rows,
#'   selected rank K0, projection diagnostics, and the continuous membership
#'   estimate.
CRYSTAL_general_Theta <- function(
  R, k, threshold = 0.5, score_epsilon = 1e-08,
  include_intercept = TRUE, return_reconstruction = FALSE
) {
  R <- as.matrix(R)
  storage.mode(R) <- "double"
  k <- as.integer(k)
  if (length(dim(R)) != 2L || any(dim(R) == 0L) || any(!is.finite(R))) {
    stop("response must be a nonempty finite numeric matrix.")
  }
  if (length(k) != 1L || is.na(k) || k < 1L || k > min(nrow(R), ncol(R))) {
    stop("k must be a positive integer no larger than min(dim(response)).")
  }
  if (length(include_intercept) != 1L || is.na(include_intercept) || !is.logical(include_intercept)) {
    stop("include_intercept must be TRUE or FALSE.")
  }
  if (length(threshold) != 1L || !is.finite(threshold)) {
    stop("threshold must be a finite scalar.")
  }
  if (length(score_epsilon) != 1L || !is.finite(score_epsilon) || score_epsilon <= 0) {
    stop("score_epsilon must be positive and finite.")
  }
  maximum_rank <- min(nrow(R), ncol(R))
  if (include_intercept && k + 1L > maximum_rank) {
    stop("The intercept model requires k + 1 <= min(dim(response)).")
  }
  spectral_rank <- if (include_intercept) k + 1L else k
  svd_fit <- .crystal_general_truncated_svd(R, spectral_rank)
  if (!include_intercept) {
    observed_gap_ratio <- NA_real_
    k0 <- k
    rank_reason <- "fixed rank k for strict intercept-free fit"
  } else {
    observed_gap_ratio <- if (svd_fit$d[k] > 0) {
      (svd_fit$d[k] - svd_fit$d[k + 1L]) / svd_fit$d[k]
    } else {
      NA_real_
    }
    k0 <- if (is.finite(observed_gap_ratio) && observed_gap_ratio > 0.5) {
      k
    } else {
      k + 1L
    }
    rank_reason <- if (k0 == k) {
      "relative k-to-(k+1) singular-value gap exceeds 0.5"
    } else {
      "relative k-to-(k+1) singular-value gap does not exceed 0.5"
    }
  }
  reconstruction_u <- svd_fit$u[, seq_len(spectral_rank), drop = FALSE]
  reconstruction_values <- svd_fit$d[seq_len(spectral_rank)]
  reconstruction_v <- svd_fit$v[, seq_len(spectral_rank), drop = FALSE]
  R_hat <- reconstruction_u %*%
    diag(reconstruction_values, nrow = spectral_rank) %*%
    t(reconstruction_v)
  U <- reconstruction_u[, seq_len(k0), drop = FALSE]
  if (include_intercept) {
    zero_fit <- .crystal_general_find_zero_profiles(sqrt(rowSums(R_hat^2)))
    zero_rows <- zero_fit$zero_rows
    if (all(zero_rows) || sum(!zero_rows) < k) {
      stop("Zero-profile detection left fewer than k nonzero-profile rows.")
    }
    zero_embedding <- colMeans(U[zero_rows, , drop = FALSE])
    centered_u <- sweep(U, 2L, zero_embedding, FUN = "-")
    initial_intercept <- colMeans(R_hat[zero_rows, , drop = FALSE])
  } else {
    zero_rows <- rep(FALSE, nrow(R))
    zero_embedding <- numeric(k0)
    centered_u <- U
    initial_intercept <- numeric(ncol(R))
    zero_fit <- list(cluster_count = 0L, zero_cluster = NA_integer_, centers = numeric(0), cutoff = NA_real_)
  }
  active_rows <- which(!zero_rows)
  score_denominator <- centered_u[active_rows, 1L]
  score_tolerance <- score_epsilon * max(1, max(abs(score_denominator)))
  score_candidates <- score_denominator > score_tolerance
  if (sum(score_candidates) < k) {
    stop("Fewer than k rows have a stable first SCORE coordinate after centering. ", "Check the standard SCORE positivity/separation condition.")
  }
  score_rows <- active_rows[score_candidates]
  score_embedding <- centered_u[score_rows, , drop = FALSE] / score_denominator[score_candidates]
  anchor_local <- successive_projection_rows(score_embedding, k = k)
  anchor_rows <- score_rows[anchor_local]
  U_centered <- centered_u
  U_anchor <- U_centered[anchor_rows, , drop = FALSE]
  U_anchor_plus <- anchor_right_inverse(U_anchor)
  mixed_membership <- U_centered %*% U_anchor_plus
  mixed_membership[zero_rows, ] <- 0
  A <- matrix(as.integer(mixed_membership > threshold), nrow = nrow(R), ncol = k)
  A[zero_rows, ] <- 0L
  if (qr(A)$rank < k) {
    stop("The thresholded membership matrix is rank deficient; parameter estimation is not identifiable.")
  }
  if (include_intercept) {
    design <- cbind(d = 1, A)
    coefficient <- qr.solve(design, R)
    d <- as.numeric(coefficient[1L, ])
    Theta <- t(coefficient[-1L, , drop = FALSE])
    R_star_hat <- tcrossprod(rep(1, nrow(R)), d) + A %*% t(Theta)
  } else {
    coefficient <- qr.solve(A, R)
    d <- numeric(ncol(R))
    Theta <- t(coefficient)
    R_star_hat <- A %*% t(Theta)
  }
  result <- list(
    d = d, A = A, Theta = Theta, S = anchor_rows, zero_rows = zero_rows,
    A_mixed = mixed_membership, K0 = k0, include_intercept = include_intercept, zero_method = if (include_intercept) "hdbscan" else "bypassed",
    singular_values = svd_fit$d, observed_rank_gap_ratio = observed_gap_ratio, rank_reason = rank_reason,
    score_denominator = score_denominator,
    zero_cluster_count = zero_fit$cluster_count, zero_cluster = zero_fit$zero_cluster,
    zero_cluster_centers = zero_fit$centers, zero_cutoff = zero_fit$cutoff,
    initial_intercept = initial_intercept, R_star_hat = R_star_hat
  )
  if (isTRUE(return_reconstruction)) {
    result$R_hat <- R_hat
  }
  result
}
