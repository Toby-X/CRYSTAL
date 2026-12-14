# Shared CRYSTAL_nonlinear.R
# Run from the package root: source("code/CRYSTAL_nonlinear.R").
source("code/utils.R")

# Nonlinear CRYSTAL uses a response-scale SVD for denoising, applies the
# inverse link, and uses a second SVD for membership and parameter recovery.
# The intercept model has mean g(d_j + A_i^T Theta_j); the no-intercept model
# has mean g(A_i^T Theta_j).

.nonlinear_crystal_svd <- function(x, requested_rank) {
  x <- as.matrix(x)
  maximum_rank <- min(dim(x))
  requested_rank <- as.integer(requested_rank)
  if (length(requested_rank) != 1L || is.na(requested_rank) ||
    requested_rank < 1L || requested_rank > maximum_rank) {
    stop("requested_rank must be between 1 and min(dim(x)).")
  }

  if (requested_rank < maximum_rank &&
    requireNamespace("RSpectra", quietly = TRUE)) {
    fit <- RSpectra::svds(x, requested_rank)
  } else {
    fit <- svd(x, nu = requested_rank, nv = requested_rank)
    fit$u <- fit$u[, seq_len(requested_rank), drop = FALSE]
    fit$v <- fit$v[, seq_len(requested_rank), drop = FALSE]
    fit$d <- fit$d[seq_len(requested_rank)]
  }

  # Fix the arbitrary signs so diagnostics are reproducible.
  for (component in seq_len(requested_rank)) {
    pivot <- which.max(abs(fit$u[, component]))
    if (fit$u[pivot, component] < 0) {
      fit$u[, component] <- -fit$u[, component]
      fit$v[, component] <- -fit$v[, component]
    }
  }
  fit
}

# Compute enough leading singular components to evaluate the adaptive cutoff,
# while enforcing a structural lower bound on the retained rank. If the last
# requested singular value still clears the cutoff, double the requested rank
# and repeat. Once it falls below the cutoff, monotonicity guarantees that no
# omitted singular value can be retained.
.nonlinear_crystal_adaptive_svd <- function(
  x,
  minimum_rank,
  threshold
) {
  x <- as.matrix(x)
  maximum_rank <- min(dim(x))
  minimum_rank <- min(as.integer(minimum_rank), maximum_rank)
  if (length(minimum_rank) != 1L || is.na(minimum_rank) || minimum_rank < 1L) {
    stop("minimum_rank must be a positive integer.")
  }
  if (length(threshold) != 1L || !is.finite(threshold) || threshold < 0) {
    stop("threshold must be a nonnegative finite scalar.")
  }

  requested_rank <- minimum_rank
  repeat {
    fit <- .nonlinear_crystal_svd(x, requested_rank)
    # A zero user cutoff should not turn floating-point roundoff into full
    # numerical rank. Positive cutoffs are used exactly as supplied.
    effective_threshold <- if (threshold == 0) {
      sqrt(.Machine$double.eps) * max(1, fit$d[1L])
    } else {
      threshold
    }
    if (requested_rank == maximum_rank ||
      fit$d[requested_rank] <= effective_threshold) {
      break
    }
    requested_rank <- min(
      maximum_rank,
      max(requested_rank + 1L, 2L * requested_rank)
    )
  }

  adaptive_rank <- sum(fit$d > effective_threshold)
  retained_rank <- max(minimum_rank, adaptive_rank)
  list(
    fit = fit,
    retained_rank = retained_rank,
    adaptive_rank = adaptive_rank,
    minimum_rank = minimum_rank,
    computed_rank = requested_rank,
    threshold = threshold,
    effective_threshold = effective_threshold,
    retained = seq_along(fit$d) <= retained_rank
  )
}

.nonlinear_crystal_reconstruct <- function(svd_fit, rank) {
  rank <- as.integer(rank)
  left <- svd_fit$u[, seq_len(rank), drop = FALSE]
  right <- svd_fit$v[, seq_len(rank), drop = FALSE]
  values <- svd_fit$d[seq_len(rank)]
  tcrossprod(sweep(left, 2L, values, "*"), right)
}

.nonlinear_crystal_resolve_link <- function(g, g_inverse = NULL) {
  if (is.character(g)) {
    if (length(g) != 1L) {
      stop("A character g must name exactly one supported link.")
    }
    link_name <- tolower(g)
    if (link_name %in% c("logit", "logistic")) {
      return(list(name = "logit", forward = stats::plogis, inverse = stats::qlogis, natural_bounds = c(
        0,
        1
      )))
    }
    if (link_name == "probit") {
      return(list(name = "probit", forward = stats::pnorm, inverse = stats::qnorm, natural_bounds = c(
        0,
        1
      )))
    }
    if (link_name == "cloglog") {
      return(list(
        name = "cloglog", forward = function(x) -expm1(-exp(x)), inverse = function(p) log(-log1p(-p)),
        natural_bounds = c(0, 1)
      ))
    }
    if (link_name == "cauchit") {
      return(list(name = "cauchit", forward = stats::pcauchy, inverse = stats::qcauchy, natural_bounds = c(
        0,
        1
      )))
    }
    stop("Unsupported link name. Use logit, probit, cloglog, or cauchit, or supply g and g_inverse as functions.")
  }
  if (!is.function(g) || !is.function(g_inverse)) {
    stop("For a custom link, g and g_inverse must both be functions.")
  }
  list(name = "custom", forward = g, inverse = g_inverse)
}

.nonlinear_crystal_clip <- function(x, link_bounds, link_clip) {
  if (is.null(link_bounds)) {
    return(x)
  }
  if (length(link_bounds) != 2L || any(is.na(link_bounds)) ||
    link_bounds[1L] >= link_bounds[2L]) {
    stop("link_bounds must be NULL or an increasing length-two numeric vector.")
  }
  if (length(link_clip) != 1L || !is.finite(link_clip) || link_clip <= 0) {
    stop("link_clip must be a positive finite scalar.")
  }

  lower <- link_bounds[1L]
  upper <- link_bounds[2L]
  clipped <- x
  if (is.finite(lower)) {
    clipped <- pmax(clipped, lower + link_clip)
  }
  if (is.finite(upper)) {
    clipped <- pmin(clipped, upper - link_clip)
  }
  if (is.finite(lower) && is.finite(upper) &&
    lower + link_clip >= upper - link_clip) {
    stop("link_clip is too large for link_bounds.")
  }
  clipped
}


# Identify the intercept-only profile as the non-noise HDBSCAN cluster with
# the smallest mean rank-(K+1) reconstructed row norm. Label 0 is HDBSCAN
# noise and is deliberately not eligible to be the intercept-only cluster.
.nonlinear_crystal_find_zero_profiles <- function(row_l2_norm) {
  values <- as.numeric(row_l2_norm)
  n <- length(values)
  if (n < 3L || any(!is.finite(values)) || length(unique(values)) < 2L) {
    stop("The reconstructed row L2 norms must contain at least two distinct ", "finite values across at least three rows.")
  }
  if (!requireNamespace("dbscan", quietly = TRUE)) {
    stop("Package 'dbscan' is required for nonlinear L2 HDBSCAN detection. ", "Install it with install.packages('dbscan').")
  }
  min_points <- max(5L, as.integer(floor(sqrt(n))))
  hdbscan_fit <- dbscan::hdbscan(
    x = matrix(values, ncol = 1L),
    minPts = min_points,
    cluster_selection_epsilon = 0
  )
  labels <- as.integer(hdbscan_fit$cluster)
  cluster_ids <- sort(unique(labels[labels > 0L]))
  if (!length(cluster_ids)) {
    stop("HDBSCAN classified every reconstructed row norm as noise.")
  }
  centers <- vapply(cluster_ids, function(cluster_id) {
    mean(values[labels == cluster_id])
  }, numeric(1L))
  names(centers) <- as.character(cluster_ids)
  zero_cluster <- cluster_ids[which.min(centers)]
  zero_rows <- labels == zero_cluster
  if (!any(zero_rows) || all(zero_rows)) {
    stop("The smallest-center HDBSCAN cluster does not define a proper subset.")
  }
  list(
    zero_rows = zero_rows,
    centers = centers,
    zero_cluster = zero_cluster,
    cluster_count = length(cluster_ids),
    selection_method = "hdbscan_smallest_center",
    cutoff = max(values[zero_rows])
  )
}


#' Fit nonlinear general-Theta CRYSTAL using double SVD
#'
#' The model is E(R_ij | A) = g(d_j + A_i^T theta_j). The first SVD produces
#' a low-rank response-scale estimate. After clipping, g^{-1} is applied
#' entrywise. A second SVD extracts the low-rank linear-predictor subspace used
#' by the same projection, SCORE, SPA, and thresholding steps as general-Theta
#' CRYSTAL.
#'
#' @param response Numeric N by J response matrix.
#' @param k Number of binary latent features.
#' @param g A supported link name (logit, probit, cloglog, or cauchit) or a
#'   custom forward-link function.
#' @param g_inverse Required inverse-link function when g is custom.
#' @param link_bounds Range of g used to clip the first reconstruction before
#'   inversion. Defaults to c(0, 1); use NULL for an unbounded custom link.
#' @param link_clip Interior distance from each finite link bound.
#' @param denoise_threshold_multiplier Multiplier in the adaptive first-SVD
#'   rule sigma_l > multiplier * sqrt(N). The value 1.01 matches the spectral
#'   initialization in the latent-invariant-prediction code. The retained
#'   first-stage rank is the maximum of K+2 and the number of singular values
#'   that clear this cutoff.
#' @param threshold Threshold used to turn continuous memberships into binary.
#' @param score_epsilon Relative tolerance for the ordinary SCORE denominator.
#' @param return_intermediate Include the large double-SVD intermediate
#'   matrices in the returned result.
#'
#' @return A list with d, A, Theta, fitted values, selected anchors, separate
#'   clustering and parameter-estimation ranks, zero-profile diagnostics, and
#'   double-SVD diagnostics.
CRYSTAL_nonlinear <- function(
  R, k, g = NULL, g_inverse = NULL, link_bounds = c(0, 1),
  link_clip = 1e-04, denoise_threshold_multiplier = 1.01, threshold = 0.5,
  score_epsilon = 1e-08, return_intermediate = FALSE
) {
  R <- as.matrix(R)
  storage.mode(R) <- "double"
  k <- as.integer(k)
  if (length(dim(R)) != 2L || any(dim(R) == 0L) || any(!is.finite(R))) {
    stop("response must be a nonempty finite numeric matrix.")
  }
  maximum_rank <- min(dim(R))
  if (length(k) != 1L || is.na(k) || k < 1L || k > maximum_rank) {
    stop("k must be a positive integer no larger than min(dim(response)).")
  }
  if (k + 1L > maximum_rank) {
    stop("The intercept model requires min(dim(response)) >= k + 1 so the ", "rank-(k+1) parameter reconstruction is available.")
  }
  if (length(threshold) != 1L || !is.finite(threshold)) {
    stop("threshold must be a finite scalar.")
  }
  if (length(denoise_threshold_multiplier) != 1L || !is.finite(denoise_threshold_multiplier) || denoise_threshold_multiplier <
    0) {
    stop("denoise_threshold_multiplier must be a nonnegative finite scalar.")
  }
  if (length(score_epsilon) != 1L || !is.finite(score_epsilon) || score_epsilon <= 0) {
    stop("score_epsilon must be positive and finite.")
  }
  link <- .nonlinear_crystal_resolve_link(g, g_inverse)
  if (missing(link_bounds) && !is.null(link$natural_bounds)) {
    link_bounds <- link$natural_bounds
  }
  parameter_estimation_rank <- k + 1L
  diagnostic_rank <- parameter_estimation_rank
  first_svd_threshold <- denoise_threshold_multiplier * sqrt(nrow(R))
  first_stage <- .nonlinear_crystal_adaptive_svd(R, minimum_rank = k + 2L, threshold = first_svd_threshold)
  first_svd <- first_stage$fit
  first_svd_rank <- first_stage$retained_rank
  first_retained <- first_stage$retained
  denoised_response <- .nonlinear_crystal_reconstruct(first_svd, first_svd_rank)
  clipped_response <- .nonlinear_crystal_clip(denoised_response, link_bounds, link_clip)
  inverse_link_matrix <- link$inverse(clipped_response)
  inverse_link_matrix <- matrix(as.numeric(inverse_link_matrix), nrow = nrow(R), ncol = ncol(R))
  if (any(!is.finite(inverse_link_matrix))) {
    stop("g_inverse returned non-finite values after clipping.")
  }
  second_svd <- .nonlinear_crystal_svd(inverse_link_matrix, diagnostic_rank)
  if (diagnostic_rank == k + 1L && second_svd$d[k] > 0) {
    observed_gap_ratio <- (second_svd$d[k] - second_svd$d[k + 1L]) / second_svd$d[k]
  } else {
    observed_gap_ratio <- NA_real_
  }
  clustering_rank <- k
  clustering_rank_reason <- "fixed rank K for SCORE, SPA, and membership reconstruction"
  left <- second_svd$u[, seq_len(clustering_rank), drop = FALSE]
  eta_hat_clustering <- .nonlinear_crystal_reconstruct(second_svd, clustering_rank)
  eta_hat_parameter <- .nonlinear_crystal_reconstruct(second_svd, parameter_estimation_rank)
  row_l2_norm <- sqrt(rowSums(eta_hat_parameter^2))
  zero_statistic <- {
    row_l2_norm
  }
  zero_fit <- {
    .nonlinear_crystal_find_zero_profiles(row_l2_norm)
  }
  zero_rows <- zero_fit$zero_rows
  if (all(zero_rows) || sum(!zero_rows) < k) {
    stop("Zero-profile detection left fewer than k nonzero-profile rows.")
  }
  zero_embedding <- colMeans(left[zero_rows, , drop = FALSE])
  centered_left <- sweep(left, 2L, zero_embedding, "-")
  active_rows <- which(!zero_rows)
  score_denominator <- centered_left[active_rows, 1L]
  score_tolerance <- score_epsilon * max(1, max(abs(score_denominator)))
  score_candidates <- score_denominator > score_tolerance
  if (sum(score_candidates) < k) {
    stop("Fewer than k rows have a stable positive first SCORE coordinate. ", "Check the SCORE positivity/separation condition.")
  }
  score_rows <- active_rows[score_candidates]
  score_embedding <- centered_left[score_rows, , drop = FALSE] / score_denominator[score_candidates]
  anchor_local <- successive_projection_rows(score_embedding, k)
  anchor_rows <- score_rows[anchor_local]
  U_centered <- centered_left
  U_anchor <- U_centered[anchor_rows, , drop = FALSE]
  U_anchor_plus <- anchor_pseudoinverse(U_anchor)
  mixed_membership <- U_centered %*% U_anchor_plus
  mixed_membership[zero_rows, ] <- 0
  A <- matrix(as.integer(mixed_membership > threshold), nrow = nrow(R), ncol = k)
  A[zero_rows, ] <- 0L
  if (qr(A)$rank < k) {
    stop("The thresholded membership matrix is rank deficient.")
  }
  design <- cbind(d = 1, A)
  coefficient <- qr.solve(design, eta_hat_parameter)
  d <- as.numeric(coefficient[1L, ])
  Theta <- t(coefficient[-1L, , drop = FALSE])
  eta_star_hat <- design %*% coefficient
  R_star_hat <- link$forward(eta_star_hat)
  R_star_hat <- matrix(as.numeric(R_star_hat), nrow = nrow(R), ncol = ncol(R))
  if (any(!is.finite(R_star_hat))) {
    stop("g returned non-finite fitted response values.")
  }
  nonzero_projection <- zero_statistic[!zero_rows]
  zero_projection <- zero_statistic[zero_rows]
  l2_gap <- min(row_l2_norm[!zero_rows]) - max(row_l2_norm[zero_rows])
  result <- list(
    d = d, A = A, Theta = Theta, S = anchor_rows, A_mixed = mixed_membership,
    zero_rows = zero_rows, K0 = clustering_rank, clustering_rank = clustering_rank, parameter_estimation_rank = parameter_estimation_rank,
    rank_gap_ratio = observed_gap_ratio, rank_reason = clustering_rank_reason, clustering_rank_reason = clustering_rank_reason,
    parameter_estimation_matrix = "second_svd_rank_K_plus_1_reconstruction", identifiability_statistic = {
      "row L2 norm of rank-(K+1) second-SVD reconstruction"
    }, link = link$name, zero_method = "hdbscan", eta_star_hat = eta_star_hat,
    R_star_hat = R_star_hat, projection = zero_statistic, projection_gap = min(nonzero_projection) -
      max(zero_projection), row_l2_norm = row_l2_norm, l2_gap = l2_gap,
    identifying_condition_estimated = {
      l2_gap > 0
    }, score_denominator = score_denominator, zero_cluster_count = zero_fit$cluster_count, zero_cluster = zero_fit$zero_cluster,
    zero_cluster_centers = zero_fit$centers, zero_cluster_selection = zero_fit$selection_method, zero_cutoff = if (!is.null(zero_fit$cutoff)) {
      zero_fit$cutoff
    } else {
      NA_real_
    }, first_svd_rank = first_svd_rank, first_svd_adaptive_rank = first_stage$adaptive_rank, first_svd_minimum_rank = first_stage$minimum_rank,
    first_svd_computed_rank = first_stage$computed_rank, first_svd_threshold = first_svd_threshold,
    first_svd_effective_threshold = first_stage$effective_threshold, first_svd_retained = first_retained,
    denoise_threshold_multiplier = denoise_threshold_multiplier, first_singular_values = first_svd$d,
    second_singular_values = second_svd$d
  )
  if (isTRUE(return_intermediate)) {
    result$denoised_response <- denoised_response
    result$clipped_response <- clipped_response
    result$inverse_link_matrix <- inverse_link_matrix
    result$eta_hat <- eta_hat_parameter
    result$eta_hat_parameter <- eta_hat_parameter
    result$eta_hat_clustering <- eta_hat_clustering
    result$second_left_subspace <- left
    result$parameter_second_left_subspace <- second_svd$u[, seq_len(parameter_estimation_rank), drop = FALSE]
  }
  result
}

#' Fit no-intercept nonlinear CRYSTAL using double SVD
#'
#' The model is E(R_ij | A) = g(A_i^T theta_j). The first response-scale SVD
#' uses the same adaptive threshold as CRYSTAL_nonlinear but a K+1 minimum
#' first-stage rank because there is no intercept dimension. After applying
#' g^{-1}, the second SVD is fixed at rank K.
#' No intercept or zero-profile detection, subtraction, or estimation occurs;
#' every response row enters SCORE and SPA.
#'
#' @inheritParams CRYSTAL_nonlinear
#' @return A list with A, Theta, and double-SVD diagnostics.
CRYSTAL_nonlinear_no_intercept <- function(
  R,
  k,
  g,
  g_inverse = NULL,
  link_bounds = c(0, 1),
  link_clip = 1e-4,
  denoise_threshold_multiplier = 1.01,
  threshold = 0.5,
  score_epsilon = 1e-8,
  return_intermediate = FALSE
) {
  R <- as.matrix(R)
  storage.mode(R) <- "double"
  k <- as.integer(k)

  if (length(dim(R)) != 2L || any(dim(R) == 0L) ||
    any(!is.finite(R))) {
    stop("response must be a nonempty finite numeric matrix.")
  }
  maximum_rank <- min(dim(R))
  if (length(k) != 1L || is.na(k) || k < 1L || k > maximum_rank) {
    stop("k must be a positive integer no larger than min(dim(response)).")
  }
  if (length(threshold) != 1L || !is.finite(threshold)) {
    stop("threshold must be a finite scalar.")
  }
  if (length(denoise_threshold_multiplier) != 1L ||
    !is.finite(denoise_threshold_multiplier) ||
    denoise_threshold_multiplier < 0) {
    stop("denoise_threshold_multiplier must be a nonnegative finite scalar.")
  }
  if (length(score_epsilon) != 1L || !is.finite(score_epsilon) ||
    score_epsilon <= 0) {
    stop("score_epsilon must be positive and finite.")
  }
  link <- .nonlinear_crystal_resolve_link(g, g_inverse)
  if (missing(link_bounds) && !is.null(link$natural_bounds)) {
    link_bounds <- link$natural_bounds
  }

  # Retain at least K+1 response-scale components, and retain more whenever
  # additional singular values clear the adaptive cutoff. The strict model has
  # no intercept dimension, so its structural floor is one below that of the
  # intercept-capable routine.
  first_svd_threshold <-
    denoise_threshold_multiplier * sqrt(nrow(R))
  first_stage <- .nonlinear_crystal_adaptive_svd(
    R,
    minimum_rank = k + 1L,
    threshold = first_svd_threshold
  )
  first_svd <- first_stage$fit
  first_svd_rank <- first_stage$retained_rank
  first_retained <- first_stage$retained
  denoised_response <- .nonlinear_crystal_reconstruct(
    first_svd,
    first_svd_rank
  )

  clipped_response <- .nonlinear_crystal_clip(
    denoised_response,
    link_bounds,
    link_clip
  )
  inverse_link_matrix <- link$inverse(clipped_response)
  inverse_link_matrix <- matrix(
    as.numeric(inverse_link_matrix),
    nrow = nrow(R),
    ncol = ncol(R)
  )
  if (any(!is.finite(inverse_link_matrix))) {
    stop("g_inverse returned non-finite values after clipping.")
  }

  # The inverse-link population structure is A Theta^T, so the second SVD has
  # fixed rank K. There is no K-versus-K+1 intercept diagnostic.
  second_svd <- .nonlinear_crystal_svd(inverse_link_matrix, k)
  left <- second_svd$u[, seq_len(k), drop = FALSE]
  right <- second_svd$v[, seq_len(k), drop = FALSE]
  second_values <- second_svd$d[seq_len(k)]
  eta_hat <- tcrossprod(
    sweep(left, 2L, second_values, "*"),
    right
  )

  # In the strict no-intercept model the data-generation scheme excludes
  # all-zero profiles. Accordingly, bypass projection clustering entirely and
  # send every row to SCORE and SPA, matching strict linear CRYSTAL.
  zero_rows <- rep(FALSE, nrow(R))

  # Apply ordinary SCORE directly to the second left singular subspace.
  active_rows <- seq_len(nrow(R))
  score_denominator <- left[active_rows, 1L]
  score_tolerance <- score_epsilon * max(1, max(abs(score_denominator)))
  score_candidates <- score_denominator > score_tolerance
  if (sum(score_candidates) < k) {
    stop(
      "Fewer than k rows have a stable positive first SCORE coordinate. ",
      "Check the SCORE positivity/separation condition."
    )
  }
  score_rows <- active_rows[score_candidates]
  score_embedding <- left[score_rows, , drop = FALSE] /
    score_denominator[score_candidates]
  anchor_local <- successive_projection_rows(score_embedding, k)
  anchor_rows <- score_rows[anchor_local]
  # No-intercept analogue of the same reconstruction:
  # A_mixed = U_centered U_anchor^+.
  U_centered <- left
  U_anchor <- U_centered[anchor_rows, , drop = FALSE]
  U_anchor_plus <- anchor_pseudoinverse(U_anchor)
  mixed_membership <- U_centered %*% U_anchor_plus

  A <- matrix(
    as.integer(mixed_membership >= threshold),
    nrow = nrow(R),
    ncol = k
  )
  if (qr(A)$rank < k) {
    stop("The thresholded membership matrix is rank deficient.")
  }

  # Estimate only Theta from the fixed-rank second-SVD reconstruction. There
  # is deliberately no intercept column or intercept subtraction.
  coefficient <- qr.solve(A, eta_hat)
  Theta <- t(coefficient)
  eta_star_hat <- A %*% t(Theta)
  R_star_hat <- link$forward(eta_star_hat)
  R_star_hat <- matrix(
    as.numeric(R_star_hat),
    nrow = nrow(R),
    ncol = ncol(R)
  )
  if (any(!is.finite(R_star_hat))) {
    stop("g returned non-finite fitted response values.")
  }

  result <- list(
    d = rep(0, ncol(R)),
    A = A,
    Theta = Theta,
    S = anchor_rows,
    A_mixed = mixed_membership,
    zero_rows = zero_rows,
    K0 = k,
    rank_reason = "fixed rank K after inverse link for the no-intercept model",
    parameter_estimation_matrix = "second_svd_reconstruction",
    link = link$name,
    eta_star_hat = eta_star_hat,
    R_star_hat = R_star_hat,
    projection_gap = NA_real_,
    score_denominator = score_denominator,
    zero_cluster_count = 0L,
    zero_cluster = NA_integer_,
    zero_cluster_centers = numeric(0),
    zero_cluster_selection = data.frame(
      cluster_count = integer(0),
      calinski_harabasz = numeric(0)
    ),
    first_svd_rank = first_svd_rank,
    first_svd_adaptive_rank = first_stage$adaptive_rank,
    first_svd_minimum_rank = first_stage$minimum_rank,
    first_svd_computed_rank = first_stage$computed_rank,
    first_svd_threshold = first_svd_threshold,
    first_svd_effective_threshold = first_stage$effective_threshold,
    first_svd_retained = first_retained,
    denoise_threshold_multiplier = denoise_threshold_multiplier,
    first_singular_values = first_svd$d,
    second_singular_values = second_svd$d
  )
  if (isTRUE(return_intermediate)) {
    result$denoised_response <- denoised_response
    result$clipped_response <- clipped_response
    result$inverse_link_matrix <- inverse_link_matrix
    result$eta_hat <- eta_hat
    result$second_left_subspace <- left
  }
  result
}
