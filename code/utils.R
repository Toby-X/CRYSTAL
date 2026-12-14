# Shared mathematical utilities for CRYSTAL.
# Matching, simplex projection, vertex hunting, and matrix-inverse support.
# Data generation, data readers and execution settings belong to their studies.
# Each function is documented immediately before its definition.

# Compute a numerically stable Moore--Penrose right pseudoinverse for the
# anchor embeddings used by the general and nonlinear estimators. The function
# verifies that its input is finite and has full row rank before inversion.
anchor_pseudoinverse <- function(x, tolerance = sqrt(.Machine$double.eps)) {
  x <- as.matrix(x)
  if (length(dim(x)) != 2L || any(dim(x) == 0L) ||
    any(!is.finite(x)) || nrow(x) > ncol(x)) {
    stop("x must be a finite nonempty matrix with no more rows than columns.")
  }
  # Moore--Penrose right pseudoinverse for
  # A_mixed = U_centered U_anchor^+.
  decomposition <- svd(x, nu = nrow(x), nv = nrow(x))
  singular_tolerance <- tolerance * max(1, max(decomposition$d))
  keep <- decomposition$d > singular_tolerance
  if (sum(keep) < nrow(x)) {
    stop("The selected anchor embedding does not have full row rank.")
  }
  sweep(
    decomposition$v[, keep, drop = FALSE], 2L,
    decomposition$d[keep], "/"
  ) %*%
    t(decomposition$u[, keep, drop = FALSE])
}

# Select k anchor rows from a score embedding using the successive projection
# algorithm (SPA).
successive_projection_rows <- function(score_embedding, k, tolerance = 1e-10) {
  score_embedding <- as.matrix(score_embedding)
  if (nrow(score_embedding) < k) {
    stop("At least k projected rows are required for vertex hunting.")
  }

  residual <- score_embedding
  anchors <- integer(k)
  selected <- rep(FALSE, nrow(score_embedding))

  for (anchor_index in seq_len(k)) {
    row_norm_squared <- rowSums(residual^2)
    row_norm_squared[selected] <- -Inf
    selected_row <- which.max(row_norm_squared)

    if (!is.finite(row_norm_squared[selected_row]) ||
      row_norm_squared[selected_row] <= tolerance^2) {
      stop("SPA could not find k linearly independent pure-profile directions.")
    }

    anchors[anchor_index] <- selected_row
    selected[selected_row] <- TRUE
    direction <- residual[selected_row, , drop = TRUE]
    direction <- direction / sqrt(sum(direction^2))
    residual <- residual - tcrossprod(as.numeric(residual %*% direction), direction)
  }

  anchors
}

# Normalize singular-vector rows by their first coordinate and use successive
# orthogonal projections to identify K vertex rows. Rows with a nearly zero
# first coordinate are excluded and returned indices refer to the original U.
SCORE <- function(U, K = NULL) {
  if (is.null(K)) {
    K <- ncol(U)
  }
  P <- NA
  # Exclude rows whose SCORE denominator is numerically zero.
  if (any(U[, 1] <= 1e-7)) {
    P <- which(U[, 1] <= 1e-7)
    U0 <- U[-P, ]
    Us <- U0 / U0[, 1]
  } else {
    Us <- U / U[, 1]
  }
  if (!any(is.na(P))) {
    idx_new <- seq_len(nrow(U))[-P]
  }

  identity <- diag(ncol(U))
  selected <- integer()
  residual <- Us
  for (k in seq_len(K)) {
    row_norm <- apply(residual, 1L, norm, "2")
    selected <- c(selected, which.max(row_norm))
    direction <- residual[selected[k], ] /
      norm(residual[selected[k], ], "2")
    direction <- data.matrix(direction)
    residual <- residual %*% (identity - direction %*% t(direction))
  }

  if (!any(is.na(P))) {
    selected <- idx_new[selected]
  }
  selected
}

# Test whether a profile row x exactly matches the reference pattern x0.
# Bernoulli and Poisson routines use this to locate specific latent profiles.
find_struc <- function(x, x0) {
  all(x == x0)
}

# Compute the Moore--Penrose right inverse of a full-row-rank anchor matrix.
anchor_right_inverse <- function(x, tolerance = sqrt(.Machine$double.eps)) {
  x <- as.matrix(x)
  if (qr(x, tol = tolerance)$rank < nrow(x)) {
    stop("The selected anchor embedding does not have full row rank.")
  }

  # Moore-Penrose right inverse for a full-row-rank rectangular matrix.  QR and
  # a small linear solve are used here so the fit still has only one spectral
  # decomposition of the response matrix.
  t(x) %*% solve(tcrossprod(x))
}

# Find the permutation that matches estimated columns to truth by minimizing
# total columnwise mean absolute error with the Hungarian algorithm.
hungarian_column_permutation <- function(estimate, truth) {
  estimate <- as.matrix(estimate)
  truth <- as.matrix(truth)

  if (!identical(dim(estimate), dim(truth))) {
    stop("estimate and truth must have identical dimensions.")
  }
  if (ncol(truth) < 1L || any(!is.finite(estimate)) || any(!is.finite(truth))) {
    stop("estimate and truth must be nonempty finite matrices.")
  }
  if (!requireNamespace("clue", quietly = TRUE)) {
    stop("Package 'clue' is required for Hungarian column matching.")
  }

  # Rows index truth columns and columns index estimated columns. The explicit
  # loops preserve the arithmetic and tie resolution used by the simulations.
  cost <- matrix(NA_real_, nrow = ncol(truth), ncol = ncol(estimate))
  for (truth_column in seq_len(ncol(truth))) {
    for (estimate_column in seq_len(ncol(estimate))) {
      cost[truth_column, estimate_column] <- mean(abs(
        truth[, truth_column] - estimate[, estimate_column]
      ))
    }
  }

  as.integer(clue::solve_LSAP(cost, maximum = FALSE))
}

# Apply Hungarian column matching and return both the reordered estimate and
# the permutation used to reorder it.
align_columns_hungarian <- function(estimate, truth) {
  permutation <- hungarian_column_permutation(estimate, truth)
  list(
    aligned = estimate[, permutation, drop = FALSE],
    permutation = permutation
  )
}

# Project vector y onto the nonnegative simplex whose entries sum to a.
.proj <- function(y, a = 1) {
  active <- y
  rho <- (sum(y) - a) / length(y)
  previous_length <- length(active)
  repeat {
    active <- active[active > rho]
    active_length <- length(active)
    rho <- (sum(active) - a) / active_length
    if (active_length == previous_length) {
      break
    }
    previous_length <- active_length
  }
  pmax(y - rho, 0)
}
