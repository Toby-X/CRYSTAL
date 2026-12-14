# Small numeric helpers used across the CRYSTAL estimators.
l2_norm <- function(x) {
  sqrt(sum(x^2))
}

safe_solve <- function(x) {
  x <- as.matrix(x)
  if (qr(x)$rank < ncol(x)) {
    return(MASS::ginv(x))
  }
  solve(x)
}

safe_linear_solve <- function(lhs, rhs) {
  lhs <- as.matrix(lhs)
  rhs <- as.matrix(rhs)
  if (qr(lhs)$rank < ncol(lhs)) {
    return(MASS::ginv(lhs) %*% rhs)
  }
  solve(lhs, rhs)
}

project_to_psd <- function(x, eps = 1e-3) {
  x <- as.matrix(x)
  x <- (x + t(x)) / 2

  eigen_fit <- eigen(x, symmetric = TRUE)
  eigenvalues <- pmax(eigen_fit$values, eps)
  projected <- eigen_fit$vectors %*% diag(eigenvalues) %*% t(eigen_fit$vectors)

  (projected + t(projected)) / 2
}

project_to_simplex <- function(y, total = 1) {
  y <- as.numeric(y)
  active_coordinates <- y
  offset <- (sum(y) - total) / length(y)
  previous_length <- length(active_coordinates)

  repeat {
    active_coordinates <- active_coordinates[active_coordinates > offset]
    current_length <- length(active_coordinates)

    if (current_length == 0) {
      break
    }

    offset <- (sum(active_coordinates) - total) / current_length
    if (current_length == previous_length) {
      break
    }

    previous_length <- current_length
  }

  pmax(y - offset, 0)
}

fix_svd_sign <- function(svd_fit, tol = 1e-14) {
  if (all(svd_fit$u[, 1] <= tol)) {
    svd_fit$u <- -svd_fit$u
    svd_fit$v <- -svd_fit$v
  }
  svd_fit
}

estimate_zero_rows <- function(left_singular_vectors, singular_values, n_rows, n_cols, zero_row_scale = 0.25) {
  smallest_signal <- singular_values[length(singular_values)]
  if (smallest_signal <= 0) {
    stop("The smallest singular value must be positive.")
  }

  rate <- 1 / sqrt(n_rows * n_cols)
  anchor_threshold <- zero_row_scale * smallest_signal^(-2)
  left_singular_vectors[, 1] <= -anchor_threshold * stats::qnorm(rate)
}

score_anchors <- function(U, k = ncol(U), prune_tolerance = 1e-7) {
  if (k > ncol(U)) {
    stop("k cannot exceed the number of columns in U.")
  }

  pruned_rows <- which(U[, 1] <= prune_tolerance)
  active_rows <- seq_len(nrow(U))

  if (length(pruned_rows) == 0) {
    scaled_u <- U / U[, 1]
  } else if (length(pruned_rows) < nrow(U)) {
    active_rows <- active_rows[-pruned_rows]
    active_u <- U[-pruned_rows, , drop = FALSE]
    scaled_u <- active_u / active_u[, 1]
  } else {
    stop("All rows were pruned before SCORE anchor selection.")
  }

  identity_k <- diag(ncol(U))
  anchor_positions <- integer(k)
  residual <- scaled_u

  for (anchor_index in seq_len(k)) {
    row_norms <- apply(residual, 1, l2_norm)
    anchor_positions[anchor_index] <- which.max(row_norms)

    basis_vector <- residual[anchor_positions[anchor_index], , drop = TRUE]
    basis_vector <- basis_vector / l2_norm(basis_vector)
    residual <- residual %*% (identity_k - basis_vector %*% t(basis_vector))
  }

  active_rows[anchor_positions]
}

match_latent_columns <- function(estimate, truth) {
  estimate <- as.matrix(estimate)
  truth <- as.matrix(truth)

  loss_matrix <- t(apply(truth, 2, function(column) {
    colMeans(abs(column - estimate))
  }))

  clue::solve_LSAP(loss_matrix)
}

source_crystal_modules <- function(project_root) {
  module_files <- c(
    "crystal_binary.R",
    "crystal_q_known.R",
    "crystal_binary_intercept.R",
    "crystal_poisson.R",
    "legacy_wrappers.R"
  )

  for (file_name in module_files) {
    source(file.path(project_root, "code", "legacy", file_name), chdir = FALSE)
  }

  invisible(module_files)
}
