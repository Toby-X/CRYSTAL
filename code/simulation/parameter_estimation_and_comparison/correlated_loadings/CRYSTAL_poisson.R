# Complete study-specific method. Baseline: code/CRYSTAL_poisson.R
# Unchanged definitions are included; only shared mathematical utils are imported.
source("code/utils.R")


.correlated_var_U1 <- function(R_hat, V_est, Lambda_est, idx_min) {
  Lambda_inv <- diag(1 / Lambda_est)
  Cov_E <- R_hat[idx_min, ]
  V_Lam <- V_est %*% Lambda_inv
  Sigma <- t(V_Lam) %*% diag(Cov_E) %*% V_Lam

  Sigma[1]
}
.correlated_var_A <- function(U_est, Sigma, V_est, S) {
  K <- ncol(U_est)
  N <- nrow(U_est)
  J <- nrow(V_est)

  R_hat <- U_est %*% diag(Sigma) %*% t(V_est)

  R_hat_S <- R_hat[S, ]

  Cov_diag_full <- R_hat_S
  V_Sigma <- V_est %*% diag(1 / Sigma)

  res_mat <- apply(Cov_diag_full, 1, function(cov_row) {
    solve(t(V_Sigma) %*% diag(cov_row) %*% (V_Sigma))
  })

  Sigma_inv <- array(res_mat, dim = c(K, K, K))


  Sigma_inv
}
.correlated_A_est0 <- function(U, idx_zero, thres = .5, K = NULL) {
  N <- nrow(U)
  if (is.null(K)) {
    K <- ncol(U)
  }

  Us <- U[!idx_zero, ]
  idx_new <- (1:N)[!idx_zero]
  S <- SCORE(Us, K)
  S <- sort(S)
  A <- matrix(rep(0, N * K), nrow = N)
  A_mixed <- Us %*% MASS::ginv(Us[S, ])
  A[!idx_zero, ] <- as.numeric(A_mixed > thres)
  S <- idx_new[S]
  list(A = A, S = S)
}
.correlated_Theta_var <- function(U_est, Sigma, V_est, S) {
  K <- ncol(U_est)
  N <- nrow(U_est)
  J <- nrow(V_est)

  R_hat <- U_est %*% diag(Sigma) %*% t(V_est)

  R_hat_S <- R_hat[S, ]
  U_S <- U_est[S, ]

  Cov_diag1 <- R_hat_S
  V_row_all <- V_est %*% t(V_est)
  V_row_all2 <- V_row_all^2
  cov_diag1_KJ <- Cov_diag1 %*% V_row_all2

  U_row_com <- U_est %*% t(U_S)
  U_row_com2 <- U_row_com^2
  Cov_all <- R_hat
  cov_diag2_KJ <- t(U_row_com2) %*% Cov_all

  Var_mat <- t(cov_diag1_KJ + cov_diag2_KJ)

  Var_mat
}
.correlated_Theta_est_sparse <- function(R, U, Sigma, V, A, S) {
  N <- nrow(U)
  J <- nrow(V)
  K <- ncol(U)

  max_NJ <- max(N, J)
  min_NJ <- min(N, J)

  Theta <- t(MASS::ginv(A) %*% R)
  var_theta <- .correlated_Theta_var(U, Sigma, V, S)
  if (any(var_theta < 0)) {
    var_theta[var_theta < 0] <- 0
  }
  thres <- 2.5 * sqrt(var_theta) * (sqrt(log(max(N, J))))

  Theta[Theta < thres] <- 0
  return(Theta)
}
.correlated_Theta_est <- function(R, A) {
  A_inv <- MASS::ginv(A)
  Theta <- t(A_inv %*% R)
  return(Theta)
}
# sparse=TRUE estimates Q using thresholded loadings; FALSE fits dense loadings.
CRYSTAL_correlated <- function(R, K, thres = 0.5, sparse = FALSE) {
  N <- nrow(R)
  J <- ncol(R)
  svd1.R <- RSpectra::svds(R, K)
  if (all(svd1.R$u[, 1] <= 1e-14)) {
    svd1.R$u <- -svd1.R$u
    svd1.R$v <- -svd1.R$v
  }
  rate <- 1 / sqrt(N * J)
  thres.A <- 1 / 4 * svd1.R$d[K]^(-2)
  idx_zero <- svd1.R$u[, 1] <= -thres.A * qnorm(rate)
  res_A <- .correlated_A_est0(svd1.R$u, idx_zero, thres)
  A <- res_A$A
  S <- res_A$S
  if (sparse) {
    Theta <- .correlated_Theta_est_sparse(R, svd1.R$u, svd1.R$d, svd1.R$v, A, S)
    Q <- Theta > 0
    return(list(A = A, Q = Q, Theta = Theta, S = S))
  } else {
    Theta <- .correlated_Theta_est(R, A)
    return(list(A = A, Theta = Theta, S = S))
  }
}
p_Theta_stat_correlated <- function(row_test, R, U_est, d_est, V_est,
                                    A_10, sub) {
  K <- ncol(U_est)
  N <- nrow(U_est)
  J <- nrow(V_est)

  R_hat <- U_est %*% diag(d_est) %*% t(V_est)

  ## Choose S rows
  ## find out the set of S
  one_1 <- rep(0, K)
  one_1[1] <- 1
  set_one1 <- which(apply(A_10, 1, find_struc, one_1))
  two_1 <- rep(0, K)
  two_1[2] <- 1
  set_two1 <- which(apply(A_10, 1, find_struc, two_1))
  three_1 <- rep(0, K)
  three_1[3] <- 1
  set_three1 <- which(apply(A_10, 1, find_struc, three_1))

  R_hat_S <- matrix(0, K, J)
  R_hat_S[1, ] <- colMeans(R_hat[set_one1, ])
  R_hat_S[2, ] <- colMeans(R_hat[set_two1, ])
  R_hat_S[3, ] <- colMeans(R_hat[set_three1, ])

  U_S <- matrix(0, K, K)
  U_S[1, ] <- colMeans(U_est[set_one1, ])
  U_S[2, ] <- colMeans(U_est[set_two1, ])
  U_S[3, ] <- colMeans(U_est[set_three1, ])

  Theta_est <- t(MASS::ginv(A_10) %*% R)

  Cov_diag2 <- R_hat[, row_test]
  Cov2 <- diag(Cov_diag2)
  U_row_com <- U_est %*% t(U_S)
  Cov_2 <- t(U_row_com) %*% Cov2 %*% U_row_com

  Cov <- Cov_2
  Cov_sub <- Cov[sub, sub]

  diff_vec <- Theta_est[row_test, sub]
  T_s <- t(diff_vec) %*% MASS::ginv(Cov_sub) %*% (diff_vec)

  pchisq(T_s, df = length(sub), lower.tail = F)
}
# sparse=TRUE estimates Q using thresholded loadings; FALSE fits dense loadings.
CRYSTAL_correlated_int <- function(R, K, thres = 0.5, sparse = FALSE) {
  if (sparse) {
    N <- nrow(R)
    J <- ncol(R)
    svd1.R <- RSpectra::svds(R, K + 1)
    if (all(svd1.R$u[, 1] <= 1e-14)) {
      svd1.R$u <- -svd1.R$u
      svd1.R$v <- -svd1.R$v
    }
    R_hat <- svd1.R$u %*% diag(svd1.R$d) %*% t(svd1.R$v)
    idx_min <- which.min(svd1.R$u[, 1])
    var_est <- .correlated_var_U1(R_hat, svd1.R$v, svd1.R$d, idx_min)
    idx_zero <- svd1.R$u[, 1] <= (svd1.R$u[idx_min, 1] + 1 * sqrt(var_est) * log(max(N, J)))
    d <- colMeans(R_hat[idx_zero, ])
    U_new <- t(t(svd1.R$u[, 1:K]) - colMeans(svd1.R$u[idx_zero, 1:K]))
    res_A <- .correlated_A_est0(U_new, idx_zero, thres, K)
    A <- res_A$A
    S <- res_A$S
    Theta <- .correlated_Theta_est_sparse(R, U_new, svd1.R$d[1:K], svd1.R$v[, 1:K], A, S)
    Q <- matrix(as.numeric(Theta > 0), ncol = K)
    return(list(d = d, A = A, Q = Q, Theta = Theta))
  } else {
    N <- nrow(R)
    initial_svd <- RSpectra::svds(R, K + 1L)
    relative_gap <- (initial_svd$d[K] - initial_svd$d[K + 1L]) / initial_svd$d[K]
    retained_rank <- if (relative_gap <= 0.5) {
      K + 1L
    } else {
      K
    }
    fitted_svd <- if (retained_rank == K + 1L) {
      initial_svd
    } else {
      RSpectra::svds(R, retained_rank)
    }
    if (all(fitted_svd$u[, 1L] <= 1e-14)) {
      fitted_svd$u <- -fitted_svd$u
      fitted_svd$v <- -fitted_svd$v
    }
    R_hat <- fitted_svd$u %*% diag(fitted_svd$d, nrow = retained_rank) %*% t(fitted_svd$v)
    minimum_index <- which.min(fitted_svd$u[, 1L])
    first_vector_variance <- .correlated_var_U1(R_hat, fitted_svd$v, fitted_svd$d, minimum_index)
    if (!is.finite(first_vector_variance) || first_vector_variance < 0) {
      stop("The estimated first-singular-vector variance is invalid.")
    }
    zero_profile <- fitted_svd$u[, 1L] <= fitted_svd$u[minimum_index, 1L] + 2 * sqrt(first_vector_variance) *
      log(max(nrow(R), ncol(R)))
    if (!any(zero_profile)) {
      stop("No zero profiles were selected in the with-intercept fit.")
    }
    if (sum(!zero_profile) < K) {
      stop("Too few nonzero profiles remain to estimate K latent features.")
    }
    zero_center <- colMeans(fitted_svd$u[zero_profile, , drop = FALSE])
    centered_u <- sweep(fitted_svd$u, 2L, zero_center, FUN = "-")
    A_result <- .correlated_A_est0(centered_u, idx_zero = zero_profile, thres = thres, K = K)
    A <- A_result$A
    augmented_A <- cbind(1, A)
    coefficient_estimate <- .correlated_Theta_est(R, augmented_A)
    list(
      d = coefficient_estimate[, 1L], A = A, Theta = coefficient_estimate[, -1L, drop = FALSE],
      zero_profile = zero_profile, retained_rank = retained_rank, relative_gap = relative_gap,
      S = A_result$S
    )
  }
}
