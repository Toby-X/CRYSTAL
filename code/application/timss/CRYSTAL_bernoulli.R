# Reported application method. Baseline: code/CRYSTAL_bernoulli.R
# Only the reported application paths and required helpers are retained.
source("code/utils.R")

.timss_var_U1 <- function(R_hat, V_est, Lambda_est, idx_min) {
  Lambda_inv <- diag(1 / Lambda_est)
  Cov_E <- R_hat[idx_min, ] * (1 - R_hat[idx_min, ])
  V_Lam <- V_est %*% Lambda_inv
  Sigma <- t(V_Lam) %*% diag(Cov_E) %*% V_Lam

  Sigma[1]
}
.timss_A_est0 <- function(U, idx_zero, thres = 0.5, K = NULL) {
  N <- nrow(U)
  if (is.null(K)) {
    K <- ncol(U)
  }
  Us <- U[!idx_zero, ]
  idx_new <- (1:N)[!idx_zero]
  S <- SCORE(Us, K)
  S <- sort(S)
  A <- matrix(rep(0, N * K), nrow = N)
  Us_SCORE <- Us / (Us[, 1] + 1e-07)
  Pi <- Us_SCORE %*% MASS::ginv(Us_SCORE[S, ])
  Pi <- t(apply(Pi, 1, .proj))
  A_mixed <- diag(Us[, 1]) %*% Pi %*% diag(Us[S, 1]^(-1))
  A[!idx_zero, ] <- as.numeric(A_mixed > thres)
  S <- idx_new[S]
  list(A = A, S = S)
}
.timss_Theta_est <- function(R, A) {
  A_inv <- MASS::ginv(A)
  Theta <- t(A_inv %*% R)
  return(Theta)
}

# Estimate each item-loading row using only the coefficients permitted by the
# corresponding known-Q row. This is the original helper from CRYSTAL_Q.R.
.timss_Theta_est_Q <- function(R, A, Q) {
  results_matrix <- sapply(seq_len(ncol(R)), function(j) {
    theta_row <- numeric(ncol(A))
    q_pattern <- Q[j, ] == 1
    if (any(q_pattern)) {
      A_sub <- A[, q_pattern, drop = FALSE]
      theta_row[q_pattern] <- MASS::ginv(A_sub) %*% R[, j]
    }
    return(theta_row)
  })

  return(t(results_matrix))
}

CRYSTAL_timss_int <- function(R, K, thres = 0.5) {
  N <- nrow(R)
  J <- ncol(R)
  svd1.R <- RSpectra::svds(R, K + 1)
  if ((svd1.R$d[K] - svd1.R$d[K + 1]) <= svd1.R$d[K] / 2) {
    K0 <- K + 1
  } else {
    K0 <- K
  }
  svd1.R <- RSpectra::svds(R, K0)
  if (all(svd1.R$u[, 1] <= 1e-14)) {
    svd1.R$u <- -svd1.R$u
    svd1.R$v <- -svd1.R$v
  }
  R_hat <- svd1.R$u %*% diag(svd1.R$d) %*% t(svd1.R$v)
  idx_min <- which.min(svd1.R$u[, 1])
  var_est <- .timss_var_U1(R_hat, svd1.R$v, svd1.R$d, idx_min)
  idx_zero <- svd1.R$u[, 1] <= (svd1.R$u[idx_min, 1] + 2 * sqrt(var_est) * log(max(N, J)))
  U_new <- sweep(svd1.R$u, 2L, colMeans(svd1.R$u[idx_zero, , drop = FALSE]), "-")
  res_A <- .timss_A_est0(U_new, idx_zero, thres, K)
  A <- res_A$A
  S <- res_A$S
  A_extend <- cbind(rep(1, N), A)
  Theta_d_est <- .timss_Theta_est(R, A_extend)
  d <- Theta_d_est[, 1]
  Theta <- Theta_d_est[, -1]
  return(list(d = d, A = A, Theta = Theta))
}
CRYSTAL_timss_int_Q <- function(R, K, Q, thres = 0.5) {
  N <- nrow(R)
  J <- ncol(R)
  svd1.R <- RSpectra::svds(R, K + 1)
  if ((svd1.R$d[K] - svd1.R$d[K + 1]) <= svd1.R$d[K] / 2) {
    K0 <- K + 1
  } else {
    K0 <- K
  }
  svd1.R <- RSpectra::svds(R, K0)
  if (all(svd1.R$u[, 1] <= 1e-14)) {
    svd1.R$u <- -svd1.R$u
    svd1.R$v <- -svd1.R$v
  }
  R_hat <- svd1.R$u %*% diag(svd1.R$d) %*% t(svd1.R$v)
  idx_min <- which.min(svd1.R$u[, 1])
  var_est <- .timss_var_U1(R_hat, svd1.R$v, svd1.R$d, idx_min)
  idx_zero <- svd1.R$u[, 1] <= (svd1.R$u[idx_min, 1] + 2 * sqrt(var_est) * log(max(N, J)))
  U_new <- sweep(svd1.R$u, 2L, colMeans(svd1.R$u[idx_zero, , drop = FALSE]), "-")
  res_A <- .timss_A_est0(U_new, idx_zero, thres, K)
  A <- res_A$A
  S <- res_A$S
  A_extend <- cbind(rep(1, N), A)
  Q_extend <- cbind(rep(1, J), Q)
  Theta_extend <- .timss_Theta_est_Q(R, A_extend, Q_extend)
  d <- Theta_extend[, 1]
  Theta <- Theta_extend[, -1]
  return(list(d = d, A = A, Q = Q, Theta = Theta))
}
