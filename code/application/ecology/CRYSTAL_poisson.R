# Reported application method. Baseline: code/CRYSTAL_poisson.R
# Only the reported application paths and required helpers are retained.
source("code/utils.R")

.ecology_A_est0 <- function(U, idx_zero, thres = .5, K = NULL) {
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
.ecology_Theta_var <- function(U_est, Sigma, V_est, S) {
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
.ecology_Theta_est_sparse <- function(R, U, Sigma, V, A, S) {
  N <- nrow(U)
  J <- nrow(V)
  K <- ncol(U)
  max_NJ <- max(N, J)
  min_NJ <- min(N, J)
  Theta <- t(MASS::ginv(A) %*% R)
  var_theta <- .ecology_Theta_var(U, Sigma, V, S)
  if (any(var_theta < 0)) {
    var_theta[var_theta < 0] <- 0
  }
  thres <- 2 * sqrt(var_theta) * (sqrt(log(max(N, J))))
  Theta[Theta < thres] <- 0
  return(Theta)
}
CRYSTAL_ecology <- function(R, K, thres = 0.5) {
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
  res_A <- .ecology_A_est0(svd1.R$u, idx_zero, thres)
  A <- res_A$A
  S <- res_A$S
  Theta <- .ecology_Theta_est_sparse(R, svd1.R$u, svd1.R$d, svd1.R$v, A, S)
  Q <- Theta > 0
  return(list(A = A, Q = Q, Theta = Theta, S = S))
}
