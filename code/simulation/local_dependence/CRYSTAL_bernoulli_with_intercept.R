# Complete study-specific method. Baseline: code/CRYSTAL_bernoulli.R
# Unchanged definitions are included; only shared mathematical utils are imported.
source("code/utils.R")


.local_dependence_var_U1 <- function(R_hat, V_est, Lambda_est, idx_min) {
  Lambda_inv <- diag(1 / Lambda_est)
  Cov_E <- R_hat[idx_min, ] * (1 - R_hat[idx_min, ])
  V_Lam <- V_est %*% Lambda_inv
  Sigma <- t(V_Lam) %*% diag(Cov_E) %*% V_Lam

  Sigma[1]
}
.local_dependence_var_A <- function(U_est, Sigma, V_est, S) {
  K <- ncol(U_est)
  N <- nrow(U_est)
  J <- nrow(V_est)

  R_hat <- U_est %*% diag(Sigma) %*% t(V_est)

  R_hat_S <- R_hat[S, ]

  Cov_diag_full <- R_hat_S * (1 - R_hat_S)
  V_Sigma <- V_est %*% diag(1 / Sigma)

  res_mat <- apply(Cov_diag_full, 1, function(cov_row) {
    solve(t(V_Sigma) %*% diag(cov_row) %*% (V_Sigma))
  })

  Sigma_inv <- array(res_mat, dim = c(K, K, K))


  Sigma_inv
}
.local_dependence_A_est0 <- function(U, idx_zero, thres = .5, K = NULL) {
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
.local_dependence_Theta_var <- function(U_est, Sigma, V_est, S) {
  K <- ncol(U_est)
  N <- nrow(U_est)
  J <- nrow(V_est)

  R_hat <- U_est %*% diag(Sigma) %*% t(V_est)

  R_hat_S <- R_hat[S, ]
  U_S <- U_est[S, ]

  Cov_diag1 <- R_hat_S * (1 - R_hat_S)
  V_row_all <- V_est %*% t(V_est)
  V_row_all2 <- V_row_all^2
  cov_diag1_KJ <- Cov_diag1 %*% V_row_all2

  U_row_com <- U_est %*% t(U_S)
  U_row_com2 <- U_row_com^2
  Cov_all <- R_hat * (1 - R_hat)
  cov_diag2_KJ <- t(U_row_com2) %*% Cov_all

  Var_mat <- t(cov_diag1_KJ + cov_diag2_KJ)

  Var_mat
}
.local_dependence_Theta_est_sparse <- function(R, U, Sigma, V, A, S, Theta = NULL) {
  N <- nrow(U)
  J <- nrow(V)
  K <- ncol(U)

  max_NJ <- max(N, J)
  min_NJ <- min(N, J)

  if (is.null(Theta)) {
    Theta <- t(MASS::ginv(A) %*% R)
  }
  var_theta <- .local_dependence_Theta_var(U, Sigma, V, S)
  if (any(var_theta < 0)) {
    var_theta[var_theta < 0] <- 0
  }
  thres <- sqrt(var_theta) * sqrt(log(max(N, J)))

  Theta[Theta < thres] <- 0
  return(Theta)
}
.local_dependence_Theta_est <- function(R, A) {
  A_inv <- MASS::ginv(A)
  Theta <- t(A_inv %*% R)
  return(Theta)
}
# sparse=TRUE estimates Q using thresholded loadings; FALSE fits dense loadings.
CRYSTAL_local_dependence <- function(R, K, thres = 0.5, sparse = FALSE) {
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
  res_A <- .local_dependence_A_est0(svd1.R$u, idx_zero, thres)
  A <- res_A$A
  S <- res_A$S
  if (sparse) {
    Theta <- .local_dependence_Theta_est_sparse(R, svd1.R$u, svd1.R$d, svd1.R$v, A, S)
    Q <- Theta > 0
    return(list(A = A, Q = Q, Theta = Theta, S = S))
  } else {
    Theta <- .local_dependence_Theta_est(R, A)
    return(list(A = A, Theta = Theta, S = S))
  }
}
# sparse=TRUE estimates Q using thresholded loadings; FALSE fits dense loadings.
CRYSTAL_local_dependence_int <- function(R, K, thres = 0.5, zero_cutoff_constant = 2, sparse = FALSE) {
  N <- nrow(R)
  J <- ncol(R)
  if (sparse) {
    if (length(zero_cutoff_constant) != 1L || !is.finite(zero_cutoff_constant) || zero_cutoff_constant <=
      0) {
      stop("zero_cutoff_constant must be one positive finite number.")
    }
    parameter_svd <- RSpectra::svds(R, K + 1L)
    if ((parameter_svd$d[K] - parameter_svd$d[K + 1L]) <= parameter_svd$d[K] / 2) {
      K0 <- K + 1
    } else {
      K0 <- K
    }
    svd1.R <- if (K0 == K + 1L) parameter_svd else RSpectra::svds(R, K0)
    if (all(svd1.R$u[, 1] <= 1e-14)) {
      svd1.R$u <- -svd1.R$u
      svd1.R$v <- -svd1.R$v
    }
    R_hat <- svd1.R$u %*% diag(svd1.R$d) %*% t(svd1.R$v)
    idx_min <- which.min(svd1.R$u[, 1])
    var_est <- .local_dependence_var_U1(R_hat, svd1.R$v, svd1.R$d, idx_min)
    idx_zero <- svd1.R$u[, 1] <= (svd1.R$u[idx_min, 1] + zero_cutoff_constant * sqrt(var_est) * sqrt(log(max(
      N,
      J
    ))))
    if (!any(idx_zero)) {
      stop("The estimated zero-profile set is empty.")
    }
    d_for_membership <- colMeans(R_hat[idx_zero, , drop = FALSE])
    R_centered <- sweep(R_hat, MARGIN = 2L, STATS = d_for_membership, FUN = "-")
    R_centered[R_centered < 0] <- 0
    svd2.R <- RSpectra::svds(R_centered, K)
    if (all(svd2.R$u[, 1] <= 1e-14)) {
      svd2.R$u <- -svd2.R$u
      svd2.R$v <- -svd2.R$v
    }
    res_A <- .local_dependence_A_est0(svd2.R$u, idx_zero, thres, K)
    A <- res_A$A
    S <- res_A$S
    Theta_d_est <- .local_dependence_Theta_est(R, cbind(1, A))
    d <- Theta_d_est[, 1L]
    Theta <- .local_dependence_Theta_est_sparse(
      R, parameter_svd$u[, seq_len(K), drop = FALSE],
      parameter_svd$d[seq_len(K)], parameter_svd$v[, seq_len(K), drop = FALSE],
      A, S, Theta = Theta_d_est[, -1L, drop = FALSE]
    )
    Q <- matrix(as.numeric(Theta > 0), ncol = K)
    return(list(d = d, A = A, Q = Q, Theta = Theta, S = S, idx_zero = idx_zero, K0 = K0))
  } else {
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
    var_est <- .local_dependence_var_U1(R_hat, svd1.R$v, svd1.R$d, idx_min)
    idx_zero <- svd1.R$u[, 1] <= (svd1.R$u[idx_min, 1] + 2 * sqrt(var_est) * log(max(N, J)))
    U_new <- sweep(svd1.R$u, 2L, colMeans(svd1.R$u[idx_zero, , drop = FALSE]), "-")
    res_A <- .local_dependence_A_est0(U_new, idx_zero, thres, K)
    A <- res_A$A
    S <- res_A$S
    A_extend <- cbind(rep(1, N), A)
    Theta_d_est <- .local_dependence_Theta_est(R, A_extend)
    d <- Theta_d_est[, 1]
    Theta <- Theta_d_est[, -1]
    return(list(d = d, A = A, Theta = Theta))
  }
}
p_Theta_stat_local_dependence <- function(row_test, Theta_est, U_est, d_est, V_est,
                                          S, sub) {
  K <- ncol(U_est)
  N <- nrow(U_est)
  J <- nrow(V_est)

  Cov_S_inv <- .local_dependence_var_A(U_est, d_est, V_est, S)

  .proj.sdp <- function(X, eps = 1e-3) {
    X <- as.matrix(X)
    X <- (X + t(X)) / 2

    evd_X <- eigen(X, symmetric = TRUE)
    d <- evd_X$values
    d <- pmax(d, eps)
    X <- evd_X$vectors %*% diag(d) %*% t(evd_X$vectors)

    (X + t(X)) / 2
  }

  calc_U_SCORE <- function(k) {
    Cov_S_k_inv <- as.matrix(Cov_S_inv[, , k])
    Cov_S_k_inv <- .proj.sdp(Cov_S_k_inv)
    dist_m <- mahalanobis(U_est, U_est[S[k], ], Cov_S_k_inv, inverted = T)
    idx_k <- (abs(dist_m) <= 50 * sqrt(log(max(N, J))))
    if (sum(idx_k) == 1) {
      U_est[idx_k, ]
    } else {
      colMeans(U_est[idx_k, ])
    }
  }

  U_S <- t(sapply(1:K, calc_U_SCORE))

  R_hat <- U_est %*% diag(d_est) %*% t(V_est)

  Cov_diag2 <- R_hat[, row_test] * (1 - R_hat[, row_test])
  Cov2 <- diag(Cov_diag2)
  U_row_com <- U_est %*% t(U_S)
  Cov_2 <- t(U_row_com) %*% Cov2 %*% U_row_com

  Cov <- Cov_2
  Cov_sub <- Cov[sub, sub]

  diff_vec <- Theta_est[row_test, sub]
  T_s <- t(diff_vec) %*% MASS::ginv(Cov_sub) %*% (diff_vec)

  pchisq(T_s, df = length(sub), lower.tail = F)
}
p_Theta_stat0_local_dependence <- function(row_test, R, U_est, d_est, V_est,
                                           A_10, sub) {
  K <- ncol(U_est)
  N <- nrow(U_est)
  J <- nrow(V_est)

  R_hat <- U_est %*% diag(d_est) %*% t(V_est)

  ## Choose S rows
  ## find out the set of S
  R_hat_S <- matrix(0, K, J)
  U_S <- matrix(0, K, K)
  for (kk in 1:K) {
    vec_k <- rep(0, K)
    vec_k[kk] <- 1
    set_k <- which(apply(A_10, 1, find_struc, vec_k))
    if (length(set_k) == 1) {
      R_hat_S[kk, ] <- R_hat[set_k, ]
      U_S[kk, ] <- U_est[set_k, ]
    } else {
      R_hat_S[kk, ] <- colMeans(R_hat[set_k, ])
      U_S[kk, ] <- colMeans(U_est[set_k, ])
    }
  }

  Theta_est <- t(MASS::ginv(A_10) %*% R)

  Cov_diag2 <- R_hat[, row_test] * (1 - R_hat[, row_test])
  Cov2 <- diag(Cov_diag2)
  U_row_com <- U_est %*% t(U_S)
  Cov_2 <- t(U_row_com) %*% Cov2 %*% U_row_com

  Cov <- Cov_2
  Cov_sub <- Cov[sub, sub]

  diff_vec <- Theta_est[row_test, sub]
  T_s <- t(diff_vec) %*% MASS::ginv(Cov_sub) %*% (diff_vec)

  pchisq(T_s, df = length(sub), lower.tail = F)
}
