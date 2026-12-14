#!/usr/bin/env Rscript

# ============================================================================
# 1. USER SETTINGS: edit these controls before running
# ============================================================================

# One worker per independent replication. Keep numerical-library threads at one.
# Edit USE_MULTICORE and N_CORES below to control parallel execution.
# Run with Rscript. Sourcing this file loads its support functions only.
if (sys.nframe() == 0L) {
  USE_MULTICORE <- FALSE
  N_CORES <- 4L
  OUTPUT_DIRECTORY <- "output/simulation/Inference"

  # ============================================================================
  # 2. SETUP: use the working directory and apply the core settings
  # ============================================================================

  # Run from the reproducibility_materials directory.
  PROJECT_ROOT <- getwd()
  # -- Execution settings: apply the controls at the top of this script. --

  N_WORKERS <- if (isTRUE(USE_MULTICORE)) as.integer(N_CORES) else 1L

  # foreach uses local socket workers on every operating system.
  required_packages <- c("foreach", "doSNOW", "MASS", "RSpectra", "clue")
  missing_packages <- required_packages[
    !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
  ]
  if (length(missing_packages)) {
    stop("Missing required R packages: ", paste(missing_packages, collapse = ", "))
  }
  suppressPackageStartupMessages(library(foreach))
  simulation_cluster <- NULL
  if (USE_MULTICORE) {
    simulation_cluster <- parallel::makePSOCKcluster(N_WORKERS)
    invisible(parallel::clusterCall(simulation_cluster, function(project_root, library_paths) {
      setwd(project_root)
      .libPaths(library_paths)
      Sys.setenv(
        OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1,
        MKL_NUM_THREADS = 1, VECLIB_MAXIMUM_THREADS = 1
      )
      NULL
    }, PROJECT_ROOT, .libPaths()))
    doSNOW::registerDoSNOW(simulation_cluster)
  } else {
    foreach::registerDoSEQ()
  }


  Sys.setenv(OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1, MKL_NUM_THREADS = 1, VECLIB_MAXIMUM_THREADS = 1)
  {
    dir.create(OUTPUT_DIRECTORY, recursive = TRUE, showWarnings = FALSE)
  }
}
source("code/utils.R")

# ============================================================================
# 3. DATA GENERATION
# ============================================================================

# ============================================================================
# 8. EXECUTION: generate data, fit methods, evaluate and save
# ============================================================================
if (sys.nframe() == 0L) {
  source("code/CRYSTAL_bernoulli.R")

  library(doSNOW)

  # DATA GENERATION: A_gen
  A_gen <- function(N, K, p = NULL) {
    I1 <- diag(1, K, K)
    I2 <- matrix(rep(I1, 5), ncol = K, byrow = T)
    A_res <- matrix(rbinom((N - nrow(I2)) * K, 1, 0.5), ncol = K)
    A <- rbind(I2, A_res)
    all_zeros <- which(apply(A, 1, function(x) all(x == 0)))
    if (length(all_zeros) > 0) {
      A[all_zeros, ] <- t(rmultinom(length(all_zeros), 1, rep(1 / K, K)))
    }

    A
  }

  # DATA GENERATION: Theta_gen
  Theta_gen <- function(J,K,nm=0.8){
    assign_theta <- function(j){
      weights <- runif(K)
      nm * weights / sum(weights)
    }
    t(sapply(1:J, assign_theta))
  }

  # DATA GENERATION: gen_data
  gen_data <- function(N,J,K){
    A = A_gen(N,K)
    Theta = Theta_gen(J,K)
    R_r = A%*%t(Theta)
    
    R = matrix(rbinom(N*J,1,R_r),nrow = N)
    R[is.na(R)] = 1
    
    return(list(R=R,Theta=Theta,A=A))
  }

  single_loop_Theta <- function(i,N,K){
    set.seed(1234)
    
    J <- N
    gen_dat <- gen_data(N,J,K)
    A <- gen_dat$A
    Theta <- gen_dat$Theta
    
    # Explicit target rows replace Q-pattern lookup.
    set_one1 <- 1L
    set_three1 <- 2L
    set_two1 <- c(1L, 3L)
    
    Theta[1,] <- c(0.1, 0.4, 0.4)
    Theta[2,] <- c(0.1, 0.3, 0.3)
    Theta[3,] <- c(0.1, 0.3, 0.4)
    
    R_true <- A %*% t(Theta)
    
    set.seed(i)
    R <- matrix(rbinom(N*J,1,R_true),nrow=N)
    # R <- gen_dat$R
    
    est_SCORE <- CRYSTAL_bernoulli(R,K,sparse=TRUE)
    svds_R <- RSpectra::svds(R,K)
    A_est0 <- matrix(as.numeric(est_SCORE$A>0.5),nrow=N)
    Theta_est0 <- t(MASS::ginv(A_est0) %*% svds_R$u %*% 
                      diag(svds_R$d) %*% t(svds_R$v))
    od <- hungarian_column_permutation(A_est0,A)
    
    # Theta_est <- est_SCORE$Theta[,od]

    ## find the corresponding set
    # Explicit target rows replace Q-pattern lookup.
    set_one1 <- 1L
    set_three1 <- 2L
    set_two1 <- c(1L, 3L)
    
    ## H0 is true for the respective row
    p_val_one1 <- p_Theta_stat0_bernoulli(set_one1[1], R, svds_R$u, svds_R$d, svds_R$v, A_est0[,od],
                               2:K)
    p_val_two1 <- p_Theta_stat0_bernoulli(set_two1[1], R, svds_R$u, svds_R$d ,svds_R$v, A_est0[,od],
                               K)
    
    p_power_0 <- p_Theta_stat0_bernoulli(set_three1[1], R, svds_R$u, svds_R$d, svds_R$v, A_est0[,od], 
                              2:K)
    p_power_d1 <- p_Theta_stat0_bernoulli(set_two1[2], R, svds_R$u, svds_R$d, svds_R$v, A_est0[,od], 
                               2:K)
    
    mad_A <- mean(abs(A_est0[,od]-A))
    mad_Theta <- mean(abs(Theta_est0-Theta))
    
    list(one_1 = p_val_one1, two_1 = p_val_two1, 
         power_0 = p_power_0, power_d1 = p_power_d1,
         mad_Theta = mad_Theta, mad_A = mad_A)
  }

  # Export the sourced methods and shared constants to socket workers.
  worker_names <- ls(.GlobalEnv, all.names = TRUE)
  worker_exports <- worker_names[vapply(mget(worker_names, .GlobalEnv), is.function, logical(1)) |
    grepl("^[A-Z][A-Z0-9_]*$", worker_names)]

  res_N500_K3 <- foreach(
    i = 1:1000, .combine = rbind, .packages = c("RSpectra", "MASS"),
    .export = worker_exports, .noexport = worker_exports
  ) %dopar% {
    single_loop_Theta(i, 500, 3)
  }

  res_N1000_K3 <- foreach(
    i = 1:1000, .combine = rbind, .packages = c("RSpectra", "MASS"),
    .export = worker_exports, .noexport = worker_exports
  ) %dopar% {
    single_loop_Theta(i, 1000, 3)
  }

  res_N2000_K3 <- foreach(
    i = 1:1000, .combine = rbind, .packages = c("RSpectra", "MASS"),
    .export = worker_exports, .noexport = worker_exports
  ) %dopar% {
    single_loop_Theta(i, 2000, 3)
  }

  res_N4000_K3 <- foreach(
    i = 1:1000, .combine = rbind, .packages = c("RSpectra", "MASS"),
    .export = worker_exports, .noexport = worker_exports
  ) %dopar% {
    single_loop_Theta(i, 4000, 3)
  }

  p_value_names <- c("one_1", "two_1", "power_0", "power_d1")
  collect_p_values <- function(result, N) {
    result <- as.data.frame(result, check.names = FALSE)
    result[p_value_names] <- lapply(result[p_value_names], function(x) as.numeric(unlist(x)))
    data.frame(
      N = N,
      J = N,
      K = 3L,
      repetition = seq_len(nrow(result)),
      result[, p_value_names, drop = FALSE],
      check.names = FALSE
    )
  }
  p_values <- rbind(
    collect_p_values(res_N500_K3, 500L),
    collect_p_values(res_N1000_K3, 1000L),
    collect_p_values(res_N2000_K3, 2000L),
    collect_p_values(res_N4000_K3, 4000L)
  )
  saveRDS(p_values, file.path(OUTPUT_DIRECTORY, "bernoulli.rds"))
}


if (sys.nframe() == 0L && !is.null(simulation_cluster)) {
  parallel::stopCluster(simulation_cluster)
  foreach::registerDoSEQ()
}
