# Simulation-specific data generation / execution helpers.
# The CRYSTAL comparison runner sources the shared estimator from code/CRYSTAL_general.R.
source("code/utils.R")

# Linear-Gaussian Indian buffet process baseline in CRYSTAL notation:
# Z follows an IBP, Theta[j, k] is normal, and R = Z Theta^T + E with normal
# noise. The upstream paper calls Theta^T "A"; this file keeps Theta for the
# item-feature matrix to match the rest of this repository.
#
# The compiled GLFM sampler is used in direct-Gaussian mode. Given its inferred
# Z, Theta is estimated by its exact conditional posterior mean. The upstream
# sampler seeds its GSL generator from wall-clock time, so initialization_seed
# controls the starting Z but does not make the full MCMC trajectory deterministic.

sample_ibp <- function(n, alpha = 1) {
  n <- as.integer(n)
  if (length(n) != 1L || is.na(n) || n < 1L) {
    stop("n must be a positive integer.")
  }
  if (length(alpha) != 1L || !is.finite(alpha) || alpha <= 0) {
    stop("alpha must be a positive finite number.")
  }

  Z <- matrix(0L, nrow = n, ncol = 0L)

  for (i in seq_len(n)) {
    old_feature_count <- ncol(Z)
    if (old_feature_count > 0L) {
      previous_counts <- if (i == 1L) {
        numeric(old_feature_count)
      } else {
        colSums(Z[seq_len(i - 1L), , drop = FALSE])
      }
      Z[i, ] <- stats::rbinom(
        n = old_feature_count,
        size = 1L,
        prob = previous_counts / i
      )
    }

    new_feature_count <- stats::rpois(1L, lambda = alpha / i)
    if (new_feature_count > 0L) {
      new_features <- matrix(
        0L,
        nrow = n,
        ncol = new_feature_count
      )
      new_features[i, ] <- 1L
      Z <- cbind(Z, new_features)
    }
  }

  storage.mode(Z) <- "integer"
  colnames(Z) <- sprintf("feature_%d", seq_len(ncol(Z)))
  Z
}

simulate_ibp_linear_gaussian <- function(
  n,
  j,
  alpha = 1,
  sigma_theta = 1,
  sigma_noise = 1,
  seed = NULL
) {
  n <- as.integer(n)
  j <- as.integer(j)
  if (n < 1L || j < 1L) {
    stop("n and j must be positive integers.")
  }
  if (!is.null(seed)) {
    set.seed(seed)
  }

  # An empty IBP draw is valid but unhelpful for this demonstration. Draw again
  # until at least one active feature is present.
  Z <- matrix(integer(), nrow = n, ncol = 0L)
  while (ncol(Z) == 0L) {
    Z <- sample_ibp(n = n, alpha = alpha)
  }

  K <- ncol(Z)
  Theta <- matrix(
    stats::rnorm(j * K, mean = 0, sd = sigma_theta),
    nrow = j,
    ncol = K,
    dimnames = list(
      sprintf("item_%d", seq_len(j)),
      colnames(Z)
    )
  )
  noise <- matrix(
    stats::rnorm(n * j, mean = 0, sd = sigma_noise),
    nrow = n,
    ncol = j,
    dimnames = list(NULL, rownames(Theta))
  )
  R_star <- Z %*% t(Theta)
  R <- R_star + noise
  colnames(R) <- rownames(Theta)

  list(
    R = R,
    Z = Z,
    Theta = Theta,
    R_star = R_star,
    noise = noise
  )
}

theta_posterior_given_z <- function(
  R,
  Z,
  sigma_theta = 1,
  sigma_noise = 1,
  draw = FALSE
) {
  R <- as.matrix(R)
  Z <- as.matrix(Z)
  if (nrow(R) != nrow(Z)) {
    stop("response and Z must have the same number of rows.")
  }
  if (ncol(Z) < 1L) {
    stop("Z must contain at least one inferred feature.")
  }
  if (!is.finite(sigma_theta) || sigma_theta <= 0 ||
    !is.finite(sigma_noise) || sigma_noise <= 0) {
    stop("sigma_theta and sigma_noise must be positive finite numbers.")
  }

  K <- ncol(Z)
  posterior_precision <-
    crossprod(Z) / sigma_noise^2 + diag(1 / sigma_theta^2, K)
  posterior_covariance <- solve(posterior_precision)
  posterior_mean_paper_A <- posterior_covariance %*%
    crossprod(Z, R) / sigma_noise^2
  posterior_mean <- t(posterior_mean_paper_A)

  if (isTRUE(draw)) {
    # chol(Covariance) is upper triangular. For a row-vector standard normal e,
    # e %*% chol(Covariance) has the desired covariance.
    covariance_cholesky <- chol(posterior_covariance)
    posterior_mean <- posterior_mean +
      matrix(
        stats::rnorm(length(posterior_mean)),
        nrow = nrow(posterior_mean)
      ) %*%
      covariance_cholesky
  }

  rownames(posterior_mean) <- colnames(R)
  colnames(posterior_mean) <- colnames(Z)
  posterior_mean
}

fit_ibp_linear_gaussian <- function(
  R,
  alpha = 1,
  sigma_theta = 1,
  sigma_noise = 1,
  iterations = 1000L,
  max_features = 30L,
  initial_Z = NULL,
  glfm_observation_variance = 0.01,
  direct_gaussian = TRUE,
  sample_alpha = TRUE,
  alpha_prior_shape = 0.001,
  alpha_prior_rate = 0.001,
  sample_loading_variance = TRUE,
  loading_variance_prior_shape = 0.001,
  loading_variance_prior_rate = 0.001,
  noise_variance_prior_shape = 0.001,
  noise_variance_prior_rate = 0.001,
  theta_draw = FALSE,
  initialization_seed = 1L
) {
  R <- as.matrix(R)
  storage.mode(R) <- "double"
  if (length(dim(R)) != 2L || any(dim(R) < 1L)) {
    stop("response must be a nonempty N x J matrix.")
  }
  if (any(!is.finite(R))) {
    stop("This first baseline requires a fully observed finite response matrix.")
  }
  if (!requireNamespace("RcppGSLExample", quietly = TRUE)) {
    stop(
      "RcppGSLExample is not installed. Install the bundled package at ",
      "code/simulation/General_CRYSTAL/IBP_comparison/IBP_sampler first."
    )
  }

  N <- nrow(R)
  J <- ncol(R)
  iterations <- as.integer(iterations)
  max_features <- as.integer(max_features)
  if (iterations < 1L || max_features < 1L) {
    stop("iterations and max_features must be positive integers.")
  }
  if (!is.finite(alpha) || alpha <= 0) {
    stop("alpha must be a positive finite number.")
  }
  if (length(direct_gaussian) != 1L || is.na(direct_gaussian) ||
    !is.logical(direct_gaussian)) {
    stop("direct_gaussian must be TRUE or FALSE.")
  }
  if (length(sample_alpha) != 1L || is.na(sample_alpha) ||
    !is.logical(sample_alpha) ||
    length(sample_loading_variance) != 1L ||
    is.na(sample_loading_variance) || !is.logical(sample_loading_variance)) {
    stop("sample_alpha and sample_loading_variance must be TRUE or FALSE.")
  }
  prior_parameters <- c(
    alpha_prior_shape,
    alpha_prior_rate,
    loading_variance_prior_shape,
    loading_variance_prior_rate,
    noise_variance_prior_shape,
    noise_variance_prior_rate
  )
  if (any(!is.finite(prior_parameters)) || any(prior_parameters <= 0)) {
    stop("All hyperprior shape and rate parameters must be positive and finite.")
  }

  if (is.null(initial_Z)) {
    set.seed(initialization_seed)
    initial_Z <- matrix(
      stats::rbinom(N, size = 1L, prob = 0.5),
      nrow = N,
      ncol = 1L
    )
    if (!any(initial_Z == 1L)) {
      initial_Z[1L, 1L] <- 1L
    }
  } else {
    initial_Z <- as.matrix(initial_Z)
    storage.mode(initial_Z) <- "integer"
    if (nrow(initial_Z) != N || ncol(initial_Z) < 1L ||
      any(!initial_Z %in% c(0L, 1L))) {
      stop("initial_Z must be an N x K binary matrix with K >= 1.")
    }
  }
  storage.mode(initial_Z) <- "integer"
  if (ncol(initial_Z) > max_features) {
    stop("initial_Z has more columns than max_features.")
  }

  # GLFM expects items by observations, whereas CRYSTAL stores response as N x J.
  # Type "g" selects its real-valued Gaussian link. direct_gaussian disables
  # item centering/scaling and fixes observed auxiliary values to Y = X; s2u is
  # consequently ignored for observed Gaussian entries in that mode.
  raw_fit <- RcppGSLExample::IBPsampler(
    input_X = t(R),
    input_C = rep("g", J),
    input_Z = t(initial_Z),
    input_bias = 0L,
    input_F = rep(1, J),
    input_s2u = glfm_observation_variance,
    input_s2B = sigma_theta^2,
    input_alpha = alpha,
    input_Nsim = iterations,
    input_maxK = max_features,
    input_missing = -1e100,
    input_direct_gaussian = direct_gaussian,
    input_sample_alpha = sample_alpha,
    input_alpha_prior_shape = alpha_prior_shape,
    input_alpha_prior_rate = alpha_prior_rate,
    input_sample_s2B = sample_loading_variance,
    input_s2B_prior_shape = loading_variance_prior_shape,
    input_s2B_prior_rate = loading_variance_prior_rate,
    input_s2Y_prior_shape = noise_variance_prior_shape,
    input_s2Y_prior_rate = noise_variance_prior_rate
  )

  Z <- t(raw_fit$Z)
  storage.mode(Z) <- "integer"
  K <- ncol(Z)
  feature_names <- sprintf("feature_%d", seq_len(K))
  colnames(Z) <- feature_names

  # In standard GLFM mode, B_j / w_j converts the loading draw to the original
  # response scale. In direct-Gaussian mode mu_j = 0 and w_j = 1, so this is B_j.
  Theta_standardized_draw <- do.call(
    rbind,
    lapply(raw_fit$B, function(item_loading) as.numeric(item_loading))
  )
  Theta_glfm_draw <- sweep(
    Theta_standardized_draw,
    MARGIN = 1L,
    STATS = raw_fit$w,
    FUN = "/"
  )
  rownames(Theta_glfm_draw) <- colnames(R)
  colnames(Theta_glfm_draw) <- feature_names

  # This is the exact Gaussian conditional update from the 2005 paper, written
  # as a J x K item-feature matrix rather than the paper's K x J matrix A.
  Theta <- theta_posterior_given_z(
    R = R,
    Z = Z,
    sigma_theta = sigma_theta,
    sigma_noise = sigma_noise,
    draw = theta_draw
  )
  R_star_hat <- Z %*% t(Theta)

  list(
    Z = Z,
    Theta = Theta,
    R_star_hat = R_star_hat,
    K = K,
    Theta_glfm_draw = Theta_glfm_draw,
    glfm_item_offset = stats::setNames(raw_fit$mu, colnames(R)),
    glfm_item_scale = stats::setNames(raw_fit$w, colnames(R)),
    glfm_latent_variance = stats::setNames(raw_fit$s2y, colnames(R)),
    glfm_alpha = raw_fit$alpha,
    glfm_loading_variance = raw_fit$s2B,
    initial_Z = initial_Z,
    settings = list(
      alpha = alpha,
      sigma_theta = sigma_theta,
      sigma_noise = sigma_noise,
      iterations = iterations,
      max_features = max_features,
      glfm_observation_variance = glfm_observation_variance,
      direct_gaussian = direct_gaussian,
      initial_alpha = alpha,
      sample_alpha = sample_alpha,
      alpha_prior_shape = alpha_prior_shape,
      alpha_prior_rate = alpha_prior_rate,
      sample_loading_variance = sample_loading_variance,
      loading_variance_prior_shape = loading_variance_prior_shape,
      loading_variance_prior_rate = loading_variance_prior_rate,
      noise_variance_prior_shape = noise_variance_prior_shape,
      noise_variance_prior_rate = noise_variance_prior_rate,
      theta_draw = theta_draw
    ),
    raw_glfm_fit = raw_fit
  )
}

.environment_integer <- function(name, default) {
  value <- Sys.getenv(name, unset = as.character(default))
  parsed <- suppressWarnings(as.integer(value))
  if (is.na(parsed)) {
    stop(name, " must be an integer.")
  }
  parsed
}

run_ibp_demo <- function(code_directory) {
  config <- list(
    N = .environment_integer("IBP_N", 100L),
    J = .environment_integer("IBP_J", 100L),
    alpha = 2,
    sigma_theta = 1,
    sigma_noise = 1,
    iterations = .environment_integer("IBP_ITERATIONS", 1000L),
    max_features = .environment_integer("IBP_MAX_FEATURES", 30L),
    seed = 20260814L
  )

  simulated <- simulate_ibp_linear_gaussian(
    n = config$N,
    j = config$J,
    alpha = config$alpha,
    sigma_theta = config$sigma_theta,
    sigma_noise = config$sigma_noise,
    seed = config$seed
  )
  fit <- fit_ibp_linear_gaussian(
    R = simulated$R,
    alpha = config$alpha,
    sigma_theta = config$sigma_theta,
    sigma_noise = config$sigma_noise,
    iterations = config$iterations,
    max_features = config$max_features,
    initialization_seed = config$seed + 1L
  )

  output_directory <- file.path(
    code_directory,
    "results",
    "ibp_linear_gaussian_demo"
  )
  dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)

  result <- list(config = config, data = simulated, estimate = fit)
  saveRDS(result, file.path(output_directory, "ibp_linear_gaussian_result.rds"))
  utils::write.csv(
    fit$Z,
    file.path(output_directory, "Z_estimate.csv"),
    row.names = FALSE
  )
  utils::write.csv(
    fit$Theta,
    file.path(output_directory, "Theta_estimate.csv"),
    row.names = FALSE
  )

  cat(sprintf(
    paste0(
      "IBP linear-Gaussian run complete.\n",
      "True K: %d; inferred K: %d.\n",
      "Z estimate: %d x %d.\n",
      "Theta estimate: %d x %d.\n",
      "Training reconstruction RMSE: %.4f.\n",
      "Saved under: %s\n"
    ),
    ncol(simulated$Z),
    fit$K,
    nrow(fit$Z),
    ncol(fit$Z),
    nrow(fit$Theta),
    ncol(fit$Theta),
    sqrt(mean((simulated$R - fit$R_star_hat)^2)),
    output_directory
  ))

  invisible(result)
}

if (sys.nframe() == 0L) {
  # Run from the reproducibility_materials directory; no command-line path
  # discovery is needed for this self-contained demo.
  run_ibp_demo(getwd())
}
