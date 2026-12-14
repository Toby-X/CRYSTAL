#!/usr/bin/env Rscript
# Run from reproducibility_materials. Each application fit is serial.
# Multicore settings are unnecessary for this single-dataset analysis.
OUTPUT_DIRECTORY <- "output/application/ecology"

# 1. Data reading and preprocessing
read_ecology_matrix <- function(ecology_data_file) {
  ecology_data <- utils::read.csv(
    ecology_data_file,
    sep = ";",
    fileEncoding = "UTF-8-BOM",
    check.names = FALSE
  )
  year_data <- ecology_data[ecology_data$Year == 2008L, , drop = FALSE]
  species_counts <- as.matrix(year_data[, 17:280, drop = FALSE])
  storage.mode(species_counts) <- "double"
  species_counts[is.na(species_counts)] <- 0
  species_counts <- species_counts[
    , colMeans(species_counts > 0) >= 0.05,
    drop = FALSE
  ]
  species_by_location <- t(species_counts)

  species_by_location
}


# 2. Reported no-intercept, sparse fit (main text)
run_ecology <- function(output_directory = OUTPUT_DIRECTORY) {
  required_packages <- c("RSpectra", "MASS")
  missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing_packages)) stop("Missing required packages: ", paste(missing_packages, collapse = ", "))
  dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)
  source("code/application/ecology/CRYSTAL_poisson.R")
  data_file <- "data/raw/ecology/observations_coarse.csv"
  R <- read_ecology_matrix(data_file)
  ecology_data <- read.csv(data_file, sep = ";", fileEncoding = "UTF-8-BOM", check.names = FALSE)
  dat_2008 <- ecology_data[ecology_data$Year == 2008L, , drop = FALSE]
  # The original reported fit has no explicit seed; preserve that convention.
  cry_2008 <- CRYSTAL_ecology(R, 4)
  Q <- matrix(as.numeric(cry_2008$Q), ncol = 4)
  sp_obs <- rowSums(R)
  A_sum <- as.integer(rowSums(cry_2008$A))
  loc_obs <- colSums(R)
  Q_sum <- as.integer(rowSums(Q))
  saveRDS(
    list(
      cry_2008 = cry_2008, dat_2008 = dat_2008[, c("x_coarse", "y_coarse")],
      Q = Q, sp_obs = sp_obs, A_sum = A_sum, loc_obs = loc_obs, Q_sum = Q_sum
    ),
    file.path(output_directory, "fit_results.rds")
  )

  # 3. Appendix residual correlations: retain the original rank-5 diagnostic.
  year <- 2008L
  rank_removed <- 5L
  prevalence_threshold <- 0.05

  year_data <- ecology_data[ecology_data$Year == year, , drop = FALSE]
  species_counts <- as.matrix(year_data[, 17:280, drop = FALSE])
  storage.mode(species_counts) <- "double"
  species_counts[is.na(species_counts)] <- 0

  species_prevalence <- colMeans(species_counts > 0)
  species_counts <- species_counts[
    , species_prevalence >= prevalence_threshold,
    drop = FALSE
  ]

  # Rows are species and columns are survey locations, matching the application.
  species_by_location <- t(species_counts)
  set.seed(20260823)
  rank_fit <- RSpectra::svds(species_by_location, k = rank_removed)
  low_rank_fit <- rank_fit$u %*% diag(rank_fit$d) %*% t(rank_fit$v)
  residual_matrix <- species_by_location - low_rank_fit

  safe_cor <- function(x) {
    out <- stats::cor(x, use = "pairwise.complete.obs")
    out[!is.finite(out)] <- 0
    diag(out) <- 1
    out
  }

  # cor() operates on columns, so transpose for species-wise correlations.
  species_correlation <- safe_cor(t(residual_matrix))
  location_correlation <- safe_cor(residual_matrix)

  cluster_order <- function(correlation_matrix) {
    distance_matrix <- 1 - correlation_matrix
    distance_matrix[distance_matrix < 0] <- 0
    diag(distance_matrix) <- 0
    distance <- stats::as.dist(distance_matrix)
    stats::hclust(distance, method = "average")$order
  }

  species_order <- cluster_order(species_correlation)
  location_order <- cluster_order(location_correlation)
  species_correlation <- species_correlation[species_order, species_order]
  location_correlation <- location_correlation[location_order, location_order]

  saveRDS(
    mget(c("species_correlation", "location_correlation", "species_by_location")),
    file.path(output_directory, "residual_results.rds")
  )
  invisible(cry_2008)
}

if (sys.nframe() == 0L) run_ecology()
