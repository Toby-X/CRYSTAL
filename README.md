# CRYSTAL

This repository is organized as follows:

- reusable estimator code under `code/`
- paper-scale simulation scripts under `simulations/`
- application scripts and cleaned datasets under `applications/`
- the manuscript PDF under `paper/`
- a provenance map from raw files to the cleaned structure under `docs/`

## What is included

- Binary-response estimators without intercept:
  - `crystal_binary()`
  - `crystal_binary_sparse()`
  - `crystal_binary_sparse_baseline()`
- Binary-response estimators with intercept:
  - `crystal_binary_intercept()`
  - `crystal_binary_intercept_constrained()`
  - `crystal_binary_intercept_sparse()`
  - `crystal_binary_intercept_sparse_baseline()`
  - `crystal_binary_intercept_known_q()`
  - `crystal_binary_intercept_known_q_constrained()`
- Known-`Q` estimator without intercept:
  - `crystal_binary_known_q()`
- Poisson-response estimators:
  - `crystal_poisson()`
  - `crystal_poisson_sparse()`
  - `crystal_poisson_sparse_baseline()`
- Paper-scale simulation runners derived from the raw scripts
- TIMSS and environment application folders with cleaned data exports
- Explicit legacy-style wrapper names without the cross-file name collisions in
  the raw code

## Repository layout

```text
CRYSTAL-open-source/
├── applications/
├── code/
├── docs/
├── paper/
└── simulations/
```

## Dependencies

```r
install.packages(c("RSpectra", "MASS", "nnls", "clue"))
```

## Quick start

Generate binary data, keep the true `(R, A, Theta)`, and then estimate the
overlapping structure:

```r
source("code/load_crystal.R")
source("simulations/simulation_utils.R")

set.seed(1)
simulated_data <- generate_binary_crystal_data(n = 200, j = 200, k = 4)

R <- simulated_data$R
A <- simulated_data$A
Theta <- simulated_data$Theta

fit <- crystal_binary_sparse_baseline(R, k = 4)

mean(fit$A != A)
mean(abs(fit$Theta - Theta))
```

## Additional example

Synthetic Poisson example:

```r
source("code/load_crystal.R")
source("simulations/simulation_utils.R")

set.seed(1)
simulated_data <- generate_poisson_dense_crystal_data(n = 200, j = 200, k = 4)

R <- simulated_data$R
A <- simulated_data$A
Theta <- simulated_data$Theta

fit <- crystal_poisson(R, k = 4)

mean(fit$A != A)
mean(abs(fit$Theta - Theta))
```

## Application data

The cleaned application assets are split into:

- `applications/timss/`
- `applications/environment/`
