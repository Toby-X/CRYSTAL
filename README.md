# CRYSTAL reproducibility materials

This repository contains the complete reproducibility materials for the CRYSTAL paper: source code, application data, saved numerical results, and figure-generation files. CRYSTAL estimates an overlapping clustering latent structure for observed data. We thank the authors of the [GLFM repository](https://github.com/ivaleraM/GLFM) for providing the prototype used by our IBP comparison runners.

All paths in this README are relative to the repository root. Run every command from the repository root.

## Directory structure

```text
./
├── README.md
├── LICENSE
├── code/
├── data/
├── simulations/           # earlier simulation helpers
└── output/
```

- `code/` contains the CRYSTAL methods and the application and simulation programs.
- `data/` contains the application data; see `data/DATA_DICTIONARY.md` for details.
- `simulations/simulation_utils.R` provides data generators for earlier examples.
- `output/` contains the saved numerical results, plotting programs, and published figures.

## Compatibility with earlier scripts

The paper workflows in `code/simulation/` and `code/application/` replace the
earlier simulation runners, the dune example and the 620-student TIMSS example.
The current applications use Scandinavian bird counts and 2,070 TIMSS students
from five countries. See the [data dictionary](data/DATA_DICTIONARY.md).

For scripts that use the earlier lowercase estimators, known-Q functions or
wrapper names, continue to source `code/load_crystal.R`. It loads the modules
in `code/legacy/`. This keeps the earlier `crystal_poisson.R` separate from the
current `code/CRYSTAL_poisson.R` on case-insensitive filesystems. The original
data generators remain in `simulations/simulation_utils.R`. The previous
[repository snapshot](https://github.com/Toby-X/CRYSTAL/tree/7e17dea1c8b5c0cf1691469d0da11b21ffad4a57)
includes the retired scripts and their inputs.

## Software

Run the code from the repository root. `code/required_packages.txt` lists the packages for the paper workflows and the earlier estimators, and `code/software_versions.csv` records the R, Python, and package versions used to produce or verify the supplied artifacts. The following R code installs missing packages available from CRAN while excluding base-R packages and the locally supplied IBP package:

```r
packages <- readLines("code/required_packages.txt")
local_or_base <- c(
  "RcppGSLExample", "grDevices", "graphics", "grid",
  "parallel", "stats", "utils"
)
cran_packages <- setdiff(packages, local_or_base)
missing_packages <- setdiff(cran_packages, rownames(installed.packages()))
if (length(missing_packages)) {
  install.packages(missing_packages)
}
```

The IBP comparison also requires a C/C++ compiler and the GNU Scientific Library (GSL). After GSL, `Rcpp`, and `RcppGSL` are available, install the bundled `RcppGSLExample` sampler with:

```sh
R CMD INSTALL code/simulation/General_CRYSTAL/IBP_comparison/IBP_sampler
```

The optional application PDF readability audit uses Python 3.9 or later, `pypdf`, and `reportlab`:

```sh
python3 -m pip install -r code/python_requirements.txt
```

## Applying the CRYSTAL method

### Input convention

The response matrix must have \(N\) observations in its rows and \(J\) response variables or items in its columns. Supply the latent dimension \(K\). Bernoulli responses are represented by zeros and ones, and Poisson responses by nonnegative counts. Choose \(K\) so that the spectral rank used by the estimator is smaller than both \(N\) and \(J\).

Each method file defines ordinary R functions when it is sourced. Public functions include the response family in their names, such as `CRYSTAL_bernoulli()` and `CRYSTAL_poisson()`, and internal helpers use the same family-specific prefixes. Consequently, Bernoulli and Poisson files can be loaded in the same R session without changing one another's helper functions.

### Bernoulli responses

```r
source("code/CRYSTAL_bernoulli.R")

# Without an intercept; dense Theta
fit <- CRYSTAL_bernoulli(R, K, sparse = FALSE)

# Without an intercept; estimate sparse Theta and Q
fit_sparse <- CRYSTAL_bernoulli(R, K, sparse = TRUE)

# With an intercept
fit_intercept <- CRYSTAL_bernoulli_int(R, K, sparse = FALSE)

# With an intercept and sparse loadings
fit_intercept_sparse <- CRYSTAL_bernoulli_int(
  R,
  K,
  sparse = TRUE
)
```

### Poisson responses

```r
source("code/CRYSTAL_poisson.R")

# Without an intercept; dense Theta
fit <- CRYSTAL_poisson(R, K, sparse = FALSE)

# Without an intercept; estimate sparse Theta and Q
fit_sparse <- CRYSTAL_poisson(R, K, sparse = TRUE)

# With an intercept
fit_intercept <- CRYSTAL_poisson_int(R, K, sparse = FALSE)

# With an intercept and sparse loadings
fit_intercept_sparse <- CRYSTAL_poisson_int(
  R,
  K,
  sparse = TRUE
)
```

The optional argument `thres` controls the threshold that converts the continuous membership reconstruction into the binary estimate of \(A\); its default is `0.5`.

### Returned estimates

The standard no-intercept estimator returns:

- `A`: estimated \(N \times K\) membership matrix;
- `Theta`: estimated \(J \times K\) loading matrix;
- `S`: rows selected as pure-profile anchors.

When `sparse = TRUE`, the result also contains `Q`, the estimated sparsity structure of \(\Theta\). An intercept fit contains `d`, the estimated length-\(J\) intercept vector. The columns of \(A\) and \(\Theta\) are identifiable only up to a common permutation.

### Complete Bernoulli example

The code follows the manuscript notation: `R` is the observed response matrix, `R_star` is the population matrix \(\mathbf R^*=\mathbb E(\mathbf R)\), and `R_hat` denotes a spectral reconstruction of \(\mathbf R^*\). Simulation examples use `A_star`, `Theta_star`, and `d_star` when it is useful to distinguish population parameters from their estimates.

The following example generates a dense Bernoulli model, fits CRYSTAL without an intercept, aligns the estimated columns with the simulation truth, and computes estimation errors.

```r
source("code/CRYSTAL_bernoulli.R")
source("code/utils.R")

set.seed(1)
N <- 200L
J <- 200L
K <- 4L

A_star <- matrix(rbinom(N * K, size = 1L, prob = 0.35), N, K)
A_star[seq_len(K), ] <- diag(K)
zero_rows <- which(rowSums(A_star) == 0L)
if (length(zero_rows)) {
  A_star[zero_rows, ] <- diag(K)[
    sample.int(K, length(zero_rows), replace = TRUE),
    ,
    drop = FALSE
  ]
}

raw_theta <- matrix(runif(J * K), J, K)
Theta_star <- 0.85 * raw_theta / rowSums(raw_theta)
R_star <- A_star %*% t(Theta_star)
R <- matrix(rbinom(N * J, 1L, as.vector(R_star)), N, J)

fit <- CRYSTAL_bernoulli(R, K, sparse = FALSE)
alignment <- align_columns_hungarian(fit$A, A_star)
permutation <- alignment$permutation

A_error <- mean(alignment$aligned != A_star)
Theta_error <- sqrt(mean((fit$Theta[, permutation] - Theta_star)^2))
c(A_error = A_error, Theta_RMSE = Theta_error)
```

If you believe the item parameters should be inherently sparse, call the same estimator with `sparse = TRUE`. The estimated sparsity structure is then available as `fit$Q`.

### Complete Poisson example

```r
source("code/CRYSTAL_poisson.R")
source("code/utils.R")

set.seed(1)
N <- 200L
J <- 200L
K <- 4L

A_star <- matrix(rbinom(N * K, size = 1L, prob = 0.35), N, K)
A_star[seq_len(K), ] <- diag(K)
zero_rows <- which(rowSums(A_star) == 0L)
if (length(zero_rows)) {
  A_star[zero_rows, ] <- diag(K)[
    sample.int(K, length(zero_rows), replace = TRUE),
    ,
    drop = FALSE
  ]
}

Theta_star <- matrix(rexp(J * K, rate = 2) + 0.2, J, K)
R_star <- A_star %*% t(Theta_star)
R <- matrix(rpois(N * J, as.vector(R_star)), N, J)

fit <- CRYSTAL_poisson(R, K, sparse = FALSE)
alignment <- align_columns_hungarian(fit$A, A_star)
permutation <- alignment$permutation

A_error <- mean(alignment$aligned != A_star)
Theta_error <- sqrt(mean((fit$Theta[, permutation] - Theta_star)^2))
c(A_error = A_error, Theta_RMSE = Theta_error)
```

### General loadings and nonlinear links

The additional shared interfaces are:

```r
# General, possibly signed loadings
source("code/CRYSTAL_general.R")
fit_general <- CRYSTAL_general_Theta(
  R = R,
  k = K,
  include_intercept = TRUE
)

# Nonlinear mean model; supported names include logit, probit,
# cloglog, and cauchit
source("code/CRYSTAL_nonlinear.R")
fit_nonlinear <- CRYSTAL_nonlinear(
  R = R,
  k = K,
  g = "logit"
)
```

For a nonlinear model without an intercept, use `CRYSTAL_nonlinear_no_intercept()`. `CRYSTAL_general.R` contains both the with-intercept and without-intercept signed-loading implementations. The general-loading and nonlinear intercept estimators use the fixed row-norm clustering rule reported in the supplement; it is an internal part of those estimators rather than a user-selectable variant.

## Reproducibility workflow

This section explains how to recompute the supplied numerical results and regenerate the simulation and application displays covered by these materials. The workflow supports two routes:

1. **Rebuild displays from supplied simulation results.** Use the supplied computation output to regenerate the covered simulation figures and summaries.
2. **Recompute analyses from source.** Run the application and simulation from scratch to reconstruct the computation output.

### Step 1: obtain the repository and set the working directory

Clone the GitHub repository or download and extract its archive. Preserve the repository structure shown above. Run commands from the directory containing this README. In the source comments, `reproducibility_materials` refers to this directory.

The runners save to fixed paths under `output/`. A fresh run can overwrite a supplied `.rds` result.

### Step 2: install and check the software

Install the R packages and the local IBP sampler as described in [Software](#software). The following code, run in an R session from the repository root, checks whether every required package is available:

```r
packages <- readLines("code/required_packages.txt")
data.frame(
  package = packages,
  available = vapply(packages, requireNamespace, logical(1), quietly = TRUE)
)
```

The IBP scripts require the local `RcppGSLExample` package. The other analyses do not require that package to be installed unless the corresponding script loads it.

### Step 3: verify the input data

Read [the data dictionary](data/DATA_DICTIONARY.md) for data sources, variable definitions, preprocessing and dimensions. The ecology inputs are under `data/raw/ecology/`. The TIMSS SPSS files, selected-item list, and official `BSATMSM5` metadata in PDF and XLS formats are under `data/raw/timss/`. The TIMSS known-Q analysis reads the supplied XLS file; no external question-metadata file is required.

### Step 4: choose and run the simulation studies

Simulation runners are organized under `code/simulation/` by study: parameter estimation and comparison, inference, general CRYSTAL, interaction misspecification, and local dependence. Each production entry point begins with `run_`. Execute the desired runner by placing its relative path after `Rscript`. For example:

```sh
Rscript code/simulation/General_CRYSTAL/nonlinear/run_nonlinear_with_intercept.R
```

Use the same form for every other simulation: `Rscript path/to/the/selected/run_script.R`. Near the top of each runner, `USE_MULTICORE` and `N_CORES` control local parallelism across independent replications. Set those computing controls for the available machine, but preserve the design grid, replication counts, and seeds for a production reproduction.

All simulation runners save combined replication results below `output/simulation/`. The result path follows the runner path. For example, `code/simulation/General_CRYSTAL/nonlinear/run_nonlinear_with_intercept.R` writes `output/simulation/General_CRYSTAL/nonlinear/with_intercept.rds`. The supplied `.rds` files allow the simulation figures and summaries to be regenerated without rerunning Step 4.

Each result file has one production writer. In particular, `run_interaction_with_intercept_vary_N.R` produces the complete four-size interaction result; the former one-size replacement runners are not part of the publication workflow. The two IBP runners create `crystal.rds` and `ibp_sampler.rds` independently and may be run in either order.

### Step 5: reproduce the application analyses

Application runners are under `code/application/`. They are serial and write their numerical results under `output/application/`. For example, run the TIMSS analysis with:

```sh
Rscript code/application/timss/run_timss_application.R
```

Run the ecology analysis in the same way using `code/application/ecology/run_ecology_application.R`. For either application, place the relative path to the selected runner after `Rscript`.

Application plotting scripts are under `output/figures/code/application/` and are executed in the same way by passing the selected script path to `Rscript`. They write to `output/figures/generated/`. The repository includes the saved ecology residual analysis. To regenerate all ecology and TIMSS figures, first run the corresponding application runners, which create the required fitted-result files under output/application/.

### Step 6: regenerate simulation figures and summaries

Simulation plotting and summary scripts are organized under `output/figures/code/simulation/`. For example, regenerate the local-dependence figures with:

```sh
Rscript output/figures/code/simulation/plot_local_dependence.R
```

For another figure or summary, replace this path with the relative path to the selected plotting or summary script. Run it either after completing its simulation runner in Step 4 or immediately to use the supplied results. The scripts write figures and tabular summaries under `output/figures/generated/`.

Use `output/figures/code/PLOT_INDEX.csv` to identify the relevant plotting file. For the IBP comparison, run `analyze_ibp_crystal_k3_theta_iid_n01.R` before `plot_ibp_crystal_k3_theta_iid_n01_supp_style.R` because the plot consumes the analysis output.

## Platform support

No GPU is required. The CRYSTAL estimators, applications, and simulations other than the bundled IBP sampler use cross-platform R and PSOCK workers and are intended for Linux, macOS, and Windows. The IBP comparison requires a Unix-like system (Linux or macOS), a C/C++ compiler, GSL, `Rcpp`, and `RcppGSL`; its bundled C++ source uses POSIX APIs and is not supported on Windows in its current form.

## License

The CRYSTAL code is distributed under the MIT License in `LICENSE`. The bundled IBP sampler is adapted from GLFM and retains its GPL (>= 2) declaration in `code/simulation/General_CRYSTAL/IBP_comparison/IBP_sampler/DESCRIPTION`.

## Inference simulations

The five current inference studies, completed results and original-style QQ
figures are included. They use positive dense Theta, H0=0.4, shifted
coordinates 0.3 and 1,000 replications at each sample size. See
[INFERENCE_UPDATE.md](INFERENCE_UPDATE.md) for the entry points, generation
protocol, tested coordinates and plotting commands.
