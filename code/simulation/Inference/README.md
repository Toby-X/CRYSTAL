# Inference studies

The five studies cover 19 combinations of study and sample size, with 1,000
replications each. To regenerate the QQ plots from the saved p-values, skip
directly to [QQ plots and tables](#qq-plots-and-tables).

## Running the simulations

Run commands from the repository root. For example, the Bernoulli study runs with

```sh
Rscript code/simulation/Inference/run_bernoulli_inference.R
```

Each runner defaults to sequential execution. To use multiple workers, set
`USE_MULTICORE` to `TRUE` and choose `N_CORES` at the top of the script.
Rerunning a study overwrites its saved p-values.

| Study | Sample sizes (N = J) | Runner | Saved p-values |
| --- | --- | --- | --- |
| Bernoulli, K = 3 | 500, 1000, 2000, 4000 | [run_bernoulli_inference.R](run_bernoulli_inference.R) | [bernoulli.rds](../../../output/simulation/Inference/bernoulli.rds) |
| Poisson, K = 3 | 500, 1000, 2000, 4000 | [run_poisson_inference.R](run_poisson_inference.R) | [poisson.rds](../../../output/simulation/Inference/poisson.rds) |
| Small-sample Poisson, K = 3 | 100, 150, 200 | [run_small_N_inference.R](run_small_N_inference.R) | [small_N.rds](../../../output/simulation/Inference/small_N.rds) |
| Poisson, K = 5, estimated covariance | 500, 1000, 2000, 5000 | [K5/run_K5_estimated_covariance.R](K5/run_K5_estimated_covariance.R) | [estimated_covariance.rds](../../../output/simulation/Inference/K5/estimated_covariance.rds) |
| Poisson, K = 5, oracle covariance | 500, 1000, 2000, 5000 | [K5/run_K5_oracle_covariance.R](K5/run_K5_oracle_covariance.R) | [oracle_covariance.rds](../../../output/simulation/Inference/K5/oracle_covariance.rds) |

The [saved results guide](../../../output/simulation/Inference/README.md)
describes the p-value columns, designs and simulation settings.

## Data generation and hypotheses

At each sample size, the design seed is 1234. The membership matrix `A`
contains five copies of the identity matrix, except in the small-sample study,
which uses two. The remaining memberships are independent Bernoulli(0.5)
draws. Each empty row is replaced by a randomly selected identity row.

All entries of `Theta` are positive. The Bernoulli study normalizes independent
uniform weights to a row sum of 0.8. Poisson loadings follow `0.2 + Exp(rate = 1)`.
The runners then replace the rows listed below. They hold `A` and `Theta` fixed
and redraw responses with seeds 1 through 1000.

Each two-sided Wald test checks whether all selected coordinates equal 0.4.
The runners use a chi-square reference distribution. The size columns below
identify tests where the null holds. The power columns identify tests where
at least one selected coordinate equals 0.3. Coordinates are numbered from 1.

| K | Row of Theta | Loadings | Coordinates for size | Coordinates for power |
| --- | --- | --- | --- | --- |
| 3 | 1 | (0.1, 0.4, 0.4) | 2–3 jointly and 3 alone | — |
| 3 | 2 | (0.1, 0.3, 0.3) | — | 2–3 |
| 3 | 3 | (0.1, 0.3, 0.4) | — | 2–3 |
| 5 | 1 | (0.1, 0.4, 0.4, 0.4, 0.4) | 2–5 | — |
| 5 | 2 | (0.1, 0.3, 0.4, 0.4, 0.4) | 3–5 | 2–5 |
| 5 | 3 | (0.1, 0.3, 0.3, 0.4, 0.4) | 4–5 | 3–5 and 2–5 separately |
| 5 | 4 | (0.1, 0.1, 0.1, 0.1, 0.4) | 5 | — |

The design uses no Q-matrix. The estimators use `sparse = TRUE`, and inference
uses unthresholded loadings computed from `R` and the aligned membership
estimate. The word `zero` in some saved column names is a historical label.

## QQ plots and tables

Run the plotting script for the study of interest from the repository root.
Each script reads its corresponding saved p-values.

```sh
Rscript output/figures/code/simulation/Inference/plot_bernoulli_inference.R
Rscript output/figures/code/simulation/Inference/plot_poisson_inference.R
Rscript output/figures/code/simulation/Inference/plot_small_N_inference.R
Rscript output/figures/code/simulation/Inference/plot_K5_estimated_covariance.R
Rscript output/figures/code/simulation/Inference/plot_K5_oracle_covariance.R
```

Both K = 5 plotting scripts default to `sample_size <- 500L`. Set `sample_size`
to another recorded value to plot that sample size.

- [Generated QQ plots](../../../output/figures/generated/simulation/Inference/)
- [Inference tables in LaTeX and PDF](../../../output/figures/generated/simulation/Inference/tables/)
- [Published simulation figures](../../../output/figures/published/Simulation/)
