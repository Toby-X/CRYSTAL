# Current inference simulations included in this upload

All five inference studies are included under their original exported names.
The code, saved results and QQ figures use dense positive Theta, null 0.4,
and shifted alternative coordinates 0.3. Each of the 19 sample-size settings
has 1,000 completed replications. No new production simulation was run while
assembling this export.

Run every command from the repository root. All file paths
are relative. No Slurm or shell files are included. Execution settings match the
other simulation scripts: USE_MULTICORE and N_CORES are at the top of each
runner; the default is sequential execution.

## Simulation entry points and saved results

| Study | R script | Saved p-values |
| --- | --- | --- |
| Bernoulli, K=3 | code/simulation/Inference/run_bernoulli_inference.R | output/simulation/Inference/bernoulli.rds |
| Poisson, K=3 | code/simulation/Inference/run_poisson_inference.R | output/simulation/Inference/poisson.rds |
| Small N Poisson | code/simulation/Inference/run_small_N_inference.R | output/simulation/Inference/small_N.rds |
| K=5 estimated covariance | code/simulation/Inference/K5/run_K5_estimated_covariance.R | output/simulation/Inference/K5/estimated_covariance.rds |
| K=5 oracle covariance | code/simulation/Inference/K5/run_K5_oracle_covariance.R | output/simulation/Inference/K5/oracle_covariance.rds |

Run an entry point with Rscript followed by its relative path. Main K=3 sizes
are 500, 1000, 2000, 4000; small sizes are 100, 150, 200; K=5 sizes are 500,
1000, 2000, 5000. Scripts preserve their previous exported p-value fields and
file interfaces. The two existing K=5 method files are retained at their
previous locations; no shared replacement runner was added.

## Data generation and hypotheses

1. Keep the original A generator, with Bernoulli(0.5) memberships, pure identity
   rows and replacement of empty membership rows. Main/K=5 use five identity
   copies; small N uses two. The design seed is 1234.
2. Generate every background Theta row without Q. Bernoulli uses independent
   Uniform weights normalized to sum to 0.8. Poisson entries are independently
   0.2 + Exp(rate=1).
3. For K=3, overwrite rows 1,2,3 with (0.1,0.4,0.4), (0.1,0.3,0.3), and
   (0.1,0.3,0.4). Test row 1 coordinates 2:3 jointly and coordinate 3 singly
   for true-null size; test row 2 coordinates 2:3 and row 3 coordinates 2:3
   for power.
4. For K=5, overwrite rows 1,2,3,4 with (0.1,0.4,0.4,0.4,0.4),
   (0.1,0.3,0.4,0.4,0.4), (0.1,0.3,0.3,0.4,0.4), and
   (0.1,0.1,0.1,0.1,0.4). True null tests use row 4 coordinate 5, row 3
   coordinates 4:5, row 2 coordinates 3:5, and row 1 coordinates 2:5. Power
   tests use row 2 coordinates 2:5 and row 3 coordinates 3:5 or 2:5.
5. Hold the design fixed at each size; redraw responses with seeds 1,...,1000.
   Preserve the original CRYSTAL fit, alignment, covariance formulas and
   chi-square references. Wald numerators subtract 0.4 directly, with no
   optional null argument. All tested hypotheses are that the selected
   coordinates equal 0.4, against a two-sided departure.

All true Theta entries are positive. Legacy column names containing zero
remain for file compatibility; they do not describe the current values.
The estimator's original sparse=TRUE option is retained as before; inference
uses the original unthresholded loading calculation from R and aligned A.

## Regenerate the QQ plots

Use the five existing plot scripts under output/figures/code/simulation/Inference/:
plot_bernoulli_inference.R, plot_poisson_inference.R,
plot_small_N_inference.R, plot_K5_estimated_covariance.R, and
plot_K5_oracle_covariance.R. They use the saved export RDS files above and
write under output/figures/generated/simulation/Inference/. The original
QQ themes, text sizes, dimensions and filenames are retained for the current
accepted figures. Each K5 script defaults to N=500 and provides a sample_size
setting for other recorded sizes.

The current compilable table source/PDF is included under
output/figures/generated/simulation/Inference/tables/. Published main QQ copies
are under output/figures/published/Simulation/.

See INFERENCE_VERIFICATION.json and INFERENCE_UPDATE_FILES.csv for validation
and file hashes. Tests compare the exported code and results with the verified
working simulations. Local socket-worker execution remains unavailable in the
sandbox; no HPC job was submitted during this packaging check.
