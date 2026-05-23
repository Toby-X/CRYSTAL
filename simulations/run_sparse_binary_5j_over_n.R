args <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", args[grep("^--file=", args)])
script_dir <- if (length(file_arg) > 0) dirname(normalizePath(file_arg)) else getwd()
project_root <- normalizePath(file.path(script_dir, ".."), winslash = "/", mustWork = TRUE)

source(file.path(project_root, "code", "load_crystal.R"))
source(file.path(project_root, "simulations", "simulation_utils.R"))

run_args <- parse_paper_run_args(default_replications = 100L)
output_dir <- if (is.null(run_args$output_dir)) {
  file.path(project_root, "simulations", "results")
} else {
  run_args$output_dir
}

scenario_grid <- data.frame(
  scenario = c(
    "N500_J2500_K20", "N1000_J5000_K20", "N1500_J7500_K20", "N2000_J10000_K20",
    "N500_J2500_K25", "N1000_J5000_K25", "N1500_J7500_K25", "N2000_J10000_K25",
    "N500_J2500_K30", "N1000_J5000_K30", "N1500_J7500_K30", "N2000_J10000_K30"
  ),
  n = c(500, 1000, 1500, 2000, 500, 1000, 1500, 2000, 500, 1000, 1500, 2000),
  j = c(2500, 5000, 7500, 10000, 2500, 5000, 7500, 10000, 2500, 5000, 7500, 10000),
  k = c(20, 20, 20, 20, 25, 25, 25, 25, 30, 30, 30, 30),
  stringsAsFactors = FALSE
)

results <- run_named_scenario_grid(
  scenario_grid = scenario_grid,
  simulate_once = function(seed, config) {
    run_binary_recovery_once(
      seed = seed,
      n = config$n,
      j = config$j,
      k = config$k,
      method = "sparse_baseline"
    )
  },
  replications = run_args$replications,
  limit = run_args$limit,
  output_dir = output_dir,
  output_stem = "binary_sparse_5j_over_n"
)

print(results$summary, row.names = FALSE)
