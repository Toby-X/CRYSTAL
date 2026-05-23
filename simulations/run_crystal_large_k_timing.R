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
  scenario = c("N3000_J1000_K20", "N3000_J1000_K25", "N3000_J1000_K30"),
  n = c(3000, 3000, 3000),
  j = c(1000, 1000, 1000),
  k = c(20, 25, 30),
  stringsAsFactors = FALSE
)

results <- run_named_scenario_grid(
  scenario_grid = scenario_grid,
  simulate_once = function(seed, config) {
    run_crystal_timing_once(
      seed = seed,
      n = config$n,
      j = config$j,
      k = config$k
    )
  },
  replications = run_args$replications,
  limit = run_args$limit,
  output_dir = output_dir,
  output_stem = "crystal_large_k_timing"
)

print(results$summary, row.names = FALSE)
