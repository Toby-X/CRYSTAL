args <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", args[grep("^--file=", args)])
script_dir <- if (length(file_arg) > 0) dirname(normalizePath(file_arg)) else getwd()
app_root <- normalizePath(script_dir, winslash = "/", mustWork = TRUE)

if (!requireNamespace("vegan", quietly = TRUE)) {
  stop("Package 'vegan' is required to export the environment example data.")
}

data("dune", package = "vegan", envir = environment())
data("dune.env", package = "vegan", envir = environment())

species_df <- data.frame(site_id = rownames(dune), dune, check.names = FALSE)
environment_df <- data.frame(site_id = rownames(dune.env), dune.env, check.names = FALSE)

output_dir <- file.path(app_root, "cleaned_data")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

write.csv(species_df, file.path(output_dir, "dune_species.csv"), row.names = FALSE)
write.csv(environment_df, file.path(output_dir, "dune_environment.csv"), row.names = FALSE)
saveRDS(
  list(
    species = as.matrix(dune),
    environment = dune.env
  ),
  file.path(output_dir, "dune_cleaned.rds")
)

cat("Exported environment cleaned data to applications/environment/cleaned_data.\n")
