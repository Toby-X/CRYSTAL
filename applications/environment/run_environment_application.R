args <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", args[grep("^--file=", args)])
script_dir <- if (length(file_arg) > 0) dirname(normalizePath(file_arg)) else getwd()
project_root <- normalizePath(file.path(script_dir, "..", ".."), winslash = "/", mustWork = TRUE)

source(file.path(project_root, "code", "load_crystal.R"))

bundle <- readRDS(file.path(project_root, "applications", "environment", "cleaned_data", "dune_cleaned.rds"))
response_matrix <- bundle$species
environment_df <- bundle$environment
k <- 4

# The ecological example is count-valued, so the Poisson variant is the natural
# default application path in the cleaned repository.
fit <- crystal_poisson(response = response_matrix, k = k)

reconstruction_error <- mean(abs(response_matrix - fit$A %*% t(fit$Theta)))
management_summary <- aggregate(
  as.data.frame(fit$A),
  by = list(Management = environment_df$Management),
  FUN = mean
)

theta_df <- as.data.frame(fit$Theta)
colnames(theta_df) <- paste0("profile_", seq_len(ncol(theta_df)))
rownames(theta_df) <- colnames(response_matrix)

top_species <- lapply(seq_len(ncol(theta_df)), function(profile_index) {
  profile_name <- paste0("profile_", profile_index)
  head(rownames(theta_df)[order(theta_df[[profile_name]], decreasing = TRUE)], 5)
})
names(top_species) <- paste0("profile_", seq_len(length(top_species)))

cat("Environment application example\n")
cat(sprintf("sites=%d species=%d k=%d\n", nrow(response_matrix), ncol(response_matrix), k))
cat(sprintf("mean absolute reconstruction error: %.4f\n", reconstruction_error))
cat("mean recovered memberships by management group:\n")
print(management_summary)
cat("top species per recovered profile:\n")
print(top_species)
