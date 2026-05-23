args <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", args[grep("^--file=", args)])
script_dir <- if (length(file_arg) > 0) dirname(normalizePath(file_arg)) else getwd()
project_root <- normalizePath(file.path(script_dir, "..", ".."), winslash = "/", mustWork = TRUE)

source(file.path(project_root, "code", "load_crystal.R"))

timss_bundle <- readRDS(file.path(project_root, "applications", "timss", "cleaned_data", "timss2011_grade8_cleaned.rds"))
response_matrix <- timss_bundle$R[, 1:26, drop = FALSE]
question_labels <- timss_bundle$ques.info[1:26]
k <- 3

# This mirrors the smaller TIMSS math slice used in the original exploratory
# analysis while staying lightweight enough for a local open-source example.
fit <- crystal_binary_intercept_sparse_baseline(response = response_matrix, k = k)

reconstruction_error <- mean(abs(response_matrix - matrix(fit$d, nrow = nrow(response_matrix), ncol = ncol(response_matrix), byrow = TRUE) - fit$A %*% t(fit$Theta)))
zero_profile_share <- mean(rowSums(fit$A) == 0)
mean_intercept <- mean(fit$d)
active_q_share <- mean(fit$Q)

cat("TIMSS application example\n")
cat(sprintf("students=%d items=%d k=%d\n", nrow(response_matrix), ncol(response_matrix), k))
cat(sprintf("mean absolute reconstruction error: %.4f\n", reconstruction_error))
cat(sprintf("share of all-zero recovered profiles: %.4f\n", zero_profile_share))
cat(sprintf("mean recovered intercept: %.4f\n", mean_intercept))
cat(sprintf("share of active Q entries: %.4f\n", active_q_share))
cat("first 5 question labels:\n")
print(utils::head(question_labels, 5))
