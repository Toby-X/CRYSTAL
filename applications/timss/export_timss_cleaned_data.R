args <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", args[grep("^--file=", args)])
script_dir <- if (length(file_arg) > 0) dirname(normalizePath(file_arg)) else getwd()
app_root <- normalizePath(script_dir, winslash = "/", mustWork = TRUE)

# This script exists for provenance. The cleaned CSV and RDS files are already
# included in the repository, but this shows the exact export shape used here.
source_rdata <- "/Users/zhiyuxu/Programmes/Covariate-Assisted-Spectral-GoM/Application/TIMSS11.RData"
if (!file.exists(source_rdata)) {
  stop("TIMSS11.RData was not found in the local workspace.")
}

load(source_rdata)
output_dir <- file.path(app_root, "cleaned_data")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

write.csv(as.data.frame(R), file.path(output_dir, "timss2011_grade8_math_responses.csv"), row.names = FALSE)
write.csv(as.data.frame(X), file.path(output_dir, "timss2011_grade8_covariates.csv"), row.names = FALSE)
write.csv(data.frame(question = ques.info, stringsAsFactors = FALSE), file.path(output_dir, "timss2011_grade8_question_info.csv"), row.names = FALSE)
saveRDS(list(R = R, X = X, ques.info = ques.info), file.path(output_dir, "timss2011_grade8_cleaned.rds"))

cat("Exported TIMSS cleaned data to applications/timss/cleaned_data.\n")
