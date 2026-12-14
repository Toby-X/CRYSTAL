#!/usr/bin/env Rscript
# Run from reproducibility_materials. Each application fit is serial.
# Multicore settings are unnecessary for this single-dataset analysis.
OUTPUT_DIRECTORY <- "output/application/timss"

# 1. Data reading and preprocessing
read_timss_data <- function(timss_variable_file, timss_raw_directory) {
  selected_variables <- scan(
    timss_variable_file,
    what = character(),
    quiet = TRUE,
    encoding = "UTF-8"
  )
  selected_variables[[1L]] <- sub("^\ufeff", "", selected_variables[[1L]])
  selected_variables <- tolower(selected_variables)

  countries <- c(
    eng = "England",
    usa = "USA",
    sgp = "Singapore",
    isr = "Israel",
    fin = "Finland"
  )
  country_data <- lapply(names(countries), function(country_code) {
    path <- file.path(
      timss_raw_directory,
      paste0("bsa", country_code, "m5.sav")
    )
    result <- haven::read_sav(
      path,
      user_na = TRUE,
      col_select = tidyselect::all_of(toupper(selected_variables))
    )
    names(result) <- tolower(names(result))
    result$.country <- unname(countries[[country_code]])
    result
  })
  combined <- do.call(rbind, country_data)

  # Match the original preprocessing: user-missing response categories remain
  # valid responses, while structurally unadministered items are removed.
  complete_rows <- stats::complete.cases(
    combined[, selected_variables, drop = FALSE]
  )
  combined <- combined[complete_rows, , drop = FALSE]
  combined$.analysis_row <- seq_len(nrow(combined))

  mathematics_variables <- selected_variables[seq_len(26L)]
  response_matrix <- matrix(
    0,
    nrow = nrow(combined),
    ncol = length(mathematics_variables),
    dimnames = list(NULL, mathematics_variables)
  )

  for (column_index in seq_along(mathematics_variables)) {
    R <- combined[[mathematics_variables[[column_index]]]]
    value_labels <- attr(R, "labels")
    label_names <- names(value_labels)

    if (any(grepl("CORRECT RESPONSE", label_names, fixed = TRUE))) {
      correct_values <- value_labels[
        grepl("CORRECT RESPONSE", label_names, fixed = TRUE) &
          !grepl("INCORRECT RESPONSE", label_names, fixed = TRUE)
      ]
    } else {
      correct_values <- value_labels[endsWith(label_names, "*")]
    }
    response_matrix[, column_index] <- as.numeric(
      as.numeric(R) %in% as.numeric(correct_values)
    )
  }


  list(
    R = response_matrix,
    country = combined$.country,
    analysis_row = combined$.analysis_row
  )
}


# 2. Reported intercept fit and alignment to the three known cognitive domains
# The official item-metadata spreadsheet is included with the raw TIMSS inputs.
QUESTION_METADATA_FILE <- "data/raw/timss/BSATMSM5.xls"

run_timss <- function(output_directory = OUTPUT_DIRECTORY,
                      question_metadata_file = QUESTION_METADATA_FILE) {
  required_packages <- c("haven", "tidyselect", "readxl", "RSpectra", "MASS", "clue")
  missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing_packages)) stop("Missing required packages: ", paste(missing_packages, collapse = ", "))
  dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)
  prepared <- read_timss_data("data/raw/timss/timss_usa_var8.csv", "data/raw/timss")
  R <- prepared$R
  source("code/application/timss/CRYSTAL_bernoulli.R")
  if (!file.exists(question_metadata_file)) stop("The reported known-Q analysis requires the original TIMSS question metadata: ", question_metadata_file)
  question.info <- readxl::read_excel(question_metadata_file)
  idx.ques <- which(tolower(question.info$FIELD_NAME) %in% colnames(R))
  ques.info <- question.info$COMMENT1[idx.ques]
  # Construct the three-domain Q-matrix used in the main-paper TIMSS analysis.
  ques.info_content2 <- sub("^.*\\\\([A-Z]+) .*$", "\\1", ques.info)
  ques_info_content2_math <- ques.info_content2[1:26]
  Q_matrix2 <- model.matrix(~ ques_info_content2_math - 1)

  K <- ncol(Q_matrix2)
  R.crystal_int <- CRYSTAL_timss_int(R[, 1:26], K)
  cost_matrix <- matrix(NA, nrow = K, ncol = K)
  Y_target <- t(MASS::ginv(R.crystal_int$A) %*% (R[, 1:26] -
    matrix(rep(R.crystal_int$d, nrow(R)), nrow = nrow(R), byrow = T)))
  for (i in 1:K) {
    for (j in 1:K) {
      result_vec <- R.crystal_int$Theta[, j] * Q_matrix2[, i]
      cost_matrix[i, j] <- mean(abs(Y_target[, j] - result_vec))
    }
  }

  assignment <- clue::solve_LSAP(cost_matrix)
  permutation_order <- order(assignment)
  Q_permuted <- Q_matrix2[, permutation_order]
  R.crystal_int1 <- CRYSTAL_timss_int_Q(R[, 1:26], K, Q_permuted)


  # 3. Save fitted matrices and the appendix count diagnostic, without plots.
  A_row_sum <- rowSums(R.crystal_int1$A)
  R_row_sum <- rowSums(R)
  scatter_df <- data.frame(A_row_sum, R_row_sum)
  Theta.df <- data.frame(cbind(R.crystal_int1$d, R.crystal_int1$Theta))
  rownames(Theta.df) <- paste0(ques.info[1:26], 1:26)
  colnames(Theta.df) <- c("Intercept", paste0("Attribute ", 1:K))
  Theta.df2 <- data.frame(
    Questions = factor(rep(rownames(Theta.df), ncol(Theta.df)), levels = rownames(Theta.df)),
    Profile = factor(rep(colnames(Theta.df), each = nrow(Theta.df))),
    value = as.vector(as.matrix(Theta.df))
  )
  country_codes <- c(England = "eng", USA = "usa", Singapore = "sgp", Israel = "isr", Finland = "fin")
  country <- unname(country_codes[prepared$country])
  summary_df <- do.call(rbind, lapply(unique(country), function(group) {
    A <- R.crystal_int1$A[country == group, , drop = FALSE]
    se <- apply(A, 2, sd) / sqrt(nrow(A))
    data.frame(
      country = group, attribute = paste0("Attribute", seq_len(K)),
      n = nrow(A), proportion = colMeans(A), sd = apply(A, 2, sd), se = se,
      lower_ci = colMeans(A) - 2 * se, upper_ci = colMeans(A) + 2 * se
    )
  }))
  # Preserve the historical 2*SE calculation; the manuscript caption says 1.96.
  saveRDS(
    list(
      fit = R.crystal_int1, alignment_fit = R.crystal_int,
      Q_permuted = Q_permuted, permutation_order = permutation_order,
      country = country, analysis_row = prepared$analysis_row,
      Theta.df2 = Theta.df2, summary_df = summary_df, scatter_df = scatter_df
    ),
    file.path(output_directory, "fit_results.rds")
  )
  invisible(R.crystal_int1)
}

if (sys.nframe() == 0L) run_timss()
