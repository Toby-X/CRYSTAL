# TIMSS Application

This folder contains the cleaned TIMSS application artifacts used by the
CRYSTAL paper workflow.

## Included cleaned data

- `cleaned_data/timss2011_grade8_math_responses.csv`
  620 students by 56 selected TIMSS grade-8 math response variables
- `cleaned_data/timss2011_grade8_covariates.csv`
  620 students by 13 cleaned covariates
- `cleaned_data/timss2011_grade8_question_info.csv`
  Question labels aligned with the 56 response columns
- `cleaned_data/timss2011_grade8_cleaned.rds`
  Bundled R object with `R`, `X`, and `ques.info`

## Provenance

These cleaned artifacts were exported from the locally available workspace file:

- `/Users/zhiyuxu/Programmes/Covariate-Assisted-Spectral-GoM/Application/TIMSS11.RData`

The original raw CRYSTAL repo did not contain the source TIMSS files required
to rebuild this application from scratch, so the cleaned repository stores the
already-cleaned TIMSS bundle directly.

Run the packaged application script:

```bash
Rscript applications/timss/run_timss_application.R
```
