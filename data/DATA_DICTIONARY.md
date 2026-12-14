# Data dictionary for the CRYSTAL real-data applications

## 1. Scandinavian bird abundance data

We supply with the original data dictionary by the data providers in `README_model_validation.txt` from the [Dryad dataset](https://doi.org/10.5061/dryad.bzkh189br).
We use `observations_coarse.csv`, the publicly available version with coarsened survey coordinates.

We select records with `Year == 2008`, and extract the species-abundance columns (columns 17–280, identified by species names). The preprocessing code replaces missing abundance values with zero and retains species with positive counts at at least 5% of the selected survey sites, consistent with the pre-processing code provided by the data-provider. There are no missing abundance values in the inspected 2008 subset, so the replacement step does not alter it.

The resulting table is transposed into a matrix with 122 species as rows and 1,283 survey sites as columns, preserving species-column order and the order of the selected survey records. Each entry is the recorded abundance of a species at a site. This matrix is used to estimate overlapping species habitat associations. Its construction uses `Year` and the species-abundance columns; the other source variables are not required to construct the response matrix. The processed data is also provided in the reproducibility materials.

## 2. TIMSS 2011 mathematics data

Public source of the data: https://timssandpirls.bc.edu/timss2011/international-database.html. The full data dictionary for TIMSS 2011: https://timssandpirls.bc.edu/timss2011/downloads/T11_G8_Codebooks.zip. The official dictionary that directly relates to the data we utilized is `BSATMSM5`. We provide both the pdf format and xls format of the original data dictionary in the reproducibility materials.

We utlize the following the eighth-grade SPSS files `bsaengm5.sav`, `bsausam5.sav`, `bsasgpm5.sav`, `bsaisrm5.sav`, and `bsafinm5.sav`. These files contain labelled student responses. The TIMSS codebook `BSATMSM5.xls` is included because the application uses the cognitive and content domain of each question to construct the known three-domain Q-matrix. The accompanying `timss_usa_var8.csv` is a UTF-8 text file with a byte-order mark, one item identifier per line, no header, and 56 rows. It is a variable-selection list, not a student-response dataset. Its first 26 entries select the mathematics response columns used for analysis.

We select the following a set of 26 mathematics questions for our analysis that is saved in `timss_usa_var8.csv` in the reproducibility materials. For TIMSS, every student is only given a set of the questions, resulting in serious missingness. We remove any student who does not answer every question of this selected set. We identify the Correct answers by value labels containing `CORRECT RESPONSE`, but not `INCORRECT RESPONSE`, or by answer-choice labels ending in `*`. Other retained categories, including omissions where present, are coded as wrong responses. Thus zero means “not scored correct,” and does not exclusively denote an attempted incorrect answer. Structurally unadministered/missing items are excluded through the complete-row filter.

The applied matrix has 2,070 student rows and 26 mathematics-item columns, no missing values, 27,067 ones and 26,753 zeros. Country counts are England 283, USA 726, Singapore 427, Israel 332 and Finland 302. The matrix is used to estimate latent mathematical skills. Country metadata support comparisons of fitted skill proportions.
