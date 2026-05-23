# Environment Application

This folder contains the environmental/ecological application path for the
cleaned CRYSTAL repository.

## Provenance

The raw CRYSTAL folder preserved ecological output figures such as
`eco_A_fin.pdf`, `eco_A_mixed.pdf`, and `eco_hm.pdf`, and also depended on the
`vegan` package. The original environment script and raw source data were not
present in the workspace, so this cleaned repository rebuilds the application
around the built-in `vegan::dune` and `vegan::dune.env` ecological datasets.

## Included cleaned data

- `cleaned_data/dune_species.csv`
- `cleaned_data/dune_environment.csv`
- `cleaned_data/dune_cleaned.rds`

Run the packaged application script:

```bash
Rscript applications/environment/run_environment_application.R
```
