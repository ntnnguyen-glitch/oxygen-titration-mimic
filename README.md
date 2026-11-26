# Pulse oximetry and FiO2 reduction after arterial hyperoxaemia (MIMIC-IV)

R code for the cohort study "Pulse oximetry and down-titration of inspired oxygen after arterial
hyperoxaemia in mechanically ventilated adults: a retrospective cohort study using the MIMIC-IV database".

## Data

MIMIC-IV v3.1 is available from PhysioNet (https://doi.org/10.13026/kpb9-mt58) to credentialed users
who have completed the required training and signed the data use agreement. No patient data are
included in this repository.

## Requirements

R 4.6.1 with: DBI, duckdb, data.table, sandwich, lmtest, WeightIt, MatchIt, cobalt, survival, cmprsk,
mice, EValue, boot, splines, ggplot2, patchwork, scales, officer, flextable. Package versions used for the
published results are listed in `output/session_info.txt` after a run.

## Running

```
MIMIC_DIR=/path/to/mimic-iv-3.1 DATA_DIR=data OUT_DIR=output Rscript run_all.R
```

`MIMIC_DIR` is the folder that contains `hosp/` and `icu/` as downloaded from PhysioNet.

| Script | Content |
|---|---|
| R/00_setup.R | packages, paths, random seed |
| R/01_extract.R | reads the required MIMIC-IV tables into parquet files |
| R/02_cohort.R | index sample selection, covariates and outcomes |
| R/03_analysis.R | multiple imputation (20 datasets), Cox and Fine-Gray models, weighting, balance, proportional hazards checks, sensitivity analyses |
| R/04_sao2.R | arterial oxygen saturation reported with the index blood gas |
| R/05_figures.R | figures 1-4 and supplementary figures S1-S2 |
| R/06_tables.R | tables 1-3 |

The full run takes about 35 minutes on a desktop computer with 16 GB of memory.
