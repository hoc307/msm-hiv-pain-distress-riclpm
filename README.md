# Anxiety symptoms, depressive symptoms, and pain interference among MSM living with HIV: CLPM and RI-CLPM analysis code

This repository holds the R code for the manuscript *Does Psychological Distress Drive Pain, or Do They Travel Together? A Random-Intercept Cross-Lagged Panel Analysis of Anxiety Symptoms, Depressive Symptoms, and Pain Interference Among Men Who Have Sex With Men Living With HIV*.

The analysis compares a standard cross-lagged panel model (CLPM) with a random-intercept cross-lagged panel model (RI-CLPM). It uses four waves, 6 months apart, from a cohort of 263 MSM living with HIV in Hawaiʻi and Philadelphia. All models are fit in `lavaan` with full-information maximum likelihood and robust (MLR) standard errors.

## Scripts

Run everything from `00_run_all.R`, which sources the scripts below in manuscript order.

| Script | What it does | Manuscript |
|---|---|---|
| `00_recode_functions.R` | Shared import and recode, sourced by both build scripts | Measures |
| `01_build_data.R` | Builds the wide analytic dataset (N = 263) | Participants |
| `05_table1_descriptives.R` | Baseline characteristics | Table 1 |
| `HTN_pain_RI_CLPM_model.R` | CLPM and RI-CLPM, fit comparison, between-person correlations | Tables 2–3, Figures 1–2 |
| `04_income_moderation.R` | Multiple-group RI-CLPM by household income | Table 4 |
| `manuscript_pipeline/00_import_recode_reliability_wide.R` | Scale reliability, retention, and missingness predictors | Measures; Results |
| `manuscript_pipeline/01_imputation.R` | Multiple imputation by chained equations (m = 20, seed 2026) | Sensitivity analysis |
| `manuscript_pipeline/02_pooled_models.R` | CLPM and RI-CLPM pooled over imputed datasets | Supplementary Table S1 |
| `manuscript_pipeline/02b_mi_fit_by_imputation.R` | Robust fit of the RI-CLPM in each imputed dataset | Sensitivity analysis |
| `manuscript_pipeline/03_delta_adjustment_sensitivity.R` | Pattern-mixture delta adjustment (m = 40 per delta) | Sensitivity analysis |
| `manuscript_pipeline/docx_build/export_lag_specific_std.R` | Lag-specific standardized coefficients for the path diagrams | Figures 1–2 |

The delta-adjustment grid is switched off by default (`RUN_DELTA <- FALSE`) because it is long-running.

## Running the code

1. Install R 4.6 or later and the packages `lavaan`, `mice`, `dplyr`, `tidyr`, `haven`, `readxl`, `psych`, `tibble`, `writexl`, and `semTools`.
2. Install the development build of `lavaan.mi`, because `fitMeasures()` is broken in the CRAN release v0.1-1:
   ```r
   remotes::install_github("TDJorgensen/lavaan.mi")
   ```
3. Arrange the folders as below and set `HTN_ROOT` at the top of `00_run_all.R` to the top-level folder:
   ```
   HTN/
   ├── Data/                 survey data files (not included)
   └── Pain 2/
       └── RICLPM_2026/      this repository
   ```
4. Run `source("00_run_all.R")`.

## Data availability

The participant data are not included because they contain sensitive health information. The data that support the findings are available from the corresponding author on reasonable request, subject to approval by the University of Hawaiʻi at Mānoa institutional review board (2018-00508).

## Funding

National Institute on Minority Health and Health Disparities (R01MD013501).

## License

The code is released under the MIT License (see `LICENSE`).
