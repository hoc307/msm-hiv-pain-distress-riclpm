################################################################################
#                                                                              #
#   MASTER SCRIPT: Reciprocal associations between anxiety, depression, and  #
#   pain among MSM living with HIV (RI-CLPM manuscript)                      #
#                                                                              #
#   Runs the full analysis pipeline in manuscript order. To relocate the     #
#   project, edit HTN_ROOT below -- every script builds its paths from it.   #
#                                                                              #
#   Script                                    Manuscript output              #
#   ---------------------------------------  ------------------------------  #
#   00_recode_functions.R                     Shared import + recode (sourced)#
#   01_build_data.R                           Analytic dataset (N = 263)     #
#   05_table1_descriptives.R                  Table 1                         #
#   HTN_pain_RI_CLPM_model.R                  Tables 2-3 (CLPM vs RI-CLPM)    #
#   04_income_moderation.R                    Table 4 (income moderation)     #
#   manuscript_pipeline/00_import_...R        Scale reliability (Methods);   #
#                                             retention + missingness        #
#                                             predictors (Results)           #
#   manuscript_pipeline/01_imputation.R       MICE-FCS, m = 20 (Sensitivity) #
#   manuscript_pipeline/02_pooled_models.R    MI-pooled CLPM / RI-CLPM /     #
#                                             income models (Sensitivity)    #
#   manuscript_pipeline/03_delta_...R         Delta-adjustment MNAR grid,    #
#                                             m = 40 (Sensitivity)           #
#                                                                              #
#   Requires: R >= 4.6; lavaan, mice, dplyr, tidyr, haven, readxl, psych,    #
#   tibble, writexl, semTools; lavaan.mi (GitHub development build; the CRAN v0.1-1 #
#   fitMeasures() is broken: remotes::install_github("TDJorgensen/lavaan.mi")). #
#                                                                              #
################################################################################

HTN_ROOT <- "path/to/HTN"   # EDIT: folder containing Data/ and "Pain 2/RICLPM_2026/"

RUN_MI    <- TRUE   # multiple imputation + pooled models (several minutes)
RUN_DELTA <- FALSE  # delta-adjustment grid: 7 deltas x m = 40 imputations
                    # (long-running; set TRUE to reproduce Supplement Table E1)

analysis_dir <- file.path(HTN_ROOT, "Pain 2", "RICLPM_2026")

run_step <- function(script) {
  cat("\n\n==================== Running", script, "====================\n")
  t0 <- Sys.time()
  source(file.path(analysis_dir, script), local = new.env(), echo = FALSE)
  cat(sprintf("---- %s finished in %.1f min\n", script, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}

# Primary analysis (FIML)
run_step("01_build_data.R")
run_step("05_table1_descriptives.R")
run_step("HTN_pain_RI_CLPM_model.R")
run_step("04_income_moderation.R")

# Sensitivity analyses
run_step("manuscript_pipeline/00_import_recode_reliability_wide.R")
if (RUN_MI) {
  run_step("manuscript_pipeline/01_imputation.R")
  run_step("manuscript_pipeline/02_pooled_models.R")
  run_step("manuscript_pipeline/02b_mi_fit_by_imputation.R")
}
if (RUN_DELTA) run_step("manuscript_pipeline/03_delta_adjustment_sensitivity.R")

cat("\nPipeline complete.\n")
sessionInfo()
