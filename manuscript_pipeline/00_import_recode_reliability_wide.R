################################################################################
#                                                                              #
#   HTN COHORT: PAIN, ANXIETY, DEPRESSION -- FULL ANALYSIS WORKFLOW           #
#   STAGE 0: Import (SPSS) -> Recode -> Scale Reliability -> Wide Reshape ->  #
#            Missingness Diagnostics                                         #
#                                                                              #
#   GBMSM living with HIV, Hawaii + Philadelphia, waves 1-4. Whole recruited  #
#   sample (no sexual-identity restriction, per PI direction).               #
#                                                                              #
#   Corrects two coding bugs present in the earlier                          #
#   Data/[2025.12.14] HTN DA-Pain.R script:                                  #
#     1. identity_gay used sex_ID==2 (codebook: 1=gay, 2=bisexual, ...) --   #
#        fixed to sex_ID==1.                                                 #
#     2. race_white used a merge artifact (ETHN_1.x, a "Black" ethnicity     #
#        checkbox item) instead of the proper Race (Single) field --  fixed. #
#                                                                              #
#   Item-level scale data (verified in the 2026-11-15 audit):                #
#     - GAD-7 items GAD_1..GAD_7 stored 1-4; total = sum - 7 (0-21)          #
#     - CESD-10 items CESDR_1..CESDR_10 stored 0-3, items 5 and 8 already    #
#       reverse-scored; total = sum (0-30)                                   #
#     - Pain (p30d = HRQOL_5_1) is a single item; no alpha applicable.       #
#                                                                              #
################################################################################

suppressPackageStartupMessages({
  library(haven)
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(psych)
})

# Project root: set once here (or define HTN_ROOT before sourcing, as
# 00_run_all.R does) -- all other paths are built from it.
if (!exists("HTN_ROOT")) HTN_ROOT <- "path/to/HTN"   # EDIT: folder containing Data/ and "Pain 2/RICLPM_2026/"
data_dir <- file.path(HTN_ROOT, "Data")
out_dir  <- file.path(HTN_ROOT, "Pain 2", "RICLPM_2026", "manuscript_pipeline")

# =============================================================================
# SECTIONS 1-3: IMPORT, MERGE, RECODE (shared with ../01_build_data.R; see
# ../00_recode_functions.R for the data-audit corrections of 2026-11-15)
# =============================================================================

source(file.path(HTN_ROOT, "Pain 2", "RICLPM_2026", "00_recode_functions.R"))
f <- htn_import_recode(data_dir)
cat("Recoded N rows:", nrow(f), " | unique PID:", length(unique(f$PID)), "\n")

# =============================================================================
# SECTION 4: SCALE RELIABILITY (Cronbach's alpha), BY WAVE
# =============================================================================

gad_items   <- paste0("GAD_", 1:7)
cesdr_items <- paste0("CESDR_", 1:10)

reliability_by_wave <- function(f, items, wave) {
  d <- f %>% dplyr::filter(Timepoint == as.character(wave)) %>% dplyr::select(dplyr::all_of(items))
  d <- as.data.frame(lapply(d, function(x) as.numeric(x)))
  n_complete <- sum(complete.cases(d))
  if (n_complete < 10) return(data.frame(wave = wave, alpha = NA, n = n_complete))
  # check.keys = TRUE lets psych::alpha auto-detect and reverse-score any
  # negatively-keyed items (e.g., CESDR "I felt hopeful"/"I was happy") based
  # on item-total correlation, regardless of how they are stored upstream.
  a <- suppressWarnings(psych::alpha(d, check.keys = TRUE))
  data.frame(wave = wave, alpha = round(a$total$raw_alpha, 3),
             alpha_std = round(a$total$std.alpha, 3), n = n_complete)
}

reliability_tbl <- bind_rows(
  bind_rows(lapply(1:4, function(w) reliability_by_wave(f, gad_items, w))) %>% mutate(scale = "GAD-7 (anxiety)"),
  bind_rows(lapply(1:4, function(w) reliability_by_wave(f, cesdr_items, w))) %>% mutate(scale = "CESD-10 (depression)")
) %>% dplyr::select(scale, wave, alpha, alpha_std, n)

cat("\n===================== SCALE RELIABILITY (Cronbach's alpha) BY WAVE =====================\n")
print(reliability_tbl, row.names = FALSE)
cat("\nNote: Pain (p30d = HRQOL_5_1) is a single item ('number of days with pain,\n",
    "past 30 days'); internal-consistency reliability is not applicable.\n", sep = "")

write.csv(reliability_tbl, file.path(out_dir, "scale_reliability_by_wave.csv"), row.names = FALSE)

# =============================================================================
# SECTION 5: AUXILIARY VARIABLES FOR IMPUTATION (broad set, mirrors the
# auxiliary-variable strategy documented in quality of life/Imputation_logbook_QoL.docx
# and quality of life/Supplementary Materials_QoL_Nov7.docx)
# =============================================================================

# Substance-use auxiliary sum (raw sum of 4 substance-use indicator items;
# a simple auxiliary predictor, not a scored clinical measure)
f$su_sum_aux <- f$SU_4 + f$SU_5 + f$SU_6 + f$SU_7

aux_time_varying <- c(
  "EOD8UNFAIR_SUM", "EOD10DAILY_SUM", "EOD9ITEM_SUM",   # everyday discrimination
  "HRQOL_6_1", "HRQOL_7_1", "HRQOL_8_1", "HRQOL_9_1",   # other HRQOL distress-days items
  "HOPE_1", "VL_1", "VL_2", "SN_1",                     # hope, viral load, social network
  "PSS_T", "MSPSS_T", "BRCS_T", "IHS_M",                # stress, support, coping, internalized stigma
  "su_sum_aux"
)
aux_time_invariant <- c(
  "ETIGeneral_SUM", "ETIPhysical_SUM", "ETIEmotional_SUM", "ETISexual_SUM",  # early trauma inventory
  "Born", "Mail_ADD_5"
)

cat("\nAuxiliary (time-varying) variables confirmed present:\n")
print(aux_time_varying %in% names(f))
cat("Auxiliary (time-invariant) variables confirmed present:\n")
print(aux_time_invariant %in% names(f))

# =============================================================================
# SECTION 6: FILTER TO TIMEPOINTS 1-4, RESHAPE TO WIDE
# =============================================================================

f4 <- f %>% dplyr::filter(Timepoint %in% as.character(1:4)) %>% droplevels()

cat("\nSample sizes by timepoint:\n")
print(table(f4$Timepoint))

demographics <- f4 %>%
  dplyr::filter(Timepoint == "1") %>%
  dplyr::select(
    PID, income1_high, age, disability, edu3, marital1_single,
    identity_gay, identity_bi, race_white, site_philly, site,
    dplyr::all_of(aux_time_invariant)
  )

time_varying <- f4 %>%
  dplyr::select(PID, Timepoint, p30d, CESDR_T, GAD7, dplyr::all_of(aux_time_varying)) %>%
  tidyr::pivot_wider(
    id_cols = PID, names_from = Timepoint,
    values_from = c(p30d, CESDR_T, GAD7, dplyr::all_of(aux_time_varying)),
    names_sep = "_"
  )

f4_wide <- dplyr::right_join(demographics, time_varying, by = "PID")

# Strip haven/SPSS labelled class (mice cannot handle haven_labelled columns);
# convert to plain numeric, preserving the underlying numeric codes.
f4_wide <- f4_wide %>%
  dplyr::mutate(dplyr::across(dplyr::where(haven::is.labelled), ~ as.numeric(haven::zap_labels(.))))

cat("\n===== Final analytic dataset =====\n")
cat("Total participants:", nrow(f4_wide), "| Variables:", ncol(f4_wide), "\n")

wave_n <- sapply(c("p30d", "CESDR_T", "GAD7"), function(v) {
  sapply(1:4, function(w) sum(!is.na(f4_wide[[paste0(v, "_", w)]])))
})
rownames(wave_n) <- paste0("T", 1:4)
cat("\nNon-missing N by wave and variable (core CLPM variables):\n"); print(wave_n)

# =============================================================================
# SECTION 7: MISSINGNESS DIAGNOSTICS
# =============================================================================

# 7.1 Attrition table
attrition_tbl <- data.frame(
  wave = 1:4,
  n_with_pain_data = sapply(1:4, function(w) sum(!is.na(f4_wide[[paste0("p30d_", w)]]))),
  pct_of_baseline = round(100 * sapply(1:4, function(w) sum(!is.na(f4_wide[[paste0("p30d_", w)]]))) /
                             sum(!is.na(f4_wide$p30d_1)), 1)
)
cat("\n===================== ATTRITION TABLE =====================\n")
print(attrition_tbl, row.names = FALSE)

# 7.2 Predictors of dropout at each follow-up wave (logistic regression of a
# "missing this wave's core triad" indicator on baseline covariates + baseline
# clinical measures), mirroring the tbl_uvregression()-style dropout-predictor
# analysis in quality of life/Quality of life HTN.R
covariates_dropout <- c("age", "disability", "edu3", "marital1_single",
                         "identity_gay", "race_white", "site_philly",
                         "income1_high", "p30d_1", "GAD7_1", "CESDR_T_1")

dropout_predictors <- list()
for (w in 2:4) {
  miss_w <- is.na(f4_wide[[paste0("p30d_", w)]]) | is.na(f4_wide[[paste0("GAD7_", w)]]) |
    is.na(f4_wide[[paste0("CESDR_T_", w)]])
  d <- f4_wide %>% dplyr::select(dplyr::all_of(covariates_dropout))
  d$miss <- as.integer(miss_w)
  res <- lapply(covariates_dropout, function(v) {
    fmla <- as.formula(paste0("miss ~ ", v))
    m <- tryCatch(glm(fmla, data = d, family = binomial), error = function(e) NULL)
    if (is.null(m) || nrow(summary(m)$coefficients) < 2) return(NULL)
    co <- summary(m)$coefficients[2, ]
    data.frame(wave = w, predictor = v, OR = round(exp(co["Estimate"]), 2),
               p = round(co["Pr(>|z|)"], 4))
  })
  dropout_predictors[[w]] <- bind_rows(res)
}
dropout_predictors_tbl <- bind_rows(dropout_predictors)

cat("\n===================== PREDICTORS OF DROPOUT (univariable logistic, OR) =====================\n")
print(dropout_predictors_tbl, row.names = FALSE)
cat("\nSignificant (p<.05) predictors of missingness by wave:\n")
print(dropout_predictors_tbl %>% dplyr::filter(p < .05), row.names = FALSE)

write.csv(attrition_tbl, file.path(out_dir, "attrition_table.csv"), row.names = FALSE)
write.csv(dropout_predictors_tbl, file.path(out_dir, "dropout_predictors_table.csv"), row.names = FALSE)

# =============================================================================
# SECTION 8: SAVE
# =============================================================================

saveRDS(f4_wide, file.path(out_dir, "f4_wide_full.rds"))
saveRDS(list(aux_time_varying = aux_time_varying, aux_time_invariant = aux_time_invariant,
             covariates_dropout = covariates_dropout),
        file.path(out_dir, "variable_lists.rds"))

cat("\nStage 0 complete. Saved f4_wide_full.rds, variable_lists.rds, and diagnostic tables to:\n", out_dir, "\n")
