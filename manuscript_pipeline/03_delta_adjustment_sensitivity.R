################################################################################
#   STAGE 3: PATTERN-MIXTURE DELTA-ADJUSTMENT SENSITIVITY ANALYSIS (MNAR)    #
#                                                                              #
#   Follows the delta-adjustment approach documented in                      #
#   quality of life/Imputation Model.docx (Stata "offset" delta-adjustment   #
#   sensitivity reference, citing Ibrahim & Molenberghs, 2009) and           #
#   quality of life/Supplementary Materials_QoL_Nov7.docx section 3(b),      #
#   which cites the same framework plus the TARMOS reporting standard        #
#   (Lee et al., 2021, J Clin Epidemiol).                                    #
#                                                                              #
#   Scope (per PI direction): applied to pain, anxiety, and depression at    #
#   ALL FOUR waves, with an asymmetric delta grid from -1 SD to +2 SD        #
#   (in 0.5 SD steps), reflecting the assumption that participants lost to   #
#   follow-up in this HIV+ chronic-illness cohort plausibly skew toward      #
#   WORSE (higher) pain/anxiety/depression than what MAR-based imputation    #
#   would predict for them -- i.e. informative dropout. Delta = 0 reproduces #
#   the Stage 1 primary (MAR) imputation.                                    #
#                                                                              #
#   Mechanism: mice's `post` processing hook adds delta*SD(observed) to      #
#   each variable's imputed (not observed) values at every iteration, for    #
#   every wave of p30d/GAD7/CESDR_T simultaneously (van Buuren, "Flexible    #
#   Imputation of Missing Data", ch. 5, sensitivity analysis pattern).       #
#                                                                              #
#   Each grid point uses M_SENS = 40 imputations, MAXIT_SENS = 15 (the       #
#   multiple-imputation robustness check uses m = 20, maxit = 10).           #
#                                                                              #
#   Revised 2026-11-15 after the data audit: RI-CLPM estimates are now       #
#   pooled only over imputations with a proper solution (as in              #
#   02_pooled_models.R), instead of over all imputations via lavaan.mi, and #
#   shifted pain values are capped at the 30-day maximum.                    #
################################################################################

suppressPackageStartupMessages({
  library(mice)
  library(lavaan)
  library(lavaan.mi)
  library(semTools)
  library(dplyr)
})

# Project root: set once here (or define HTN_ROOT before sourcing, as
# 00_run_all.R does) -- all other paths are built from it.
if (!exists("HTN_ROOT")) HTN_ROOT <- "path/to/HTN"   # EDIT: folder containing Data/ and "Pain 2/RICLPM_2026/"
out_dir <- file.path(HTN_ROOT, "Pain 2", "RICLPM_2026", "manuscript_pipeline")
f4_wide <- as.data.frame(readRDS(file.path(out_dir, "f4_wide_full.rds")))
imp_config <- readRDS(file.path(out_dir, "imputation_config.rds"))

M_SENS     <- 40  # bumped from 15 -> 40 (matching the primary analysis's m) to check
                   # whether the isolated significant point found at m=15, delta=+0.5
                   # (H3 Depression->Pain, p=.040) is a genuine sensitivity threshold
                   # or Monte Carlo noise from the smaller imputation count.
MAXIT_SENS <- 15
SEED       <- 2026
DELTA_GRID <- seq(-1, 2, by = 0.5)   # in SD units

covariates <- "age + disability + edu3 + marital1_single + identity_gay + race_white + site_philly"

target_vars <- c(paste0("p30d_", 1:4), paste0("GAD7_", 1:4), paste0("CESDR_T_", 1:4))
target_sds <- sapply(target_vars, function(v) sd(f4_wide[[v]], na.rm = TRUE))

# =============================================================================
# SECTION 1: RI-CLPM MODEL SYNTAX (primary hypothesis test only, to keep the
# per-delta model fit fast; this is the model whose 4 key paths -- H1-H4 --
# are the tipping-point targets)
# =============================================================================

riclpm_model <- paste0("
  RIx =~ 1*p30d_1 + 1*p30d_2 + 1*p30d_3 + 1*p30d_4
  RIy =~ 1*GAD7_1 + 1*GAD7_2 + 1*GAD7_3 + 1*GAD7_4
  RIz =~ 1*CESDR_T_1 + 1*CESDR_T_2 + 1*CESDR_T_3 + 1*CESDR_T_4
  wx1 =~ 1*p30d_1
  wx2 =~ 1*p30d_2
  wx3 =~ 1*p30d_3
  wx4 =~ 1*p30d_4
  wy1 =~ 1*GAD7_1
  wy2 =~ 1*GAD7_2
  wy3 =~ 1*GAD7_3
  wy4 =~ 1*GAD7_4
  wz1 =~ 1*CESDR_T_1
  wz2 =~ 1*CESDR_T_2
  wz3 =~ 1*CESDR_T_3
  wz4 =~ 1*CESDR_T_4
  RIx ~~ 0*wx1 + 0*wx2 + 0*wx3 + 0*wx4
  RIy ~~ 0*wy1 + 0*wy2 + 0*wy3 + 0*wy4
  RIz ~~ 0*wz1 + 0*wz2 + 0*wz3 + 0*wz4
  # random intercepts are uncorrelated with ALL within-person components; without these
  # lines auto.cov.y frees RI covariances with the other constructs' wave-4 residuals
  RIx ~~ 0*wy4 + 0*wz4
  RIy ~~ 0*wx4 + 0*wz4
  RIz ~~ 0*wx4 + 0*wy4
  RIx ~~ RIy + RIz
  RIy ~~ RIz
  wx1 ~ 0*1
  wx2 ~ 0*1
  wx3 ~ 0*1
  wx4 ~ 0*1
  wy1 ~ 0*1
  wy2 ~ 0*1
  wy3 ~ 0*1
  wy4 ~ 0*1
  wz1 ~ 0*1
  wz2 ~ 0*1
  wz3 ~ 0*1
  wz4 ~ 0*1
  wx2 ~ ax*wx1 + cxy*wy1 + cxz*wz1
  wx3 ~ ax*wx2 + cxy*wy2 + cxz*wz2
  wx4 ~ ax*wx3 + cxy*wy3 + cxz*wz3
  wy2 ~ ay*wy1 + cyx*wx1 + cyz*wz1
  wy3 ~ ay*wy2 + cyx*wx2 + cyz*wz2
  wy4 ~ ay*wy3 + cyx*wx3 + cyz*wz3
  wz2 ~ az*wz1 + czx*wx1 + czy*wy1
  wz3 ~ az*wz2 + czx*wx2 + czy*wy2
  wz4 ~ az*wz3 + czx*wx3 + czy*wy3
  wx1 ~~ wy1 + wz1
  wy1 ~~ wz1
  wx2 ~~ c12*wy2 + c13*wz2
  wy2 ~~ c23*wz2
  wx3 ~~ c12*wy3 + c13*wz3
  wy3 ~~ c23*wz3
  wx4 ~~ c12*wy4 + c13*wz4
  wy4 ~~ c23*wz4
  p30d_1 ~~ 0*p30d_1
  p30d_2 ~~ 0*p30d_2
  p30d_3 ~~ 0*p30d_3
  p30d_4 ~~ 0*p30d_4
  GAD7_1 ~~ 0*GAD7_1
  GAD7_2 ~~ 0*GAD7_2
  GAD7_3 ~~ 0*GAD7_3
  GAD7_4 ~~ 0*GAD7_4
  CESDR_T_1 ~~ 0*CESDR_T_1
  CESDR_T_2 ~~ 0*CESDR_T_2
  CESDR_T_3 ~~ 0*CESDR_T_3
  CESDR_T_4 ~~ 0*CESDR_T_4
  RIx ~ ", covariates, "
  RIy ~ ", covariates, "
  RIz ~ ", covariates, "
")

# =============================================================================
# SECTION 2: DELTA-ADJUSTED IMPUTATION + MODEL FIT, LOOPED OVER THE GRID
# =============================================================================

hyp_labels <- c(cxy = "H1: Anxiety->Pain", cyx = "H2: Pain->Anxiety",
                 cxz = "H3: Depression->Pain", czx = "H4: Pain->Depression")

run_one_delta <- function(delta) {
  cat("\n---- Delta =", delta, "SD ----\n")
  imp_data <- f4_wide %>% dplyr::select(-PID, -site)

  # Build post-processing expressions: for each target variable, shift only
  # the IMPUTED (not observed) cells by delta * SD(observed), applied at
  # every mice iteration (the standard van Buuren delta-adjustment pattern).
  post <- mice::make.post(imp_data)
  for (v in target_vars) {
    sdv <- target_sds[[v]]
    vmax <- if (grepl("^p30d", v)) 30 else if (grepl("^GAD7", v)) 21 else 30
    post[v] <- sprintf(
      "imp[[j]][, i] <- pmin(pmax(imp[[j]][, i] + %f, 0), %d)", delta * sdv, vmax
    )
  }

  set.seed(SEED)
  imp_d <- tryCatch(
    mice::mice(imp_data, m = M_SENS, maxit = MAXIT_SENS,
               method = imp_config$meth, predictorMatrix = imp_config$pred,
               post = post, seed = SEED, printFlag = FALSE),
    error = function(e) { cat("mice() failed at delta=", delta, ":", conditionMessage(e), "\n"); NULL }
  )
  if (is.null(imp_d)) return(NULL)

  # Fit the RI-CLPM to each imputed dataset and pool only proper solutions
  # with Rubin's rules (same rule as 02_pooled_models.R).
  fits <- lapply(seq_len(M_SENS), function(i) tryCatch(
    suppressWarnings(lavaan(riclpm_model, data = mice::complete(imp_d, i),
                            meanstructure = TRUE, int.ov.free = TRUE, int.lv.free = FALSE,
                            auto.fix.first = TRUE, auto.fix.single = TRUE, auto.var = TRUE,
                            auto.cov.lv.x = TRUE, auto.cov.y = TRUE, estimator = "MLR")),
    error = function(e) NULL))
  proper <- sapply(fits, function(f) !is.null(f) && lavInspect(f, "converged") && isTRUE(lavInspect(f, "post.check")))
  cat("  proper solutions:", sum(proper), "of", M_SENS, "\n")
  pes <- lapply(fits[proper], function(f) parameterEstimates(f, standardized = TRUE))
  dplyr::bind_rows(lapply(names(hyp_labels), function(lab) {
    est <- sapply(pes, function(pe) pe$est[pe$label == lab][1])
    se  <- sapply(pes, function(pe) pe$se[pe$label == lab][1])
    std <- sapply(pes, function(pe) pe$std.all[pe$label == lab][1])
    m <- length(est); qbar <- mean(est); ubar <- mean(se^2); b <- var(est)
    tvar <- ubar + (1 + 1 / m) * b; r <- (1 + 1 / m) * b / ubar
    df <- (m - 1) * (1 + 1 / r)^2
    data.frame(delta = delta, hypothesis = hyp_labels[[lab]], label = lab,
               est = round(qbar, 3), se = round(sqrt(tvar), 3),
               pvalue = round(2 * pt(-abs(qbar / sqrt(tvar)), df), 4),
               std_all = round(mean(std), 3), n_proper = sum(proper), m = M_SENS)
  }))
}

results_list <- lapply(DELTA_GRID, run_one_delta)
delta_results <- dplyr::bind_rows(results_list)

cat("\n===================== DELTA-ADJUSTMENT TIPPING-POINT TABLE (RI-CLPM, H1-H4) =====================\n")
print(delta_results, row.names = FALSE)

# Wide view: one row per path, one column per delta, showing std_all (est) and sig flag
delta_wide <- delta_results %>%
  dplyr::mutate(cell = sprintf("%.3f%s", std_all, ifelse(pvalue < .05, "*", ""))) %>%
  dplyr::select(hypothesis, delta, cell) %>%
  tidyr::pivot_wider(names_from = delta, values_from = cell, names_prefix = "delta_")

cat("\n===================== DELTA-ADJUSTMENT TIPPING-POINT TABLE (wide; * = p<.05) =====================\n")
print(delta_wide, row.names = FALSE)

write.csv(delta_results, file.path(out_dir, sprintf("delta_adjustment_sensitivity_long_m%d.csv", M_SENS)), row.names = FALSE)
write.csv(delta_wide, file.path(out_dir, sprintf("delta_adjustment_sensitivity_wide_m%d.csv", M_SENS)), row.names = FALSE)

cat("\nStage 3 complete (m=", M_SENS, "). Saved delta-adjustment sensitivity tables to:\n", out_dir, "\n", sep = "")
