################################################################################
#                                                                              #
#   HTN COHORT: PAIN, ANXIETY, AND DEPRESSION                                 #
#   Standard CLPM vs. Random-Intercept CLPM (RI-CLPM)                         #
#   GBMSM living with HIV, Hawaii + Philadelphia, waves 1-4                   #
#                                                                              #
#   Purpose: fit a conventional (Hamaker et al., 2015, "type") trivariate     #
#   CLPM alongside its random-intercept counterpart on the identical sample,  #
#   covariates, estimator, and missing-data handling, so that any difference  #
#   in the cross-lagged (within-person) estimates is attributable to the      #
#   RI-CLPM's separation of stable between-person (trait) variance from       #
#   wave-to-wave within-person variance -- not to a change in sample,         #
#   variable coding, or estimation method. This "triangulation" comparison    #
#   is the core analytic logic for the manuscript's methods/results.         #
#                                                                              #
#   Depends on: 01_build_data.R (f4_wide.rds, N = 263, waves 1-4).          #
#                                                                              #
#   Revised 2026-11-15 after the data audit: fixed.x = FALSE so all 263      #
#   participants enter the likelihood (3 with a missing covariate were       #
#   previously dropped), and the wave-1 within-person covariances are now    #
#   estimated freely instead of being constrained equal to the wave 2-4      #
#   innovation covariances (standard RI-CLPM specification).                 #
#                                                                              #
################################################################################

suppressPackageStartupMessages({
  library(lavaan)
  library(dplyr)
})

# Project root: set once here (or define HTN_ROOT before sourcing, as
# 00_run_all.R does) -- all other paths are built from it.
if (!exists("HTN_ROOT")) HTN_ROOT <- "path/to/HTN"   # EDIT: folder containing Data/ and "Pain 2/RICLPM_2026/"
out_dir <- file.path(HTN_ROOT, "Pain 2", "RICLPM_2026")
f4_wide <- as.data.frame(readRDS(file.path(out_dir, "f4_wide.rds")))
f4_wide$age <- f4_wide$age / 10  # age in decades: puts it on a scale closer to the 0/1 covariates (lavaan variance-ratio warning)

# x = pain (p30d), y = anxiety (GAD7), z = depression (CESDR_T); 4 waves.
# Covariates on every random-intercept / every wave (see model syntax below):
covariates <- "age + disability + edu3 + marital1_single + identity_gay + race_white + site_philly"

# =============================================================================
# SECTION 1: MODEL SYNTAX
# =============================================================================

# -----------------------------------------------------------------------------
# 1.1 Standard (conventional) CLPM
# -----------------------------------------------------------------------------
# No random intercepts: autoregressive and cross-lagged paths are estimated
# directly on the observed wave scores. Stability (AR) and cross-lagged (CL)
# paths are constrained equal across waves 2-4 (stationarity), matching the
# RI-CLPM's constraint so the two are directly comparable. Covariates predict
# every wave of every construct (the closest CLPM analogue to "RI ~ covariates"
# in the RI-CLPM, since there is no single trait factor to absorb them here).
# Contemporaneous (same-wave) residual covariances are estimated at every wave.
clpm_model <- paste0("
  # ---- Autoregressive (stability) + cross-lagged paths (stationary) ----
  p30d_2 ~ ax*p30d_1 + cxy*GAD7_1 + cxz*CESDR_T_1
  p30d_3 ~ ax*p30d_2 + cxy*GAD7_2 + cxz*CESDR_T_2
  p30d_4 ~ ax*p30d_3 + cxy*GAD7_3 + cxz*CESDR_T_3

  GAD7_2 ~ ay*GAD7_1 + cyx*p30d_1 + cyz*CESDR_T_1
  GAD7_3 ~ ay*GAD7_2 + cyx*p30d_2 + cyz*CESDR_T_2
  GAD7_4 ~ ay*GAD7_3 + cyx*p30d_3 + cyz*CESDR_T_3

  CESDR_T_2 ~ az*CESDR_T_1 + czx*p30d_1 + czy*GAD7_1
  CESDR_T_3 ~ az*CESDR_T_2 + czx*p30d_2 + czy*GAD7_2
  CESDR_T_4 ~ az*CESDR_T_3 + czx*p30d_3 + czy*GAD7_3

  # ---- Contemporaneous (same-wave) residual covariances ----
  p30d_1 ~~ GAD7_1 + CESDR_T_1
  GAD7_1 ~~ CESDR_T_1
  p30d_2 ~~ GAD7_2 + CESDR_T_2
  GAD7_2 ~~ CESDR_T_2
  p30d_3 ~~ GAD7_3 + CESDR_T_3
  GAD7_3 ~~ CESDR_T_3
  p30d_4 ~~ GAD7_4 + CESDR_T_4
  GAD7_4 ~~ CESDR_T_4

  # ---- Covariates predict every wave (no trait factor to absorb them) ----
  p30d_1 ~ ", covariates, "
  p30d_2 ~ ", covariates, "
  p30d_3 ~ ", covariates, "
  p30d_4 ~ ", covariates, "
  GAD7_1 ~ ", covariates, "
  GAD7_2 ~ ", covariates, "
  GAD7_3 ~ ", covariates, "
  GAD7_4 ~ ", covariates, "
  CESDR_T_1 ~ ", covariates, "
  CESDR_T_2 ~ ", covariates, "
  CESDR_T_3 ~ ", covariates, "
  CESDR_T_4 ~ ", covariates, "
")

# -----------------------------------------------------------------------------
# 1.2 RI-CLPM (Hamaker, Kuiper, & Grasman, 2015)
# -----------------------------------------------------------------------------
# Adds RIx/RIy/RIz random intercepts capturing each person's stable, trait-
# level standing on pain/anxiety/depression; the within-person factors
# (wx*, wy*, wz*) capture wave-to-wave deviations from that trait level, and
# it is only these deviations that carry the autoregressive/cross-lagged
# paths. Covariates predict the random intercepts (trait level) rather than
# every wave directly. Same stationarity constraints and same covariates as
# the standard CLPM above.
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
# SECTION 2: FIT BOTH MODELS (identical sample, estimator, missing-data
# handling: FIML under MAR, robust MLR estimator)
# =============================================================================

fit_clpm <- lavaan(
  model = clpm_model, data = f4_wide, missing = "fiml", estimator = "MLR",
  model.type = "sem", meanstructure = TRUE, int.ov.free = TRUE,
  auto.fix.first = TRUE, auto.fix.single = TRUE, auto.var = TRUE,
  auto.cov.lv.x = TRUE, auto.cov.y = TRUE,
  fixed.x = FALSE  # keep participants with a missing covariate (FIML); default TRUE dropped 3
)

fit_riclpm <- lavaan(
  model = riclpm_model, data = f4_wide, missing = "fiml", estimator = "MLR",
  model.type = "sem", meanstructure = TRUE, int.ov.free = TRUE,
  int.lv.free = FALSE, auto.fix.first = TRUE, auto.fix.single = TRUE,
  auto.var = TRUE, auto.cov.lv.x = TRUE, auto.cov.y = TRUE,
  fixed.x = FALSE  # keep participants with a missing covariate (FIML); default TRUE dropped 3
)

cat("CLPM converged: ", lavInspect(fit_clpm, "converged"), "\n")
cat("RI-CLPM converged: ", lavInspect(fit_riclpm, "converged"), "\n")
cat("CLPM post-hoc check (Heywood cases): ",
    paste(lavInspect(fit_clpm, "post.check")), "\n")
cat("RI-CLPM post-hoc check (Heywood cases): ",
    paste(lavInspect(fit_riclpm, "post.check")), "\n")

# =============================================================================
# SECTION 3: MODEL FIT COMPARISON
# =============================================================================

pull_fit <- function(fit_obj, model_name) {
  fm <- fitMeasures(fit_obj, c("npar", "df", "chisq.scaled", "df.scaled",
                                "pvalue.scaled", "cfi.robust", "tli.robust",
                                "rmsea.robust", "rmsea.ci.lower.robust",
                                "rmsea.ci.upper.robust", "srmr", "aic", "bic"))
  data.frame(model = model_name,
             npar = unname(fm["npar"]), df = unname(fm["df.scaled"]),
             chisq_scaled = unname(fm["chisq.scaled"]), pvalue = unname(fm["pvalue.scaled"]),
             cfi_robust = unname(fm["cfi.robust"]), tli_robust = unname(fm["tli.robust"]),
             rmsea_robust = unname(fm["rmsea.robust"]),
             rmsea_lo = unname(fm["rmsea.ci.lower.robust"]),
             rmsea_hi = unname(fm["rmsea.ci.upper.robust"]),
             srmr = unname(fm["srmr"]), aic = unname(fm["aic"]), bic = unname(fm["bic"])) %>%
    mutate(across(where(is.numeric), ~round(.x, 3)))
}

fit_comparison <- bind_rows(
  pull_fit(fit_clpm, "Standard CLPM (no random intercept)"),
  pull_fit(fit_riclpm, "RI-CLPM (Hamaker et al., 2015)")
)

cat("\n===================== MODEL FIT: CLPM vs RI-CLPM =====================\n")
print(fit_comparison)

# =============================================================================
# SECTION 4: CROSS-LAGGED (WITHIN-PERSON / PROSPECTIVE) PATH COMPARISON
# This is the core triangulation table for the manuscript.
# =============================================================================

extract_paths <- function(fit_obj, model_name) {
  parameterEstimates(fit_obj, standardized = TRUE) %>%
    filter(label %in% c("ax", "ay", "az", "cxy", "cxz", "cyx", "cyz", "czx", "czy")) %>%
    distinct(label, .keep_all = TRUE) %>%
    transmute(model = model_name, label, est = round(est, 3), se = round(se, 3),
              z = round(z, 2), pvalue = round(pvalue, 4), std_all = round(std.all, 3))
}

path_labels <- c(ax = "Pain autoregression", ay = "Anxiety autoregression",
                  az = "Depression autoregression",
                  cxy = "H1: Anxiety(t) -> Pain(t+1)", cyx = "H2: Pain(t) -> Anxiety(t+1)",
                  cxz = "H3: Depression(t) -> Pain(t+1)", czx = "H4: Pain(t) -> Depression(t+1)",
                  cyz = "Depression(t) -> Anxiety(t+1)", czy = "Anxiety(t) -> Depression(t+1)")

path_comparison <- bind_rows(
  extract_paths(fit_clpm, "Standard CLPM"),
  extract_paths(fit_riclpm, "RI-CLPM")
) %>%
  mutate(hypothesis = path_labels[label]) %>%
  select(hypothesis, label, model, est, se, z, pvalue, std_all) %>%
  arrange(label, model)

cat("\n===================== CROSS-LAGGED PATH TRIANGULATION: CLPM vs RI-CLPM =====================\n")
print(path_comparison, row.names = FALSE)

# Side-by-side wide table: does significance/direction change between models?
path_wide <- path_comparison %>%
  select(hypothesis, label, model, std_all, pvalue) %>%
  tidyr::pivot_wider(names_from = model, values_from = c(std_all, pvalue),
                      names_sep = "_") %>%
  mutate(sig_change = ifelse(
    (`pvalue_Standard CLPM` < .05) != (`pvalue_RI-CLPM` < .05),
    "YES -- significance differs between models", "No change"
  ))

cat("\n===================== DOES SIGNIFICANCE CHANGE FROM CLPM TO RI-CLPM? =====================\n")
print(path_wide, row.names = FALSE)

# =============================================================================
# SECTION 5: BETWEEN-PERSON (TRAIT-LEVEL) ASSOCIATIONS -- RI-CLPM ONLY
# (the standard CLPM has no mechanism to estimate this separately from the
# cross-lagged paths above; that absence is itself part of the triangulation
# story -- see methods section)
# =============================================================================

ri_cor <- parameterEstimates(fit_riclpm, standardized = TRUE) %>%
  filter(lhs %in% c("RIx", "RIy", "RIz"), op == "~~", lhs != rhs) %>%
  transmute(pair = paste(lhs, "~~", rhs), est = round(est, 3),
            se = round(se, 3), pvalue = round(pvalue, 4), r = round(std.all, 3))

cat("\n===================== BETWEEN-PERSON (TRAIT) CORRELATIONS (RI-CLPM only) =====================\n")
print(ri_cor, row.names = FALSE)

# =============================================================================
# SECTION 6: SAVE ALL OUTPUTS
# =============================================================================

write.csv(fit_comparison, file.path(out_dir, "CLPM_vs_RICLPM_fit_comparison.csv"), row.names = FALSE)
write.csv(path_comparison, file.path(out_dir, "CLPM_vs_RICLPM_path_comparison_long.csv"), row.names = FALSE)
write.csv(path_wide, file.path(out_dir, "CLPM_vs_RICLPM_path_comparison_wide.csv"), row.names = FALSE)
write.csv(ri_cor, file.path(out_dir, "RICLPM_between_person_correlations.csv"), row.names = FALSE)
saveRDS(fit_clpm, file.path(out_dir, "fit_clpm.rds"))
saveRDS(fit_riclpm, file.path(out_dir, "fit_riclpm.rds"))

cat("\nAll CLPM-vs-RI-CLPM triangulation outputs saved to:\n", out_dir, "\n")
