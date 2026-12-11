################################################################################
# RI-CLPM: Income moderation (<$30k vs >=$30k)
#
# Whole sample (no GBMSM restriction; site-moderation line deprioritized per
# PI direction -- site retained here only as a covariate). Tests whether the
# anxiety<->pain and depression<->pain within-person cross-lagged paths
# differ by household income, replicating and updating the team's prior
# income-moderation approach in
# Pain 2/FULL_run_from_scratch_preferred_bidirectional_confounders_with_models.R
# on the corrected recoding (fixed identity_gay, race_white bugs) and full
# (non-GBMSM-filtered) sample.
################################################################################

suppressPackageStartupMessages({
  library(lavaan)
  library(dplyr)
})

# Project root: set once here (or define HTN_ROOT before sourcing, as
# 00_run_all.R does) -- all other paths are built from it.
if (!exists("HTN_ROOT")) HTN_ROOT <- "path/to/HTN"   # EDIT: folder containing Data/ and "Pain 2/RICLPM_2026/"
out_dir <- file.path(HTN_ROOT, "Pain 2", "RICLPM_2026")
f4_wide <- readRDS(file.path(out_dir, "f4_wide.rds"))
f4_wide <- as.data.frame(f4_wide)
f4_wide$age <- f4_wide$age / 10  # age in decades: puts it on a scale closer to the 0/1 covariates (lavaan variance-ratio warning)
f4_wide$income_group <- factor(f4_wide$income1_high, levels = c(0, 1),
                                labels = c("Low (<$30k)", "High (>=$30k)"))

# income1_high is now the grouping variable, so it's dropped from the RI
# covariate block; site_philly stays in as a covariate (site-moderation was
# deprioritized, but we still want to adjust for the two-site design).
covariates <- "age + disability + edu3 + marital1_single + identity_gay + race_white + site_philly"

build_riclpm_income <- function(cxy, cxz, cyx, cyz, czx, czy) {
  cov_block <- paste0(
    "\n  RIx ~ ", covariates,
    "\n  RIy ~ ", covariates,
    "\n  RIz ~ ", covariates, "\n"
  )
  paste0("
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

  wx2 ~ ax*wx1 + ", cxy, "*wy1 + ", cxz, "*wz1
  wx3 ~ ax*wx2 + ", cxy, "*wy2 + ", cxz, "*wz2
  wx4 ~ ax*wx3 + ", cxy, "*wy3 + ", cxz, "*wz3

  wy2 ~ ay*wy1 + ", cyx, "*wx1 + ", cyz, "*wz1
  wy3 ~ ay*wy2 + ", cyx, "*wx2 + ", cyz, "*wz2
  wy4 ~ ay*wy3 + ", cyx, "*wx3 + ", cyz, "*wz3

  wz2 ~ az*wz1 + ", czx, "*wx1 + ", czy, "*wy1
  wz3 ~ az*wz2 + ", czx, "*wx2 + ", czy, "*wy2
  wz4 ~ az*wz3 + ", czx, "*wx3 + ", czy, "*wy3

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
", cov_block)
}

fit_riclpm_g <- function(model_syntax) {
  lavaan(model = model_syntax, data = f4_wide, group = "income_group",
         missing = "fiml", estimator = "MLR", model.type = "sem",
         meanstructure = TRUE, int.ov.free = TRUE, int.lv.free = FALSE,
         auto.fix.first = TRUE, auto.fix.single = TRUE, auto.var = TRUE,
         auto.cov.lv.x = TRUE, auto.cov.y = TRUE,
         fixed.x = FALSE, em.h1.args = list(max_iter = 20000))
}

# Free: cross-lags allowed to differ by income group
mod_free <- build_riclpm_income(
  cxy = "c(cxy_low, cxy_high)", cxz = "c(cxz_low, cxz_high)",
  cyx = "c(cyx_low, cyx_high)", cyz = "c(cyz_low, cyz_high)",
  czx = "c(czx_low, czx_high)", czy = "c(czy_low, czy_high)"
)
fit_free <- fit_riclpm_g(mod_free)

# Equal: cross-lags constrained equal across income
mod_eq <- build_riclpm_income(cxy = "cxy", cxz = "cxz", cyx = "cyx",
                               cyz = "cyz", czx = "czx", czy = "czy")
fit_eq <- fit_riclpm_g(mod_eq)

pull_fit <- function(fit_obj, model_name) {
  # robust (scaled) indices, consistent with the single-group models in Table 2
  fm <- fitMeasures(fit_obj, c("npar", "df.scaled", "chisq.scaled", "pvalue.scaled", "cfi.robust",
                               "tli.robust", "rmsea.robust", "srmr", "aic", "bic"))
  data.frame(model = model_name, npar = unname(fm["npar"]), df = unname(fm["df.scaled"]),
             chisq_scaled = unname(fm["chisq.scaled"]), pvalue = unname(fm["pvalue.scaled"]),
             cfi_robust = unname(fm["cfi.robust"]), tli_robust = unname(fm["tli.robust"]),
             rmsea_robust = unname(fm["rmsea.robust"]), srmr = unname(fm["srmr"]),
             aic = unname(fm["aic"]), bic = unname(fm["bic"])) %>%
    mutate(across(where(is.numeric), ~round(.x, 3)))
}

cat("\n===================== INCOME MODERATION: FIT COMPARISON =====================\n")
fit_tbl <- bind_rows(pull_fit(fit_eq, "Cross-lags EQUAL across income"),
                      pull_fit(fit_free, "Cross-lags FREE by income"))
print(fit_tbl)

cat("\n----- LRT: do cross-lagged (reciprocal) effects differ by income? -----\n")
lrt <- lavTestLRT(fit_eq, fit_free)
print(lrt)

cat("\n===================== CROSS-LAGGED ESTIMATES BY INCOME (free model) =====================\n")
pe <- parameterEstimates(fit_free, standardized = TRUE)
income_labels <- c(
  cxy_low="H1 Anxiety->Pain (Low income)",   cxy_high="H1 Anxiety->Pain (High income)",
  cxz_low="H3 Depression->Pain (Low income)", cxz_high="H3 Depression->Pain (High income)",
  cyx_low="H2 Pain->Anxiety (Low income)",    cyx_high="H2 Pain->Anxiety (High income)",
  czx_low="H4 Pain->Depression (Low income)", czx_high="H4 Pain->Depression (High income)"
)
tbl <- pe %>% filter(label %in% names(income_labels)) %>% distinct(label, .keep_all = TRUE) %>%
  transmute(hypothesis = income_labels[label], est = round(est,3), se = round(se,3),
            pvalue = round(pvalue,4), std_all = round(std.all,3)) %>%
  arrange(hypothesis)
print(tbl, row.names = FALSE)

# Individual Wald tests for each path's low-vs-high income difference
cat("\n----- Wald tests: low vs high income difference, per path -----\n")
wald_res <- lapply(list(
  "H1 Anxiety->Pain"    = "cxy_low == cxy_high",
  "H3 Depression->Pain" = "cxz_low == cxz_high",
  "H2 Pain->Anxiety"    = "cyx_low == cyx_high",
  "H4 Pain->Depression" = "czx_low == czx_high"
), function(constr) lavTestWald(fit_free, constraints = constr))
for (nm in names(wald_res)) {
  cat(sprintf("%-22s chisq=%.3f, df=%d, p=%.4f\n", nm,
              wald_res[[nm]]$stat, wald_res[[nm]]$df, wald_res[[nm]]$p.value))
}

write.csv(fit_tbl, file.path(out_dir, "riclpm_income_fit_table.csv"), row.names = FALSE)
write.csv(tbl, file.path(out_dir, "riclpm_income_moderation_estimates.csv"), row.names = FALSE)
saveRDS(fit_free, file.path(out_dir, "fit_income_free.rds"))
saveRDS(fit_eq, file.path(out_dir, "fit_income_eq.rds"))

cat("\nSaved income moderation outputs to:", out_dir, "\n")
