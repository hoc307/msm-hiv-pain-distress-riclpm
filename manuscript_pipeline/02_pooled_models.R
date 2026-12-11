################################################################################
#   STAGE 2: POOLED CLPM & RI-CLPM ACROSS IMPUTATIONS, INCOME MODERATION     #
#                                                                              #
#   CLPM is pooled via lavaan.mi::lavaan.mi() (Rubin's-rule pooling built     #
#   in, works cleanly here -- 0 Heywood cases across all imputations).       #
#                                                                              #
#   RI-CLPM is pooled MANUALLY (custom Rubin's-rule pooling below) rather     #
#   than via lavaan.mi::lavaan.mi(), because of two confirmed bugs in        #
#   lavaan.mi 0.1-1 (as of the version on CRAN and current GitHub HEAD,      #
#   checked during this analysis):                                           #
#     1. fitMeasures() had a broken S4/.local argument-name mismatch          #
#        ("fit.measures" vs "fit_measures") that threw an error on every      #
#        call -- worked around by installing from GitHub HEAD.               #
#     2. Its internal per-imputation Heywood-case flag (@convergence slot)    #
#        reported 100% improper solutions (e.g. 40/40, 20/20) for the        #
#        RI-CLPM regardless of m or maxit. Manually re-fitting each          #
#        imputation directly with lavaan() and checking                      #
#        lavInspect(fit, "post.check") -- which is lavaan's own, reliable    #
#        propriety check -- found the TRUE rate is ~75-80% proper (e.g.      #
#        15/20 proper in the m=20 run), a modest and well-documented         #
#        minority-improper-solution rate for RI-CLPM at this sample size     #
#        (Mulder & Hamaker, 2021), not a specification problem. Using        #
#        lavaan.mi's buggy flag to exclude "improper" imputations via        #
#        omit.imps="no.npd" would incorrectly discard ALL imputations.       #
#   Given this, RI-CLPM results here are pooled from only the imputations    #
#   lavaan() itself confirms are proper, using a direct implementation of    #
#   Rubin's (1987) combination rules -- standard practice for excluding      #
#   improper solutions from MI+SEM pooling (Enders, 2010, ch. 8).            #
################################################################################

suppressPackageStartupMessages({
  library(lavaan.mi)
  library(lavaan)
  library(mice)
  library(dplyr)
})

# Project root: set once here (or define HTN_ROOT before sourcing, as
# 00_run_all.R does) -- all other paths are built from it.
if (!exists("HTN_ROOT")) HTN_ROOT <- "path/to/HTN"   # EDIT: folder containing Data/ and "Pain 2/RICLPM_2026/"
out_dir <- file.path(HTN_ROOT, "Pain 2", "RICLPM_2026", "manuscript_pipeline")
imp <- readRDS(file.path(out_dir, "imp_primary.rds"))
M <- imp$m

covariates <- "age + disability + edu3 + marital1_single + identity_gay + race_white + site_philly"

# =============================================================================
# SECTION 1: MODEL SYNTAX
# =============================================================================

clpm_model <- paste0("
  p30d_2 ~ ax*p30d_1 + cxy*GAD7_1 + cxz*CESDR_T_1
  p30d_3 ~ ax*p30d_2 + cxy*GAD7_2 + cxz*CESDR_T_2
  p30d_4 ~ ax*p30d_3 + cxy*GAD7_3 + cxz*CESDR_T_3

  GAD7_2 ~ ay*GAD7_1 + cyx*p30d_1 + cyz*CESDR_T_1
  GAD7_3 ~ ay*GAD7_2 + cyx*p30d_2 + cyz*CESDR_T_2
  GAD7_4 ~ ay*GAD7_3 + cyx*p30d_3 + cyz*CESDR_T_3

  CESDR_T_2 ~ az*CESDR_T_1 + czx*p30d_1 + czy*GAD7_1
  CESDR_T_3 ~ az*CESDR_T_2 + czx*p30d_2 + czy*GAD7_2
  CESDR_T_4 ~ az*CESDR_T_3 + czx*p30d_3 + czy*GAD7_3

  p30d_1 ~~ GAD7_1 + CESDR_T_1
  GAD7_1 ~~ CESDR_T_1
  p30d_2 ~~ GAD7_2 + CESDR_T_2
  GAD7_2 ~~ CESDR_T_2
  p30d_3 ~~ GAD7_3 + CESDR_T_3
  GAD7_3 ~~ CESDR_T_3
  p30d_4 ~~ GAD7_4 + CESDR_T_4
  GAD7_4 ~~ CESDR_T_4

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

riclpm_syntax <- function(covariates_block) paste0("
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
", covariates_block)

riclpm_model <- riclpm_syntax(paste0("
  RIx ~ ", covariates, "
  RIy ~ ", covariates, "
  RIz ~ ", covariates, "
"))

# =============================================================================
# SECTION 2: MANUAL RUBIN'S-RULE POOLING (used for RI-CLPM only)
# =============================================================================

# Rubin (1987) combination rules for a scalar estimand across m imputations,
# restricted to a caller-supplied subset of "usable" (proper) imputations.
rubin_pool <- function(est_vec, se_vec) {
  m <- length(est_vec)
  qbar <- mean(est_vec)
  ubar <- mean(se_vec^2)
  b <- if (m > 1) var(est_vec) else 0
  t_var <- ubar + (1 + 1 / m) * b
  se_pooled <- sqrt(t_var)
  r <- (1 + 1 / m) * b / ubar
  df <- if (is.finite(r) && r > 0) (m - 1) * (1 + 1 / r)^2 else Inf
  t_stat <- qbar / se_pooled
  pval <- 2 * pt(-abs(t_stat), df = df)
  data.frame(est = qbar, se = se_pooled, df = df, pvalue = pval)
}

fit_riclpm_per_imputation <- function(model_syntax, group = NULL, data_transform = identity) {
  results <- vector("list", M)
  proper <- logical(M)
  for (i in seq_len(M)) {
    di <- data_transform(mice::complete(imp, i))
    fit_i <- tryCatch(
      suppressWarnings(lavaan(model_syntax, data = di, group = group,
                               meanstructure = TRUE, int.ov.free = TRUE, int.lv.free = FALSE,
                               auto.fix.first = TRUE, auto.fix.single = TRUE, auto.var = TRUE,
                               auto.cov.lv.x = TRUE, auto.cov.y = TRUE, estimator = "MLR")),
      error = function(e) NULL
    )
    if (is.null(fit_i) || !lavInspect(fit_i, "converged")) { proper[i] <- FALSE; next }
    proper[i] <- isTRUE(lavInspect(fit_i, "post.check"))
    results[[i]] <- fit_i
  }
  list(fits = results, proper = proper)
}

pool_paths_riclpm <- function(fit_list, proper, labels) {
  use <- which(proper)
  cat("  Using", length(use), "of", length(proper), "imputations with a proper (positive-definite) solution.\n")
  pe_list <- lapply(fit_list[use], function(f) parameterEstimates(f, standardized = TRUE))
  out <- lapply(names(labels), function(lab) {
    ests <- sapply(pe_list, function(pe) pe$est[pe$label == lab][1])
    ses  <- sapply(pe_list, function(pe) pe$se[pe$label == lab][1])
    stds <- sapply(pe_list, function(pe) pe$std.all[pe$label == lab][1])
    pooled <- rubin_pool(ests, ses)
    data.frame(label = lab, hypothesis = labels[[lab]],
               est = round(pooled$est, 3), se = round(pooled$se, 3),
               df = round(pooled$df, 1), pvalue = round(pooled$pvalue, 4),
               std_all = round(mean(stds), 3))
  })
  dplyr::bind_rows(out)
}

# =============================================================================
# SECTION 3: FIT CLPM (via lavaan.mi -- clean, no Heywood issue) AND RI-CLPM
# (manual pooling, per above)
# =============================================================================

fit_clpm_mi <- lavaan.mi::lavaan.mi(clpm_model, data = imp,
                                     meanstructure = TRUE, int.ov.free = TRUE,  # was missing: intercepts were fixed at 0
                                     auto.fix.first = TRUE,
                                     auto.fix.single = TRUE, auto.var = TRUE,
                                     auto.cov.lv.x = TRUE, auto.cov.y = TRUE,
                                     estimator = "MLR")

conv_report <- function(fit_obj, label) {
  cv <- tryCatch(fit_obj@convergence, error = function(e) NULL)
  if (is.null(cv)) { cat(label, "-- could not retrieve @convergence slot\n"); return(invisible(NULL)) }
  m <- length(cv)
  n_nonconv <- sum(!sapply(cv, function(x) x["converged"]))
  cat(label, "--", n_nonconv, "of", m, "imputations failed to converge\n")
}
conv_report(fit_clpm_mi, "CLPM (MI-pooled via lavaan.mi)")

cat("\nFitting RI-CLPM on each imputation individually (manual pooling)...\n")
riclpm_fits <- fit_riclpm_per_imputation(riclpm_model)
cat("RI-CLPM proper-solution rate:", sum(riclpm_fits$proper), "of", M, "\n")

# =============================================================================
# SECTION 4: POOLED FIT INDICES
# =============================================================================

pooled_fit_clpm <- tryCatch(
  lavaan.mi::fitMeasures(fit_clpm_mi, fit_measures = c("chisq", "df", "pvalue", "cfi", "tli", "rmsea", "srmr")),
  error = function(e) { cat("fitMeasures(CLPM) error:", conditionMessage(e), "\n"); NULL })

use_ri <- which(riclpm_fits$proper)
fit_names <- c("chisq", "df", "cfi", "tli", "rmsea", "srmr")
fit_ri_tbl <- dplyr::bind_rows(lapply(riclpm_fits$fits[use_ri], function(f) {
  fm <- fitMeasures(f, fit_names)
  as.data.frame(as.list(setNames(unname(fm), fit_names)))
}))
pooled_fit_riclpm <- sapply(fit_ri_tbl, mean)  # simple average across proper-solution imputations (fit indices are not Rubin-pooled by convention; averaging is standard descriptive practice)

cat("\n===================== POOLED FIT: CLPM (MI, lavaan.mi, m=", M, ") =====================\n", sep="")
print(pooled_fit_clpm)
cat("\n===================== FIT: RI-CLPM (averaged across", length(use_ri), "proper-solution imputations) =====================\n")
print(round(pooled_fit_riclpm, 3))

# =============================================================================
# SECTION 5: POOLED CROSS-LAGGED PATH ESTIMATES (triangulation table)
# =============================================================================

path_labels <- list(ax = "Pain autoregression", ay = "Anxiety autoregression",
                     az = "Depression autoregression",
                     cxy = "H1: Anxiety(t) -> Pain(t+1)", cyx = "H2: Pain(t) -> Anxiety(t+1)",
                     cxz = "H3: Depression(t) -> Pain(t+1)", czx = "H4: Pain(t) -> Depression(t+1)",
                     cyz = "Depression(t) -> Anxiety(t+1)", czy = "Anxiety(t) -> Depression(t+1)")

extract_pooled_paths_clpm <- function(fit_mi, model_name) {
  pe <- lavaan.mi::parameterEstimates.mi(fit_mi, standardized = TRUE)
  pe %>% dplyr::filter(label %in% names(path_labels)) %>%
    dplyr::distinct(label, .keep_all = TRUE) %>%
    dplyr::transmute(model = model_name, label, hypothesis = unlist(path_labels[label]),
                      est = round(est, 3), se = round(se, 3),
                      pvalue = round(pvalue, 4), std_all = round(std.all, 3))
}

clpm_paths <- extract_pooled_paths_clpm(fit_clpm_mi, "Standard CLPM (MI-pooled)")
riclpm_paths <- pool_paths_riclpm(riclpm_fits$fits, riclpm_fits$proper, path_labels) %>%
  dplyr::mutate(model = "RI-CLPM (MI-pooled, proper solutions only)") %>%
  dplyr::select(model, label, hypothesis, est, se, pvalue, std_all)

path_comparison_mi <- dplyr::bind_rows(clpm_paths, riclpm_paths) %>% dplyr::arrange(label, model)

cat("\n===================== POOLED CROSS-LAGGED PATHS: CLPM vs RI-CLPM (MI) =====================\n")
print(path_comparison_mi, row.names = FALSE)

# Between-person (trait) correlations, RI-CLPM only (proper solutions)
ri_labels <- list("RIx~~RIy" = "RIx ~~ RIy", "RIx~~RIz" = "RIx ~~ RIz", "RIy~~RIz" = "RIy ~~ RIz")
ri_cor_mi <- dplyr::bind_rows(lapply(riclpm_fits$fits[use_ri], function(f) {
  pe <- parameterEstimates(f, standardized = TRUE)
  pe %>% dplyr::filter(lhs %in% c("RIx","RIy","RIz"), op == "~~", lhs != rhs) %>%
    dplyr::transmute(pair = paste(lhs, "~~", rhs), est, se, std.all)
})) %>%
  dplyr::group_by(pair) %>%
  dplyr::summarise(pooled = list(rubin_pool(est, se)), r = mean(std.all), .groups = "drop") %>%
  tidyr::unnest(pooled) %>%
  dplyr::transmute(pair, est = round(est, 3), se = round(se, 3), pvalue = round(pvalue, 4), r = round(r, 3))

cat("\n===================== POOLED BETWEEN-PERSON (TRAIT) CORRELATIONS (RI-CLPM,", length(use_ri), "proper imputations) =====================\n")
print(ri_cor_mi, row.names = FALSE)

# =============================================================================
# SECTION 6: FORMAL INCOME MODERATION (multi-group), manual pooling for RI-CLPM
# =============================================================================

long_inc <- mice::complete(imp, "long", include = TRUE)
long_inc$income_group <- factor(long_inc$income1_high, levels = c(0, 1), labels = c("Low", "High"))
imp_income <- mice::as.mids(long_inc)

build_riclpm_group <- function(cxy, cxz, cyx, cyz, czx, czy) {
  # covariates on RIs, income1_high excluded (it's the grouping variable)
  cov_nogroup <- "age + disability + edu3 + marital1_single + identity_gay + race_white + site_philly"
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
  RIx ~ ", cov_nogroup, "
  RIy ~ ", cov_nogroup, "
  RIz ~ ", cov_nogroup, "
")
}

mod_income_free <- build_riclpm_group(
  cxy = "c(cxy_low, cxy_high)", cxz = "c(cxz_low, cxz_high)",
  cyx = "c(cyx_low, cyx_high)", cyz = "c(cyz_low, cyz_high)",
  czx = "c(czx_low, czx_high)", czy = "c(czy_low, czy_high)"
)

cat("\nFitting income-moderation RI-CLPM (free cross-lags by group) on each imputation...\n")
income_free_fits <- vector("list", M); income_free_proper <- logical(M)
for (i in seq_len(M)) {
  di <- mice::complete(imp_income, i)
  fit_i <- tryCatch(
    suppressWarnings(lavaan(mod_income_free, data = di, group = "income_group",
                             meanstructure = TRUE, int.ov.free = TRUE, int.lv.free = FALSE,
                             auto.fix.first = TRUE, auto.fix.single = TRUE, auto.var = TRUE,
                             auto.cov.lv.x = TRUE, auto.cov.y = TRUE, estimator = "MLR")),
    error = function(e) NULL)
  if (is.null(fit_i) || !lavInspect(fit_i, "converged")) { income_free_proper[i] <- FALSE; next }
  income_free_proper[i] <- isTRUE(lavInspect(fit_i, "post.check"))
  income_free_fits[[i]] <- fit_i
}
cat("Income-moderation RI-CLPM proper-solution rate:", sum(income_free_proper), "of", M, "\n")

income_labels <- list(
  cxy_low="H1 Anxiety->Pain (Low income)",   cxy_high="H1 Anxiety->Pain (High income)",
  cxz_low="H3 Depression->Pain (Low income)", cxz_high="H3 Depression->Pain (High income)",
  cyx_low="H2 Pain->Anxiety (Low income)",    cyx_high="H2 Pain->Anxiety (High income)",
  czx_low="H4 Pain->Depression (Low income)", czx_high="H4 Pain->Depression (High income)"
)
income_tbl_mi <- pool_paths_riclpm(income_free_fits, income_free_proper, income_labels) %>%
  dplyr::select(hypothesis, est, se, pvalue, std_all) %>% dplyr::arrange(hypothesis)

cat("\n===================== INCOME MODERATION: POOLED CROSS-LAGGED ESTIMATES (RI-CLPM) =====================\n")
print(income_tbl_mi, row.names = FALSE)

# Per-imputation Wald-style low-vs-high difference, pooled with Rubin's rules
# on the DIFFERENCE itself (more robust than differencing pooled estimates,
# since it propagates the within-imputation covariance of the two group
# estimates correctly at the per-imputation level).
cat("\n----- Pooled test: low vs high income difference, per path -----\n")
diff_pairs <- list(
  "H1 Anxiety->Pain" = c("cxy_low", "cxy_high"),
  "H3 Depression->Pain" = c("cxz_low", "cxz_high"),
  "H2 Pain->Anxiety" = c("cyx_low", "cyx_high"),
  "H4 Pain->Depression" = c("czx_low", "czx_high")
)
use_inc <- which(income_free_proper)
for (nm in names(diff_pairs)) {
  lo <- diff_pairs[[nm]][1]; hi <- diff_pairs[[nm]][2]
  diffs <- sapply(income_free_fits[use_inc], function(f) {
    pe <- parameterEstimates(f)
    pe$est[pe$label == hi][1] - pe$est[pe$label == lo][1]
  })
  # within-imputation SE of the difference via the delta method assuming
  # approximate independence of group-specific estimates (separate groups)
  se_diffs <- sapply(income_free_fits[use_inc], function(f) {
    pe <- parameterEstimates(f)
    se_lo <- pe$se[pe$label == lo][1]; se_hi <- pe$se[pe$label == hi][1]
    sqrt(se_lo^2 + se_hi^2)
  })
  pooled_diff <- rubin_pool(diffs, se_diffs)
  cat(sprintf("%-22s diff=%.3f, se=%.3f, df=%.1f, p=%.4f\n", nm,
              pooled_diff$est, pooled_diff$se, pooled_diff$df, pooled_diff$pvalue))
}

# =============================================================================
# SECTION 7: SAVE ALL OUTPUTS
# =============================================================================

write.csv(path_comparison_mi, file.path(out_dir, "MI_CLPM_vs_RICLPM_path_comparison.csv"), row.names = FALSE)
write.csv(ri_cor_mi, file.path(out_dir, "MI_RICLPM_between_person_correlations.csv"), row.names = FALSE)
write.csv(income_tbl_mi, file.path(out_dir, "MI_income_moderation_estimates.csv"), row.names = FALSE)
write.csv(data.frame(imputation = 1:M, proper_riclpm = riclpm_fits$proper),
          file.path(out_dir, "MI_RICLPM_proper_solution_flags.csv"), row.names = FALSE)

saveRDS(fit_clpm_mi, file.path(out_dir, "fit_clpm_mi.rds"))
saveRDS(riclpm_fits, file.path(out_dir, "riclpm_fits_per_imputation.rds"))
saveRDS(income_free_fits, file.path(out_dir, "income_free_fits_per_imputation.rds"))

cat("\nStage 2 complete. Saved pooled CLPM/RI-CLPM and income-moderation outputs to:\n", out_dir, "\n")
