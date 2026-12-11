################################################################################
#   STAGE 1: MULTIPLE IMPUTATION (MICE-FCS)                                  #
#                                                                              #
#   Follows the MI-FCS approach documented in                                #
#   quality of life/Supplementary Materials_QoL_Nov7.docx (per-variable      #
#   method selection via mice defaults + quickpred-screened predictor        #
#   matrix, broad auxiliary-variable set) and                                #
#   quality of life/Imputation_logbook_QoL.docx (quickpred with forced       #
#   inclusion of core analysis variables).                                   #
#                                                                              #
#   Imputation is done in WIDE format (one row per PID) because the target   #
#   analysis models (CLPM/RI-CLPM) are fit in wide format via lavaan; this   #
#   differs from the team's earlier long-format 2-level (PID-clustered)      #
#   MI approach used for the QoL mixed models, which was needed there        #
#   because those models were fit in long format. Predictors of dropout      #
#   identified in Stage 0 (site, age, race, education, income) are strong    #
#   in the sample and are guaranteed to enter the imputation model as        #
#   forced predictors, not left to quickpred's correlation screen.           #
#                                                                              #
#   m = 20 imputations, maxit = 10 (see the maxit note below).               #
################################################################################

suppressPackageStartupMessages({
  library(mice)
  library(dplyr)
})

# Project root: set once here (or define HTN_ROOT before sourcing, as
# 00_run_all.R does) -- all other paths are built from it.
if (!exists("HTN_ROOT")) HTN_ROOT <- "path/to/HTN"   # EDIT: folder containing Data/ and "Pain 2/RICLPM_2026/"
out_dir <- file.path(HTN_ROOT, "Pain 2", "RICLPM_2026", "manuscript_pipeline")
f4_wide <- as.data.frame(readRDS(file.path(out_dir, "f4_wide_full.rds")))
var_lists <- readRDS(file.path(out_dir, "variable_lists.rds"))

M_PRIMARY <- 20
MAXIT     <- 10   # see note below re: maxit=20 producing Heywood cases in RI-CLPM
SEED      <- 2026

# NOTE (added after diagnosis): maxit=20 was tried first and reproducibly
# produced an improper (Heywood-case) RI-CLPM solution in 40/40 imputations,
# traced to inflated implied variance for p30d at waves 3-4 (PMM chain drift
# over successive iterations, compounded by a sparse donor pool at those
# waves -- only ~90-114 complete cases). The Stage 3 sensitivity grid, run
# with maxit=10, showed zero Heywood cases across 105 model fits (7 deltas x
# 15 imputations), isolating maxit as the driver. maxit=10 is standard
# practice (van Buuren generally recommends 5-20) and is used here for the
# primary analysis specifically to keep the imputed-data covariance
# structure numerically stable for the RI-CLPM's latent decomposition.

# =============================================================================
# SECTION 1: PREPARE IMPUTATION DATA (drop PID; keep everything else)
# =============================================================================

imp_data <- f4_wide %>% dplyr::select(-PID, -site)  # 'site' is a factor duplicate of site_philly; drop to avoid collinear redundancy in the predictor matrix
pid_vec  <- f4_wide$PID

# Core analysis variables that must always be forced into every other
# variable's predictor set, regardless of quickpred's correlation screen.
core_vars <- c(paste0("p30d_", 1:4), paste0("GAD7_", 1:4), paste0("CESDR_T_", 1:4),
               "income1_high", "age", "disability", "edu3", "marital1_single",
               "identity_gay", "race_white", "site_philly")

# =============================================================================
# SECTION 2: PREDICTOR MATRIX (quickpred, force-including core + dropout predictors)
# =============================================================================

pred <- mice::quickpred(imp_data, mincor = 0.10, include = core_vars)

# method vector: mice defaults. All variables, including the 0/1 covariates,
# are stored as numeric, so mice assigns predictive mean matching (pmm) to
# all of them; pmm only imputes observed values, so binary variables stay 0/1.
meth <- mice::make.method(imp_data)

cat("Imputation methods assigned:\n")
print(table(meth[meth != ""]))

cat("\nPredictor matrix density (proportion of cells used as predictors):",
    round(mean(pred), 3), "\n")

# =============================================================================
# SECTION 3: RUN MICE
# =============================================================================

set.seed(SEED)
imp <- mice::mice(imp_data, m = M_PRIMARY, maxit = MAXIT, method = meth,
                   predictorMatrix = pred, seed = SEED, printFlag = FALSE)

cat("\nMICE run complete. Convergence check (should show no strong trend):\n")
conv_summary <- imp$chainMean
cat("Number of iterations:", imp$iteration, " | Number of imputations:", imp$m, "\n")

# Logged-events (problems mice flagged, e.g. collinearity / constant variables)
if (!is.null(imp$loggedEvents)) {
  cat("\nLogged events during imputation (collinearity/skip warnings):\n")
  print(imp$loggedEvents)
} else {
  cat("\nNo logged events -- imputation ran without collinearity/skip warnings.\n")
}

# =============================================================================
# SECTION 4: REATTACH PID AND SAVE
# =============================================================================

# Re-attach PID as a passive (non-imputed) identifier column across all m
# completed datasets, needed downstream for any PID-keyed operations.
long <- mice::complete(imp, "long", include = TRUE)
long$PID <- rep(pid_vec, times = M_PRIMARY + 1)
imp_with_pid <- mice::as.mids(long)

saveRDS(imp_with_pid, file.path(out_dir, "imp_primary.rds"))
saveRDS(list(core_vars = core_vars, pred = pred, meth = meth),
        file.path(out_dir, "imputation_config.rds"))

cat("\nStage 1 complete. Saved imp_primary.rds (mids object, m=", M_PRIMARY, ") to:\n", out_dir, "\n", sep = "")
