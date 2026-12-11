################################################################################
# Robust fit of the RI-CLPM in each imputed dataset (Cursor audit H2).
# Reads riclpm_fits_per_imputation.rds and MI_RICLPM_proper_solution_flags.csv
# written by 02_pooled_models.R; writes MI_RICLPM_fit_by_imputation.csv.
################################################################################
suppressPackageStartupMessages(library(lavaan))
if (!exists("HTN_ROOT")) HTN_ROOT <- "path/to/HTN"   # EDIT: folder containing Data/ and "Pain 2/RICLPM_2026/"
mp <- file.path(HTN_ROOT, "Pain 2", "RICLPM_2026", "manuscript_pipeline")
fits <- readRDS(file.path(mp, "riclpm_fits_per_imputation.rds"))[[1]]
proper <- read.csv(file.path(mp, "MI_RICLPM_proper_solution_flags.csv"))$proper_riclpm
out <- do.call(rbind, lapply(seq_along(fits), function(i) {
  fm <- fitMeasures(fits[[i]], c("chisq.scaled", "df.scaled", "cfi.robust", "tli.robust", "rmsea.robust", "srmr"))
  data.frame(imputation = i, proper = proper[i], as.list(round(unclass(fm), 3)))
}))
write.csv(out, file.path(mp, "MI_RICLPM_fit_by_imputation.csv"), row.names = FALSE)
p <- out[out$proper, ]
cat("Proper solutions:", nrow(p), "of", nrow(out), "\n")
cat(sprintf("Robust CFI %.3f-%.3f (mean %.3f); RMSEA %.3f-%.3f\n", min(p$cfi.robust), max(p$cfi.robust),
            mean(p$cfi.robust), min(p$rmsea.robust), max(p$rmsea.robust)))
