# Export lag-specific standardized estimates for the SEM path diagrams.
# Unstandardized paths are constrained equal across waves, but standardized
# betas differ by lag because variances change over time.
suppressMessages(library(lavaan))
# Usage: Rscript export_lag_specific_std.R <RICLPM_2026 project root>
args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args)) args[1] else "../.."
out <- list()
for (m in c("CLPM", "RICLPM")) {
  fit <- readRDS(file.path(root, if (m == "CLPM") "fit_clpm.rds" else "fit_riclpm.rds"))
  pe <- parameterEstimates(fit)
  ss <- standardizedSolution(fit)
  pe <- pe[pe$op == "~" & pe$label != "", c("lhs", "rhs", "label", "est", "se", "pvalue")]
  ss <- ss[ss$op == "~", c("lhs", "rhs", "est.std")]
  r <- merge(pe, ss, by = c("lhs", "rhs"))
  r$lag <- as.integer(sub(".*_?([0-9])$", "\\1", r$rhs))   # wave of predictor
  r$model <- m
  out[[m]] <- r
}
res <- do.call(rbind, out)
res <- res[order(res$model, res$label, res$lag), ]
write.csv(res, file.path(root, "manuscript_pipeline", "figures", "path_std_by_lag.csv"),
          row.names = FALSE)
print(res, row.names = FALSE)
