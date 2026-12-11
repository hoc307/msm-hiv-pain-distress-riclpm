################################################################################
#                                                                              #
#   TABLE 1: Participant characteristics at baseline (N = 263)               #
#   Reads f4_wide.rds (from 01_build_data.R). Percentages are computed       #
#   among non-missing responses for each characteristic.                     #
#                                                                              #
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(haven)
})

if (!exists("HTN_ROOT")) HTN_ROOT <- "path/to/HTN"   # EDIT: folder containing Data/ and "Pain 2/RICLPM_2026/"
out_dir <- file.path(HTN_ROOT, "Pain 2", "RICLPM_2026")

d <- as.data.frame(readRDS(file.path(out_dir, "f4_wide.rds")))
d[] <- lapply(d, function(x) if (haven::is.labelled(x)) as.numeric(haven::zap_labels(x)) else x)

n_pct <- function(x, value) {
  x <- x[!is.na(x)]
  sprintf("%d (%.1f)", sum(x == value), 100 * mean(x == value))
}
m_sd <- function(x) sprintf("%.1f (%.1f)", mean(x, na.rm = TRUE), sd(x, na.rm = TRUE))

# Sexual identity: identity_gay = 1 (gay); identity_bi = 1 (bisexual);
# both 0 = heterosexual or other.
identity3 <- ifelse(is.na(d$identity_gay), NA,
                    ifelse(d$identity_gay == 1, "gay", ifelse(d$identity_bi == 1, "bi", "other")))

table1 <- tibble::tribble(
  ~characteristic,                                   ~value,
  "Age, years, M (SD)",                              m_sd(d$age),
  "Study site: Hawaii",                              n_pct(d$site_philly, 0),
  "Study site: Philadelphia",                        n_pct(d$site_philly, 1),
  "Sexual identity: Gay",                            n_pct(identity3, "gay"),
  "Sexual identity: Bisexual",                       n_pct(identity3, "bi"),
  "Sexual identity: Heterosexual or other",          n_pct(identity3, "other"),
  "Race/ethnicity: Non-Hispanic White",              n_pct(d$race_white, 1),
  "Race/ethnicity: Other",                           n_pct(d$race_white, 0),
  "Education: Bachelor's degree or higher",          n_pct(d$edu3, 1),
  "Education: Less than bachelor's degree",          n_pct(d$edu3, 0),
  "Disability: On disability",                       n_pct(d$disability, 1),
  "Disability: Not on disability",                   n_pct(d$disability, 0),
  "Marital status: Never married",                   n_pct(d$marital1_single, 1),
  "Marital status: Married/cohabiting/divorced/widowed", n_pct(d$marital1_single, 0),
  "Income: Less than $30,000",                       n_pct(d$income1_high, 0),
  "Income: $30,000 or more",                         n_pct(d$income1_high, 1),
  "Baseline pain, days in past 30, M (SD)",          m_sd(d$p30d_1),
  "Baseline anxiety (GAD-7), M (SD)",                m_sd(d$GAD7_1),
  "Baseline depression (CESD-10), M (SD)",           m_sd(d$CESDR_T_1)
)

missing_counts <- sapply(d[c("age", "site_philly", "identity_gay", "race_white", "edu3", "disability",
                             "marital1_single", "income1_high", "p30d_1", "GAD7_1", "CESDR_T_1")],
                         function(x) sum(is.na(x)))

cat("N =", nrow(d), "\n\n")
print(as.data.frame(table1), row.names = FALSE)
cat("\nMissing (n) per characteristic:\n"); print(missing_counts)
cat(sprintf("\nAge range: %g-%g\n", min(d$age, na.rm = TRUE), max(d$age, na.rm = TRUE)))

write.csv(table1, file.path(out_dir, "table1_descriptives.csv"), row.names = FALSE)
cat("\nSaved table1_descriptives.csv to:", out_dir, "\n")
