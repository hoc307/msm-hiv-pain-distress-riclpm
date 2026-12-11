################################################################################
# RI-CLPM: Reciprocal effects of anxiety and depressive symptoms on pain
# HTN cohort -- MSM living with HIV, Hawaii and Philadelphia
#
# STEP 1: Import, recode, and reshape to the wide (4-wave) analytic dataset.
#
# Import and recoding live in 00_recode_functions.R (shared with
# manuscript_pipeline/00_import_recode_reliability_wide.R); see that file for
# the data-audit corrections applied on 2026-11-15. Earlier fixes retained:
# identity_gay uses sex_ID == 1 (gay), and race uses the Race (Single) field.
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(writexl)
})

if (!exists("HTN_ROOT")) HTN_ROOT <- "path/to/HTN"   # EDIT: folder containing Data/ and "Pain 2/RICLPM_2026/"
data_dir <- file.path(HTN_ROOT, "Data")
out_dir  <- file.path(HTN_ROOT, "Pain 2", "RICLPM_2026")
source(file.path(out_dir, "00_recode_functions.R"))

f <- htn_import_recode(data_dir)
cat("Recoded N rows:", nrow(f), " | unique PID:", length(unique(f$PID)), "\n")

# Whole recruited sample (no restriction on self-identified sexual
# orientation, per PI direction; eligibility was defined by behavior).
f4 <- f %>% dplyr::filter(Timepoint %in% as.character(1:4)) %>% droplevels()
cat("\nRecords by wave:\n"); print(table(f4$Timepoint))

demographics <- f4 %>%
  dplyr::filter(Timepoint == "1") %>%
  dplyr::select(PID, income1_high, age, disability, edu3, marital1_single,
                identity_gay, identity_bi, race_white, site_philly, site)

time_varying <- f4 %>%
  dplyr::select(PID, Timepoint, p30d, CESDR_T, GAD7) %>%
  tidyr::pivot_wider(id_cols = PID, names_from = Timepoint,
                     values_from = c(p30d, CESDR_T, GAD7), names_sep = "_")

f4_wide <- dplyr::right_join(demographics, time_varying, by = "PID")

cat("\n===== Final analytic dataset =====\n")
cat("Total participants:", nrow(f4_wide), "\n")
cat("\nBy site:\n"); print(table(f4_wide$site, useNA = "ifany"))
cat("\nBy income group:\n"); print(table(f4_wide$income1_high, useNA = "ifany"))
wave_n <- sapply(c("p30d", "CESDR_T", "GAD7"), function(v)
  sapply(1:4, function(w) sum(!is.na(f4_wide[[paste0(v, "_", w)]]))))
rownames(wave_n) <- paste0("T", 1:4)
cat("\nNon-missing N by wave and variable:\n"); print(wave_n)

saveRDS(f4_wide, file.path(out_dir, "f4_wide.rds"))
write_xlsx(f4_wide, path = file.path(out_dir, "f4_wide.xlsx"))
cat("\nSaved f4_wide to:", out_dir, "\n")
