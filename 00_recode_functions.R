################################################################################
#                                                                              #
#   SHARED IMPORT + RECODE FOR THE ANXIETY/DEPRESSION/PAIN RI-CLPM PAPER      #
#                                                                              #
#   Sourced by 01_build_data.R and manuscript_pipeline/                      #
#   00_import_recode_reliability_wide.R so both build their datasets from    #
#   one recode (they previously duplicated it).                              #
#                                                                              #
#   Corrections from the data audit (audit/AUDIT_REPORT.md, 2026-11-15):     #
#     A1.7a  age = baseline-visit year - birth year (was 2023 - birth year)  #
#     A1.7b  birth year = participant's most frequent plausible value across #
#            waves (was: baseline value, implausible values set to 58);     #
#            corrects one baseline typo and one digit transposition          #
#     A1.7c  race "Unknown" coded missing (was non-White)                    #
#     A1.5b  GAD-7 / CESD-10 totals recomputed from items: complete items =  #
#            sum; >= 80% of items answered = prorated; otherwise missing     #
#            (raw totals summed whatever items were answered)                #
#     A2.7b  follow-up records started on the same day as the participant's  #
#            baseline are dropped (not a follow-up; affects 3 records)      #
#                                                                              #
################################################################################

suppressPackageStartupMessages({
  library(haven)
  library(readxl)
  library(dplyr)
})

htn_import_recode <- function(data_dir) {
  f1 <- read_sav(file.path(data_dir, "HIV_HTN Survey Dataset Timepoint Cleaned - 5.18.23.sav"))
  f0 <- read_excel(file.path(data_dir, "HIV HTN Ethnicity Demographics Recode.xlsx"))
  f1$Timepoint <- as.character(f1$Timepoint)
  f0$Timepoint <- as.character(f0$Timepoint)
  num <- function(x) as.numeric(haven::zap_labels(x))

  f0_race <- f0 %>% dplyr::select(PID, Timepoint, race_single = `Race (Single)`)
  f <- merge(f1, f0_race, by = c("PID", "Timepoint"))

  # PID 2012: no baseline record; all baseline covariates missing.
  f <- f %>% dplyr::filter(as.character(PID) != "2012")

  # Same-day "follow-up" records (A2.7b): drop any wave > 1 record whose
  # StartDate equals that participant's baseline StartDate.
  # StartDate carries a fractional time of day; compare calendar days only.
  f$sdate <- as.Date(floor(as.numeric(as.Date(f$StartDate))), origin = "1970-01-01")
  base_date <- f %>% dplyr::filter(Timepoint == "1") %>% dplyr::select(PID, base_sdate = sdate)
  f <- f %>% dplyr::left_join(base_date, by = "PID")
  same_day <- !is.na(f$base_sdate) & f$Timepoint %in% as.character(2:7) & f$sdate == f$base_sdate
  message("Dropping ", sum(same_day), " same-day follow-up record(s): PID ",
          paste(f$PID[same_day], collapse = ", "))
  f <- f[!same_day, ]
  f$Timepoint <- factor(f$Timepoint, levels = as.character(1:7))

  # ---- Age at the baseline visit (A1.7a, A1.7b) ----------------------------
  dob <- num(f$DOB_1)
  dob[!is.na(dob) & (dob < 1920 | dob > 2005)] <- NA
  f$dob_clean <- dob
  # Birth year = the participant's most frequently reported plausible value
  # across all waves (ties resolved in favour of baseline). Corrects one
  # baseline typo and one baseline digit transposition.
  dob_tbl <- f %>% dplyr::filter(!is.na(dob_clean)) %>% dplyr::group_by(PID) %>%
    dplyr::summarise(birth_year = {
      tab <- table(dob_clean); top <- as.numeric(names(tab)[tab == max(tab)])
      b <- dob_clean[Timepoint == "1"][1]
      if (!is.na(b) && b %in% top) b else top[1]
    }, .groups = "drop")
  f <- f %>% dplyr::left_join(dob_tbl %>% dplyr::select(PID, birth_year), by = "PID")
  f$age <- as.numeric(format(f$base_sdate, "%Y")) - f$birth_year

  # ---- Binary covariates (codes confirmed from SPSS value labels) -----------
  f$disability      <- ifelse(num(f$EMPL) == 5, 1, 0)                                   # on disability
  f$edu3            <- ifelse(num(f$ED) >= 5, 1, 0)                                     # bachelor's or higher
  f$marital1_single <- ifelse(num(f$MARSTA) == 1, 1, 0)                                 # never married
  f$income1_high    <- ifelse(num(f$INC) >= 4, 1, ifelse(num(f$INC) <= 3, 0, NA))       # >= $30,000
  f$identity_gay    <- ifelse(num(f$sex_ID) == 1, 1, 0)
  f$identity_bi     <- ifelse(num(f$sex_ID) == 2, 1, 0)
  f$race_white      <- ifelse(f$race_single %in% "White", 1,
                              ifelse(is.na(f$race_single) | f$race_single == "Unknown", NA, 0))   # A1.7c
  f$site_philly     <- ifelse(num(f$LOC_1) <= 4, 0, ifelse(num(f$LOC_1) == 5, 1, NA))
  f$site <- factor(f$site_philly, levels = c(0, 1), labels = c("Hawaii", "Philadelphia"))

  # ---- Outcomes -------------------------------------------------------------
  f$p30d <- num(f$HRQOL_5_1)   # days pain made it hard to do usual activities, past 30 days

  # GAD-7 items stored 1-4 (total = sum - 7, range 0-21); CESD-10 items stored
  # 0-3 with items 5 and 8 already reverse-scored (total = sum, range 0-30).
  score_scale <- function(items, offset, min_prop = 0.8) {
    m <- sapply(items, function(v) num(f[[v]]) - offset)
    k <- ncol(m); n_ans <- rowSums(!is.na(m))
    ifelse(n_ans == k, rowSums(m),
           ifelse(n_ans >= ceiling(min_prop * k), rowMeans(m, na.rm = TRUE) * k, NA))
  }
  gad_raw <- num(f$GAD7); cesd_raw <- num(f$CESDR_T)
  f$GAD7    <- score_scale(paste0("GAD_", 1:7), offset = 1)
  f$CESDR_T <- score_scale(paste0("CESDR_", 1:10), offset = 0)
  message("Rescored totals: GAD-7 changed in ", sum(xor(is.na(gad_raw), is.na(f$GAD7)) | (gad_raw != f$GAD7), na.rm = TRUE),
          " record(s); CESD-10 changed in ", sum(xor(is.na(cesd_raw), is.na(f$CESDR_T)) | (cesd_raw != f$CESDR_T), na.rm = TRUE), " record(s)")
  f
}
