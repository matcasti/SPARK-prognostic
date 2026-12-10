# ==============================================================================
# R/io/vitaldb.R -- the VitalDB clinical table (data-raw/vitaldb/cases.csv) -> one row per case with the perioperative composite outcome and the G0 candidates.
#   VITALDB_G0         twelve clinical baseline candidates known at the end of anaesthesia, fixed on 2026-11-11 before any outcome-feature relation
#   cohort_vitaldb()   adults; outcome = death in hospital or any postoperative ICU stay (`icu_days` > 0); time origin t0 = the end of the feature window (10 minutes before the end of anaesthesia)
# The outcome has no time stamp in the table: it occurs after the end of anaesthesia by construction, and `follow_days` is set to a nominal 30 days so that the common leakage guard (outcome after t0) applies unchanged.
# ==============================================================================
VITALDB_G0 <- c("age", "sex_m", "bmi", "asa", "emop", "preop_htn", "preop_dm", "preop_hb", "preop_cr", "preop_alb", "thoracic", "ane_duration_h")

vitaldb_clinical <- function(cases) {
  d <- as.data.table(cases); num <- function(x) suppressWarnings(as.numeric(x))
  d[, .(dataset = "vitaldb", patient = as.character(caseid), recording = sprintf("%04d", as.integer(caseid)), age = num(age), sex = ifelse(sex == "M", "M", "F"), sex_m = as.integer(sex == "M"), bmi = num(bmi), asa = num(asa), emop = num(emop),
        preop_htn = num(preop_htn), preop_dm = num(preop_dm), preop_hb = num(preop_hb), preop_cr = num(preop_cr), preop_alb = num(preop_alb), thoracic = as.integer(department == "Thoracic surgery"),
        ane_duration_h = (num(aneend) - num(anestart)) / 3600, death_inhosp = num(death_inhosp), icu_days = num(icu_days), subjectid = as.character(subjectid))] }

cohort_vitaldb <- function(clinical, min_age = 18) {
  d <- as.data.table(clinical)[is.finite(age) & age >= min_age]
  d[, death_3y := as.numeric(death_inhosp %in% 1 | icu_days > 0)]                       # name kept for the common pipeline: here the composite perioperative outcome
  d[, `:=`(died = as.numeric(death_inhosp %in% 1), follow_days = 30, af_flag = FALSE, paced_flag = FALSE, outcome_status = ifelse(is.na(death_3y), "no outcome data", ifelse(death_3y == 1, "death or ICU stay", "no death, no ICU stay")))]
  d[, .(dataset, patient, recording, age, sex, died, follow_days, af_flag, paced_flag, outcome_status, death_3y)] }
