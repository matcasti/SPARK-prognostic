# ==============================================================================
# R/io/mover.R -- MOVER (UC Irvine, EPIC 2017-2022): the clinical table data/mover/clinical.csv (tools/data/prep_mover_clinical.py) -> one row per patient with the composite outcome and the G0 candidates.
#   MOVER_G0          twelve clinical baseline candidates known at the end of anaesthesia, fixed on 2026-11-26 before any outcome-feature relation (as VitalDB's twelve)
#   cohort_mover()    adults; one surgery per patient: the first (by end of anaesthesia) with a prepared ECG recording (status "ok" in data/mover/prep_qc.csv), a choice that uses no outcome;
#                     outcome = death in hospital or the ICU admission flag of the encounter (as VitalDB: death or intensive care); t0 = 10 minutes before the end of anaesthesia
# The outcome has no time stamp: it occurs after the end of anaesthesia by construction, and `follow_days` is a nominal 30 days so that the common leakage guard applies unchanged.
# ==============================================================================
MOVER_G0 <- c("age", "sex_m", "bmi", "asa", "inpatient", "general", "ane_duration_h", "preop_htn", "preop_dm", "preop_cr", "preop_hb", "preop_alb")

cohort_mover <- function(clinical, prep_qc, min_age = 18) {
  d <- as.data.table(clinical)[is.finite(age) & age >= min_age & !is.na(PAT_ID)]
  ok <- as.data.table(prep_qc)[status == "ok", record]
  d <- d[LOG_ID %in% ok][order(PAT_ID, AN_STOP_DATETIME)][, .SD[1], by = PAT_ID]
  d[, `:=`(dataset = "mover", patient = LOG_ID, recording = LOG_ID, sex = ifelse(sex_m %in% 1, "M", ifelse(sex_m %in% 0, "F", NA_character_)), died = death_inhosp, follow_days = 30,
           af_flag = FALSE, paced_flag = FALSE, death_3y = death_or_icu)]      # name kept for the common pipeline: here the composite perioperative outcome
  d[, outcome_status := ifelse(is.na(death_3y), "no outcome data", ifelse(death_3y == 1, "death or ICU", "no death, no ICU"))]
  d[, c("dataset", "patient", "recording", "age", "sex", "died", "follow_days", "af_flag", "paced_flag", "outcome_status", "death_3y", setdiff(MOVER_G0, "age"),
        "death_inhosp", "icu_flag", "stay14", "aki"), with = FALSE] }
