# ==============================================================================
# R/io/music.R -- the MUSIC clinical table (data-raw/music/subject-info.csv; semicolon separated, decimal comma) -> one row per patient with the outcome, the rhythm flags, the Holter clock and the G0 candidates.
#   music_clinical()   columns by name pattern (the file has odd characters); outcome fields as in subject-info_codes.csv: exit 0 survivor, 1 lost, 2 transplant, 3 death; follow-up in days from enrollment
#   MUSIC_G0           the twelve clinical baseline candidates, fixed on 2026-11-11 before any outcome-feature relation
# Rhythm: the Holter's dominant rhythm (0 sinus, 1 AF, 2 flutter, 3 pacemaker, 4 other); where it is missing the dominant rhythm of the 20-minute ECG is used. AF, flutter, pacemaker and "other" are excluded (the
# first two as af_flag, pacemaker as paced_flag). The MUSIC-provided Holter HRV variables (SDNN, SDANN, RMSSD, pNN50; 41% missing) are NOT model features: our own recomputation is complete, and they serve as a cross-check.
# ==============================================================================
MUSIC_G0 <- c("age", "sex_m", "nyha", "lvef", "log_probnp", "diabetes", "ischemic", "creatinine", "sbp", "beta_blocker", "raas_inhibitor", "loop_diuretic")

music_clinical <- function(info) {
  info <- as.data.table(info); col <- function(pat) { j <- grep(pat, names(info), fixed = TRUE); if (!length(j)) stop("MUSIC column not found: ", pat, call. = FALSE); names(info)[j[1]] }
  num <- function(pat) as.numeric(info[[col(pat)]]); onset <- gsub("'", "", as.character(info[[col("Holter onset")]]), fixed = TRUE)    # the cells are text like '12:30:15 (a leading apostrophe)
  hh <- suppressWarnings(as.numeric(sub("^([0-9]+):([0-9]+).*$", "\\1", onset))); mm <- suppressWarnings(as.numeric(sub("^([0-9]+):([0-9]+).*$", "\\2", onset)))
  holter_rhythm <- num("Holter  rhythm"); ecg_rhythm <- num("ECG rhythm"); rhythm <- ifelse(is.finite(holter_rhythm), holter_rhythm, ecg_rhythm)
  etiology <- num("HF etiology"); raas <- pmax(num("ACE inhibitor"), num("Angiotensin-II receptor blocker"), na.rm = TRUE)
  data.table(dataset = "music", patient = as.character(info[[col("Patient ID")]]), recording = as.character(info[[col("Patient ID")]]), age = num("Age"), sex = ifelse(num("Gender") == 1, "M", "F"), sex_m = as.integer(num("Gender") == 1),
             nyha = num("NYHA class"), lvef = num("LVEF"), log_probnp = log(num("Pro-BNP")), diabetes = num("Diabetes (yes=1)"), ischemic = as.integer(etiology %in% c(2, 6)), creatinine = num("Creatinine"), sbp = num("Systolic blood"),
             beta_blocker = num("Betablockers"), raas_inhibitor = raas, loop_diuretic = num("Loop diuretics"), exit = ifelse(is.finite(num("Exit of the study")), num("Exit of the study"), ifelse(num("Cause of death") %in% 0, 0, NA_real_)), follow_days = num("Follow-up period"),
             died = as.numeric(num("Exit of the study") %in% 3), cause = num("Cause of death"), holter_available = num("Holter available"), clock_start_h = hh + mm / 60,
             rhythm_code = rhythm, af_flag = !(rhythm %in% c(0, 3)), paced_flag = rhythm %in% 3)    # non-sinus, non-paced (AF, flutter, other, unknown) counts as af_flag: excluded
}

#' @return the cohort table of cohort_uvaholter()'s form: adults with a Holter, outcome death within the horizon (transplant or loss before the horizon = censored = not evaluable)
cohort_music <- function(clinical, horizon_y = 3, min_age = 18) {
  d <- as.data.table(clinical)[holter_available %in% 1 & is.finite(age) & age >= min_age]; h <- 365.25 * horizon_y
  d[, death_3y := binary_outcome(ifelse(exit %in% 0:3, died, NA_real_), follow_days, h)]
  d[, outcome_status := fcase(!is.finite(follow_days), "no survival data", death_3y == 1, "died within horizon", death_3y == 0, "alive at horizon", default = "censored before horizon")]
  d[, .(dataset, patient, recording, age, sex, died, follow_days, af_flag, paced_flag, outcome_status, death_3y)] }
