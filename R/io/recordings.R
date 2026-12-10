# ==============================================================================
# R/io/recordings.R -- the standard form of a prepared recording, and the contract every dataset adapter must meet.
# A recording is a data.table with columns `time` (s from the patient's origin, strictly increasing) and `rri` (s), one row per beat, plus optional covariates.
# Adapters (one function per dataset, written when access is granted) turn raw files into this form and return QC counts; nothing downstream knows the dataset.
#   standard_recording()   validates and returns the recording (stops with the reason)
#   adapter_contract()     the fields an adapter must return, for docs and tests
# ==============================================================================
standard_recording <- function(rec, io) {
  rec <- as.data.table(rec); need <- c(io$time_col, io$rr_col)
  if (!all(need %in% names(rec))) stop("Recording lacks column(s): ", paste(setdiff(need, names(rec)), collapse = ", "), call. = FALSE)
  setnames(rec, need, c("time", "rri"))
  if (anyNA(rec$time) || anyNA(rec$rri)) stop("Recording has missing time or rri.", call. = FALSE)
  if (is.unsorted(rec$time, strictly = TRUE)) stop("Beat times are not strictly increasing.", call. = FALSE)
  if (any(rec$rri < io$rr_range_s[1] | rec$rri > io$rr_range_s[2])) stop("rri outside the plausible range; clean before standardising.", call. = FALSE)
  rec[]
}

adapter_contract <- function() list(
  input  = "raw files of one dataset (data-raw/<dataset>/), a patient id",
  output = "list(recording = <standard recording>, qc = list(n_beats, n_removed, frac_ectopic, rhythm_flag), clinical = <one row: age, sex, severity scores, outcome times>)",
  rules  = c("never write patient-level files outside data/ and data-raw/ (git-ignored)", "outcome times and feature times share one clock, seconds from the origin", "no outcome-derived field may be used to select or clean beats"))
