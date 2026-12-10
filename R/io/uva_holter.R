# R/io/uva_holter.R -- adapter of the UVA Holter beat annotations (doi 10.18130/V3/TSJ8IC): `.bea` text files -> the standard recording, plus quality and rhythm counts.
#   parse_bea()       text lines of a .bea file -> data.table(beat_ms, label, rhythm): one row per annotation (beats and non-beat marks)
#   bea_to_recording() normal-to-normal intervals, quality counts (ectopy, artefacts, gaps) and the share of time in atrial fibrillation / flutter or paced rhythm
#   uva_clinical()    the Info table -> one row per adult patient (first recording): age, sex, died, survival days, AF and paced flags
# Format (from the authors' readbea.m): whitespace-separated columns beat time in ms, beat label, rhythm label, then ignored columns. Beats are the labels NORMAL, PVC, APC, AESC, VESC, PACE,
# PFUS, UNKNOWN/UNCLASS and any other label that is not a mark; marks (RHYTHM, AUX, SUB, ARFCT, VFON, FLWAV, VFOFF) are not beats. The rhythm name, e.g. "(AFIB", is in the third column of the
# **AUX** rows (label code 11 in readbea.m; a RHYTHM row only signals a change, its third column is empty).
# Normal-to-normal (NN) intervals: both beats NORMAL and consecutive in the annotation sequence (no beat between them), inside cfg$io$rr_range_s. Intervals touching an ectopic or
# unclassified beat are dropped: the interval series is then shorter than the beat series, which is acceptable up to the ectopy limit of config.R (sensitivity analysis later).
BEA_MARKS <- c("RHYTHM", "AUX", "SUB", "SUBTYPE", "ARFCT", "VFON", "FLWAV", "VFOFF")
BEA_AF <- c("AFIB", "AFL"); BEA_PACED <- c("P", "PREX")

parse_bea <- function(lines) {
  lines <- trimws(lines[nzchar(trimws(lines))]); if (!length(lines)) return(data.table(beat_ms = numeric(), label = character(), rhythm = character()))
  # vectorised (about 20x faster than splitting every line): keep lines "<integer> <label> [<rhythm> ...]"; the same rows and values as the line-by-line split
  lines <- lines[grepl("^-?[0-9]+[[:space:]]+[^[:space:]]", lines, perl = TRUE)]
  third <- grepl("^[^[:space:]]+[[:space:]]+[^[:space:]]+[[:space:]]+[^[:space:]]", lines, perl = TRUE)
  rhythm <- rep("", length(lines)); rhythm[third] <- sub("^[^[:space:]]+[[:space:]]+[^[:space:]]+[[:space:]]+([^[:space:]]+).*$", "\\1", lines[third], perl = TRUE)
  data.table(beat_ms = as.numeric(sub("^([^[:space:]]+).*$", "\\1", lines, perl = TRUE)), label = sub("^[^[:space:]]+[[:space:]]+([^[:space:]]+).*$", "\\1", lines, perl = TRUE), rhythm = rhythm)
}

#' @return list(recording = data.table(time, rri) NN intervals (time = end of the interval, s from the first annotation), qc = one-row data.table)
bea_to_recording <- function(bea, io) {
  beats <- bea[!label %in% BEA_MARKS]; beats <- beats[beat_ms > shift(beat_ms, fill = -Inf)]            # non-increasing times are dropped
  n <- nrow(beats); if (n < 2) return(list(recording = data.table(time = numeric(), rri = numeric()), qc = data.table(n_beats = n)))
  t <- beats$beat_ms / 1000; normal <- beats$label == "NORMAL"; rr <- diff(t); nn <- normal[-1] & normal[-n] & rr >= io$rr_range_s[1] & rr <= io$rr_range_s[2]
  rec <- data.table(time = t[-1][nn] - t[1], rri = rr[nn])
  rh <- bea[label == "AUX" & nzchar(rhythm)]; dur <- diff(range(t))
  share <- function(set) { if (!nrow(rh)) return(NA_real_); r <- sub("^\\(", "", rh$rhythm); s <- rh$beat_ms / 1000; e <- c(s[-1], max(t)); sum(pmax(0, e - s)[r %in% set]) / dur }
  qc <- data.table(n_beats = n, duration_h = dur / 3600, frac_normal = mean(normal), frac_ectopic = mean(!normal & !beats$label %in% c("UNKNOWN", "UNCLASS")),
                   frac_unclassified = mean(beats$label %in% c("UNKNOWN", "UNCLASS")), n_artefact_marks = sum(bea$label == "ARFCT"), n_nn = nrow(rec),
                   valid_frac = if (dur > 0) min(1, sum(rec$rri) / dur) else 0, max_gap_s = if (nrow(rec) > 1) max(diff(rec$time)) else NA_real_,
                   af_share = share(BEA_AF), paced_share = share(BEA_PACED), n_rhythm_marks = nrow(rh))
  list(recording = rec, qc = qc)
}

#' Info table (as written by tools/data/uva_info.py) -> first recording of each ADULT patient, with the outcome fields. `died` and `survival_days` may be NA.
uva_clinical <- function(info, min_age = 18) {
  info <- as.data.table(info); setnames(info, c("Holter ID", "Patient ID", "Sequence", "Days from First", "Age at First", "Gender", "Died", "Survival Days", "AF", "Paced"),
                                           c("holter_id", "patient_id", "sequence", "days_from_first", "age", "sex", "died", "survival_days", "af_flag", "paced_flag"), skip_absent = TRUE)
  first <- info[order(patient_id, sequence)][, .SD[1], by = patient_id]; first <- first[is.finite(age) & age >= min_age]
  first[, `:=`(af_flag = !is.na(af_flag), paced_flag = !is.na(paced_flag))]
  first[, .(holter_id, patient_id, age, sex, died, survival_days, af_flag, paced_flag)] }
