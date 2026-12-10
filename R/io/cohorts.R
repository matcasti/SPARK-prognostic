# ==============================================================================
# R/io/cohorts.R -- cohort tables: one row per patient with the time origin, the outcome and the reasons for exclusion. One builder per dataset.
#   binary_outcome()      death within a horizon: 1 = died within, 0 = alive at the horizon (died later or followed at least that long), NA = censored before the horizon
#   cohort_uvaholter()    adults, first recording per patient (uva_clinical()), with the 3-year death outcome and its status
#   qc_eligibility()      adds the signal-quality, ectopy and rhythm rules of config.R to a cohort and returns the flow (patients left after each rule, in order)
# Rules fixed before outcomes were examined: first recording only; AF / flutter and paced rhythm excluded (Info flags or more than cfg$cohort$max_rhythm_share of the
# recording in those rhythms by the Holter's own marks); valid share >= min_valid_frac; ectopic share <= max_ectopic_frac. Nothing here looks at an outcome to decide a quality rule.
# ==============================================================================
binary_outcome <- function(died, follow_days, horizon_days) {
  out <- rep(NA_real_, length(died)); ok <- is.finite(died) & is.finite(follow_days)
  out[ok & died == 1 & follow_days <= horizon_days] <- 1
  out[ok & follow_days >= horizon_days & !(died == 1 & follow_days <= horizon_days)] <- 0
  out
}

#' @param clinical output of uva_clinical(); @return data.table(dataset, patient, recording, age, sex, died, follow_days, af_flag, paced_flag, outcome_status, death_3y)
cohort_uvaholter <- function(clinical, horizon_y = 3) {
  h <- 365.25 * horizon_y; d <- as.data.table(clinical)
  d[, `:=`(dataset = "uvaholter", patient = as.character(patient_id), recording = holter_id, follow_days = survival_days, death_3y = binary_outcome(died, survival_days, h))]
  d[, outcome_status := fcase(!is.finite(died) | !is.finite(follow_days), "no survival data", death_3y == 1, "died within horizon", death_3y == 0, "alive at horizon", default = "censored before horizon")]
  d[, .(dataset, patient, recording, age, sex, died, follow_days, af_flag, paced_flag, outcome_status, death_3y)]
}

#' @param cohort a cohort table; @param qc one row per recording (holter id in `holter_id`) with status, duration_h, valid_frac, frac_ectopic, af_share, paced_share (prep_qc.csv); @param rules cfg$cohort.
#' @return list(table = cohort + qc + one logical column per rule + `eligible` + `first_failed`, flow = data.table(step, n, lost) for the whole cohort and for the evaluable-outcome subset)
qc_eligibility <- function(cohort, qc, rules) {
  d <- merge(as.data.table(cohort), as.data.table(qc), by.x = "recording", by.y = "holter_id", all.x = TRUE, sort = FALSE)
  share <- rules$max_rhythm_share
  d[, r_evaluable_outcome := !is.na(death_3y)]      # the outcome is known (UVA, MUSIC: died within or alive at the horizon; VitalDB: the composite perioperative outcome has no horizon)
  d[, r_readable := !is.na(status) & status == "ok"]                                                   # (one `:=` per rule: later rules use earlier ones)
  d[, r_valid := r_readable & valid_frac >= rules$min_valid_frac]
  d[, r_ectopy := r_readable & frac_ectopic <= rules$max_ectopic_frac]
  d[, r_no_af := !af_flag & !(r_readable & !is.na(af_share) & af_share > share)]
  d[, r_no_paced := !paced_flag & !(r_readable & !is.na(paced_share) & paced_share > share)]
  d[, r_after_t0 := r_readable & is.finite(duration_h) & (is.na(follow_days) | follow_days * 24 > duration_h)]   # the outcome must come after the end of the recording (t0)
  d[is.na(r_valid), r_valid := FALSE]; d[is.na(r_ectopy), r_ectopy := FALSE]; d[is.na(r_after_t0), r_after_t0 := FALSE]
  rule_cols <- c("r_readable", "r_valid", "r_ectopy", "r_no_af", "r_no_paced", "r_after_t0")
  d[, eligible := Reduce(`&`, .SD), .SDcols = rule_cols]
  # sensitivity set (keep what a strict recording-level rule would drop): readable, no documented AF/flutter or paced rhythm, outcome after t0; the recording-level valid-share and ectopy limits are replaced by the
  # block-level validity of the SPARK steps (at least three valid blocks)
  d[, eligible_sens := r_readable & r_no_af & r_no_paced & r_after_t0]
  d[, first_failed := { m <- as.matrix(.SD); apply(m, 1, function(r) if (all(r)) NA_character_ else sub("^r_", "", rule_cols[which(!r)[1]])) }, .SDcols = rule_cols]
  flow <- function(sub, label) { keep <- rep(TRUE, nrow(sub)); n0 <- sum(keep); rows <- list(data.table(population = label, step = "first adult recordings", n = n0, lost = NA_integer_))
    for (rc in rule_cols) { n_prev <- sum(keep); keep <- keep & sub[[rc]]; rows[[length(rows) + 1L]] <- data.table(population = label, step = sub("^r_", "", rc), n = sum(keep), lost = n_prev - sum(keep)) }
    rbindlist(rows) }
  ev <- d[r_evaluable_outcome == TRUE]
  list(table = d, flow = rbind(flow(d, "all adults, first recording"), flow(ev, "3-year outcome evaluable")))
}
