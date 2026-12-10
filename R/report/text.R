# ==============================================================================
# R/report/text.R -- sentences of the manuscript built from the saved results, so that no number is typed by hand. Each returns "[PENDING]" when its input does not exist yet.
#   fmt_n()            integer with thousands separators;  fmt_pct()  percentage with one decimal
#   txt_cohort_uva()   the UVA Holter cohort sentence: Info table, adults, eligibility, analysis set, events
#   txt_feasibility()  fit time per block and per recording, share of fitted blocks
# ==============================================================================
fmt_n <- function(x) format(round(x), big.mark = ",", trim = TRUE)
fmt_pct <- function(x, digits = 1) sprintf(paste0("%.", digits, "f%%"), 100 * x)
#' Display names of the outcome cohorts, in the order of the tables.
DS_LABEL <- c(music = "MUSIC", uvaholter = "UVA", vitaldb = "VitalDB", mover = "MOVER")

txt_cohort_uva <- function(cohort, rr_qc) {
  if (is.null(cohort) || is.null(rr_qc)) return("[PENDING]")
  f0 <- cohort$flows$uvaholter; fl <- rr_qc$flows$uvaholter; all_ <- fl[population == "all adults, first recording"]; ev <- fl[population == "3-year outcome evaluable"]; g <- function(d, s) d[step == s, n]
  coh <- cohort$cohort[dataset == "uvaholter"]; deaths <- sum(coh$death_3y == 1, na.rm = TRUE); set_n <- ev[.N, n]; tab <- rr_qc$table[dataset == "uvaholter"]; set_ev <- sum(tab$eligible & tab$r_evaluable_outcome); set_d <- sum(tab$death_3y[tab$eligible & tab$r_evaluable_outcome])
  sprintf(paste0("The UVA table lists %s recordings of %s patients; %s were adults and their first recording was used. %s recordings were readable, %s had at least %s of the interval series valid, %s kept the ectopic share at or below %s, ",
                 "%s were free of atrial fibrillation or flutter, %s of paced rhythm and %s had their outcome after the end of the recording, so %s adults were eligible. Of the %s adults with an evaluable 3-year outcome ",
                 "(death within 3 years or follow-up of at least 3 years; %s deaths before exclusions), %s remained, with %s deaths (%s)."),
          fmt_n(f0[step == "recordings in the Info table", n]), fmt_n(f0[step == "patients", n]), fmt_n(all_[1, n]), fmt_n(g(all_, "readable")), fmt_n(g(all_, "valid")), fmt_pct(rr_qc$rules$min_valid_frac, 0), fmt_n(g(all_, "ectopy")), fmt_pct(rr_qc$rules$max_ectopic_frac, 0),
          fmt_n(g(all_, "no_af")), fmt_n(g(all_, "no_paced")), fmt_n(g(all_, "after_t0")), fmt_n(all_[.N, n]), fmt_n(ev[1, n]), fmt_n(deaths), fmt_n(set_ev), fmt_n(set_d), fmt_pct(set_d / set_ev))
}

txt_feasibility <- function(feas) {
  if (is.null(feas)) return("[PENDING]")
  sprintf("In UVA a 10-minute block was fitted in a median of %.2f s (90th percentile %.2f s; %s); %s of the valid blocks converged, a 24-h recording took a median of %.1f CPU-minutes, and %s of the adults had an eligible window.",
          feas$block_fit_s[["50%"]], feas$block_fit_s[["90%"]], feas$machine, fmt_pct(feas$converged_share), feas$patient_cpu_min[["50%"]], fmt_pct(feas$patients_with_eligible_window_share)) }

# ---- Results sentences (generated from the saved results; "[PENDING]" until the result exists) -------------------------------------------
fmt_ci <- function(est, lo, hi, digits = 3) sprintf(paste0("%.", digits, "f (95%% CI %.", digits, "f to %.", digits, "f)"), est, lo, hi)

txt_cohort_music <- function(cohort, rr_qc) {
  if (is.null(cohort) || is.null(rr_qc) || is.null(rr_qc$flows$music)) return("[PENDING]")
  fl <- rr_qc$flows$music; all_ <- fl[population == "all adults, first recording"]; g <- function(s) all_[step == s, n]; tab <- rr_qc$table[dataset == "music"]; ev <- tab[eligible == TRUE & r_evaluable_outcome == TRUE]
  sprintf("The MUSIC table lists %s patients, %s adults with a Holter recording. %s files were readable, %s kept at least %s of the interval series valid, %s kept the share of flagged intervals (the proxy for the 5%% ectopic-beat limit, calibrated on annotated beats) at or below %s, %s were free of atrial fibrillation, flutter or other non-sinus rhythm by the Holter variable, %s of pacemaker rhythm, so %s were eligible. The analysis set for the 3-year outcome has %s patients with %s deaths (%s).",
          fmt_n(cohort$flows$music[step == "patients in the table", n]), fmt_n(all_[1, n]), fmt_n(g("readable")), fmt_n(g("valid")), fmt_pct(rr_qc$rules$min_valid_frac, 0), fmt_n(g("ectopy")), fmt_pct(rr_qc$ectopy_limits[["music"]], 0), fmt_n(g("no_af")), fmt_n(g("no_paced")), fmt_n(all_[.N, n]),
          fmt_n(nrow(ev)), fmt_n(sum(ev$death_3y)), fmt_pct(mean(ev$death_3y))) }

txt_h1 <- function(pred) {
  if (is.null(pred)) return("[PENDING]"); p <- pred$primary; h <- p$h1; perf <- p$performance; a1 <- perf[model == "M1", auroc]; a3 <- perf[model == "M3", auroc]
  if (!nrow(h) || !length(a1)) return("[PENDING]")
  sprintf("In %s (%s patients, %s events within 3 years), the cross-validated AUROC of the clinical baseline with conventional HRV (P1) was %.3f and of the model that adds the SPARK parameters and latent-state summaries (P3) %.3f; the paired difference was %s, an interval that %s gains of %.2f or more.",
          sub("_SENS", " (sensitivity set)", toupper(pred$dataset)), fmt_n(p$n), fmt_n(p$events), a1, a3, fmt_ci(h$delta_auroc, h$lo, h$hi), if (h$hi < h$min_delta) "excluded" else "did not exclude", h$min_delta) }

txt_h2 <- function(pred) {
  if (is.null(pred)) return("[PENDING]"); h2 <- pred$primary$h2; if (is.null(h2) || !nrow(h2)) return("[PENDING]")
  sprintf("For P3 the calibration slope was %.2f and the calibration intercept %.2f; the mean net benefit of P3 over P1 across risk thresholds of 0.5 to 2 times the prevalence was %.4f, positive at %s of the thresholds.",
          h2$cal_slope, h2$cal_intercept, h2$net_benefit_mean_gain, fmt_pct(h2$net_benefit_positive_share, 0)) }

txt_external <- function(ext) {
  if (is.null(ext)) return("[PENDING]"); out <- character()
  if (!is.null(ext$frozen)) { e <- ext$frozen$evaluation; d <- e$deltas[base == "M1" & larger == "M3"]; p <- e$performance
    out <- c(out, sprintf("Applied unchanged to %s (%s patients, %s events; clinical variables shared with the derivation set: %s), the frozen models had an AUROC of %.3f (P1) and %.3f (P3); the paired difference was %s.",
                          sub("uvaholter", "UVA", ext$frozen$external), fmt_n(e$n), fmt_n(e$events), paste(sub("sex_m", "sex", ext$frozen$g0_shared), collapse = " and "), p[model == "M1", auroc], p[model == "M3", auroc], if (nrow(d)) fmt_ci(d$delta_auroc, d$lo, d$hi) else "not estimable")) }
  for (ds in names(ext$refit)) { r <- ext$refit[[ds]]; d <- r$deltas[base == "M1" & larger == "M3"]
    if (nrow(d)) out <- c(out, sprintf("In %s, where the outcome differs, the same model structure refitted by cross-validation (%s cases, %s events of the composite perioperative outcome) gave a paired difference of %s.", DS_LABEL[[ds]], fmt_n(r$n), fmt_n(r$events), fmt_ci(d$delta_auroc, d$lo, d$hi))) }
  if (!is.null(ext$pooled) && ext$pooled$pooled$k >= 2) { pp <- ext$pooled$pooled; out <- c(out, sprintf("Pooled over %d validation sets (random effects) the difference was %s%s.", pp$k, fmt_ci(pp$pooled, pp$lo, pp$hi), if (is.finite(pp$pred_lo)) sprintf("; 95%% prediction interval %.3f to %.3f", pp$pred_lo, pp$pred_hi) else "")) }
  if (!length(out)) "[PENDING]" else paste(out, collapse = " ") }

txt_reliability <- function(instrument, min_icc = 0.4) {
  if (is.null(instrument)) return("[PENDING]"); r <- as.data.table(instrument$reliability); s <- r[group == "SPARK"]; h <- r[group != "SPARK"]
  sprintf("Across %s patients and %s valid blocks, %d of %d SPARK block features reached an ICC of %.1f or more both for adjacent blocks and between the two halves of the recording (adjacent-pair ICC %.2f to %.2f); for conventional HRV %d of %d did so.",
          fmt_n(instrument$n_patients), fmt_n(instrument$n_blocks), sum(s$pass_h5), nrow(s), min_icc, min(s$icc_adjacent_pair, na.rm = TRUE), max(s$icc_adjacent_pair, na.rm = TRUE), sum(h$pass_h5), nrow(h)) }

txt_dynamic <- function(dyn, ds) {
  if (is.null(dyn) || is.null(dyn[[ds]])) return("[PENDING]"); d <- dyn[[ds]]; p <- d$performance; dl <- d$deltas[base == "M1" & larger == "M3"]
  sprintf("In %s (%s patients, %s deaths, median follow-up %.0f days) the out-of-fold C-index was %.3f for P1 and %.3f for P3; the paired difference was %s.", sub("UVAHOLTER", "UVA", toupper(ds)), fmt_n(d$n), fmt_n(d$events), d$median_follow_days, p[model == "M1", c_index], p[model == "M3", c_index],
          if (nrow(dl)) fmt_ci(dl$delta_cindex, dl$lo, dl$hi) else "not estimable") }

# ---- Methods sentences that quote validation summaries of the preparation (json files written by tools/data/) ---------------------------------------------------------------
.json <- function(name, dir = if (dir.exists("results")) "results" else "../results") { f <- file.path(dir, name); if (file.exists(f)) jsonlite::fromJSON(f) else NULL }
txt_detector <- function() { d <- .json("checks/detector_validation_summary_fast_test.json"); if (is.null(d)) return("[PENDING]")
  s <- d$fs200_sinus; sprintf("%s annotated recordings of the VitalDB Arrhythmia set (the held-out four fifths; %s beats in sinus rhythm at 200 Hz after resampling): sensitivity %.3f, positive predictive value %.3f and median absolute error of the RR interval %.1f ms, against the required %.2f, %.2f and %.0f ms", fmt_n(d$n_cases), fmt_n(s$beats), s$sensitivity, s$ppv, s$median_abs_rr_err_ms, d$criteria$sens, d$criteria$ppv, d$criteria$median_abs_rr_err_ms) }
txt_ectopy_cal <- function() { d <- .json("checks/ectopy_calibration.json"); if (is.null(d)) return("[PENDING]")
  sprintf("%s annotated recordings: at 4 to 6%% of annotated ectopic beats the median flagged share was %.1f%%, so a flagged share of 7%% stands in for the 5%% limit", fmt_n(d$cases), 100 * d$median_flagged_share_at_annotated_ectopy_4_to_6_percent) }
txt_af_screen <- function() { d <- .json("checks/af_screen_summary.json"); if (is.null(d)) return("[PENDING]"); t <- d$test; r <- t$recordings
  sprintf("window AUROC %.3f, sensitivity %.3f and specificity %.3f; recording level (burden above 5%%) sensitivity %.3f and specificity %.3f, below the 0.90 required", t$auroc, t$window_sensitivity, t$window_specificity, r$sensitivity, r$specificity) }

