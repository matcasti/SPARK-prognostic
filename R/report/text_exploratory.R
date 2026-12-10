# ==============================================================================
# R/report/text_exploratory.R -- sentence generators for the SPARK-centred analyses (step 20, results/spark_centred*.rds). Same rule as text.R: every number comes from a result object.
#   txt_alone()      SPARK alone against HRV, age and sex, and the clinical battery; share of the clinical discrimination retained; label-permutation null
#   txt_ecg_only()   SPARK with age and sex (an ECG-based model) against age and sex and against the clinical battery
#   txt_sparkplus()  SPARK with HRV, and with everything
#   txt_screen()     every combination of feature blocks and the feature-permutation null
#   txt_robust()     boosted trees, Cox models, selection stability, one-feature-at-a-time associations
# ==============================================================================
.lad <- function(sc, lab) { r <- sc$ladder[label == lab]; if (nrow(r)) r[1] else NULL }
.dlt <- function(sc, a, b) { r <- sc$ladder_deltas[base_label == a & larger_label == b]; if (nrow(r)) r[1] else NULL }
.ret <- function(sc, ref, sp) { r <- sc$retained[reference == ref & spark == sp]; if (nrow(r)) r[1] else NULL }
.ci <- function(r, d = 3) sprintf(paste0("%.", d, "f (95%% CI %.", d, "f to %.", d, "f)"), r$auroc, r$lo, r$hi)
.n3 <- function(x, d = 3) ifelse(x != 0 & abs(x) < 0.5 * 10^-d, sprintf(paste0("%.", d + 1L, "f"), x), sprintf(paste0("%.", d, "f"), x))
.dci <- function(r, d = 3) sprintf("%s (95%% CI %s to %s)", .n3(r$delta, d), .n3(r$lo, d), .n3(r$hi, d))
.pfmt <- function(p) if (p < 0.001) "<0.001" else sprintf("%.3f", p)

# a difference with its interval, in words that follow the direction: "SPARK higher", "SPARK lower" or "no difference shown" (an interval that includes 0 never establishes equivalence)
.dir <- function(r, what = "the SPARK model") if (r$lo > 0) sprintf("%s was higher (the interval lies above 0)", what) else if (r$hi < 0) sprintf("%s was lower (the interval lies below 0)", what) else sprintf("the interval includes 0 and spans %.3f to %.3f, so the data neither separate the two nor establish equivalence", r$lo, r$hi)
.outcome <- function(sc) if (grepl("^(vitaldb|mover)", sc$dataset)) "the perioperative composite outcome (in-hospital death or an intensive-care stay)" else "death within 3 years"
.has_battery <- function(sc) { c0 <- .lad(sc, "Clinical"); !is.null(c0) && c0$n_features > 2 }      # MUSIC has a clinical battery; UVA has age and sex only

txt_alone <- function(sc) {
  if (is.null(sc)) return("[PENDING]"); a <- .lad(sc, "SPARK all (G2+G3)"); h <- .lad(sc, "HRV"); c0 <- .lad(sc, "Clinical"); d <- .lad(sc, "Age + sex"); if (is.null(a) || is.null(c0) || is.null(h)) return("[PENDING]")
  pl <- sc$perm_label[model == "G2+G3"]; fw <- sc$perm_fwe; dh <- .dlt(sc, "HRV", "SPARK all (G2+G3)"); bat <- .has_battery(sc)
  s1 <- sprintf("Using only the SPARK features (%d candidates: parameters and latent-state summaries), the cross-validated AUROC for %s was %s, against %.3f for conventional HRV alone, %.3f for age and sex alone%s (%s patients with every SPARK feature, %s events).",
                a$n_features, .outcome(sc), .ci(a), h$auroc, if (!is.null(d)) d$auroc else NA_real_, if (bat) sprintf(" and %.3f for the full clinical battery", c0$auroc) else "", fmt_n(sc$n), fmt_n(sc$events))
  s2 <- sprintf("Fitted to outcomes shuffled across patients the same model gave a mean AUROC of %.3f (95th percentile %.3f; %d permutations): permutation p %s, and %s for the largest of the %d SPARK-only models.", pl$null_mean, pl$null_q95, sc$perms, .pfmt(pl$p), .pfmt(fw$p), fw$n_models)
  s3 <- sprintf("Against conventional HRV the paired difference was %s; %s.", .dci(dh), .dir(dh))
  if (bat) { dc <- .dlt(sc, "Clinical", "SPARK all (G2+G3)"); r <- .ret(sc, "Clinical", "SPARK all (G2+G3)")
    s4 <- sprintf("Against the clinical battery the paired difference was %s; %s. The SPARK model retained %.0f%% (95%% CI %.0f%% to %.0f%%) of the battery's discrimination above chance (AUROC minus 0.5).", .dci(dc), .dir(dc), 100 * r$retained, 100 * r$lo, 100 * r$hi) }
  else { da <- .dlt(sc, "Age + sex", "SPARK all (G2+G3)"); s4 <- if (is.null(da)) "" else sprintf("Against age and sex, the only clinical information in this dataset, the paired difference was %s; %s.", .dci(da), .dir(da)) }
  paste(s1, s2, s3, s4) }

txt_ecg_only <- function(sc) {
  if (is.null(sc)) return("[PENDING]"); s <- .lad(sc, "Age + sex + SPARK all"); b <- .lad(sc, "Age + sex"); c0 <- .lad(sc, "Clinical"); g <- .dlt(sc, "Age + sex", "Age + sex + SPARK all"); hh <- .dlt(sc, "Age + sex", "Age + sex + HRV"); if (is.null(s) || is.null(b)) return("[PENDING]")
  o <- sprintf("Adding the SPARK features to age and sex, the only clinical information a recording of RR intervals brings with it, changed the AUROC from %.3f to %s (paired difference %s); conventional HRV added to age and sex gave a difference of %s.", b$auroc, .ci(s), .dci(g), if (is.null(hh)) "[PENDING]" else .dci(hh))
  if (.has_battery(sc)) o <- paste(o, sprintf("The model with age, sex and SPARK did not need ejection fraction, natriuretic peptide, functional class or drugs, and its AUROC was %.3f below that of the full clinical battery (%.3f).", c0$auroc - s$auroc, c0$auroc))
  o }

txt_sparkplus <- function(sc) {
  if (is.null(sc)) return("[PENDING]"); a <- .lad(sc, "SPARK all + HRV"); e <- .dlt(sc, "Clinical + HRV", "Everything"); ca <- .dlt(sc, "Clinical", "Clinical + SPARK all"); sh <- .dlt(sc, "HRV", "SPARK all + HRV"); if (is.null(a) || is.null(e)) return("[PENDING]")
  base <- if (.has_battery(sc)) "the clinical battery" else "age and sex"
  sprintf("Combining SPARK with conventional HRV gave an AUROC of %s; relative to HRV alone the paired difference was %s. Adding every SPARK feature to %s changed the AUROC by %s, and adding all the SPARK features to %s with conventional HRV by %s.",
    .ci(a), if (is.null(sh)) "[PENDING]" else .dci(sh), base, if (is.null(ca)) "[PENDING]" else .dci(ca), base, .dci(e)) }

txt_screen <- function(sc) {
  if (is.null(sc)) return("[PENDING]"); s <- sc$screen; f <- sc$perm_feature; if (!nrow(s)) return("[PENDING]")
  sprintf("Across all %d combinations of feature blocks that contain SPARK, the paired AUROC gain over the same combination without SPARK had a median of %.3f (range %.3f to %.3f) and a lower confidence bound above 0 in %d of them; nothing was selected from this set. Shuffling the SPARK block across patients, which keeps its distribution and its internal correlation but removes any link to the outcome, gave a gain of %s on average over the clinical battery with HRV (95th percentile %.3f), against an observed gain of %.3f (permutation p %s).",
    nrow(s), round(median(s$delta), 3) + 0, round(min(s$delta), 3) + 0, round(max(s$delta), 3) + 0, sum(s$lo > 0), if (nrow(f)) sprintf("%.3f", f$null_mean[1]) else "[PENDING]", if (nrow(f)) f$null_q95[1] else NA_real_, if (nrow(f)) f$observed_gain[1] else NA_real_, if (nrow(f)) .pfmt(f$p[1]) else "[PENDING]") }

txt_robust <- function(sc) {
  if (is.null(sc)) return("[PENDING]"); out <- character(); rb <- sc$robustness; u <- sc$univariable
  if (!is.null(rb$xgboost)) { x <- rb$xgboost; g <- function(m) { r <- x[model == m]; if (nrow(r)) r$auroc else NA_real_ }; out <- c(out, sprintf("With gradient-boosted trees instead of the elastic net the AUROC was %.3f for SPARK alone, %.3f for HRV alone and %.3f for SPARK with HRV.", g("G2+G3"), g("G1"), g("G1+G2+G3"))) }
  if (!is.null(rb$cox) && !grepl("^(vitaldb|mover)", sc$dataset)) { p <- rb$cox$performance; g <- function(m) { r <- p[model == m]; if (nrow(r)) r$c_index else NA_real_ }; d <- rb$cox$deltas[base == "G1" & larger == "G2+G3"]
    out <- c(out, sprintf("In Cox models the out-of-fold C-index was %.3f for SPARK alone and %.3f for HRV alone%s.", g("G2+G3"), g("G1"), if (nrow(d)) sprintf(" (paired difference %.3f, 95%% CI %.3f to %.3f)", d$delta_cindex, d$lo, d$hi) else "")) }
  if (!is.null(u) && nrow(u)) { sp <- u[block %in% c("G2", "G3")][order(p_wilcoxon)]; out <- c(out, sprintf("Among the %d SPARK features examined one at a time, %d had a Benjamini-Hochberg q below 0.05 unadjusted, %d after adjustment for age and sex and %d after adjustment for the clinical battery.", nrow(sp), sum(sp$q_wilcoxon < 0.05), sum(sp$q_age_sex < 0.05, na.rm = TRUE), sum(sp$q_clinical < 0.05, na.rm = TRUE))) }
  if (!length(out)) "[PENDING]" else paste(out, collapse = " ") }

# ---- short accessors for the prose of the manuscript (one number or one interval from a result object) -------------------------------------------------------------------
ci_of <- function(sc, label, d = 3) { r <- .lad(sc, label); if (is.null(r)) "[PENDING]" else .ci(r, d) }
auc_of <- function(sc, label, d = 3) { r <- .lad(sc, label); if (is.null(r)) "[PENDING]" else sprintf(paste0("%.", d, "f"), r$auroc) }
dl_of <- function(sc, base, larger, d = 3) { r <- .dlt(sc, base, larger); if (is.null(r)) "[PENDING]" else .dci(r, d) }
ret_of <- function(sc, ref = "Clinical", sp = "SPARK all (G2+G3)") { r <- .ret(sc, ref, sp); if (is.null(r)) "[PENDING]" else sprintf("%.0f%% (95%% CI %.0f%% to %.0f%%)", 100 * r$retained, 100 * r$lo, 100 * r$hi) }
perm_of <- function(sc, mod = "G2+G3") { r <- as.data.frame(sc$perm_label); r <- r[r$model == mod, , drop = FALSE]; if (!nrow(r)) "[PENDING]" else sprintf("null mean %.3f, 95th percentile %.3f, p %s", r$null_mean, r$null_q95, .pfmt(r$p)) }
n_of <- function(sc) sprintf("%s patients, %s %s", fmt_n(sc$n), fmt_n(sc$events), if (grepl("^(vitaldb|mover)", sc$dataset)) "events" else "deaths")

# ---- accessors for the numbers of the Discussion and Results (one number or one interval each) -----------------------------------------------------------------------
.sd <- function(est, lo, hi, d = 3) sprintf("%s (95%% CI %s to %s)", .n3(est, d), .n3(lo, d), .n3(hi, d))
dl_of_h1 <- function(pred) { h <- pred$primary$h1; .sd(h$delta_auroc, h$lo, h$hi) }
dl_of_ext <- function(ext, which = "frozen") { d <- if (which == "frozen") ext$frozen$evaluation$deltas[base == "M1" & larger == "M3"] else ext$refit[[which]]$deltas[base == "M1" & larger == "M3"]; .sd(d$delta_auroc, d$lo, d$hi) }
median_cpu <- function(feas) sprintf("%.1f", feas$patient_cpu_min[["50%"]])
map_auc <- function(ms, ds) sprintf("%.2f", ms[[ds]]$auc)
map_cells <- function(ms, ds) { m <- ms[[ds]]; sprintf("%.0f%% among the %s patients in the lowest third of both drives and %.0f%% among the %s in the highest third of both", 100 * m$low$mort, fmt_n(m$low$n), 100 * m$high$mort, fmt_n(m$high$n)) }

# ---- more accessors (Results) ----------------------------------------------------------------------------------------------------------------------------------------
kg_of <- function(inst, feat) { k <- as.data.table(inst$known_groups)[feature == feat]; if (!nrow(k)) "[PENDING]" else .sd(k$r, k$lo, k$hi, 2) }
conv_of <- function(f) if (is.null(f)) "[PENDING]" else fmt_pct(f$converged_share)
cal_of <- function(ext) { e <- ext$frozen$evaluation$performance[model == "M3"]; sprintf("%.2f and the calibration-in-the-large %.2f on the logit scale, observed-to-expected ratio %.2f, as expected for models derived in a cohort with about three times the mortality; recalibrating the intercept lowered the Brier score from %.4f to %.4f", e$cal_slope, e$cal_intercept, e$oe, e$brier, e$brier_recalibrated) }

map_cor <- function(ms, ds) sprintf("%.2f", ms[[ds]]$cor_xy)

rsp_text <- function(rsp) { if (is.null(rsp)) return("[PENDING: responsiveness in CAST RR].")
  x <- as.data.table(rsp$responsiveness); g <- function(grp, f) x[group == grp & feature == f]; cv <- as.data.table(rsp$convergence); ndrug <- x[group != "all" & feature == "log_sd_p_med", .(group, n)]
  d <- function(r) sprintf("%.2f (95%% CI %.2f to %.2f)", r$dz, r$lo, r$hi); nok <- sum(cv$same_sign); bad <- cv[same_sign == FALSE]
  sprintf("In CAST RR, %d patients had a usable baseline and on-drug record (%s); treatment with the class I antiarrhythmic drugs lowered the variability of both drives, with a standardised change of %s for log SD_p and %s for log SD_s, whereas RMSSD changed by %s and SDNN by %s. The change of log SD_p had the same sign as that of log RMSSD in %d of the %d groups (%s)%s%s.",
          x[group == "all" & feature == "log_sd_p_med"]$n, paste(sprintf("%s %d", ndrug$group, ndrug$n), collapse = ", "), d(g("all", "log_sd_p_med")), d(g("all", "log_sd_s_med")), d(g("all", "log_rmssd")), d(g("all", "log_sdnn")), nok, nrow(cv),
          paste(sub("^all$", "all pairs together", cv[same_sign == TRUE]$group), collapse = " and "),
          if (nrow(bad)) sprintf("; in %s log SD_p fell and log RMSSD did not", paste(sprintf("%s (%.2f against %+.2f)", bad$group, bad$log_sd_p_med, bad$log_rmssd), collapse = " and ")) else "", if (nok == nrow(cv)) ", so the two measures agreed throughout" else "") }

#' Standardised change from baseline to on-drug in CAST RR (all pairs together) of one feature, as "-0.57".
rsp_dz <- function(rsp, key = c("log_sd_p_med", "log_sd_s_med", "log_rmssd", "log_sdnn")) { key <- match.arg(key); if (is.null(rsp)) return("[PENDING]"); x <- as.data.table(rsp$responsiveness); r <- x[group == "all" & feature == key]; if (!nrow(r)) "[PENDING]" else sprintf("%.2f", r$dz) }

txt_sample <- function(rq) { f <- function(ds) { x <- as.data.table(rq$sample_sizes[[ds]]); if (is.null(x) || !nrow(x)) return(NULL); x[model == "M3" & abs(cstat - 0.75) < 1e-9] }
  m <- f("music"); u <- f("uvaholter"); v <- f("vitaldb"); mv <- f("mover"); if (is.null(m) || is.null(u) || is.null(v)) return("[PENDING]")
  one <- function(nm, r) sprintf("%s had %s patients and %s events (%.1f events per candidate parameter), %s the minimum of %s patients and %s events", nm, fmt_n(r$n_available), fmt_n(r$events_available), r$epp_available, if (r$n_available >= r$n_required && r$events_available >= r$events_required) "above" else "below", fmt_n(r$n_required), fmt_n(round(r$events_required)))
  sprintf("By the criteria of Riley et al. [@riley2020sample], for the full model P3 (%d candidate parameters, the same count in every cohort) at an anticipated C statistic of 0.75, among the eligible patients with an evaluable outcome, %s; %s; %s%s. Where the minimum is not reached, the penalised models, the cross-validation and the emphasis on intervals respond to the limit; they do not remove it.", m$parameters, one("MUSIC", m), one("UVA", u),
          if (is.null(mv)) "and " else "", if (is.null(mv)) one("VitalDB", v) else paste0(one("VitalDB", v), "; and ", one("MOVER", mv))) }

