# ==============================================================================
# R/report/text_lowdim.R -- numbers and tables of the manuscript for the low-dimensional summary of SPARK (step 22), the overlap with HRV, the patients left out by the cohort rules, the reliability counts and the
# baseline tables with readable labels. Same rule as text.R: every number comes from a result object.
#   ld_dl(), ld_auc(), ld_lrt(), ld_r2(), ld_r2_all()   one number or interval of results/low_dimensional.rds
#   ld_sel()                                              outcome rate of the patients kept and left out by the cohort rules
#   pl_or(), pl_dl(), pl_share(), tbl_pooled_or(), tbl_pooled_dl()   pooled estimates over the cohorts (step 30) and their supplement tables
#   pl_loo(), pl_bayes(), tbl_pooled_sens()             their sensitivity: one cohort left out, Bayesian random effects
#   rel_pass(), rel_range()                               reliability counts of SPARK and of conventional HRV
#   coh_brief()                                           one sentence per cohort: adults, eligible, analysis set
#   tbl_baseline()                                        Table 1 with variable names and units
# ==============================================================================
.ldr <- function(ld, ds) { x <- ld[[ds]]; if (is.null(x)) NULL else x }
.pf <- function(p) if (p < 0.001) "<0.001" else sprintf("%.3f", p)
ld_dl <- function(ld, ds, b, l, d = 3) { x <- .ldr(ld, ds); if (is.null(x)) return("[PENDING]"); r <- x$deltas[base == b & larger == l]; if (!nrow(r)) "[PENDING]" else sprintf("%.*f (95%% CI %.*f to %.*f)", d, round(r$delta, d) + 0, d, round(r$lo, d) + 0, d, round(r$hi, d) + 0) }
ld_dlv <- function(ld, ds, b, l) { x <- .ldr(ld, ds); r <- x$deltas[base == b & larger == l]; if (!nrow(r)) NA_real_ else r$delta }
ld_auc <- function(ld, ds, model, d = 3) { x <- .ldr(ld, ds); if (is.null(x)) return("[PENDING]"); m <- model; r <- x$performance[model == m]; if (!nrow(r)) "[PENDING]" else sprintf("%.*f", d, r$auroc) }
ld_lrt <- function(ld, ds, adj) { x <- .ldr(ld, ds); if (is.null(x)) return("[PENDING]"); a <- adj; r <- x$lrt[adjusted_for == a]; if (!nrow(r)) "[PENDING]" else sprintf("chi-square %.1f on 2 df, P %s", r$lr_chisq, .pf(r$p)) }
ld_r2 <- function(ld, ds, feature = "log_sd_p_med") { x <- .ldr(ld, ds); if (is.null(x)) return("[PENDING]"); f <- feature; r <- x$r2_hrv[feature == f]; if (!nrow(r)) "[PENDING]" else sprintf("%.0f%%", 100 * r$r2_hrv) }
ld_r2_all <- function(ld, ds) { x <- .ldr(ld, ds); if (is.null(x)) return("[PENDING]"); r <- x$r2_hrv$r2_hrv; sprintf("median %.2f, range %.2f to %.2f", median(r), min(r), max(r)) }

#' Outcome rate of the kept patients and of those left out, as "x% against y%" (patients with an evaluable outcome).
ld_sel <- function(ld, ds) { x <- .ldr(ld, ds); if (is.null(x)) return("[PENDING]"); s <- x$selection; k <- s[reason == "kept"]; o <- s[reason == "left out (any rule)"]
  sprintf("%.1f%% in the %s patients kept and %.1f%% in the %s left out (median age %.0f and %.0f years)", 100 * k$event_rate, format(k$n, big.mark = ","), 100 * o$event_rate, format(o$n, big.mark = ","), k$median_age, o$median_age) }

rel_pass <- function(inst, group = "SPARK") { r <- as.data.table(inst$reliability); s <- if (group == "SPARK") r[group == "SPARK"] else r[group != "SPARK"]; sprintf("%d of %d", sum(s$pass_h5), nrow(s)) }
rel_range <- function(inst) { r <- as.data.table(inst$reliability)[group == "SPARK"]; sprintf("%.2f to %.2f", min(r$icc_adjacent_pair, na.rm = TRUE), max(r$icc_adjacent_pair, na.rm = TRUE)) }
rel_pn <- function(inst) sprintf("%s patients, %s valid blocks", format(inst$n_patients, big.mark = ","), format(inst$n_blocks, big.mark = ","))

#' One sentence about the cohort: adults with a first recording, eligible after the rules, analysis set with its events (`at` is the analysis_table result, `rq` the rr_qc result).
coh_brief <- function(rq, at, ds, label, event_label = "deaths") {
  fl <- rq$flows[[ds]]; if (is.null(fl) || is.null(at[[ds]])) return("[PENDING]"); a <- fl[population == "all adults, first recording"]; t <- as.data.table(at[[ds]]$table)
  sprintf("%s: %s adults with a first recording, %s (%.0f%%) eligible after the signal-quality and rhythm rules; the analysis set has %s patients and %s %s (%.1f%%)%s.",
          label, format(a[1, n], big.mark = ","), format(a[.N, n], big.mark = ","), 100 * a[.N, n] / a[1, n], format(nrow(t), big.mark = ","), format(sum(t$y == 1), big.mark = ","), event_label, 100 * mean(t$y == 1), .lost_note(at[[ds]]$flow)) }
#' Patients eligible with an evaluable outcome who were not analysed because a SPARK feature could not be computed ("" when none).
.lost_note <- function(fl) { if (is.null(fl) || is.null(fl$n) || is.null(fl$step)) return(""); n <- fl$n[fl$step != "with all four G4 descriptors"]; if (length(n) < 2) return(""); lost <- n[1] - n[length(n)]
  if (!is.finite(lost) || lost <= 0) "" else sprintf("; %s eligible patients without every SPARK feature were not analysed", format(lost, big.mark = ",")) }

.var_labels <- c(age = "Age, years", sex_m = "Male sex", nyha = "NYHA class III or IV", lvef = "LVEF, %", nt_probnp = "NT-proBNP, ng/L", diabetes = "Diabetes", ischemic = "Ischaemic aetiology", creatinine = "Creatinine, µmol/L",
  sbp = "Systolic blood pressure, mmHg", beta_blocker = "Beta-blocker", raas_inhibitor = "RAAS inhibitor", loop_diuretic = "Loop diuretic", bmi = "Body mass index, kg/m2", asa = "ASA class", emop = "Emergency surgery",
  preop_htn = "Hypertension", preop_dm = "Diabetes", preop_hb = "Haemoglobin, g/dL", preop_cr = "Creatinine, mg/dL", preop_alb = "Albumin, g/dL", thoracic = "Thoracic surgery", ane_duration_h = "Anaesthesia duration, h")

#' Baseline table with names, units and the natural scale of NT-proBNP (the analysis table keeps its logarithm; quantiles are preserved by the monotone transform).
tbl_baseline <- function(at, outcome_label = "death within 3 years") {
  a2 <- at; tab <- copy(as.data.table(at$table)); g <- at$groups
  if ("log_probnp" %in% names(tab)) { tab[, nt_probnp := exp(log_probnp)]; tab[, log_probnp := NULL]; names(g)[names(g) == "log_probnp"] <- "nt_probnp" }
  if ("nyha" %in% names(tab)) tab[, nyha := ifelse(is.na(nyha), NA_integer_, as.integer(nyha >= 3))]            # an ordinal class with a median of 2 in every column says nothing: report the share in class III or IV
  a2$table <- tab; a2$groups <- g; out <- tbl_characteristics(a2, outcome_label = outcome_label)
  nm <- sub(", (median \\(quartiles\\)|n \\(%\\))$", "", out$Variable); kind <- ifelse(grepl("n \\(%\\)$", out$Variable), ", n (%)", ifelse(grepl("median", out$Variable), ", median (quartiles)", ""))
  out[, Variable := paste0(ifelse(nm %in% names(.var_labels), .var_labels[nm], nm), kind)]; out[] }

#' Range over cohorts of the share of the (rank) variance of the two numbers that the nine HRV indices explain, as "81% to 91%".
ld_r2_rng <- function(ld, dss = c("music", "uvaholter", "vitaldb", "mover")) { v <- unlist(lapply(ld[intersect(dss, names(ld))], function(x) x$r2_hrv[feature %in% c("log_sd_p_med", "log_sd_s_med")]$r2_hrv));      # the four cohorts only (not the 120-Hz re-analysis of VitalDB)
   sprintf("%.0f%% to %.0f%%", 100 * min(v), 100 * max(v)) }

#' Table 3: what the two numbers add to age and sex, to HRV, to age, sex and HRV and to the clinical battery with HRV, by cohort.
tbl_lowdim <- function(ld) {
  lab <- DS_LABEL
  pairs <- list(c("Age + sex", "Age + sex + two numbers", "age and sex", "Age and sex"), c("HRV", "HRV + two numbers", NA, "HRV"), c("Age + sex + HRV", "Age + sex + HRV + two numbers", "age, sex and HRV", "Age, sex and HRV"),
                c("Clinical + HRV", "Clinical + HRV + two numbers", "clinical battery and HRV", "Clinical battery and HRV"))
  rbindlist(lapply(names(lab), function(ds) { x <- ld[[ds]]; if (is.null(x)) return(NULL)
    rbindlist(lapply(pairs, function(pr) { d <- x$deltas[base == pr[1] & larger == pr[2]]; if (!nrow(d)) return(NULL); a <- x$performance[model == pr[1], auroc]; l <- if (is.na(pr[3])) x$lrt[0] else x$lrt[adjusted_for == pr[3]]
      data.table(`Cohort and reference model` = paste0(lab[[ds]], ": ", pr[4]), `AUROC of the reference` = sprintf("%.3f", a), `Difference with the two numbers (95% CI)` = sprintf("%.3f (%.3f to %.3f)", round(d$delta, 3) + 0, round(d$lo, 3) + 0, round(d$hi, 3) + 0),
                 `Likelihood-ratio test (2 df)` = if (nrow(l)) sprintf("%.1f, P %s", l$lr_chisq, .pf(l$p)) else "\u2013",
                 `Same test, normal scores` = if (nrow(l) && !is.null(l$lr_chisq_ranked)) sprintf("%.1f, P %s", l$lr_chisq_ranked, .pf(l$p_ranked)) else "\u2013") })) })) }

# ---- values in absolute terms (step 23: results/absolute_values.rds) ---------------------------------------------------------------------------------------------
.avr <- function(av, ds, drive) { x <- av[[ds]]$values; dr <- drive; if (is.null(x)) NULL else x[drive == dr] }
av_med <- function(av, ds, drive, grp = c("alive", "died"), d = 1) { r <- .avr(av, ds, drive); grp <- match.arg(grp); if (is.null(r) || !nrow(r)) "[PENDING]" else sprintf("%.*f", d, r[[paste0(grp, "_med")]]) }
av_cut <- function(av, ds, drive, which = c("low", "high"), d = 1) { r <- .avr(av, ds, drive); which <- match.arg(which); if (is.null(r) || !nrow(r)) "[PENDING]" else sprintf("%.*f", d, r[[paste0("cut_", which)]]) }
av_rate <- function(av, ds, drive, which = c("low", "high")) { r <- .avr(av, ds, drive); which <- match.arg(which); if (is.null(r) || !nrow(r)) "[PENDING]" else sprintf("%.0f%%", 100 * r[[paste0("rate_", which)]]) }
av_or <- function(av, ds, drive, adj = TRUE) { r <- .avr(av, ds, drive); if (is.null(r) || !nrow(r)) return("[PENDING]"); s <- if (adj) "_adj" else ""
  sprintf("%.2f (95%% CI %.2f to %.2f)", r[[paste0("or_halving", s)]], r[[paste0("or_halving", s, "_lo")]], r[[paste0("or_halving", s, "_hi")]]) }
av_orv <- function(av, ds, drive, adj = TRUE) { r <- .avr(av, ds, drive); if (is.null(r) || !nrow(r)) "[PENDING]" else sprintf("%.1f", r[[paste0("or_halving", if (adj) "_adj" else "")]]) }

#' Table 3: the SPARK values and conventional HRV indices in absolute terms, by cohort: median (quartiles) in survivors and in those who died, outcome rate in the lowest and the highest third, and the odds ratio for halving the value (adjusted for age and sex).
tbl_absolute <- function(av) {
  lab <- DS_LABEL; nm <- c(sd_p = "SD_p, vagal-like (bpm)", sd_s = "SD_s, sympathetic-like (bpm)", sdnn = "SDNN (ms)", rmssd = "RMSSD (ms)")
  rbindlist(lapply(names(lab), function(ds) { x <- av[[ds]]$values; if (is.null(x)) return(NULL)
    rbindlist(lapply(names(nm), function(v) { r <- x[drive == v]; d <- if (r$unit == "bpm") 1L else 0L; f <- function(z) sprintf("%.*f", d, z)
      data.table(`Cohort and index` = paste0(lab[[ds]], ": ", nm[[v]]), `Survived, median (quartiles)` = sprintf("%s (%s to %s)", f(r$alive_med), f(r$alive_q1), f(r$alive_q3)), `Died, median (quartiles)` = sprintf("%s (%s to %s)", f(r$died_med), f(r$died_q1), f(r$died_q3)),
                 `Lowest third` = sprintf("<%s: %.0f%%", f(r$cut_low), 100 * r$rate_low), `Highest third` = sprintf(">%s: %.0f%%", f(r$cut_high), 100 * r$rate_high),
                 `Odds ratio for halving (95% CI)` = sprintf("%.2f (%.2f to %.2f)", r$or_halving_adj, r$or_halving_adj_lo, r$or_halving_adj_hi)) })) })) }

# ---- other outcomes (step 24: results/complications.rds) --------------------------------------------------------------------------------------------------------------
.cxo <- function(cx, ds, out) { o <- cx[[ds]][[out]]; if (is.null(o) || !isTRUE(o$modelled)) NULL else o }
cx_n <- function(cx, ds, out) { o <- cx[[ds]][[out]]; if (is.null(o)) "[PENDING]" else sprintf("%s patients, %s events", format(o$n, big.mark = ","), format(o$events, big.mark = ",")) }
cx_auc <- function(cx, ds, out, model, d = 3) { o <- .cxo(cx, ds, out); if (is.null(o)) return("[PENDING]"); m <- model; r <- o$performance[model == m]; if (!nrow(r)) "[PENDING]" else sprintf("%.*f", d, r$auroc) }
cx_dl <- function(cx, ds, out, b, l, d = 3) { o <- .cxo(cx, ds, out); if (is.null(o)) return("[PENDING]"); r <- o$deltas[base == b & larger == l]; if (!nrow(r)) "[PENDING]" else sprintf("%.*f (95%% CI %.*f to %.*f)", d, round(r$delta, d) + 0, d, round(r$lo, d) + 0, d, round(r$hi, d) + 0) }
cx_or <- function(cx, ds, out, index = "SD_p", ci = FALSE) { o <- .cxo(cx, ds, out); if (is.null(o)) return("[PENDING]"); i <- index; r <- o$odds_halving[index == i]; if (!nrow(r)) "[PENDING]" else if (ci) sprintf("%.1f (95%% CI %.1f to %.1f)", r$or_adj, r$or_adj_lo, r$or_adj_hi) else sprintf("%.1f", r$or_adj) }

#' Table 5: other outcomes than death. AUROC of age and sex, HRV, SPARK (two numbers in MUSIC) and the clinical battery with HRV; gain from SPARK over the battery with HRV; odds ratio of halving SD_p and SDNN (adjusted for age and sex).
tbl_complications <- function(cx) {
  one <- function(ds, out, label, cohort, spk, plus) { o <- .cxo(cx, ds, out); if (is.null(o)) return(NULL); a <- function(m) { r <- o$performance[model == m]; if (nrow(r)) sprintf("%.3f", r$auroc) else "\u2013" }
    d <- o$deltas[base == "Clinical + HRV" & larger == plus]; g <- if (nrow(d)) sprintf("%.3f (%.3f, %.3f)", round(d$delta, 3) + 0, round(d$lo, 3) + 0, round(d$hi, 3) + 0) else "\u2013"
    f <- function(i) { r <- o$odds_halving[index == i]; if (nrow(r)) sprintf("%.1f (%.1f, %.1f)", r$or_adj, r$or_adj_lo, r$or_adj_hi) else "\u2013" }
    data.table(Outcome = paste0(cohort, ": ", label), `n (events)` = sprintf("%s (%s)", format(o$n, big.mark = ","), o$events), `Age, sex` = a("Age + sex"), HRV = a("HRV"), `SPARK*` = a(spk), `Clinical + HRV` = a("Clinical + HRV"),
               `Gain from SPARK*` = g, `OR, halving SD_p` = f("SD_p")) }
  v <- c(aki = "Acute kidney injury", anaemia = "Severe anaemia", liver = "Liver injury", icu2 = "ICU stay of 2 days or more", stay14 = "Hospital stay of 14 days or more"); m <- c(scd = "Sudden cardiac death", pump = "Pump-failure death", noncardiac = "Non-cardiac death")
  w <- c(stay14 = "Hospital stay of 14 days or more", aki = "Acute kidney injury")      # MOVER: the ICU flag alone is not shown, it equals the composite in the analysis set; death alone has too few events
  rbindlist(c(lapply(names(v), function(k) one("vitaldb", k, v[[k]], "VitalDB", "SPARK", "Clinical + HRV + SPARK")), lapply(names(w), function(k) one("mover", k, w[[k]], "MOVER", "SPARK", "Clinical + HRV + SPARK")),
              lapply(names(m), function(k) one("music", k, m[[k]], "MUSIC", "Two numbers", "Clinical + HRV + two numbers")))) }

#' Range of the adjusted odds ratio for halving SD_p over the five VitalDB complications, as "1.6 to 2.6".
cx_or_rng <- function(cx, idx = "SD_p") { v <- vapply(cx$vitaldb, function(o) if (isTRUE(o$modelled)) o$odds_halving[index == idx]$or_adj else NA_real_, 0); sprintf("%.1f to %.1f", min(v, na.rm = TRUE), max(v, na.rm = TRUE)) }

#' Pipe table with its caption (numbered by Quarto) and column widths from the content: pandoc takes the relative widths from the dashes of the separator row, so short numeric columns next to long
#' ones are squeezed and their values run together; every column here is at least `minw` dashes wide.
kable_wide <- function(d, caption, minw = 8L, maxw = 32L) {
  l <- as.character(knitr::kable(d, format = "pipe", caption = caption)); i <- grep("^[|]:?-{3}", l)[1]; lf <- intToUtf8(10)
  cells <- strsplit(sub("^[|]", "", sub("[|]$", "", l[i])), "|", fixed = TRUE)[[1]]
  w <- vapply(seq_along(d), function(j) max(minw, min(maxw, max(nchar(c(names(d)[j], as.character(d[[j]])))))) + if (any(grepl("(", as.character(d[[j]]), fixed = TRUE))) 4L else 0L, 1L)       # a cell with an interval needs a little more room than its characters suggest
  l[i] <- paste0("|", paste(mapply(function(cl, wj) if (grepl(":$", cl)) paste0(strrep("-", wj - 1L), ":") else paste0(":", strrep("-", wj - 1L)), cells, w), collapse = "|"), "|")
  knitr::asis_output(paste0(lf, paste(l, collapse = lf), lf)) }

#' Odds ratio for one standard deviation lower of the log value (adjusted for age and sex), as "1.8"; `ci` adds the interval.
av_sd <- function(av, ds, drive, ci = FALSE) { r <- .avr(av, ds, drive); if (is.null(r) || !nrow(r) || is.null(r$or_sd_adj)) return("[PENDING]"); if (ci) sprintf("%.1f (95%% CI %.1f to %.1f)", r$or_sd_adj, r$or_sd_adj_lo, r$or_sd_adj_hi) else sprintf("%.1f", r$or_sd_adj) }

#' Single-feature AUROC, oriented so that it is at least 0.5, of one feature of the SPARK-alone analyses (e.g. "log_sd_s_med", "sdnn_ms_med").
uv_auc <- function(sc, feat) { u <- as.data.table(sc$univariable)[feature == feat]; if (!nrow(u)) "[PENDING]" else sprintf("%.2f", max(u$auroc, 1 - u$auroc)) }

#' Number of features of a group that stay associated with the outcome after adjustment (Benjamini-Hochberg q < 0.05), as "10 of 27"; `adj` is "q_clinical" or "q_age_sex"; `spark` FALSE counts the conventional HRV indices.
uv_surv <- function(sc, adj = "q_clinical", spark = TRUE) { u <- as.data.table(sc$univariable); u <- if (spark) u[block != "G1"] else u[block == "G1"]; if (!nrow(u)) "[PENDING]" else sprintf("%d of %d", sum(u[[adj]] < 0.05, na.rm = TRUE), nrow(u)) }

# ---- transport of a score of age, sex and the two numbers between the Holter cohorts (step 25: results/transport_two_numbers.rds) -------------------------------------
.trk <- function(tr, key) { x <- tr[[key]]; if (is.null(x)) NULL else x }
tr_auc <- function(tr, key, model, d = 3) { x <- .trk(tr, key); if (is.null(x)) return("[PENDING]"); m <- model; r <- x$performance[model == m]; if (!nrow(r)) "[PENDING]" else sprintf("%.*f", d, r$auroc) }
tr_dl <- function(tr, key, b = "Age + sex", l = "Age + sex + two numbers", d = 3) { x <- .trk(tr, key); if (is.null(x)) return("[PENDING]"); r <- x$deltas[base == b & larger == l]; if (!nrow(r)) "[PENDING]" else sprintf("%.*f (95%% CI %.*f to %.*f)", d, round(r$delta, d) + 0, d, round(r$lo, d) + 0, d, round(r$hi, d) + 0) }
tr_cal <- function(tr, key, what = c("oe", "slope"), model = "Age + sex + two numbers") { x <- .trk(tr, key); what <- match.arg(what); if (is.null(x)) return("[PENDING]"); m <- model; r <- x$performance[model == m]; if (!nrow(r)) "[PENDING]" else sprintf("%.2f", if (what == "oe") r$oe else r$cal_slope) }
tr_n <- function(tr, key) { x <- .trk(tr, key); if (is.null(x)) "[PENDING]" else sprintf("%s patients, %s events", format(x$n_test, big.mark = ","), format(x$events_test, big.mark = ",")) }

# ---- model adequacy (step 26: results/model_adequacy.rds) ------------------------------------------------------------------------------------------------------------
.mas <- function(ma, ds) { x <- ma[[ds]]; if (is.null(x)) NULL else x$summary }
ma_v <- function(ma, ds, col, d = 2) { s <- .mas(ma, ds); if (is.null(s) || is.null(s[[col]])) "[PENDING]" else sprintf("%.*f", d, round(s[[col]], d) + 0) }
ma_pct <- function(ma, ds, col, complement = FALSE) { s <- .mas(ma, ds); if (is.null(s) || is.null(s[[col]])) "[PENDING]" else sprintf("%.0f%%", 100 * (if (complement) 1 - s[[col]] else s[[col]])) }
ma_blocks <- function(ma, ds) { s <- .mas(ma, ds); if (is.null(s)) "[PENDING]" else format(s$blocks, big.mark = ",") }

#' Supplement table: adequacy of the fit, one row per statistic and one column per cohort (text, so that counts and shares keep their own format).
tbl_adequacy <- function(ma) { lab <- DS_LABEL; ds <- names(lab)[vapply(names(lab), function(d) !is.null(.mas(ma, d)), NA)]
  rows <- list(list("Recordings sampled", function(s) sprintf("%d", s$recordings)), list("Blocks refitted", function(s) sprintf("%d", s$blocks)), list("Innovations per block, median", function(s) sprintf("%.0f", s$innovations_median)),
    list("Lag-1 autocorrelation, median", function(s) sprintf("%.2f", round(s$lag1_median, 2) + 0)), list("Blocks with lag-1 autocorrelation below 0.1 in absolute value", function(s) sprintf("%.0f%%", 100 * s$`abs_lag1_below_0.1`)),
    list("RMS autocorrelation, lags 1-10, innovations (median)", function(s) sprintf("%.2f", s$ac_rms_median)), list("RMS autocorrelation, lags 1-10, the series itself (median)", function(s) sprintf("%.2f", s$raw_ac_rms_median)),
    list("Blocks that do not reject whiteness (Ljung-Box, lag 10)", function(s) sprintf("%.0f%%", 100 * s$white_share)), list("Excess kurtosis, median", function(s) sprintf("%.1f", s$kurtosis_median)),
    list("Excess kurtosis, 75th percentile", function(s) sprintf("%.1f", s$kurtosis_q3)))
  out <- data.table(Statistic = vapply(rows, `[[`, "", 1L)); for (d in ds) set(out, j = lab[[d]], value = vapply(rows, function(r) r[[2L]](.mas(ma, d)), "")); out }

# ---- the sampling-rate comparison (step 29: results/sampling_rate.rds) ------------------------------------------------------------
#' Agreement of the features at 500 and 120 Hz, as "median 0.97, range 0.83 to 1.00, over 34 features".
sr120_rho <- function(srt) { a <- srt$agreement; if (is.null(a)) return("[PENDING]"); sprintf("median %.2f, range %.2f to %.2f, over %d features", median(a$spearman), min(a$spearman), max(a$spearman), nrow(a)) }
#' Spearman correlation of one feature between 500 and 120 Hz, as "0.99".
sr120_one <- function(srt, f) { a <- srt$agreement[feature == f]; if (is.null(a) || !nrow(a)) "[PENDING]" else sprintf("%.2f", a$spearman) }
#' Largest absolute change of a paired ladder difference between 500 and 120 Hz, as "0.009".
sr120_maxd <- function(srt) { l <- srt$ladder_deltas; if (is.null(l)) "[PENDING]" else sprintf("%.3f", max(abs(l$delta_500 - l$delta_120))) }
#' Patients of the VitalDB analysis set at each rate, as "4,064 at 500 Hz and 4,091 at 120 Hz, 3,961 in both".
sr120_n <- function(srt) { s <- srt$sets; if (is.null(s)) "[PENDING]" else sprintf("%s at 500 Hz and %s at 120 Hz, %s in both", fmt_n(s$patients[1]), fmt_n(s$patients[2]), fmt_n(s$both[1])) }

#' Range of point estimates over cohorts, as "0.05 to 0.12": ld_rng() for the two-number deltas of results/low_dimensional.rds, dl_rng() for the ladder deltas of a list of spark_centred results.
ld_rng <- function(ld, dss, b, l, d = 2) { v <- vapply(dss, function(ds) ld_dlv(ld, ds, b, l), 0); if (all(is.na(v))) "[PENDING]" else sprintf("%.*f to %.*f", d, min(v, na.rm = TRUE), d, max(v, na.rm = TRUE)) }
dl_rng <- function(scs, base, larger, d = 2) { v <- vapply(scs, function(sc) { r <- .dlt(sc, base, larger); if (is.null(r)) NA_real_ else r$delta }, 0); if (all(is.na(v))) "[PENDING]" else sprintf("%.*f to %.*f", d, min(v, na.rm = TRUE), d, max(v, na.rm = TRUE)) }
#' Split-half ICC of the two amplitudes (UVA reliability table), as "0.88 and 0.90".
icc_amp <- function(inst) { r <- as.data.table(inst$reliability); f <- function(x) r[feature == x]$icc_first_vs_second_half; if (!nrow(r)) "[PENDING]" else sprintf("%.2f and %.2f", f("log_sd_p"), f("log_sd_s")) }
#' Range of the gain over age and sex of the frozen score of age, sex and the two numbers over the transport directions, as "0.03 to 0.06".
tr_rng <- function(tr, keys = c("music_to_uvaholter", "uvaholter_to_music", "vitaldb_to_mover", "mover_to_vitaldb"), d = 2) { v <- vapply(keys, function(k) { x <- .trk(tr, k); if (is.null(x)) NA_real_ else x$deltas[base == "Age + sex" & larger == "Age + sex + two numbers"]$delta }, 0)
  if (all(is.na(v))) "[PENDING]" else sprintf("%.*f to %.*f", d, min(v, na.rm = TRUE), d, max(v, na.rm = TRUE)) }
#' Odds ratio for halving, adjusted for age, sex and mean heart rate (step 23), as "2.4" or with its interval.
av_orhr <- function(av, ds, drive, ci = FALSE) { r <- .avr(av, ds, drive); if (is.null(r) || !nrow(r) || is.null(r$or_halving_adj_hr)) return("[PENDING]")
  if (ci) sprintf("%.2f (95%% CI %.2f to %.2f)", r$or_halving_adj_hr, r$or_halving_adj_hr_lo, r$or_halving_adj_hr_hi) else sprintf("%.1f", r$or_halving_adj_hr) }
#' Spearman correlation of an index with age in one cohort of the analysis table (unadjusted; Figure 1b), as "-0.68".
age_rho <- function(at, ds, v) { t <- as.data.table(at[[ds]]$table); x <- switch(v, sd_p = t$log_sd_p_med, sd_s = t$log_sd_s_med, rmssd = log(t$rmssd_ms_med), sdnn = log(t$sdnn_ms_med)); k <- is.finite(x) & is.finite(t$age)
  sprintf("%.2f", cor(x[k], t$age[k], method = "spearman")) }

# ---- pooled over the cohorts (step 30: results/pooled.rds) ---------------------------------------------------------------------------------------------------------------------------
.plo <- function(pl, drive, adjusted, scale) { if (is.null(pl)) return(NULL); r <- as.data.table(pl$odds_ratios$pooled); dr <- drive; a <- adjusted; s <- scale; r <- r[drive == dr & adjusted == a & scale == s]; if (nrow(r)) r else NULL }
.pld <- function(pl, table, b, l = NULL) { if (is.null(pl)) return(NULL); r <- if (table == "final") as.data.table(pl$final[[b]]$pooled) else as.data.table(pl[[table]]$pooled)[base == b & larger == l]; if (nrow(r)) r else NULL }
#' Pooled odds ratio (step 30) for one index, scale ("per halving", "per SD lower") and adjustment ("none", "age, sex", "age, sex, heart rate"), as "1.76 (95% CI 1.19 to 2.60)", or "1.76" with
#' ci = FALSE; lab = "" drops the "95% CI " label; het = TRUE adds "; I^2 92%; 95% prediction interval 0.61 to 5.10".
pl_or <- function(pl, drive, adjusted = "age, sex", scale = "per halving", ci = TRUE, het = FALSE, lab = "95% CI ") { r <- .plo(pl, drive, adjusted, scale); if (is.null(r)) return("[PENDING]"); if (!ci) return(sprintf("%.2f", r$estimate))
  sprintf("%.2f (%s%.2f to %.2f%s)", r$estimate, lab, r$lo, r$hi, if (het) sprintf("; I^2^ %.0f%%; 95%% prediction interval %.2f to %.2f", 100 * r$I2, r$pred_lo, r$pred_hi) else "") }
#' I^2 of a pooled odds ratio, as "92%".
pl_or_i2 <- function(pl, drive, adjusted = "age, sex", scale = "per halving") { r <- .plo(pl, drive, adjusted, scale); if (is.null(r)) "[PENDING]" else sprintf("%.0f%%", 100 * r$I2) }
#' Pooled paired AUROC difference: table "two_numbers" (step 22) or "ladder" (step 20) with the base and the larger model, or "final" with b = "four" or "validation" (P1 -> P3), as
#' "0.059 (95% CI 0.034 to 0.085)" (lab = "" drops the label); het = TRUE adds "; I^2 19%; 95% prediction interval 0.007 to 0.112".
.pn <- function(x, d = 3) sub("^-(0[.]0+)$", "\\1", .n3(round(x, d + 1L) + 0, d))      # a value that rounds to zero prints as 0.000, never -0.000 or -0.0000
pl_dl <- function(pl, table, b, l = NULL, het = FALSE, d = 3, lab = "95% CI ") { r <- .pld(pl, table, b, l); if (is.null(r)) return("[PENDING]")
  sprintf("%s (%s%s to %s%s)", .pn(r$estimate, d), lab, .pn(r$lo, d), .pn(r$hi, d), if (het) sprintf("; I^2^ %.0f%%; 95%% prediction interval %s to %s", 100 * r$I2, .pn(r$pred_lo, d), .pn(r$pred_hi, d)) else "") }
#' 95% prediction interval of a pooled odds ratio, as "0.61 to 5.10".
pl_or_pi <- function(pl, drive, adjusted = "age, sex", scale = "per halving") { r <- .plo(pl, drive, adjusted, scale); if (is.null(r)) "[PENDING]" else sprintf("%.2f to %.2f", r$pred_lo, r$pred_hi) }
#' Share of one cohort in the weight of the pooled P1 -> P3 difference, as "66%".
pl_share <- function(pl, ds, set = "four") { if (is.null(pl)) return("[PENDING]"); w <- as.data.table(pl$final[[set]]$cohorts)[dataset == ds]$weight; if (!length(w)) "[PENDING]" else sprintf("%.0f%%", 100 * w) }
#' Number of pooled estimates, as "41".
pl_count <- function(pl) if (is.null(pl)) "[PENDING]" else as.character(nrow(pl$odds_ratios$pooled) + nrow(pl$two_numbers$pooled) + nrow(pl$ladder$pooled) + length(pl$final))
PL_INDEX <- c(sd_p = "SD_p", sd_s = "SD_s", sdnn = "SDNN", rmssd = "RMSSD")
PL_MODEL <- c(`SPARK all (G2+G3)` = "SPARK", `SPARK all + HRV` = "HRV + SPARK", `Age + sex + SPARK all` = "Age + sex + SPARK",
              `Age + sex + HRV + SPARK all` = "Age + sex + HRV + SPARK", `Clinical + SPARK all` = "Clinical + SPARK", Everything = "Clinical + HRV + SPARK")
.pl_lab <- function(x) ifelse(x %in% names(PL_MODEL), PL_MODEL[x], x)
#' Supplement tables of the pooled estimates (step 30): odds ratios, and paired AUROC differences, each with the cohort estimates, the pooled estimate (REML, Hartung-Knapp-Sidik-Jonkman), I^2, tau, the
#' prediction interval and the DerSimonian-Laird estimate.
.pl_wide <- function(cohorts, by, fmt) { cc <- as.data.table(cohorts); cc[, cell := fmt(estimate)]; w <- dcast(cc, as.formula(paste(paste(by, collapse = " + "), "~ cohort")), value.var = "cell")
  for (k in setdiff(unname(DS_LABEL), names(w))) set(w, j = k, value = NA_character_); for (k in unname(DS_LABEL)) set(w, j = k, value = ifelse(is.na(w[[k]]), "–", w[[k]])); w }
tbl_pooled_or <- function(pl) { if (is.null(pl)) return(NULL); p <- as.data.table(pl$odds_ratios$pooled); f2 <- function(x) sprintf("%.2f", x); by <- c("drive", "scale", "adjusted")
  p <- merge(p, .pl_wide(pl$odds_ratios$cohorts, by, f2), by = by, sort = FALSE)
  p[, ord := match(drive, names(PL_INDEX)) * 100 + match(scale, c("per halving", "per SD lower")) * 10 + match(adjusted, c("none", "age, sex", "age, sex, heart rate"))]; setorder(p, ord)
  p[, .(Index = PL_INDEX[drive], `Odds ratio` = paste0(scale, "; ", ifelse(adjusted == "none", "unadjusted", adjusted)), MUSIC, UVA, VitalDB, MOVER,
        `Pooled (95% CI)` = sprintf("%.2f (%.2f to %.2f)", estimate, lo, hi), `I^2^` = sprintf("%.0f%%", 100 * I2), `Prediction interval` = sprintf("%.2f to %.2f", pred_lo, pred_hi),
        `DerSimonian-Laird` = sprintf("%.2f (%.2f to %.2f)", dl_estimate, dl_lo, dl_hi))] }
tbl_pooled_dl <- function(pl) { if (is.null(pl)) return(NULL); f3 <- function(x) .pn(x, 3)
  one <- function(x) { p <- as.data.table(x$pooled); by <- intersect(c("base", "larger", "set"), names(p)); p <- merge(p, .pl_wide(x$cohorts, by, f3), by = by, sort = FALSE)
    if (!"base" %in% names(p)) p[, `:=`(base = "Clinical + HRV (P1)", larger = ifelse(grepl("^all", set), "+ SPARK parameters and states (P3)", "+ SPARK parameters and states (P3), validation sets only"))]
    p[, .(Comparison = sprintf("%s → %s", .pl_lab(base), .pl_lab(larger)), MUSIC, UVA, VitalDB, MOVER, `Pooled (95% CI)` = sprintf("%s (%s to %s)", f3(estimate), f3(lo), f3(hi)), `I^2^` = sprintf("%.0f%%", 100 * I2),
          `Prediction interval` = ifelse(is.finite(pred_lo), sprintf("%s to %s", f3(pred_lo), f3(pred_hi)), "–"), `DerSimonian-Laird` = sprintf("%s (%s to %s)", f3(dl_estimate), f3(dl_lo), f3(dl_hi)))] }
  rbind(one(pl$two_numbers), one(pl$ladder), one(pl$final$four), one(pl$final$validation)) }
#' Sensitivity of one pooled estimate (step 30): the range of the pooled estimates with one cohort left out, as "1.66 to 2.00", and the Bayesian random-effects estimate, as
#' "1.76 (95% credible interval 1.23 to 2.62; predictive interval 0.79 to 4.08)". kind "odds" takes drive, adjusted, scale; the others take the table ("two_numbers", "ladder") and the two models.
.plany <- function(pl, kind, a, b, c) if (kind == "odds") .plo(pl, a, b, c) else .pld(pl, kind, a, b)
pl_loo <- function(pl, kind, a, b = NULL, c = NULL, d = if (kind == "odds") 2 else 3) { r <- .plany(pl, kind, a, b, c); if (is.null(r) || !is.finite(r$loo_min)) "[PENDING]" else sprintf("%s to %s", .pn(r$loo_min, d), .pn(r$loo_max, d)) }
pl_bayes <- function(pl, kind, a, b = NULL, c = NULL, d = if (kind == "odds") 2 else 3) { r <- .plany(pl, kind, a, b, c); if (is.null(r)) return("[PENDING]")
  sprintf("%s (95%% credible interval %s to %s; predictive interval %s to %s)", .pn(r$bayes_estimate, d), .pn(r$bayes_lo, d), .pn(r$bayes_hi, d), .pn(r$bayes_pred_lo, d), .pn(r$bayes_pred_hi, d)) }
#' Supplement table: every pooled estimate with its sensitivity analyses (one cohort left out; Bayesian random effects with a half-normal prior on tau).
tbl_pooled_sens <- function(pl) { if (is.null(pl)) return(NULL); f <- function(x, d) .pn(x, d)
  row <- function(p, what, d) p[, .(Quantity = what, `Pooled [95% CI]` = sprintf("%s [%s, %s]", f(estimate, d), f(lo, d), f(hi, d)), `Prediction interval` = ifelse(is.finite(pred_lo), sprintf("%s to %s", f(pred_lo, d), f(pred_hi, d)), "-"),
    `One cohort out` = ifelse(is.finite(loo_min), sprintf("%s to %s", f(loo_min, d), f(loo_max, d)), "-"), `Bayesian [95% CrI]` = sprintf("%s [%s, %s]", f(bayes_estimate, d), f(bayes_lo, d), f(bayes_hi, d)),
    `Bayesian predictive` = sprintf("%s to %s", f(bayes_pred_lo, d), f(bayes_pred_hi, d)))]
  o <- as.data.table(pl$odds_ratios$pooled); o[, ord := match(drive, names(PL_INDEX)) * 100 + match(scale, c("per halving", "per SD lower")) * 10 + match(adjusted, c("none", "age, sex", "age, sex, heart rate"))]; setorder(o, ord)
  lab_o <- o[, sprintf("OR %s %s (%s)", scale, PL_INDEX[drive], ifelse(adjusted == "none", "unadjusted", paste("adjusted for", adjusted)))]
  dl <- function(x) { p <- as.data.table(x$pooled); if (!"base" %in% names(p)) p[, `:=`(base = "Clinical + HRV (P1)", larger = paste("+ SPARK parameters and states (P3),", set))]; p }
  t2 <- dl(pl$two_numbers); lad <- dl(pl$ladder); fin <- rbind(dl(pl$final$four), dl(pl$final$validation), fill = TRUE)
  rbind(row(o, lab_o, 2), row(t2, t2[, sprintf("%s → %s", .pl_lab(base), .pl_lab(larger))], 3), row(lad, lad[, sprintf("%s → %s", .pl_lab(base), .pl_lab(larger))], 3), row(fin, fin[, sprintf("%s → %s", .pl_lab(base), .pl_lab(larger))], 3)) }
