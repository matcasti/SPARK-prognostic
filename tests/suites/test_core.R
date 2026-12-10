# Unit checks of the leakage guards, the metrics, the grouped folds and the recording contract (no SPARK fits, no data).
#   Rscript tests/suites/test_core.R
source("config.R"); source("R/load.R"); suppressPackageStartupMessages(library(data.table)); load_project_code(c("core", "io", "signals", "features", "models", "report"))
check <- function(name, cond) { if (!isTRUE(cond)) stop("FAILED: ", name, call. = FALSE); cat(sprintf("ok   %s\n", name)) }
fails <- function(expr) inherits(try(expr, silent = TRUE), "try-error")

# windows and leakage
t <- seq(0, 7200, by = 1); w <- feature_window(t, t0 = 7200, hours = 1); check("feature window is [t0 - h, t0): excludes t0 itself", sum(w) == 3600 && !w[t == 7200] && w[t == 3600])
check("valid_fraction counts usable RR over the window", abs(valid_fraction(seq(0.8, 3600, by = 0.8), rep(0.8, 4500), t0 = 3600, hours = 1) - 1) < 1e-3)
check("leakage guard stops a feature after t0", fails(assert_no_leakage(feature_end = 10, t0 = 5, outcome_time = Inf)))
check("outcome at or before t0 is refused", fails(assert_no_leakage(feature_end = 3, t0 = 5, outcome_time = 5)))
check("a clean row passes", isTRUE(assert_no_leakage(feature_end = 4, t0 = 5, outcome_time = c(Inf, NA, 9))))

# metrics
set.seed(1); y <- rbinom(4000, 1, 0.2); p <- plogis(rnorm(4000, qlogis(0.2), 0.3) + 1.2 * (y - 0.2))
check("auroc equals the Mann-Whitney value (perfect, reversed, tied)", auroc(c(0, 0, 1, 1), c(.1, .2, .8, .9)) == 1 && auroc(c(0, 0, 1, 1), c(.9, .8, .2, .1)) == 0 && auroc(c(0, 1), c(.5, .5)) == 0.5)
check("auroc agrees with a direct pairwise count", { a <- p[y == 1]; b <- p[y == 0]; abs(auroc(y, p) - mean(outer(a, b, ">") + 0.5 * outer(a, b, "=="))) < 1e-10 })
check("auprc of a perfect ranking is 1; prevalence-level for a random one", auprc(c(0, 0, 1, 1), c(.1, .2, .8, .9)) == 1 && abs(auprc(y, runif(4000)) - mean(y)) < 0.04)
check("brier of the true risk is below the one of a constant", { r <- runif(4000, 0.05, 0.5); yy <- rbinom(4000, 1, r); brier(yy, r) < brier(yy, rep(mean(yy), 4000)) })
cal <- { r <- runif(20000, 0.05, 0.6); yy <- rbinom(20000, 1, r); calibration(yy, r) }; check("calibration slope and intercept are ideal for the true risk", abs(cal["slope"] - 1) < 0.08 && abs(cal["intercept"]) < 0.08 && abs(cal["oe"] - 1) < 0.05)
nb <- net_benefit(y, rep(mean(y), 4000), 0.2); check("net benefit of acting on everybody equals the treat-all curve", abs(nb$model - nb$all) < 1e-12)
pid <- rep(1:400, each = 10); yy <- rbinom(4000, 1, 0.3); pp <- runif(4000)
d <- paired_delta(yy, pp, pp, pid, n = 200); check("paired difference of a model with itself is exactly 0", all(d == 0))
b <- boot_patients(pid, function(r) mean(yy[r]), n = 500); check("patient bootstrap interval covers the estimate and is narrower than [0, 1]", b["lo"] < b["estimate"] && b["estimate"] < b["hi"] && b["hi"] - b["lo"] < 0.2)

# alert burden and measurement properties
ab <- alert_burden(y, p, sens = 0.8, days = rep(0.5, length(y))); check("alert burden: sensitivity reaches the target and alerts are counted per patient-day", ab$sensitivity >= 0.8 && abs(ab$alerts_per_100_patient_days - 100 * mean(p >= ab$threshold) / 0.5) < 1e-9)
check("alert burden: a stricter sensitivity target needs more alerts", alert_burden(y, p, 0.9)$alerts_per_100_patient_days > alert_burden(y, p, 0.5)$alerts_per_100_patient_days)
set.seed(5); g <- rep(1:300, each = 6); x <- rnorm(300, 0, 1)[g] + rnorm(1800, 0, 1); check("ICC of a measure with equal between and within variance is about 0.5", abs(icc_oneway(x, g) - 0.5) < 0.06)
check("ICC is about 0 for pure noise and about 1 for a constant per patient", abs(icc_oneway(rnorm(1800), g)) < 0.06 && icc_oneway(rnorm(300)[g], g) > 0.999)
check("ICC works with unequal block counts and missing blocks", { xx <- x; xx[sample(1800, 300)] <- NA; abs(icc_oneway(xx, g) - 0.5) < 0.08 })
check("standard error of measurement shrinks as reliability rises", sem(x, 0.9) < sem(x, 0.5))

# validation design
pid <- rep(1:200, times = sample(2:8, 200, TRUE)); yrow <- ave(rbinom(length(pid), 1, 0.15) * (pid %% 4 == 0), pid, FUN = max); f <- grouped_folds(pid, yrow, k = 5, repeats = 3, seed = 3)
check("every patient is in exactly one fold per repetition", all(apply(f, 2, function(col) all(tapply(col, pid, function(z) length(unique(z))) == 1))))
check("folds are balanced in patients and in patients with the outcome", all(apply(f, 2, function(col) { n <- tapply(pid, col, function(z) length(unique(z))); e <- tapply(pid[yrow == 1], col[yrow == 1], function(z) length(unique(z))); diff(range(n)) <= 2 && diff(range(e)) <= 2 })))
check("repetitions differ", !identical(f[, 1], f[, 2]))
sp <- dataset_splits(rep(c("a", "b", "c"), c(5, 4, 3))); check("leave-one-dataset-out keeps train and test disjoint", all(vapply(sp, function(s) !length(intersect(s$train, s$test)) && length(c(s$train, s$test)) == 12, NA)))
check("nested feature sets are nested", { ns <- nested_feature_sets(c(a = "G0", b = "G1", c = "G2"), list(M0 = "G0", M1 = c("G0", "G1"), M2 = c("G0", "G1", "G2"))); all(ns$M0 %in% ns$M1) && all(ns$M1 %in% ns$M2) })

# recording contract
ok <- data.table(time = cumsum(rep(0.8, 100)), rri = rep(0.8, 100)); check("a clean recording passes the contract", nrow(standard_recording(copy(ok), cfg$io)) == 100)
check("unsorted times, missing values, implausible RR and missing columns are refused", fails(standard_recording(copy(ok)[c(2, 1, 3:100)], cfg$io)) && fails(standard_recording(copy(ok)[, rri := replace(rri, 3, NA)], cfg$io)) &&
      fails(standard_recording(copy(ok)[, rri := replace(rri, 3, 5)], cfg$io)) && fails(standard_recording(ok[, .(time)], cfg$io)))
# UVA Holter adapter on synthetic annotations (no patient data)
ln <- c("1000 NORMAL (N 1 2", "1800 NORMAL (N 1 2", "2650 NORMAL (N 1 2", "3500 PVC (N 1 2", "4400 NORMAL (N 1 2", "5250 NORMAL (N 1 2", "5300 ARFCT (N 1 2", "6100 NORMAL (N 1 2", "6900 RHYTHM", "6900 AUX (AFIB", "7700 NORMAL (AFIB 1 2", "bad line")
b <- parse_bea(ln); check("parse_bea reads times, labels and rhythm and skips malformed lines", nrow(b) == 11 && b$beat_ms[1] == 1000 && b$label[4] == "PVC" && any(b$label == "AUX" & b$rhythm == "(AFIB"))
parse_bea_ref <- function(lines) { lines <- trimws(lines[nzchar(trimws(lines))]); parts <- strsplit(lines, "[[:space:]]+"); ok <- vapply(parts, function(p) length(p) >= 2 && grepl("^-?[0-9]+$", p[1]), NA)
  parts <- parts[ok]; data.table(beat_ms = as.numeric(vapply(parts, `[`, "", 1)), label = vapply(parts, `[`, "", 2), rhythm = vapply(parts, function(p) if (length(p) >= 3) p[3] else "", "")) }
set.seed(9); odd <- c("", "   ", "12", "x 5 6", "  300  NORMAL   (N  1 2  ", "400\tPVC\t(N", "-5 NORMAL", "7 AUX (AFIB extra", "8 RHYTHM", "1.5 NORMAL", "9 NORMAL (N", "10 NORMAL")
big <- c(odd, sprintf("%d %s %s 1 2", sample(1e6, 3000), sample(c("NORMAL", "PVC", "AUX", "ARFCT"), 3000, TRUE), sample(c("(N", "(AFIB", "(P", ""), 3000, TRUE)))
check("vectorised parse_bea gives the same table as the line-by-line split (odd lines included)", isTRUE(all.equal(parse_bea(big), parse_bea_ref(big))) && nrow(parse_bea(character())) == 0)
r <- bea_to_recording(b, cfg$io); check("NN intervals skip those touching an ectopic beat and artefact marks are not beats", identical(round(r$recording$rri, 3), c(0.8, 0.85, 0.85, 0.85, 1.6)) && r$qc$n_artefact_marks == 1)
check("quality counts: ectopic share and the AF share (from the AUX rows) are computed", abs(r$qc$frac_ectopic - 1 / 8) < 1e-9 && r$qc$af_share > 0 && r$qc$af_share < 1 && r$qc$n_rhythm_marks == 1)
check("an empty or one-beat file gives an empty recording, not an error", nrow(bea_to_recording(parse_bea("1000 NORMAL (N"), cfg$io)$recording) == 0)
info <- data.table(`Holter ID` = c("a", "b", "c", "d"), `Patient ID` = c(1, 1, 2, 3), Sequence = c(2, 1, 1, 1), `Days from First` = c(50, 0, 0, 0), `Age at First` = c(60, 60, 12, 40), Gender = "M", Died = c(0, 0, 1, 1), `Survival Days` = c(10, 10, 20, 30), AF = c(NA, 1, NA, NA), Paced = NA_real_)
cl <- uva_clinical(info); check("clinical table keeps the first recording of each adult patient only", identical(cl$holter_id, c("b", "d")) && cl$af_flag[1] && !cl$af_flag[2])

# elastic-net prediction inside grouped folds (glmnet)
set.seed(21); n <- 900; dd <- data.table(patient = seq_len(n), age = rnorm(n), hrv = rnorm(n), z = rnorm(n), noise = rnorm(n)); dd[, y := rbinom(n, 1, plogis(-1.6 + 0.8 * age + 0.6 * z))]
grp <- c(age = "G0", hrv = "G1", z = "G2", noise = "G3"); nest <- list(M0 = "G0", M1 = c("G0", "G1"), M2 = c("G0", "G1", "G2"), M3 = c("G0", "G1", "G2", "G3"))
pr <- nested_cv(dd, grp, nest, repeats = 2L, seed = 5L); sm <- nested_summary(pr, dd$y, dd$patient, pairs = list(c("M1", "M2"), c("M2", "M3")), n_boot = 300L)
check("cv_predict gives every row an out-of-fold risk in (0, 1)", all(vapply(pr, function(P) all(is.finite(P) & P > 0 & P < 1), NA)))
check("an informative feature raises the cross-validated AUROC and the paired interval excludes 0", sm$deltas[larger == "M2", delta_auroc > 0.02 & lo > 0])
check("a pure-noise feature gives a paired difference near 0 whose interval covers 0", sm$deltas[larger == "M3", abs(delta_auroc) < 0.01 & lo < 0 & hi > 0])
check("calibration of the out-of-fold risks is close to ideal", sm$performance[model == "M2", abs(cal_slope - 1) < 0.25 & abs(cal_intercept) < 0.25])
tr <- dd[1:600]; te <- copy(dd[601:900]); tr2 <- copy(tr); tr2[sample(600, 60), age := NA]; te2 <- copy(te); te2[1:5, age := NA]
check("median imputation uses the training rows only", { a <- fit_predict(tr2, te2, c("age", "z"), impute = "age"); te3 <- copy(te2); te3[, y := 1 - y]; identical(a, fit_predict(tr2, te3, c("age", "z"), impute = "age")) && all(is.finite(a)) })
check("a missing value in a feature that is not listed as imputable is an error, not a silent fill", fails(fit_predict(tr2, te2, c("age", "z"))))
check("with no features the prediction is the training prevalence", all(abs(fit_predict(tr, te, character()) - mean(tr$y)) < 1e-12))

# cohort and eligibility rules (synthetic)
cl2 <- data.table(holter_id = paste0("h", 1:8), patient_id = 1:8, age = 50, sex = "M", died = c(1, 1, 0, 0, 0, 1, NA, 0), survival_days = c(100, 2000, 3000, 500, 3000, 0.5, NA, 3000), af_flag = FALSE, paced_flag = FALSE)
cl2[5, af_flag := TRUE]; co <- cohort_uvaholter(cl2, 3)
check("binary outcome: death within 3 y = 1, alive at 3 y = 0, censored earlier = NA", identical(co$death_3y, c(1, 0, 0, NA, 0, 1, NA, 0)) && co$outcome_status[4] == "censored before horizon" && co$outcome_status[7] == "no survival data")
qcs <- data.table(holter_id = paste0("h", 1:8), status = c("ok", "ok", "ok", "ok", "ok", "ok", "ok", "too few NN intervals"), duration_h = 24, valid_frac = c(.95, .5, .95, .95, .95, .95, .95, NA), frac_ectopic = c(.01, .01, .1, .01, .01, .01, .01, NA), af_share = c(0, 0, 0, 0, 0, 0, 0.2, NA), paced_share = 0)
el <- qc_eligibility(co, qcs, cfg$cohort); tb <- el$table[order(recording)]
check("eligibility: valid share, ectopy, AF flag, AF share, outcome before t0 and unreadable files each exclude, with the first rule failed named", identical(tb$first_failed, c(NA, "valid", "ectopy", NA, "no_af", "after_t0", "no_af", "readable")))
check("sensitivity set: drops the recording-level valid-share and ectopy limits but keeps readability, the AF and paced exclusions and the outcome-after-t0 rule; it contains the strict set", identical(tb$eligible_sens, c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE)) && all(tb$eligible_sens[tb$eligible]))
rn <- c(rname("fit_spark", "uvaholter"), rname("fit_spark", "music"), rname("fit_spark", "music", set = "sens"), rname("fit_spark", "uvaholter", set = "sens")); check("result names: UVA keeps the plain name, other datasets get a suffix, the sensitivity set adds _sens", identical(rn, c("fit_spark", "fit_spark_music", "fit_spark_music_sens", "fit_spark_sens")))
check("flow counts only go down and end at the number of eligible patients", all(diff(el$flow[population == "all adults, first recording", n]) <= 0) && el$flow[population == "all adults, first recording", n[.N]] == sum(tb$eligible))

# conventional HRV on signals with known properties
set.seed(12); tt <- cumsum(rep(0.8, 700)); rr0 <- rep(0.8, 700) + 0.04 * sin(2 * pi * 0.25 * tt) + rnorm(700, 0, 0.005)
h <- hrv_time(tt, rr0); check("hrv_time: mean HR, SDNN, RMSSD, pNN50 of a known series", abs(h[["mean_hr"]] - 75) < 0.5 && abs(h[["sdnn_ms"]] - 28.3) < 2 && h[["rmssd_ms"]] > 20)
gp <- tt; gp[351:700] <- gp[351:700] + 0.6; rr1 <- rr0; check("RMSSD ignores differences across a gap (a dropped interval) but sees the others", { r <- rr0; r[350] <- r[350]; hg <- hrv_time(c(tt[1:350], tt[352:700]), c(rr0[1:350], rr0[352:700])); is.finite(hg[["rmssd_ms"]]) && hg[["rmssd_ms"]] < 1.3 * h[["rmssd_ms"]] })
lb <- lomb_bands(tt, rr0); check("Lomb-Scargle puts a 0.25 Hz oscillation in the HF band (LF/HF small) and the band powers are in ms^2", lb[["hf_ms2"]] > 5 * lb[["lf_ms2"]] && lb[["lf_hf"]] < 0.3)
rrl <- rep(0.8, 700) + 0.04 * sin(2 * pi * 0.08 * tt) + rnorm(700, 0, 0.005); check("an oscillation at 0.08 Hz goes to LF", lomb_bands(tt, rrl)[["lf_hf"]] > 5)
unevenly <- sort(sample(tt, 500)); lbu <- lomb_bands(unevenly, 0.8 + 0.04 * sin(2 * pi * 0.25 * unevenly)); check("Lomb-Scargle works on unevenly sampled times", lbu[["hf_ms2"]] > 5 * lbu[["lf_ms2"]])
check("DFA alpha1 is about 0.5 for white noise and above 1.2 for an integrated series", abs(dfa_alpha1(rnorm(800)) - 0.5) < 0.12 && dfa_alpha1(cumsum(rnorm(800))) > 1.2)
check("sample entropy: a regular series is lower than a random one", sample_entropy(sin(seq(0, 60, length.out = 600)) + rnorm(600, 0, 0.01)) < sample_entropy(rnorm(600)))

# block reliability table on synthetic blocks: a stable feature, a half-stable one and pure noise
set.seed(31); np <- 150; nb <- 24; bkt <- data.table(patient = rep(seq_len(np), each = nb), t_start = rep(seq_len(nb) * 600, np))
bkt[, stable := rnorm(np, 0, 1)[patient] + rnorm(.N, 0, 0.3)]; bkt[, half := rnorm(np, 0, 1)[patient] + rnorm(.N, 0, 1)]; bkt[, noise := rnorm(.N)]
rl <- block_reliability(bkt, c("stable", "half", "noise")); check("block reliability: ICC is high for a stable feature, about 0.5 for the half-stable one and about 0 for noise", rl[feature == "stable", icc_all_blocks] > 0.9 && abs(rl[feature == "half", icc_all_blocks] - 0.5) < 0.08 && abs(rl[feature == "noise", icc_all_blocks]) < 0.06)
check("reliability: adjacent-pair and half-vs-half ICCs agree in order, and only the noise feature fails the H5 threshold", rl[feature == "stable", icc_adjacent_pair] > rl[feature == "half", icc_adjacent_pair] && rl[feature == "half", icc_first_vs_second_half] > rl[feature == "noise", icc_first_vs_second_half] && identical(rl$pass_h5, c(TRUE, TRUE, FALSE)))

# Riley sample size wrapper
rt <- riley_table(1000, 100, cfg$features$candidates, cfg$models$nested, cstats = c(0.75)); check("sample size: more candidate parameters need more patients, and enough/epp are consistent with the counts", all(diff(rt$n_required) >= 0) && all(abs(rt$epp_available - 100 / rt$parameters) < 1e-9) && identical(rt$enough, rt$n_available >= rt$n_required))

# figures from synthetic result tables (they draw without error and carry the right data)
suppressPackageStartupMessages(library(patchwork)); chk <- list(null = data.table(d_spark = rnorm(10, 0, 0.01)), positive = data.table(d_spark = rnorm(10, 0.01, 0.01)), strong = data.table(d_spark = rnorm(10, 0.04, 0.01)), config = list(effect = 0.4, effect_strong = 1)); check("fig_controls draws three arms", length(unique(ggplot_build(fig_controls(chk))$data[[2]]$y)) == 3)
td <- tempfile(); fo <- save_figure(fig_controls(chk), "t", list(paths = list(figures = td), figures = list(width_mm = 90, dpi = 72)), 40); check("save_figure writes a vector and a raster file", all(file.exists(fo)))

# supplement helpers: number formats, merged intervals, model names, automatic table numbers
source("R/report/supplement.R"); supp_reset()
sd_ <- data.table(model = c("M1", "M3"), n = c(1200L, 800L), auroc = c(0.7431, 0.7), lo = c(0.7, 0.65), hi = c(0.79, 0.75), p = c(0.0004, 0.5), flag = c(TRUE, NA))
sf <- supp_format(sd_, ci = list(c(est = "auroc", lo = "lo", hi = "hi")))
check("supplement: models shown as P, counts as integers, intervals merged, p as <0.001, logicals as yes/no, missing as a dash",
  identical(sf$table$Model, c("P1", "P3")) && identical(sf$table$n, c("1,200", "800")) && sf$table$AUROC[1] == "0.743 (0.700 to 0.790)" && sf$table$P[1] == "<0.001" && identical(sf$table$Flag, c("yes", "–")))
check("supplement: tables are numbered in order of appearance and tn() returns the number", { a <- supp_table("one", sd_, "First."); b <- supp_table("two", sd_, "Second."); grepl("Table S1. First", a) && grepl("Table S2. Second", b) && tn("two") == "S2" })
check("supplement: an empty table is a visible placeholder, not a gap, and takes no number", { x <- supp_table("none", data.table(), "Nothing."); grepl("PENDING", x) && tn("none") == "S?" })
w <- supp_wide(list(A = data.table(k = c("x", "y"), v = c(1, 2)), B = data.table(k = c("y", "x"), v = c(3, 4))), key = function(d) d$k, value = function(d) as.character(d$v), name = "Row")
check("supplement: side-by-side tables are joined on the key in the order of the first table", identical(w$Row, c("x", "y")) && identical(w$B, c("4", "3")))

# low-dimensional summary: text helpers and Table 3 from a synthetic result
source("R/report/text_lowdim.R"); source("R/report/text_state.R")
ld_t <- list(music = list(n = 100L, events = 20L, performance = data.table(model = c("Age + sex", "Age + sex + two numbers"), auroc = c(0.65, 0.70)),
  deltas = data.table(base = "Age + sex", larger = "Age + sex + two numbers", delta = 0.05, lo = 0.01, hi = 0.09), lrt = data.table(adjusted_for = "age and sex", n = 100L, events = 20L, lr_chisq = 12.3, df = 2L, p = 0.002),
  r2_hrv = data.table(feature = c("log_sd_p_med", "log_sd_s_med"), group = "G2", r2_hrv = c(0.8, 0.9)), selection = data.table(reason = c("kept", "left out (any rule)"), n = c(80L, 20L), events = c(10L, 8L), event_rate = c(0.125, 0.4), median_age = c(60, 70)),
  spearman = data.table(map_feature = "log_sd_p_med", hrv_index = "rmssd_ms_med", spearman = 0.3)))
check("low-dimensional helpers read an interval, a test and the overlap from the result",
  ld_dl(ld_t, "music", "Age + sex", "Age + sex + two numbers") == "0.050 (95% CI 0.010 to 0.090)" && ld_lrt(ld_t, "music", "age and sex") == "chi-square 12.3 on 2 df, P 0.002" && ld_r2_rng(ld_t) == "80% to 90%")
check("Table 3 has one row per comparison present in the result", nrow(tbl_lowdim(ld_t)) == 1 && grepl("0.002", tbl_lowdim(ld_t)[[4]]) && !grepl("-0.000", ld_dl(list(music = list(deltas = data.table(base = "a", larger = "b", delta = -0.0001, lo = -0.0004, hi = 0.0002))), "music", "a", "b")))

# other outcomes: accessors and Table 5 from a synthetic result
cx_t <- list(vitaldb = list(aki = list(name = "aki", label = "Acute kidney injury", n = 1000L, events = 80L, rate = 0.08, modelled = TRUE,
    performance = data.table(model = c("Age + sex", "HRV", "SPARK", "Clinical + HRV", "Clinical + HRV + SPARK"), auroc = c(0.57, 0.65, 0.60, 0.72, 0.73)),
    deltas = data.table(base = "Clinical + HRV", larger = "Clinical + HRV + SPARK", delta = 0.006, lo = -0.01, hi = 0.02),
    odds_halving = data.table(index = c("SD_p", "SDNN"), or = c(1.8, 2), or_lo = 1.4, or_hi = 2.4, or_adj = c(2, 2.1), or_adj_lo = 1.5, or_adj_hi = 2.6)),
  rare = list(name = "rare", label = "Rare", n = 1000L, events = 5L, modelled = FALSE)))
check("complication accessors read AUROC, odds ratio and range, and flag what was not modelled",
  cx_auc(cx_t, "vitaldb", "aki", "HRV") == "0.650" && cx_or(cx_t, "vitaldb", "aki", "SD_p") == "2.0" && cx_or_rng(cx_t) == "2.0 to 2.0" && cx_auc(cx_t, "vitaldb", "rare", "HRV") == "[PENDING]" && grepl("80 events", cx_n(cx_t, "vitaldb", "aki")))
check("Table 5 has one row per modelled outcome", nrow(tbl_complications(cx_t)) == 1)

# per-SD odds ratio and single-feature accessors
av_t <- list(music = list(values = data.table(drive = "sd_p", or_sd_adj = 1.83, or_sd_adj_lo = 1.38, or_sd_adj_hi = 2.42)))
sc_t <- list(univariable = data.table(feature = c("log_sd_s_med", "sdnn_ms_med", "x", "y"), block = c("G2", "G1", "G2", "G1"), auroc = c(0.31, 0.65, 0.5, 0.5), q_clinical = c(0.01, 0.2, 0.9, 0.03), q_age_sex = 0.01))
check("per-SD odds ratio, oriented single-feature AUROC and counts of features that survive adjustment", av_sd(av_t, "music", "sd_p") == "1.8" && grepl("1.4 to 2.4", av_sd(av_t, "music", "sd_p", TRUE)) && uv_auc(sc_t, "log_sd_s_med") == "0.69" && uv_surv(sc_t) == "1 of 2" && uv_surv(sc_t, spark = FALSE) == "1 of 2")

# transport of the two-number score: accessors
tr_t <- list(music_to_uvaholter = list(n_test = 1233L, events_test = 70L, performance = data.table(model = c("Age + sex", "Age + sex + two numbers"), auroc = c(0.747, 0.798), cal_slope = c(0.98, 0.76), oe = c(0.46, 0.51)),
  deltas = data.table(base = "Age + sex", larger = "Age + sex + two numbers", delta = 0.051, lo = 0.014, hi = 0.091)))
check("transport accessors read AUROC, the paired difference, calibration and the size of the target cohort",
  tr_auc(tr_t, "music_to_uvaholter", "Age + sex + two numbers") == "0.798" && tr_dl(tr_t, "music_to_uvaholter") == "0.051 (95% CI 0.014 to 0.091)" && tr_cal(tr_t, "music_to_uvaholter", "oe") == "0.51" && tr_cal(tr_t, "music_to_uvaholter", "slope", "Age + sex") == "0.98" && tr_n(tr_t, "music_to_uvaholter") == "1,233 patients, 70 events" && tr_auc(tr_t, "none", "x") == "[PENDING]")

# model adequacy: accessors
ma_t <- list(music = list(summary = data.table(recordings = 60L, blocks = 120L, lag1_median = -0.0175, ac_rms_median = 0.12, white_share = 0.0583)))
check("adequacy accessors format a statistic, a percentage and its complement", ma_v(ma_t, "music", "lag1_median") == "-0.02" && ma_v(ma_t, "music", "ac_rms_median") == "0.12" && ma_pct(ma_t, "music", "white_share", TRUE) == "94%" && ma_blocks(ma_t, "music") == "120" && ma_v(ma_t, "uvaholter", "lag1_median") == "[PENDING]")

# STATE response: accessors
sr_t <- list(n = 100L, events = 20L, descriptors = data.table(descriptor = c("D", "T", "P"), no_event_med = c(9.9, 110, 0.97), no_event_q1 = c(5.6, 0, 0.27), no_event_q3 = c(20, 540, 1), event_med = c(12.7, 214, 0.8), event_q1 = c(6.7, 0, 0.07), event_q3 = c(33, 540, 1)),
  odds_per_sd = data.table(descriptor = rep(c("D", "T", "P"), each = 1), adjusted_for = "age, sex and the two amplitudes", or = c(1.02, 1.16, 0.84), lo = c(0.94, 1.04, 0.76), hi = c(1.1, 1.28, 0.94), p = 0.01),
  lrt = data.table(adjusted_for = "age and sex", n = 100L, events = 20L, lr_chisq = 15.6, df = 3L, p = 0.0014), spearman = data.table(descriptor = c("D", "T", "P"), log_sd_p = c(-0.03, -0.05, 0.05), log_sd_s = c(-0.06, -0.06, 0.08)),
  composite = list(name = "composite", n = 100L, events = 20L, performance = data.table(model = "STATE", auroc = 0.546), deltas = data.table(base = "Age + sex", larger = "Age + sex + STATE", delta = 0.007, lo = -0.002, hi = 0.016)), complications = list())
tj_t <- list(curves = data.table(group = c("with the outcome", "without the outcome"), t = 450, median = c(5.95, 5.0)))
check("STATE accessors read medians, odds ratios, the test, AUROC, differences and the curves", sr_med(sr_t, "trec", "event") == "214 (0 to 540)" && sr_or(sr_t, "trec", ci = FALSE) == "1.16" && sr_lrt(sr_t) == "chi-square 15.6 on 3 df, P 0.001" && sr_auc(sr_t, "STATE") == "0.546" &&
  sr_dl(sr_t, "Age + sex", "Age + sex + STATE") == "0.007 (95% CI -0.002 to 0.016)" && sr_rho(sr_t, "trec", "log_sd_s") == "-0.06" && tj_med(tj_t, "with", 450) == "6.0" && sr_n(sr_t) == "100 patients, 20 events" && sr_auc(NULL, "STATE") == "[PENDING]")

# text generators
check("txt_cohort_uva and txt_feasibility return a pending marker without results", txt_cohort_uva(NULL, NULL) == "[PENDING]" && txt_feasibility(NULL) == "[PENDING]" && fmt_n(1234567) == "1,234,567" && fmt_pct(0.0571) == "5.7%")

# assembly of the analysis table
set.seed(4); np <- 40; ids <- as.character(seq_len(np)); ctab <- data.table(patient = ids, recording = paste0("r", ids), eligible = TRUE, r_evaluable_outcome = TRUE, death_3y = rbinom(np, 1, 0.3), follow_days = 1500, duration_h = 24, age = rnorm(np), sex = "M"); ctab[, died := death_3y]
mk <- function(cols, ids) { m <- as.data.table(matrix(rnorm(length(ids) * length(cols)), length(ids), dimnames = list(NULL, cols))); m[, patient := ids][] }
as_ <- assemble_features(ctab, c("age"), mk(FEATURE_COLUMNS$G1, ids), mk(c(FEATURE_COLUMNS$G2, FEATURE_COLUMNS$G3), ids[-(1:5)]))
check("assembly: one row per patient with SPARK features, patients without them are dropped and counted, groups named for every column", nrow(as_$table) == 35 && identical(as_$flow$n, c(40L, 40L, 35L)) && all(setdiff(names(as_$table), c("patient", "recording", "y", "time_days", "event")) %in% names(as_$groups)) && length(as_$spark_columns_with_missing) == 0)
check("assembly: group sizes follow the fixed candidate counts of config.R (G1 9, G2 12, G3 10)", all(table(as_$groups)[c("G1", "G2", "G3")] == c(9, 12, 10)))
ct2 <- copy(ctab); ct2[1, `:=`(death_3y = 1, follow_days = 0.5)]; check("assembly: a death before the end of the recording stops the assembly (leakage guard)", fails(assemble_features(ct2, "age", mk(FEATURE_COLUMNS$G1, ids), mk(c(FEATURE_COLUMNS$G2, FEATURE_COLUMNS$G3), ids))))

# primary analysis functions on synthetic cohorts with a known effect: derivation, frozen application, verdicts
dtab <- sim_cohort(900, effect = 1, seed = 61); cfg_t <- cfg; cfg_t$models$cv$repeats <- 2L; cfg_t$models$n_boot <- 200L
cfg_t$models$nested <- list(M0 = "G0", M1 = c("G0", "G1"), M2 = c("G0", "G1", "G2"), M3 = c("G0", "G1", "G2", "G3"))
grp <- c(age = "G0", sex = "G0", nyha = "G0", hr = "G0", sdnn_log = "G1", rmssd_log = "G1", sd_p = "G2", sd_s = "G2", noise1 = "G3", noise2 = "G3")
dv <- run_derivation(dtab, grp, cfg_t); check("derivation: nested performance for every model, paired differences, verdicts H1 and H2 are computed", nrow(dv$performance) == 4 && nrow(dv$h1) == 1 && is.logical(dv$h1$pass) && nrow(dv$h2) == 1 && nrow(dv$alert_burden) == 2 && !is.null(dv$net_benefit))
check("derivation: with a strong known effect M2 beats M1 (paired gain positive); the H1 verdict is a computed logical", dv$deltas[base == "M1" & larger == "M2", delta_auroc] > 0 && is.logical(dv$h1$pass))
nul <- sim_cohort(900, effect = 0, seed = 62); dn <- run_derivation(nul, grp, cfg_t); check("derivation: with no effect the H1 verdict is fail (a failed criterion is reported as failed)", isFALSE(dn$h1$pass))
trn <- sim_cohort(900, effect = 1, seed = 63); ext <- sim_cohort(900, effect = 1, seed = 64); f1 <- fit_frozen(trn, c("age", "sex", "nyha", "hr", "sdnn_log", "rmssd_log"), impute = c("age", "sex", "nyha", "hr")); f3 <- fit_frozen(trn, c("age", "sex", "nyha", "hr", "sdnn_log", "rmssd_log", "sd_p", "sd_s"), impute = c("age", "sex", "nyha", "hr"))
ev <- evaluate_frozen(list(M1 = f1, M3 = f3), ext, n_boot = 200L); check("frozen models: applied unchanged to a new cohort, the model with the SPARK-like features discriminates better (paired gain > 0)", ev$deltas$delta_auroc > 0 && ev$performance[model == "M3", auroc] > ev$performance[model == "M1", auroc])
check("frozen models: predictions do not depend on the external outcome, and a missing feature column is an error", { e2 <- copy(ext); e2[, y := sample(y)]; identical(predict_frozen(f3, ext), predict_frozen(f3, e2)) && fails(predict_frozen(f3, ext[, !"sd_p"])) })
ext_na <- copy(ext); ext_na[1:5, age := NA]; ext_na2 <- copy(ext); ext_na2[1:5, sd_p := NA]
check("frozen models: a missing clinical value is filled with the TRAINING median; a missing SPARK feature is an error (never imputed)", all(is.finite(predict_frozen(f3, ext_na))) && fails(predict_frozen(f3, ext_na2)))

# MUSIC clinical table (synthetic, same column names as subject-info.csv)
mi <- data.table(`Patient ID` = c("P0001", "P0002", "P0003", "P0004", "P0005"), `Follow-up period from enrollment (days)` = c(500, 2000, 700, 1500, 1900), `Exit of the study` = c(3, NA, 2, NA, NA), `Cause of death` = c(6, 0, 0, 0, 0),
                 Age = c(70, 60, 55, 80, 17), `Gender (male=1)` = c(1, 0, 1, 1, 0), `NYHA class` = c(2, 3, 2, 3, 2), `HF etiology - Diagnosis` = c(2, 1, 6, 9, 1), `Diabetes (yes=1)` = 0, `Systolic blood pressure (mmHg)` = 120, `LVEF (%)` = 30,
                 `Pro-BNP (ng/L)` = c(800, NA, 500, 1000, 200), `Creatinine (?mol/L)` = 100, `ECG rhythm ` = c(0, 0, 0, 1, 0), `Holter available` = 1, `Holter onset (hh:mm:ss)` = c("'10:30:00", "'9:05:30", NA, "'23:00:00", "'8:00:00"),
                 `Holter  rhythm ` = c(0, 3, NA, 1, 0), `Betablockers (yes=1)` = 1, `ACE inhibitor (yes=1)` = c(1, 0, 0, 0, 0), `Angiotensin-II receptor blocker (yes=1)` = c(0, 1, 0, 0, 0), `Loop diuretics (yes=1)` = 1)
mc <- music_clinical(mi); mo <- cohort_music(mc, 3)
check("MUSIC: blank exit code is a survivor, transplant before 3 years is censored, a minor is dropped, died within 3 years = 1", nrow(mo) == 4 && identical(mo$death_3y, c(1, 0, NA, 0)) && mo$outcome_status[3] == "censored before horizon")
check("MUSIC: rhythm falls back to the ECG rhythm when the Holter's is missing; AF and pacemaker are flagged", identical(mc$rhythm_code, c(0, 3, 0, 1, 0)) && identical(mc$af_flag, c(FALSE, FALSE, FALSE, TRUE, FALSE)) && identical(mc$paced_flag, c(FALSE, TRUE, FALSE, FALSE, FALSE)))
check("MUSIC: the clock start parses the quoted hh:mm:ss text, ischemic etiology and RAAS inhibitor are derived, all twelve G0 candidates exist", abs(mc$clock_start_h[1] - 10.5) < 1e-9 && is.na(mc$clock_start_h[3]) && identical(mc$ischemic, c(1L, 0L, 1L, 0L, 0L)) && identical(mc$raas_inhibitor, c(1, 1, 0, 0, 0)) && all(MUSIC_G0 %in% names(mc)))

# VitalDB clinical table (synthetic)
vc <- data.table(caseid = 1:4, subjectid = 11:14, age = c(60, 17, 45, 70), sex = c("M", "F", "F", "M"), bmi = 25, asa = c(2, 1, 3, 2), emop = c(0, 0, 1, 0), preop_htn = 0, preop_dm = 0, preop_hb = 13, preop_cr = 1, preop_alb = 4, department = c("General surgery", "Thoracic surgery", "Thoracic surgery", "Urology"),
                 anestart = 0, aneend = 3 * 3600, death_inhosp = c(0, 0, 0, 1), icu_days = c(0, 0, 2, 0))
vcl <- vitaldb_clinical(vc); vco <- cohort_vitaldb(vcl)
check("VitalDB: adults only, composite outcome = death in hospital or any ICU day, anaesthesia duration and department derived", nrow(vco) == 3 && identical(vco$death_3y, c(0, 1, 1)) && abs(vcl$ane_duration_h[1] - 3) < 1e-9 && identical(vcl$thoracic, c(0L, 1L, 1L, 0L)) && all(VITALDB_G0 %in% names(vcl)))

# time-to-event models on synthetic survival data with a known effect
set.seed(3); ns <- 500; ds <- data.table(patient = seq_len(ns), age = rnorm(ns), x = rnorm(ns), noise = rnorm(ns)); te <- rexp(ns, 0.0008 * exp(0.6 * ds$age + 0.7 * ds$x)); ce <- runif(ns, 300, 2000); ds[, `:=`(time_days = pmin(te, ce), event = as.integer(te <= ce))]
prs <- nested_cv_cox(ds, c(age = "G0", x = "G2", noise = "G3"), list(M0 = "G0", M2 = c("G0", "G2"), M3 = c("G0", "G2", "G3")), repeats = 2L, seed = 4L)
ss <- survival_summary(prs, ds$time_days, ds$event, ds$patient, n_boot = 200L, pairs = list(c("M0", "M2"), c("M2", "M3")))
check("Cox: the informative feature raises the out-of-fold C-index (interval above 0); a noise feature does not", ss$deltas[larger == "M2", delta_cindex > 0.02 & lo > 0] && ss$deltas[larger == "M3", abs(delta_cindex) < 0.02 & lo < 0.005])
check("Cox: C-index and time-dependent AUROC are near those of the true risk score", abs(ss$performance[model == "M2", c_index] - cindex(ds$time_days, ds$event, 0.6 * ds$age + 0.7 * ds$x)) < 0.04 && all(ss$performance[model == "M2", .(auroc_1y, auroc_2y, auroc_3y)] > 0.7))
check("C-index of a reversed score is 1 minus the C-index; td_auroc ignores patients censored before t", abs(cindex(ds$time_days, ds$event, -ds$age) + cindex(ds$time_days, ds$event, ds$age) - 1) < 1e-9 && is.finite(td_auroc(ds$time_days, ds$event, ds$age, 1000)))

# incremental-value helpers
set.seed(8); yi <- rbinom(3000, 1, 0.2); pi_ <- plogis(rnorm(3000, qlogis(0.2) + 0.5, 0.4) + 1.1 * (yi - 0.2)); cc <- calibration_curve(yi, pi_)
r1 <- recalibrate(yi, pi_, "intercept"); r2 <- recalibrate(yi, pi_, "intercept_slope")
check("calibration curve: ten bins covering every patient; recalibration fixes the intercept (O/E = 1) or intercept and slope without changing the AUROC", nrow(cc) == 10 && sum(cc$n) == 3000 && abs(r1$performance$oe[2] - 1) < 0.02 && abs(r2$performance$cal_slope[2] - 1) < 0.02 && abs(r2$performance$auroc[1] - auroc(yi, pi_)) < 1e-12)
sgd <- subgroup_delta(yi, pi_, plogis(qlogis(pi_) + 0.5 * (yi - 0.2)), seq_along(yi), rep(c("a", "b", "c"), length.out = 3000), n_boot = 100L)
check("subgroup differences: one row per level with counts, a positive gain where the second model is better; too few events gives NA, not a number", nrow(sgd) == 3 && all(sgd$n == 1000) && all(sgd$delta > 0) && is.na(subgroup_delta(yi[1:100], pi_[1:100], pi_[1:100], 1:100, rep("a", 100), min_events = 50L)$delta))
dq <- sim_cohort(600, effect = 1, seed = 5); cfg_q <- cfg; cfg_q$models$cv$repeats <- 1L; cfg_q$models$n_boot <- 100L; ab <- ablate_groups(dq, CONTROL_GROUPS, cfg_q)
check("ablation: removing the informative group costs more AUROC than removing the noise group", nrow(ab) == 3 && ab[removed == "G2", delta_full_minus_without] > ab[removed == "G3", delta_full_minus_without])

# alternative learner (gradient boosting) through the same cross-validation
dx <- sim_cohort(500, effect = 1, seed = 9); fx <- c("age", "sex", "nyha", "hr", "sdnn_log", "rmssd_log", "sd_p", "sd_s")
Px <- cv_predict(dx, fx, impute = c("age", "sex", "nyha", "hr"), k = 4L, repeats = 1L, seed = 2L, learner = fit_predict_xgb)
check("gradient boosting through cv_predict: every row predicted, discriminates better than chance, a missing SPARK-like feature is an error", all(is.finite(Px)) && auroc(dx$y, Px[, 1]) > 0.65 && fails(fit_predict_xgb(copy(dx[1:300])[, sd_p := NA_real_], dx[301:400], fx, impute = c("age", "sex", "nyha", "hr"))))

# random-effects pooling of paired differences
pe <- pool_random_effects(c(0.02, 0.02, 0.02), c(0.01, 0.01, 0.01), c(0.03, 0.03, 0.03)); ph <- pool_random_effects(c(0.00, 0.04, 0.02), c(-0.01, 0.03, 0.01), c(0.01, 0.05, 0.03))
check("random-effects pooling: identical estimates give that estimate with no heterogeneity; heterogeneous ones widen the prediction interval; fewer than 3 datasets give no prediction interval", abs(pe$pooled - 0.02) < 1e-9 && pe$tau2 == 0 && ph$tau2 > 0 && (ph$pred_hi - ph$pred_lo) > (pe$pred_hi - pe$pred_lo) && is.na(pool_random_effects(c(0.01, 0.02), c(0, 0.01), c(0.02, 0.03))$pred_lo))
# pooling over few cohorts (step 30): equal variances give tau^2 = sample variance - v and the one-sample t interval; unequal ones give the REML maximum; odds ratios on the log scale
ye <- c(0.10, 0.30, 0.15, 0.45); se0 <- 0.05; pq <- pool_reml_hk(ye, ye - 1.959964 * se0, ye + 1.959964 * se0)
check("REML + Hartung-Knapp pooling: with equal variances tau^2 is the sample variance minus v and the interval is the one-sample t interval of the estimates",
      abs(pq$tau2 - (var(ye) - se0^2)) < 1e-8 && abs(pq$hi - (mean(ye) + qt(0.975, 3) * sd(ye) / 2)) < 1e-6 && abs(pq$estimate - mean(ye)) < 1e-9)
yu <- c(0.85, 0.53, 0.70, 0.30); su <- c(0.20, 0.08, 0.06, 0.03); pu <- pool_reml_hk(yu, yu - 1.959964 * su, yu + 1.959964 * su)
reml_ll <- function(t2) { w <- 1 / (su^2 + t2); mu <- sum(w * yu) / sum(w); -0.5 * sum(log(su^2 + t2)) - 0.5 * log(sum(w)) - 0.5 * sum(w * (yu - mu)^2) }
check("REML + Hartung-Knapp pooling: tau^2 maximises the restricted likelihood; the interval is never narrower than the standard one; DerSimonian-Laird is returned beside it; the weights sum to 1",
      abs(pu$tau2 - optimize(reml_ll, c(0, 1), maximum = TRUE, tol = 1e-12)$maximum) < 1e-5 && (pu$hi - pu$lo) >= 2 * qt(0.975, 3) / sqrt(sum(1 / (su^2 + pu$tau2))) - 1e-9 && is.finite(pu$dl_estimate) && abs(sum(pu$weights[[1]]) - 1) < 1e-9)
po <- pool_reml_hk(c(2, 2, 2), c(1.5, 1.6, 1.4), c(2.67, 2.5, 2.86), log = TRUE)
check("REML + Hartung-Knapp pooling of odds ratios on the log scale: equal ratios give that ratio, no heterogeneity, a prediction interval around it; two cohorts give none",
      abs(po$estimate - 2) < 1e-9 && po$tau2 == 0 && po$I2 == 0 && po$pred_lo < 2 && po$pred_hi > 2 && is.na(pool_reml_hk(c(2, 2), c(1.5, 1.5), c(2.67, 2.67), log = TRUE)$pred_lo))
pb0 <- pool_bayes_hn(yu, yu - 1.959964 * su, yu + 1.959964 * su, scale = 1e-6); wf <- 1 / su^2; fe <- sum(wf * yu) / sum(wf)
pb1 <- pool_bayes_hn(yu, yu - 1.959964 * su, yu + 1.959964 * su, scale = 0.5)
check("Bayesian pooling: with a prior that forces tau to 0 it is the fixed-effect estimate and interval; with a wider prior the interval and the predictive interval widen around a similar mean",
      abs(pb0$estimate - fe) < 1e-4 && abs(pb0$hi - (fe + 1.959964 / sqrt(sum(wf)))) < 1e-4 && pb1$hi - pb1$lo > pb0$hi - pb0$lo && pb1$pred_hi - pb1$pred_lo > pb1$hi - pb1$lo && pb1$tau > 0 && abs(pb1$estimate - pu$estimate) < 0.1)
# G4 in the assembly: a left join that keeps NA (never imputed)
st4 <- mk(FEATURE_COLUMNS$G4, ids[1:20]); a4 <- assemble_features(ctab, c("age"), mk(FEATURE_COLUMNS$G1, ids), mk(c(FEATURE_COLUMNS$G2, FEATURE_COLUMNS$G3), ids), state = st4)
check("assembly with G4: every patient stays, G4 is NA where there is no segment, the flow counts the complete cases, G4 appears in the groups", nrow(a4$table) == 40 && sum(complete.cases(a4$table[, FEATURE_COLUMNS$G4, with = FALSE])) == 20 && a4$flow$n[a4$flow$step == "with all four G4 descriptors"] == 20 && sum(a4$groups == "G4") == 4)

# map_recordings with a named function of the caller (a lazy promise for FUN would be evaluated on the worker and fail)
twice <- function(x, k) x * k; mr <- map_recordings(1:3, twice, cores = 2L, k = 2, init = function() NULL)
check("map_recordings accepts a named function of the caller and extra arguments by value on PSOCK workers", identical(unlist(mr), c(2, 4, 6)))

# Results sentences from synthetic result objects
pr_fake <- list(dataset = "music", primary = list(n = 600, events = 120, performance = data.table(model = c("M1", "M3"), auroc = c(0.70, 0.73)), h1 = data.table(base = "M1", larger = "M3", delta_auroc = 0.03, lo = 0.01, hi = 0.05, min_delta = 0.02, pass = TRUE),
                h2 = data.table(cal_slope = 0.95, cal_intercept = 0.02, slope_ok = TRUE, intercept_ok = TRUE, net_benefit_mean_gain = 0.004, net_benefit_positive_share = 0.75)))
ex_fake <- list(frozen = list(external = "uvaholter", g0_shared = c("age", "sex_m"), evaluation = list(n = 1000, events = 70, deltas = data.table(base = "M1", larger = "M3", delta_auroc = 0.01, lo = -0.02, hi = 0.04), performance = data.table(model = c("M1", "M3"), auroc = c(0.7, 0.71)))),
                refit = list(vitaldb = list(n = 5000, events = 900, deltas = data.table(base = "M1", larger = "M3", delta_auroc = 0.02, lo = 0.01, hi = 0.03))), pooled = list(pooled = pool_random_effects(c(0.01, 0.02), c(-0.02, 0.01), c(0.04, 0.03))))
sent <- c(txt_h1(pr_fake), txt_h2(pr_fake), txt_external(ex_fake)); check("Results sentences: H1, H2 and the external sentence state the numbers from the result objects and whether the interval excludes the reference gain (no verdict); missing results give [PENDING]", all(grepl("0\\.", sent)) && grepl("an interval that (excluded|did not exclude) gains of 0.02", sent[1]) && !grepl("\\bmet\\b|reached", paste(sent, collapse = " ")) && grepl("0.030 \\(95% CI 0.010 to 0.050\\)", sent[1]) && txt_h1(NULL) == "[PENDING]" && txt_external(NULL) == "[PENDING]")

# the outcome is evaluable whenever it is known, whatever the labels of the dataset (VitalDB uses its own composite labels), and the exploratory accessors give signed, readable numbers
co_v <- data.table(dataset = "vitaldb", patient = c("a", "b", "c"), recording = c("a", "b", "c"), age = 50, sex = "M", died = 0, follow_days = 30, af_flag = FALSE, paced_flag = FALSE, outcome_status = c("death or ICU stay", "no death, no ICU stay", "no outcome data"), death_3y = c(1, 0, NA))
qc_v <- data.table(holter_id = c("a", "b", "c"), status = "ok", valid_frac = 0.99, frac_ectopic = 0.01, duration_h = 2, af_share = 0, paced_share = 0)
el_v <- qc_eligibility(co_v, qc_v, cfg$cohort)$table[order(recording)]; check("evaluable outcome: true when the outcome is known, whatever the label (VitalDB composite labels included)", identical(el_v$r_evaluable_outcome, c(TRUE, TRUE, FALSE)))
check("number formats never print a negative zero for a nonzero value", identical(.n3(-0.0002), "-0.0002") && identical(.n3(0.0123), "0.012") && identical(.n3(0), "0.000"))

# results store round trip
tmp <- tempfile(); cfg_t <- list(paths = list(results = tmp)); write_result(list(a = 1), "x", cfg_t); check("results store round trip", identical(read_result("x", cfg_t)$a, 1))
cat("core checks passed\n")
