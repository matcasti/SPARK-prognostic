# ==============================================================================
# 12_instrument_properties.R -- Reliability and known-groups validity (age and sex) of the SPARK features, with the conventional HRV next to them. No outcome is used.
# (blocks are keyed by the recording id, so the cohort is joined on `recording`.)
# Reads: cohort, fit_spark, feat_spark, feat_hrv. Writes: results/instrument.rds. Used in: Results: instrument properties.
# Reliability: ICC(1) across one adjacent pair of valid blocks per patient and between the two halves of the recording (the clock-free stand-in for day vs night) decide whether a feature is a candidate instrument (both >= 0.4, config criteria);
# the ICC across all valid blocks (it includes the circadian variation within a patient) and the SEM are reported, not judged.
# Known groups (expected direction negative): SD_p lower with older age after adjusting for heart rate; reported as the rank partial correlation. Failures are reported. Aggregates only.
# ==============================================================================
source("analysis/00_setup.R")
arg <- function(name, default = NULL) { a <- grep(paste0("^--", name, "="), commandArgs(TRUE), value = TRUE); if (length(a)) sub(paste0("^--", name, "="), "", a[1]) else default }
ds <- arg("dataset", "uvaholter"); sfx <- if ("--pilot" %in% commandArgs(TRUE)) "_pilot" else ""                    # --pilot: dry run on the cost-pilot recordings
fs <- read_result(if (nzchar(sfx)) paste0("fit_spark", sfx) else rname("fit_spark", ds), cfg); hv <- read_result(if (nzchar(sfx)) paste0("feat_hrv", sfx) else rname("feat_hrv", ds), cfg); coh <- read_result("cohort", cfg)$cohort
b <- fs$blocks[valid == TRUE & ok %in% TRUE]; b[, `:=`(log_sd_p = log(sd_p_bpm), log_sd_s = log(sd_s_bpm), log_tau_p = log(tau_p), log_tau_s = log(tau_s), log_jitter = log(rr_jitter_ms))]
h <- hv$blocks; h[, `:=`(log_sdnn = log(sdnn_ms), log_rmssd = log(rmssd_ms), log_lf = log(lf_ms2), log_hf = log(hf_ms2), log_lf_hf = log(lf_hf))]
bb <- merge(b, h[, .(patient, block, log_sdnn, log_rmssd, pnn50, log_lf, log_hf, log_lf_hf, dfa_alpha1, sampen)], by = c("patient", "block"))
spark_f <- c("log_sd_p", "log_sd_s", "log_tau_p", "log_tau_s", "log_jitter", "exceed_p", "exceed_s", "cor_xp_xs"); hrv_f <- c("mean_hr_bpm", "log_sdnn", "log_rmssd", "pnn50", "log_lf", "log_hf", "log_lf_hf", "dfa_alpha1", "sampen")
rel <- block_reliability(bb, c(spark_f, hrv_f), min_icc = cfg$criteria$reliability_icc_min, seed = cfg$seed); rel[, group := ifelse(feature %in% spark_f, "SPARK", "conventional HRV")]
cat("Reliability (ICC across valid blocks of a patient; threshold", cfg$criteria$reliability_icc_min, "):\n"); print(rel[, .(group, feature, n_patients, icc_all_blocks = round(icc_all_blocks, 2), icc_adjacent_pair = round(icc_adjacent_pair, 2), icc_halves = round(icc_first_vs_second_half, 2), pass_h5)])
pat <- bb[, .(log_sd_p = median(log_sd_p), log_sd_s = median(log_sd_s), log_tau_p = median(log_tau_p), hr = median(mean_hr_bpm), log_rmssd = median(log_rmssd)), by = patient]; pat <- merge(pat, coh[, .(patient = recording, age, sex)], by = "patient")
pcor <- function(y, x, z) { ry <- resid(lm(rank(y) ~ rank(z))); rx <- resid(lm(rank(x) ~ rank(z))); r <- cor(ry, rx); n <- length(y); c(r = r, lo = tanh(atanh(r) - 1.96 / sqrt(n - 4)), hi = tanh(atanh(r) + 1.96 / sqrt(n - 4)), n = n) }
kg <- rbindlist(lapply(c("log_sd_p", "log_sd_s", "log_tau_p", "log_rmssd"), function(f) { a <- pcor(pat[[f]], pat$age, pat$hr); data.table(feature = f, vs = "age, adjusted for heart rate", r = a[["r"]], lo = a[["lo"]], hi = a[["hi"]], n = a[["n"]], expected_direction = if (f == "log_tau_p") "none stated" else "negative") }))
cat("\nKnown groups (rank partial correlation with age, adjusted for median heart rate):\n"); print(kg[, .(feature, r = round(r, 2), lo = round(lo, 2), hi = round(hi, 2), n, expected_direction)])
h5 <- rel[group == "SPARK"]; log_msg("Reliability: %d of %d SPARK block features reach ICC >= %.1f (adjacent pair and halves); tau_s adjacent-pair ICC %.2f (expected low, prior-dominated)", sum(h5$pass_h5), nrow(h5), cfg$criteria$reliability_icc_min, rel[feature == "log_tau_s", icc_adjacent_pair])
write_result(list(reliability = rel, known_groups = kg, n_patients = uniqueN(bb$patient), n_blocks = nrow(bb)), if (nzchar(sfx)) paste0("instrument", sfx) else rname("instrument", ds), cfg)
