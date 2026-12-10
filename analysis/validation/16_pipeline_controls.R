# ==============================================================================
# 16_pipeline_controls.R -- Synthetic null and synthetic positive control of the whole pipeline.
#   Rscript analysis/validation/16_pipeline_controls.R            full (config.R: controls$n_null, n_positive; about 10-20 minutes on 8 cores)
#   Rscript analysis/validation/16_pipeline_controls.R --quick    a few replicates, to see that it runs
# Reads: nothing (no data). Writes: results/controls.rds. Used in: Supplement: pipeline validity.
# A. Feature level: sim_cohort() with effect 0 (null), cfg$controls$positive_effect (0.4 per SD: a power study, reported) and cfg$controls$strong_log_odds_per_sd (pass/fail) through nested_cv() / nested_summary(), the code of steps 09 and 13.
# B. End to end: simulate_rr() with a latent patient variable -> SPARK M3 fit -> features -> the same models; checks that the SPARK parameters carry the latent variable and reports the fit cost.
# The criteria of each check are in R/models/controls.R and fixed before the run; a failed check is a bug in the pipeline until shown otherwise.
# ==============================================================================
source("analysis/00_setup.R")
quick <- "--quick" %in% commandArgs(trailingOnly = TRUE); cores <- max(1L, min(cfg$cores, 8L))
n_null <- if (quick) 12L else cfg$controls$n_null; n_pos <- if (quick) 12L else cfg$controls$n_positive; n_e2e <- if (quick) 24L else 150L
effect <- cfg$controls$positive_effect$log_odds_per_sd; effect_strong <- cfg$controls$strong_log_odds_per_sd; n_cohort <- 1000L

# ---- A. feature level -------------------------------------------------------------------------------------------
log_msg("A. feature-level controls: %d replicates each of null, effect %.2f and effect %.2f (n = %d)", n_null, effect, effect_strong, n_cohort)
t_a <- system.time({
  null     <- rbindlist(drop_failed(map_recordings(cfg$seed + seq_len(n_null),            control_replicate, cores = cores, n = n_cohort, effect = 0),      "null replicate"))
  positive <- rbindlist(drop_failed(map_recordings(cfg$seed + 100000L + seq_len(n_pos),   control_replicate, cores = cores, n = n_cohort, effect = effect), "positive replicate"))
  strong   <- rbindlist(drop_failed(map_recordings(cfg$seed + 200000L + seq_len(n_pos),   control_replicate, cores = cores, n = n_cohort, effect = effect_strong), "strong replicate"))
})[["elapsed"]]
checks_a <- control_summary(null, positive, strong, effect, effect_strong); log_msg("A done in %.0f s", t_a); print(checks_a[, .(control, check = substr(check, 1, 70), value = signif(value, 3), criterion, pass)])

# ---- B. end to end through SPARK ------------------------------------------------------------------------------------
log_msg("B. end-to-end control: %d synthetic patients, 10-minute recordings, SPARK M3, %d workers", n_e2e, cores)
set.seed(cfg$seed + 7L); age <- rnorm(n_e2e); z <- -0.4 * age + sqrt(1 - 0.16) * rnorm(n_e2e); e2e_effect <- 1.0                       # a strong effect: this control tests the chain, not the power at 0.4
lin <- 0.7 * age + e2e_effect * z; y <- rbinom(n_e2e, 1, plogis(uniroot(function(a) mean(plogis(a + lin)) - 0.2, c(-10, 5))$root + lin))
t_b <- system.time(rows <- drop_failed(map_recordings(seq_len(n_e2e), e2e_patient, cores = cores, z = z, age = age, seed = cfg$seed), "synthetic patient"))[["elapsed"]]
e2e <- rbindlist(rows); e2e[, `:=`(patient = i, y = y[i])]; ok <- e2e[ok == TRUE & is.finite(log_sd_p)]
rec_r <- cor(ok$log_sd_p, ok$z); log_msg("B done in %.0f s; fits ok %d of %d; r(log SD_p, latent) = %.2f", t_b, nrow(ok), n_e2e, rec_r)
grp <- c(age = "G0", hr = "G1", sdnn_log = "G1", rmssd_log = "G1", log_sd_p = "G2", log_sd_s = "G2"); nest <- list(M1 = c("G0", "G1"), M2 = c("G0", "G1", "G2"))
pr <- nested_cv(ok, grp, nest, repeats = 5L, seed = cfg$seed); sm <- nested_summary(pr, ok$y, ok$patient, n_boot = 1000L, seed = cfg$seed)
checks_b <- rbindlist(list(
  data.table(control = "end_to_end", check = "SPARK fits succeed", value = nrow(ok) / n_e2e, criterion = ">= 0.90", pass = nrow(ok) / n_e2e >= 0.90),
  data.table(control = "end_to_end", check = "estimated log SD_p tracks the latent variable that scaled the simulated drives", value = rec_r, criterion = "r >= 0.70", pass = rec_r >= 0.70),
  data.table(control = "end_to_end", check = "the SPARK parameters add AUROC to the baseline and conventional HRV (strong effect)", value = sm$deltas$delta_auroc, criterion = "delta > 0 (interval reported)", pass = sm$deltas$delta_auroc > 0)))
print(checks_b[, .(check, value = signif(value, 3), criterion, pass)])

controls <- list(config = list(n_null = n_null, n_positive = n_pos, n_e2e = n_e2e, effect = effect, effect_strong = effect_strong, n_cohort = n_cohort, e2e_effect = e2e_effect, quick = quick, seed = cfg$seed),
                 checks = rbindlist(list(checks_a, checks_b), fill = TRUE), null = null, positive = positive, strong = strong, e2e_delta = sm$deltas, e2e_performance = sm$performance,
                 e2e_cost = e2e[, .(n = .N, ok_share = mean(ok), fit_s_median = median(fit_s), fit_s_p90 = quantile(fit_s, 0.9), tau_p_median = median(tau_p, na.rm = TRUE))], wall_s = c(feature_level = t_a, end_to_end = t_b))
write_result(controls, "controls", cfg)
failed <- controls$checks[pass == FALSE]; if (nrow(failed)) { log_msg("FAILED checks: %s", paste(failed$check, collapse = " | ")); if (!quick) quit(status = 1) }
log_msg("Step 16 done: %d checks, %d failed", sum(!is.na(controls$checks$pass)), nrow(failed))
