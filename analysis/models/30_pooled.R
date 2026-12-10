# ==============================================================================
# 30_pooled.R -- One estimate over the cohorts beside the estimate of each: random-effects pooling of the odds ratios of step 23 and of the paired AUROC differences of steps 09-10, 20 and 22.
#   Rscript analysis/models/30_pooled.R
# Reads: absolute_values, low_dimensional, spark_centred (MUSIC, UVA, VitalDB, MOVER), prediction, external. Writes: results/pooled.rds. Used in: Results; Figures 3, 4e-f and 5; supplement (pooled estimates and their sensitivity).
# Method (pool_reml_hk): between-cohort variance by REML, Hartung-Knapp-Sidik-Jonkman 95% interval (t, k - 1 df, never narrower than the standard one), I^2, Cochran's Q and a 95% prediction interval for a
# new setting (t, k - 2 df); DerSimonian-Laird beside it. Odds ratios are pooled on the log scale; the standard error of each cohort comes from its 95% interval. AUROCs themselves are not pooled, because
# they depend on case mix and on the outcome; only paired differences between models fitted on the same patients are. A row is pooled over the cohorts that have it (UVA has no clinical battery beyond age
# and sex, so its rows with the battery are left out); the 120-Hz VitalDB series and the MUSIC sensitivity set are never pooled (same patients). The cohorts differ in outcome, recording and population, so
# the pooled value is an average association over settings, not one common parameter. Sensitivity: (i) leave one cohort out, the same pooling over the others (rows with three or more cohorts),
# so that no single cohort carries a pooled value unseen; (ii) a Bayesian random-effects model with a weakly informative half-normal prior on tau (pool_bayes_hn: scale 0.5 for log odds ratios,
# 0.05 for AUROC differences), whose predictive interval is the usual answer to the very wide t interval with four cohorts. Aggregates only: no patient-level row is read.
# ==============================================================================
source("analysis/00_setup.R")
COHORTS <- c(music = "MUSIC", uvaholter = "UVA", vitaldb = "VitalDB", mover = "MOVER")
pool_by <- function(d, by, log = FALSE) {
  d <- as.data.table(d)[is.finite(estimate) & is.finite(lo) & is.finite(hi)]; d[, dataset := factor(dataset, levels = names(COHORTS))]; setorderv(d, c(by, "dataset"))
  p <- d[, { r <- pool_reml_hk(estimate, lo, hi, log = log); r[, cohorts := paste(COHORTS[as.character(dataset)], collapse = ", ")]; r }, by = by]
  w <- d[, .(dataset = as.character(dataset), weight = pool_reml_hk(estimate, lo, hi, log = log)$weights[[1]]), by = by]
  d <- merge(d[, dataset := as.character(dataset)], w, by = c(by, "dataset"), sort = FALSE)
  bay <- d[, pool_bayes_hn(estimate, lo, hi, log = log)[, .(bayes_estimate = estimate, bayes_lo = lo, bayes_hi = hi, bayes_pred_lo = pred_lo, bayes_pred_hi = pred_hi, bayes_tau = tau, bayes_prior_scale = prior_scale)], by = by]
  loo <- d[, if (.N >= 3) rbindlist(lapply(dataset, function(out) { k <- dataset != out; pool_reml_hk(estimate[k], lo[k], hi[k], log = log)[, .(left_out = COHORTS[[out]], estimate, lo, hi)] })), by = by]
  rng <- if (nrow(loo)) loo[, .(loo_min = min(estimate), loo_max = max(estimate)), by = by] else NULL
  p <- merge(p[, weights := NULL], bay, by = by, sort = FALSE); if (!is.null(rng)) p <- merge(p, rng, by = by, all.x = TRUE, sort = FALSE)
  list(cohorts = d[, cohort := COHORTS[dataset]][], pooled = p[], leave_one_out = loo[]) }

# (A) odds ratios of the outcome for halving each index and per SD lower (step 23): unadjusted, adjusted for age and sex, and also for mean heart rate
av <- read_result("absolute_values", cfg)
or <- rbindlist(lapply(intersect(names(COHORTS), names(av)), function(ds) { x <- as.data.table(av[[ds]]$values)
  rbind(x[, .(dataset = ds, drive, scale = "per halving", adjusted = "none", estimate = or_halving, lo = or_halving_lo, hi = or_halving_hi)],
        x[, .(dataset = ds, drive, scale = "per halving", adjusted = "age, sex", estimate = or_halving_adj, lo = or_halving_adj_lo, hi = or_halving_adj_hi)],
        x[, .(dataset = ds, drive, scale = "per halving", adjusted = "age, sex, heart rate", estimate = or_halving_adj_hr, lo = or_halving_adj_hr_lo, hi = or_halving_adj_hr_hi)],
        x[, .(dataset = ds, drive, scale = "per SD lower", adjusted = "age, sex", estimate = or_sd_adj, lo = or_sd_adj_lo, hi = or_sd_adj_hi)],
        x[, .(dataset = ds, drive, scale = "per SD lower", adjusted = "age, sex, heart rate", estimate = or_halving_adj_hr^sd_log2, lo = or_halving_adj_hr_lo^sd_log2, hi = or_halving_adj_hr_hi^sd_log2)]) }))
odds <- pool_by(or, c("drive", "scale", "adjusted"), log = TRUE)

# (B) the two numbers (step 22) and (C) the SPARK features (step 20) added to simpler models: paired AUROC differences
ld <- read_result("low_dimensional", cfg)
two <- rbindlist(lapply(intersect(names(COHORTS), names(ld)), function(ds) as.data.table(ld[[ds]]$deltas)[, .(dataset = ds, base, larger, estimate = delta, lo, hi)]))
two_numbers <- pool_by(two, c("base", "larger"))
sc_files <- c(music = "spark_centred_music", uvaholter = "spark_centred", vitaldb = "spark_centred_vitaldb", mover = "spark_centred_mover")
lad <- rbindlist(lapply(names(sc_files), function(ds) { s <- read_result(sc_files[[ds]], cfg); x <- as.data.table(s$ladder_deltas)[, .(dataset = ds, base = base_label, larger = larger_label, estimate = delta, lo, hi)]
  if (ds == "uvaholter") x <- x[!grepl("Clinical|Everything", paste(base, larger))]; x }))      # in UVA the "clinical battery" is age and sex: those rows repeat the age-and-sex rows
ladder <- pool_by(lad, c("base", "larger"))

# (D) SPARK parameters and latent-state summaries added to the clinical battery with HRV (P1 -> P3): MUSIC cross-validated (step 09), UVA frozen, VitalDB and MOVER refitted (step 10)
pred <- read_result("prediction", cfg); ext <- read_result("external", cfg); m13 <- function(z, ds) as.data.table(z)[base == "M1" & larger == "M3", .(dataset = ds, estimate = delta_auroc, lo, hi)]
fin <- rbind(data.table(dataset = "music", estimate = pred$primary$h1$delta_auroc, lo = pred$primary$h1$lo, hi = pred$primary$h1$hi), m13(ext$frozen$evaluation$deltas, "uvaholter"),
             m13(ext$refit$vitaldb$deltas, "vitaldb"), m13(ext$refit$mover$deltas, "mover"))
final <- list(four = pool_by(copy(fin)[, set := "all cohorts"], "set"), validation = pool_by(copy(fin)[dataset != "music"][, set := "validation sets (UVA, VitalDB, MOVER)"], "set"))

out <- list(method = paste("REML between-cohort variance; Hartung-Knapp-Sidik-Jonkman 95% interval (t, k - 1 df, variance never below the standard one); 95% prediction interval (t, k - 2 df); DerSimonian-Laird beside it;",
                            "sensitivity: leave one cohort out, and a Bayesian random-effects model with a half-normal prior on tau (scale 0.5 for log odds ratios, 0.05 for AUROC differences)"),
            odds_ratios = odds, two_numbers = two_numbers, ladder = ladder, final = final)
write_result(out, "pooled", cfg)
pp <- odds$pooled[drive == "sd_p" & scale == "per halving" & adjusted == "age, sex"]; ff <- final$four$pooled
log_msg("pooled over %d cohorts: OR for halving SD_p %.2f (%.2f to %.2f; I2 %.0f%%; without one cohort %.2f to %.2f; Bayesian %.2f, %.2f to %.2f, predictive %.2f to %.2f); P1 -> P3 %+.4f (%.4f to %.4f); %d odds-ratio rows, %d two-number rows, %d ladder rows",
        pp$k, pp$estimate, pp$lo, pp$hi, 100 * pp$I2, pp$loo_min, pp$loo_max, pp$bayes_estimate, pp$bayes_lo, pp$bayes_hi, pp$bayes_pred_lo, pp$bayes_pred_hi, ff$estimate, ff$lo, ff$hi, nrow(odds$pooled), nrow(two_numbers$pooled), nrow(ladder$pooled))
