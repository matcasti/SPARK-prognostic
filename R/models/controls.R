# ==============================================================================
# R/models/controls.R -- controls of the pipeline itself: data with a KNOWN answer go through the same prediction code as the real data.
#   sim_cohort()          synthetic cohort at the feature level: clinical baseline (G0), conventional HRV (G1), SPARK-like parameters (G2, measured with error) and noise features (G3);
#                         `effect` = log-odds of the outcome per SD of the latent SPARK variable (0 = null control, 0.4 = the positive control of config.R)
#   control_replicate()   one replicate: nested models M1 -> M2 -> M3 by repeated grouped CV, paired differences with cluster-bootstrap intervals, and the logistic coefficient of the G2 feature
#   control_summary()     over replicates: bias, interval coverage of 0 (null) or of the truth, power and ranking (positive)
#   e2e_patient()         end to end for one synthetic patient: simulate_rr() -> prepare_series() -> fit_variant(M3) -> the SPARK features the pipeline would compute
# The latent SPARK variable is correlated with age and with the conventional HRV feature on purpose: a null control must not reward confounded features.
# ==============================================================================
sim_cohort <- function(n = 1000L, effect = 0, prevalence = 0.15, reliability = 0.9, seed = 1L) {
  with_seed(seed, {
    age <- rnorm(n); sex <- rbinom(n, 1, 0.5); nyha <- sample(1:3, n, TRUE, prob = c(0.2, 0.6, 0.2))
    z <- -0.4 * age + sqrt(1 - 0.16) * rnorm(n)                                          # latent standardised SPARK variable (e.g. log SD_p), lower with age
    hr <- 0.3 * age + rnorm(n); sdnn_log <- 0.7 * z + sqrt(1 - 0.49) * rnorm(n); rmssd_log <- 0.5 * z + sqrt(1 - 0.25) * rnorm(n)
    base <- 0.7 * age + 0.4 * sex + 0.3 * (nyha - 2) + 0.2 * hr; lin <- base + effect * z
    a <- uniroot(function(a) mean(plogis(a + lin)) - prevalence, c(-10, 5))$root
    d <- data.table(patient = seq_len(n), age = age, sex = sex, nyha = nyha, hr = hr, sdnn_log = sdnn_log, rmssd_log = rmssd_log,
                    sd_p = sqrt(reliability) * z + sqrt(1 - reliability) * rnorm(n), sd_s = rnorm(n) + 0.2 * z, noise1 = rnorm(n), noise2 = rnorm(n))
    d[, y := rbinom(n, 1, plogis(a + lin))]
    d[] })
}
CONTROL_GROUPS <- c(age = "G0", sex = "G0", nyha = "G0", hr = "G0", sdnn_log = "G1", rmssd_log = "G1", sd_p = "G2", sd_s = "G2", noise1 = "G3", noise2 = "G3")
CONTROL_NESTED <- list(M1 = c("G0", "G1"), M2 = c("G0", "G1", "G2"), M3 = c("G0", "G1", "G2", "G3"))

#' @return one-row data.table: effect, seed, AUROC of M1..M3 and the paired differences M1 -> M2 (the SPARK parameters) and M2 -> M3 (noise) with their intervals, and the logistic coefficient of `sd_p` adjusted for the clinical baseline only (the model that generated the outcome, with `sd_p` measured with error).
control_replicate <- function(seed, n = 1000L, effect = 0, repeats = 2L, n_boot = 200L) {
  d <- sim_cohort(n, effect, seed = seed); pr <- nested_cv(d, CONTROL_GROUPS, CONTROL_NESTED, repeats = repeats, seed = seed); s <- nested_summary(pr, d$y, d$patient, pairs = list(c("M1", "M2"), c("M2", "M3")), n_boot = n_boot, seed = seed)
  fit <- suppressWarnings(glm(y ~ age + sex + nyha + hr + sd_p, data = d, family = binomial))
  data.table(seed = seed, effect = effect, auroc_m1 = s$performance[model == "M1", auroc], auroc_m2 = s$performance[model == "M2", auroc], auroc_m3 = s$performance[model == "M3", auroc],
             d_spark = s$deltas[larger == "M2", delta_auroc], d_spark_lo = s$deltas[larger == "M2", lo], d_spark_hi = s$deltas[larger == "M2", hi],
             d_noise = s$deltas[larger == "M3", delta_auroc], d_noise_lo = s$deltas[larger == "M3", lo], d_noise_hi = s$deltas[larger == "M3", hi], coef_sd_p = unname(coef(fit)["sd_p"]))
}

#' Checks with their criteria (fixed here before the controls are run on real data): `null`, `positive` (the configured effect) and `strong` (a strong effect, `effect_strong`) are the stacked replicates of control_replicate().
#' Pass or fail is decided by the null control and the strong positive control (the pipeline must detect a strong effect and report no effect when there is none); the configured effect (0.4 per SD) is a
#' power study: its detection rate and mean gain are reported, not judged, because they depend on the sample size and say how large an effect the real cohorts can show.
control_summary <- function(null, positive, strong, effect, effect_strong, reliability = 0.9) {
  cover0 <- function(lo, hi) mean(lo <= 0 & hi >= 0); atten <- function(e) e * sqrt(reliability) * 0.84 / (reliability * 0.84 + 1 - reliability)   # coefficient attenuated by measurement error, given age (var(z | age) = 0.84)
  recovered <- function(d, e) data.table(check = "the known effect is recovered (logistic coefficient of sd_p)", value = mean(d$coef_sd_p), criterion = sprintf("within 25%% of %.3f (effect %.2f attenuated by the reliability)", atten(e), e), pass = abs(mean(d$coef_sd_p) / atten(e) - 1) < 0.25)
  rbindlist(list(
    cbind(control = "null", data.table(check = "mean paired AUROC difference of the SPARK parameters is about 0", value = mean(null$d_spark), criterion = "|mean| < 0.005", pass = abs(mean(null$d_spark)) < 0.005)),
    cbind(control = "null", data.table(check = "bootstrap interval of that difference covers 0", value = cover0(null$d_spark_lo, null$d_spark_hi), criterion = ">= 0.90", pass = cover0(null$d_spark_lo, null$d_spark_hi) >= 0.90)),
    cbind(control = "null", data.table(check = "interval of the noise features covers 0", value = cover0(null$d_noise_lo, null$d_noise_hi), criterion = ">= 0.90", pass = cover0(null$d_noise_lo, null$d_noise_hi) >= 0.90)),
    cbind(control = "null", data.table(check = "the SPARK interval excludes 0 on the positive side in at most 10% of replicates", value = mean(null$d_spark_lo > 0), criterion = "<= 0.10", pass = mean(null$d_spark_lo > 0) <= 0.10)),
    cbind(control = "positive_strong", recovered(strong, effect_strong)),
    cbind(control = "positive_strong", data.table(check = "the SPARK group adds AUROC and its interval excludes 0", value = mean(strong$d_spark_lo > 0), criterion = "power >= 0.80", pass = mean(strong$d_spark_lo > 0) >= 0.80)),
    cbind(control = "positive_strong", data.table(check = "the SPARK group ranks first: its gain exceeds the gain of the noise group", value = mean(strong$d_spark > strong$d_noise), criterion = ">= 0.90", pass = mean(strong$d_spark > strong$d_noise) >= 0.90)),
    cbind(control = "positive_configured", recovered(positive, effect)),
    cbind(control = "positive_configured", data.table(check = "power study: share of replicates whose SPARK interval excludes 0", value = mean(positive$d_spark_lo > 0), criterion = "reported, not judged", pass = NA)),
    cbind(control = "positive_configured", data.table(check = "power study: mean AUROC gain of the SPARK group (smallest useful gain 0.02)", value = mean(positive$d_spark), criterion = "reported, not judged", pass = NA))))
}

#' One synthetic patient through simulation, SPARK and the feature definitions; latent `z` (standard normal) scales the drives: sigma^2 = sig2 * exp(0.35 z), so log SD_p is linear in z.
#' @return one-row data.table: z, the age used, SPARK-estimated log SD_p and log SD_s (bpm-equivalent scale not needed: the pipeline log-standardises them), conventional HRV, fit flags.
e2e_patient <- function(i, z, age, duration_s = 600, sig2 = 9e-4, seed = 1L) {
  s <- id_seed(i, seed); sim <- simulate_rr(duration_s, sig2 = sig2 * exp(0.35 * z[i]), seed = s); rr <- sim$rr
  t_fit <- system.time(f <- fit_variant(series <- prepare_series(rr), model_spec("M3")))[["elapsed"]]
  data.table(i = i, z = z[i], age = age[i], ok = isTRUE(f$ok), fit_s = t_fit, log_sd_p = if (isTRUE(f$ok)) 0.5 * log(series$priors$energy_ratio * f$sig2) else NA_real_,
             log_sd_s = if (isTRUE(f$ok)) 0.5 * log(f$sig2) else NA_real_, tau_p = if (isTRUE(f$ok)) f$tau_p else NA_real_, hr = 60 / mean(rr), sdnn_log = log(sd(rr)), rmssd_log = log(sqrt(mean(diff(rr)^2))))
}
