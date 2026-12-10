# ==============================================================================
# R/features/patient_features.R -- one row of SPARK features per patient from the block table of step 03 (G2, G3, circadian part of G3).
#   spark_patient_features()   G2: median and SD across valid blocks of log SD_p, log SD_s, log tau_p, log tau_s (exploratory), log lambda_P, log rr jitter; G3: trend per hour of log SD_p and log SD_s,
#                              median excursion fractions, median state correlation, median posterior-to-stationary SD ratio, and the clock-free circadian features (see below)
# Circadian features need the clock; the UVA Holter files have none, so the clock-free versions are computed and named for what they are: amplitude of a 24-h cosine of log SD_p and of heart rate over time since the start,
# and log SD_p at rest vs at activity (lowest vs highest heart-rate quartile of blocks). With a clock start (`clock_start_h`) day/night and the phase are added.
# SPARK features are never imputed: a patient with fewer than `min_blocks` fitted valid blocks gets no row.
# ==============================================================================
.slope_per_h <- function(t_s, y) { ok <- is.finite(y) & is.finite(t_s); if (sum(ok) < 4) return(NA_real_); unname(coef(lm(y[ok] ~ I(t_s[ok] / 3600)))[2]) }
.cos_amp <- function(t_s, y, period_h = 24) { ok <- is.finite(y) & is.finite(t_s); if (sum(ok) < 8 || diff(range(t_s[ok])) < 0.5 * period_h * 3600) return(c(amp = NA_real_, phase_h = NA_real_))
  w <- 2 * pi * t_s[ok] / (period_h * 3600); b <- coef(lm(y[ok] ~ cos(w) + sin(w))); c(amp = unname(sqrt(b[2]^2 + b[3]^2)), phase_h = unname((atan2(b[3], b[2]) %% (2 * pi)) * period_h / (2 * pi))) }

spark_patient_features <- function(blocks, min_blocks = 3L, clock_start_h = NA_real_, block_min = 10) {
  b <- as.data.table(blocks)[valid == TRUE & ok %in% TRUE & is.finite(sd_p_bpm)]; if (nrow(b) < min_blocks) return(NULL)
  lg <- function(x) log(x); stat <- function(x, nm) setNames(c(median(x, na.rm = TRUE), sd(x, na.rm = TRUE)), paste0(nm, c("_med", "_sd")))
  g2 <- c(stat(lg(b$sd_p_bpm), "log_sd_p"), stat(lg(b$sd_s_bpm), "log_sd_s"), stat(lg(b$tau_p), "log_tau_p"), stat(lg(b$tau_s), "log_tau_s"), stat(lg(b$lambda_p), "log_lambda_p"), stat(lg(b$rr_jitter_ms), "log_jitter"))
  rest <- b$mean_hr_bpm <= quantile(b$mean_hr_bpm, 0.25); act <- b$mean_hr_bpm >= quantile(b$mean_hr_bpm, 0.75)
  ap <- .cos_amp(b$t_start, lg(b$sd_p_bpm)); ah <- .cos_amp(b$t_start, b$mean_hr_bpm)
  g3 <- c(slope_log_sd_p_per_h = .slope_per_h(b$t_start, lg(b$sd_p_bpm)), slope_log_sd_s_per_h = .slope_per_h(b$t_start, lg(b$sd_s_bpm)), exceed_p_med = median(b$exceed_p), exceed_s_med = median(b$exceed_s),
          cor_xp_xs_med = median(b$cor_xp_xs, na.rm = TRUE), post_to_stationary_p_med = median(b$mean_sd_post_p_bpm / b$sd_p_bpm), post_to_stationary_s_med = median(b$mean_sd_post_s_bpm / b$sd_s_bpm),
          circ_amp_log_sd_p = ap[["amp"]], circ_amp_hr = ah[["amp"]], logsdp_rest_minus_active = if (sum(rest) >= 2 && sum(act) >= 2) mean(lg(b$sd_p_bpm[rest])) - mean(lg(b$sd_p_bpm[act])) else NA_real_)
  if (is.finite(clock_start_h)) { hod <- (clock_start_h + b$t_start / 3600) %% 24; night <- hod >= 23 | hod < 6; day <- hod >= 8 & hod < 22
    g3 <- c(g3, night_minus_day_log_sd_p = if (sum(night) >= 2 && sum(day) >= 2) mean(lg(b$sd_p_bpm[night])) - mean(lg(b$sd_p_bpm[day])) else NA_real_, circ_phase_h = (clock_start_h + ap[["phase_h"]]) %% 24) }
  as.data.table(c(list(patient = b$patient[1], n_blocks_fitted = nrow(b), valid_hours = nrow(b) * block_min / 60), as.list(g2), as.list(g3))) }
