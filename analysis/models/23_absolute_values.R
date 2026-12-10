# ==============================================================================
# 23_absolute_values.R -- What the SPARK values mean in absolute terms (beats per minute), and what the reconstructed latent states look like in two illustrative patients chosen for contrast.
#   Rscript analysis/models/23_absolute_values.R
# Reads: analysis_table; the per-recording fits of step 03 (results/patient_level/fit_spark/<dataset>/, only to draw two traces per cohort). Writes: results/absolute_values.rds. Used in: Results: the numbers in beats per minute; Figure 2.
# (A) Per cohort and per drive (SD_p, SD_s: the stationary standard deviation of the drive, in beats per minute, median over the blocks of the recording; and, for comparison, RMSSD and SDNN in ms): median and quartiles in those who died and who survived,
#     the cut-offs of the thirds and the outcome rate in the lowest and highest third, and the odds ratio of the outcome for halving the value (unadjusted, adjusted for age and sex, and adjusted for age,
#     sex and mean heart rate, so that the amplitude is not read as heart rate in disguise; Wald interval).
# (B) The reconstructed states (posterior mean and standard deviation, in bpm, centred within the block: the tonic level of a drive is not identified) of one ten-minute block of two illustrative patients
#     chosen for contrast: the survivor nearest, in the plane of the two standardised log values, to the 90th percentile of both among the survivors, and the patient who died nearest to the 10th
#     percentile among those who died (they show the contrast and are not typical patients; the block is the one nearest to the patient's own medians). Patient-level traces: they stay in results/ (git-ignored); only the figure is a deliverable. Aggregates are printed.
# ==============================================================================
source("analysis/00_setup.R")
at <- read_result("analysis_table", cfg); out <- list()
q <- function(x) quantile(x, c(0.5, 0.25, 0.75), na.rm = TRUE)
for (ds in intersect(c("music", "uvaholter", "vitaldb", "mover"), names(at))) {
  tab <- as.data.table(at[[ds]]$table); tab <- tab[is.finite(log_sd_p_med) & is.finite(log_sd_s_med)]; tab[, `:=`(sd_p = exp(log_sd_p_med), sd_s = exp(log_sd_s_med), rmssd = rmssd_ms_med, sdnn = sdnn_ms_med)]
  demo <- intersect(c("age", "sex_m"), names(tab)); res <- list()
  for (v in c("sd_p", "sd_s", "rmssd", "sdnn")) {
    x <- tab[[v]]; y <- tab$y; cut <- quantile(x, c(1 / 3, 2 / 3)); lo <- x <= cut[[1]]; hi <- x > cut[[2]]
    f0 <- glm(y ~ I(log2(x)), binomial, data = tab); f1 <- if (length(demo) == 2L) glm(reformulate(c("I(log2(x))", demo), "y"), binomial, data = cbind(tab, x = x)) else NULL
    orh <- function(f) { if (is.null(f)) return(c(NA, NA, NA)); b <- coef(summary(f))["I(log2(x))", ]; exp(-(b[["Estimate"]] + c(0, -1, 1) * qnorm(0.975) * b[["Std. Error"]])) }      # odds ratio for halving: exp(-beta); lower and upper swapped below
    f2 <- if (length(demo) == 2L && "mean_hr_med" %in% names(tab)) glm(reformulate(c("I(log2(x))", demo, "mean_hr_med"), "y"), binomial, data = cbind(tab, x = x)) else NULL
    o0 <- orh(f0); o1 <- orh(f1); o2 <- orh(f2)
    sdl <- sd(log2(x))
    res[[v]] <- data.table(drive = v, n = nrow(tab), events = sum(y), alive_med = q(x[y == 0])[[1]], alive_q1 = q(x[y == 0])[[2]], alive_q3 = q(x[y == 0])[[3]], died_med = q(x[y == 1])[[1]], died_q1 = q(x[y == 1])[[2]], died_q3 = q(x[y == 1])[[3]],
                           cut_low = cut[[1]], cut_high = cut[[2]], rate_low = mean(y[lo]), rate_high = mean(y[hi]), n_low = sum(lo), n_high = sum(hi),
                           or_halving = o0[1], or_halving_lo = min(o0[2:3]), or_halving_hi = max(o0[2:3]), or_halving_adj = o1[1], or_halving_adj_lo = min(o1[2:3]), or_halving_adj_hi = max(o1[2:3]),
                           sd_log2 = sdl, or_sd_adj = o1[1]^sdl, or_sd_adj_lo = min(o1[2:3])^sdl, or_sd_adj_hi = max(o1[2:3])^sdl,
                           or_halving_adj_hr = o2[1], or_halving_adj_hr_lo = min(o2[2:3]), or_halving_adj_hr_hi = max(o2[2:3]))   # odds ratio for one standard deviation lower of the log value: comparable across indices
  }
  res <- rbindlist(res); res[, dataset := ds]; res[, unit := ifelse(drive %in% c("sd_p", "sd_s"), "bpm", "ms")]; setcolorder(res, c("dataset", "drive", "unit"))
  hr <- if ("mean_hr_med" %in% names(tab)) tab[, .(hr_alive = median(mean_hr_med[y == 0]), hr_died = median(mean_hr_med[y == 1]))] else NULL
  out[[ds]] <- list(values = res, heart_rate = hr)
  cat(sprintf("\n== %s: %d patients, %d events ==\n", ds, nrow(tab), sum(tab$y))); print(res[, .(drive, alive = sprintf("%.1f (%.1f-%.1f)", alive_med, alive_q1, alive_q3), died = sprintf("%.1f (%.1f-%.1f)", died_med, died_q1, died_q3), cuts = sprintf("%.1f / %.1f", cut_low, cut_high),
                                                  low = sprintf("%.1f%%", 100 * rate_low), high = sprintf("%.1f%%", 100 * rate_high), or_halving = sprintf("%.2f (%.2f-%.2f)", or_halving, or_halving_lo, or_halving_hi), or_adj = sprintf("%.2f (%.2f-%.2f)", or_halving_adj, or_halving_adj_lo, or_halving_adj_hi))])
  if (ds %in% c("music", "uvaholter")) {                                                              # (B) two illustrative patients chosen for contrast: 90th percentile of the survivors, 10th of those who died
    z <- cbind(as.numeric(scale(tab$log_sd_p_med)), as.numeric(scale(tab$log_sd_s_med))); traces <- list(); pct <- c(`0` = 0.9, `1` = 0.1)
    for (g in c(0, 1)) { idx <- which(tab$y == g); cen <- apply(z[idx, , drop = FALSE], 2, quantile, probs = pct[[as.character(g)]], names = FALSE)
      cand <- idx[order(rowSums((z[idx, , drop = FALSE] - rep(cen, each = length(idx)))^2))]; b <- NULL       # nearest first; the next one if a recording has no valid fitted block
      for (pick in head(cand, 20)) { pid <- tab$patient[pick]; f <- file.path(cfg$paths$results, "patient_level", "fit_spark", ds, paste0(pid, ".rds")); if (!file.exists(f)) next
        r <- readRDS(f); b <- as.data.table(r$blocks)[valid == TRUE & ok %in% TRUE]; if (nrow(b)) break }
      bm <- b[which.min((log(sd_p_bpm) - tab$log_sd_p_med[pick])^2 + (log(sd_s_bpm) - tab$log_sd_s_med[pick])^2)]; s <- as.data.table(r$bins)[block == bm$block]
      traces[[if (g == 0) "survived" else "died"]] <- list(trace = data.table(t_min = (s$t - min(s$t)) / 60, xp = 60 * (s$y1 - mean(s$y1)), xs = 60 * (s$y2 - mean(s$y2)), sp = 60 * sqrt(s$v1), ss = 60 * sqrt(s$v2)),
                                                           sd_p_bpm = bm$sd_p_bpm, sd_s_bpm = bm$sd_s_bpm, tau_p = bm$tau_p, tau_s = bm$tau_s, patient_median_sd_p = exp(tab$log_sd_p_med[pick]), patient_median_sd_s = exp(tab$log_sd_s_med[pick]),
                                                           percentile = pct[[as.character(g)]]) }
    out[[ds]]$traces <- traces
    cat(sprintf("traces: survived block SD_p %.1f SD_s %.1f bpm; died block SD_p %.1f SD_s %.1f bpm\n", traces$survived$sd_p_bpm, traces$survived$sd_s_bpm, traces$died$sd_p_bpm, traces$died$sd_s_bpm)) }
}
write_result(out, "absolute_values", cfg); log_msg("written results/absolute_values.rds")
