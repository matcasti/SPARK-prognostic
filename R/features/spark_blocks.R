# ==============================================================================
# R/features/spark_blocks.R -- SPARK M3 fitted in 10-minute blocks of a prepared recording (pipeline step 03); one row of parameters and state summaries per block, and the states averaged on a coarse grid (kept for the example traces of Figure 2).
#   rr_blocks()              the NN intervals of the feature window cut into blocks by the clock; a block is valid with enough NN intervals and valid share
#   fit_spark_block()        prepare_series() + fit_variant(M3) on one block -> parameters (G2 base), state summaries (G3 base), the binned states and the fit cost
#   fit_spark_recording()    all blocks of one recording; writes results/patient_level/fit_spark/<dataset>/<id>.rds (resumable: an existing file is read, not refitted)
# Input intervals are NN intervals (intervals touching an ectopic beat were dropped by the adapter), so a block's series is shorter than its clock and the state time axis is the cumulative sum
# of the intervals (SPARK's own convention); the clock position of a block is its start. Nothing here uses an outcome.
# ==============================================================================
rr_blocks <- function(rec, t0, hours, block_min, min_valid_frac, min_nn) {
  rec <- as.data.table(rec); w0 <- max(t0 - hours * 3600, 0); bl <- block_min * 60
  rec <- rec[time >= w0 & time < t0]; if (!nrow(rec)) return(data.table(block = integer(), t_start = numeric(), n_nn = integer(), valid_frac = numeric(), valid = logical(), rr = list()))
  rec[, block := floor((time - w0) / bl)]
  b <- rec[, .(t_start = w0 + block[1] * bl, n_nn = .N, valid_frac = min(1, sum(rri) / bl), rr = list(rri)), by = block]
  b[, valid := n_nn >= min_nn & valid_frac >= min_valid_frac][]
}

#' @return list(row = one-row data.table, bins = data.table(t, y1, y2, v1, v2) or NULL)
fit_spark_block <- function(dy, cfg_spark = cfg$features$spark, spec = model_spec(cfg$features$spark$model)) {
  t_fit <- system.time({ series <- prepare_series(dy); f <- fit_variant(series, spec) })[["elapsed"]]
  if (!isTRUE(f$ok)) return(list(row = data.table(ok = FALSE, fit_s = t_fit), bins = NULL))
  lp <- series$priors$energy_ratio; sd_p <- sqrt(lp * f$sig2); sd_s <- sqrt(f$sig2); ok_in <- is.finite(f$gate_multiplier) & f$gate_multiplier < series$control$diag_gate_max
  tt <- cumsum(dy); ex <- cfg_spark$block$excursion_sd
  row <- data.table(ok = TRUE, fit_s = t_fit, conv = f$conv, tau_p = f$tau_p, tau_s = f$tau_s, sig2 = f$sig2, lambda_p = lp, sd_p_bpm = 60 * sd_p, sd_s_bpm = 60 * sd_s, nu0_hz = f$nu0, rr_jitter_ms = f$rr_jitter_ms,
                    ll = f$LL_star, rmse_ms = f$rmse_ms, innov_sd = sd(f$std_innov[ok_in], na.rm = TRUE), gated_frac = mean(!ok_in), share_p = f$share_p,
                    sd_xp_bpm = 60 * sd(f$X_p), sd_xs_bpm = 60 * sd(f$X_s), mean_sd_post_p_bpm = 60 * mean(sqrt(f$X_p_var)), mean_sd_post_s_bpm = 60 * mean(sqrt(f$X_s_var)), cor_xp_xs = suppressWarnings(cor(f$X_p, f$X_s)),
                    exceed_p = mean(abs(f$X_p - mean(f$X_p)) > ex * sd_p), exceed_s = mean(abs(f$X_s - mean(f$X_s)) > ex * sd_s), mean_hr_bpm = 60 / mean(dy))
  g <- to_grid1(tt, f$X_p, f$X_s, f$X_p_var, f$X_s_var); bins <- if (nrow(g) > 10) bin_states(g$t, g$xp, g$xs, g$vp, g$vs, by = cfg_spark$block$grid_s) else NULL
  list(row = row, bins = bins)
}

#' @param file prepared recording (time, rri); @param t0 end of the feature window (s from the recording start; NULL = the last NN interval); returns the block table (parameters only) and writes the states to `out_file`.
fit_spark_recording <- function(id, file, out_file, t0 = NULL, hours = 24, cfg_all = cfg, every = 1L) {
  if (file.exists(out_file)) return(readRDS(out_file)$blocks)
  rec <- fread(file, select = c("time", "rri")); if (is.null(t0)) t0 <- max(rec$time) + 1e-6
  bl <- rr_blocks(rec, t0, hours, cfg_all$windows$block_min, cfg_all$cohort$min_valid_frac, cfg_all$features$spark$block$min_nn)
  bl <- bl[order(block)][seq(1L, .N, by = every)]
  fits <- lapply(seq_len(nrow(bl)), function(i) if (bl$valid[i]) fit_spark_block(bl$rr[[i]], cfg_all$features$spark) else list(row = data.table(ok = FALSE, fit_s = 0), bins = NULL))
  blocks <- cbind(data.table(patient = id, block = bl$block, t_start = bl$t_start, n_nn = bl$n_nn, valid_frac = bl$valid_frac, valid = bl$valid), rbindlist(lapply(fits, `[[`, "row"), fill = TRUE))
  bins <- rbindlist(Map(function(b, k) if (is.null(b)) NULL else cbind(block = k, b), lapply(fits, `[[`, "bins"), bl$block)); if (nrow(bins)) bins[, t := t + bl$t_start[match(block, bl$block)]]
  dir.create(dirname(out_file), showWarnings = FALSE, recursive = TRUE); tmp <- paste0(out_file, ".tmp"); saveRDS(list(blocks = blocks, bins = bins), tmp); file.rename(tmp, out_file); blocks      # atomic write
}
