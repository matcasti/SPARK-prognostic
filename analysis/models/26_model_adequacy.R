# ==============================================================================
# 26_model_adequacy.R -- Does SPARK describe the RR series well? Whiteness and shape of the standardised innovations in a random sample of blocks.
#   Rscript analysis/models/26_model_adequacy.R [--recordings=60] [--blocks=2] [--cores=6]
# Reads: rr_qc, data (prepared recordings). Writes: results/model_adequacy.rds. Used in: Results (properties of the instrument); supplement.
# The optimiser's convergence code says that a fit finished, not that the model is adequate; the variance of the innovations is 1 by construction (the scale is estimated), so it cannot show misfit either.
# What can: if the model captures the dynamics of the series, its standardised one-step innovations are uncorrelated. For a seeded random sample of eligible recordings of each cohort (`--recordings`) and up to
# `--blocks` valid blocks of each, the block is refitted exactly as in step 03 and the innovations that the artifact gate keeps are summarised: lag-1 autocorrelation, the root-mean-square autocorrelation over lags 1 to 10 (against that of the series itself before any model),
# the Ljung-Box test at lag 10 (no degrees of freedom subtracted; with about 800 innovations it rejects small departures) and the excess kurtosis. Nothing here uses an outcome. Aggregates only.
# ==============================================================================
source("analysis/00_setup.R")
arg <- function(name, default = NULL) { a <- grep(paste0("^--", name, "="), commandArgs(TRUE), value = TRUE); if (length(a)) sub(paste0("^--", name, "="), "", a[1]) else default }
nrec <- as.integer(arg("recordings", 60L)); nblk <- as.integer(arg("blocks", 2L)); cores <- as.integer(arg("cores", min(cfg$cores, 6L))); seed <- cfg$seed
rq <- read_result("rr_qc", cfg)$table
one_recording <- function(i, elig, nblk, hours, seed) {      # self-contained: parallel workers only have the project, not the objects of this script
  spec <- model_spec(cfg$features$spark$model)
  diag_block <- function(dy) {
    series <- prepare_series(dy); f <- fit_variant(series, spec); if (!isTRUE(f$ok)) return(NULL)
    ok_in <- is.finite(f$gate_multiplier) & f$gate_multiplier < series$control$diag_gate_max; z <- f$std_innov[ok_in]; z <- z[is.finite(z)]; if (length(z) < 100L) return(NULL)
    lb <- Box.test(z, lag = 10L, type = "Ljung-Box"); ac <- as.numeric(acf(z, lag.max = 10L, plot = FALSE)$acf)[-1]
    ac0 <- as.numeric(acf(dy - mean(dy), lag.max = 10L, plot = FALSE)$acf)[-1]                        # the series itself, before any model: what the innovations are read against
    data.table(n_innov = length(z), conv = f$conv, lag1 = ac[1], lb_p = lb$p.value, ac_rms = sqrt(mean(ac^2)), raw_lag1 = ac0[1], raw_ac_rms = sqrt(mean(ac0^2)), kurt_excess = mean(((z - mean(z)) / sd(z))^4) - 3, gated_frac = mean(!ok_in), n_nn = length(dy)) }
  set.seed(seed + i); rec <- data.table::fread(elig$file[i], select = c("time", "rri")); t0 <- max(rec$time) + 1e-6
  bl <- rr_blocks(rec, t0, hours, cfg$windows$block_min, cfg$cohort$min_valid_frac, cfg$features$spark$block$min_nn); bl <- bl[valid == TRUE]; if (!nrow(bl)) return(NULL)
  pick <- bl[sample.int(nrow(bl), min(nblk, nrow(bl)))]; rbindlist(lapply(seq_len(nrow(pick)), function(k) { d <- diag_block(pick$rr[[k]]); if (is.null(d)) NULL else cbind(data.table(recording = elig$recording[i], block = pick$block[k]), d) })) }
out <- list()
for (ds in intersect(c("music", "uvaholter", "vitaldb", "mover"), unique(rq$dataset))) {
  hours <- cfg$domains[[cfg$datasets[[ds]]$domain]]$feature_h; elig <- rq[dataset == ds & eligible == TRUE]
  elig <- elig[recording %in% pick_patients(elig$recording, nrec, seed = seed)]; elig[, file := file.path(cfg$paths$data, ds, paste0(recording, ".csv"))]; elig <- elig[file.exists(file)]
  log_msg("%s: %d recordings, up to %d blocks each", ds, nrow(elig), nblk)
  r <- map_recordings(seq_len(nrow(elig)), one_recording, cores = cores, elig = elig, nblk = nblk, hours = hours, seed = seed); r <- r[!vapply(r, is_err, NA)]
  d <- rbindlist(r, fill = TRUE); if (!nrow(d)) next
  summ <- d[, .(recordings = uniqueN(recording), blocks = .N, innovations_median = median(n_innov), gated_share_median = median(gated_frac), lag1_median = median(lag1), lag1_q1 = quantile(lag1, 0.25), lag1_q3 = quantile(lag1, 0.75),
                abs_lag1_below_0.1 = mean(abs(lag1) < 0.1), ac_rms_median = median(ac_rms), raw_ac_rms_median = median(raw_ac_rms), raw_lag1_median = median(raw_lag1), white_share = mean(lb_p >= 0.05), kurtosis_median = median(kurt_excess),
                kurtosis_q3 = quantile(kurt_excess, 0.75), converged_share = mean(conv == 0))]
  out[[ds]] <- list(summary = summ, n_blocks = nrow(d)); cat(sprintf("\n== %s ==\n", ds)); print(t(summ))
}
write_result(out, "model_adequacy", cfg)
log_msg("written results/model_adequacy.rds")
