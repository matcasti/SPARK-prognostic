# ==============================================================================
# R/models/measurement.R -- properties of a feature as a measurement, computed from scratch so that they are testable.
#   icc_oneway()       intraclass correlation of repeated measures within patients (blocks are exchangeable): between-patient share of the variance
#   sem()              standard error of measurement from the ICC and the total SD
# ==============================================================================
#' ICC(1) from a one-way random-effects ANOVA: `x` repeated blocks, `patient` the grouping; patients with fewer than two finite blocks are ignored.
icc_oneway <- function(x, patient) {
  d <- data.table(x = x, g = patient)[is.finite(x)]; d <- d[g %in% d[, .N, by = g][N >= 2, g]]; if (uniqueN(d$g) < 3) return(NA_real_)
  k <- d[, .N, by = g]$N; n <- length(k); N <- sum(k); k0 <- (N - sum(k^2) / N) / (n - 1)
  gm <- d[, .(m = mean(x), n = .N), by = g]; ms_b <- sum(gm$n * (gm$m - mean(d$x))^2) / (n - 1); ms_w <- sum((d$x - gm$m[match(d$g, gm$g)])^2) / (N - n)
  (ms_b - ms_w) / (ms_b + (k0 - 1) * ms_w) }

#' Standard error of measurement: SD of the feature times sqrt(1 - ICC).
sem <- function(x, icc) sd(x, na.rm = TRUE) * sqrt(pmax(0, 1 - icc))

#' Reliability table of block-level features: for each column of `features`, the ICC(1) across all valid blocks of a patient, the ICC across ONE adjacent pair of valid blocks per patient
#' (random pair, so the pairs of different patients are independent), the ICC between the first and the second half of the recording (block means per half), the SEM, and `pass_h5`: the criterion, both the adjacent-pair ICC and the first-vs-second-half ICC (the clock-free stand-in for day vs night) at or above `min_icc`; the all-block ICC (which includes the circadian variation inside a patient) is reported, not judged.
#' @param blocks table with `patient`, `t_start` (s) and the feature columns, one row per valid block.
block_reliability <- function(blocks, features, min_icc = 0.4, seed = 1L) {
  b <- as.data.table(blocks)[order(patient, t_start)]
  pairs <- with_seed(seed, b[, { i <- which(diff(t_start) <= 1.5 * min(diff(t_start)[diff(t_start) > 0], Inf) & diff(t_start) > 0); if (length(i)) { k <- if (length(i) == 1L) i else sample(i, 1L); .(a = k, b = k + 1L) } else NULL }, by = patient])
  rbindlist(lapply(features, function(f) { x <- b[[f]]
    pr <- b[, .(v = list(.SD[[1]])), by = patient, .SDcols = f]; pp <- merge(pairs, pr, by = "patient"); adj <- if (nrow(pp)) { v <- unlist(Map(function(vv, a, bb) vv[c(a, bb)], pp$v, pp$a, pp$b)); icc_oneway(v, rep(pp$patient, each = 2)) } else NA_real_
    hh <- b[, .(m1 = mean(.SD[[1]][t_start < median(range(t_start))]), m2 = mean(.SD[[1]][t_start >= median(range(t_start))])), by = patient, .SDcols = c(f, "t_start")]
    hh <- hh[is.finite(m1) & is.finite(m2)]; icc_half <- if (nrow(hh) >= 3) icc_oneway(c(hh$m1, hh$m2), rep(hh$patient, 2)) else NA_real_
    icc_all <- icc_oneway(x, b$patient)
    data.table(feature = f, n_patients = uniqueN(b$patient[is.finite(x)]), n_blocks = sum(is.finite(x)), icc_all_blocks = icc_all, icc_adjacent_pair = adj, icc_first_vs_second_half = icc_half, sem = sem(x, icc_all), pass_h5 = is.finite(adj) & adj >= min_icc & is.finite(icc_half) & icc_half >= min_icc) })) }
