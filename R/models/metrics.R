# ==============================================================================
# R/models/metrics.R -- performance measures of a risk prediction (binary outcome y in {0,1}, predicted risk p in (0,1)); all rank/calibration measures are computed from scratch
# so that they are testable. Cluster (patient) bootstrap for intervals and for paired differences between two models.
#   auroc(), auprc(), brier(), calibration(), net_benefit(), boot_patients(), paired_delta()
# ==============================================================================
auroc <- function(y, p) { n1 <- sum(y == 1); n0 <- sum(y == 0); if (!n1 || !n0) return(NA_real_); (sum(rank(p)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }

#' Average precision (area under the precision-recall step curve).
auprc <- function(y, p) { if (!any(y == 1)) return(NA_real_); o <- order(p, decreasing = TRUE); y <- y[o]; tp <- cumsum(y); prec <- tp / seq_along(y); sum(prec[y == 1]) / sum(y) }

brier <- function(y, p) mean((p - y)^2)

#' Calibration slope and intercept (logistic recalibration of the linear predictor; slope 1 and intercept 0 are ideal) and the observed/expected ratio.
calibration <- function(y, p, eps = 1e-6) {
  p <- pmin(pmax(p, eps), 1 - eps); lp <- qlogis(p)
  slope <- unname(coef(suppressWarnings(glm(y ~ lp, family = binomial)))[2])
  intercept <- unname(coef(suppressWarnings(glm(y ~ offset(lp), family = binomial)))[1])
  c(slope = slope, intercept = intercept, oe = sum(y) / sum(p)) }

#' Net benefit of acting on a predicted risk >= t (decision curve), against treat-all and treat-none (0).
net_benefit <- function(y, p, thresholds = seq(0.05, 0.5, by = 0.05)) { n <- length(y)
  data.table(threshold = thresholds, model = vapply(thresholds, function(t) { a <- p >= t; sum(a & y == 1) / n - sum(a & y == 0) / n * t / (1 - t) }, numeric(1)),
             all = vapply(thresholds, function(t) sum(y == 1) / n - sum(y == 0) / n * t / (1 - t), numeric(1)), none = 0) }

#' Patient-cluster bootstrap: `stat(rows)` is evaluated on `n` resamples of whole patients; returns the estimate on the full data and the percentile interval.
boot_patients <- function(patient, stat, n = 2000L, alpha = 0.05, seed = 1L) {
  ids <- unique(patient); rows <- split(seq_along(patient), patient)
  est <- stat(seq_along(patient))
  draws <- with_seed(seed, vapply(seq_len(n), function(i) stat(unlist(rows[as.character(sample(ids, replace = TRUE))], use.names = FALSE)), numeric(1)))
  c(estimate = est, lo = unname(quantile(draws, alpha / 2, na.rm = TRUE)), hi = unname(quantile(draws, 1 - alpha / 2, na.rm = TRUE))) }

#' Paired difference `metric(y, p1) - metric(y, p0)` between two models on the same rows, with a patient-cluster bootstrap interval (incremental value of the larger model).
paired_delta <- function(y, p0, p1, patient, metric = auroc, n = 2000L, alpha = 0.05, seed = 1L)
  boot_patients(patient, function(r) metric(y[r], p1[r]) - metric(y[r], p0[r]), n = n, alpha = alpha, seed = seed)

#' Alert burden at a target sensitivity: the risk threshold that flags `sens` of the events, the specificity and PPV there, and the alerts per 100 patient-days
#' (`days`: follow-up of each row in patient-days; alerts are rows with p >= threshold, each counted once for its follow-up).
alert_burden <- function(y, p, sens = 0.8, days = rep(1, length(y))) {
  thr <- unname(quantile(p[y == 1], 1 - sens, type = 1)); a <- p >= thr
  data.table(sens_target = sens, threshold = thr, sensitivity = mean(a[y == 1]), specificity = mean(!a[y == 0]), ppv = if (any(a)) mean(y[a]) else NA_real_,
             alerts_per_100_patient_days = 100 * sum(a) / sum(days)) }
