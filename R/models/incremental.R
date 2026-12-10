# ==============================================================================
# R/models/incremental.R -- what each feature group adds, in forms the paper reports (pipeline steps 13-15).
#   calibration_curve()       observed against predicted risk in quantile bins (flexible curves are drawn from the same predictions)
#   recalibrate()             logistic recalibration of a frozen model's risks on the data it is applied to: intercept only, or intercept and slope; returns the new risks and the performance before and after
#   subgroup_delta()          paired AUROC difference between two models inside each level of a subgroup variable (cluster bootstrap), with the AUROC of both models and the counts
#   ablate_groups()           the derivation of run_derivation() repeated with one feature group removed at a time (leave-one-group-out of the full set), as paired differences against the full set
#   add_quality_columns()     quality-adjusted sensitivity model: adds the valid share, the number of fitted blocks and the flagged-interval share to a feature set
#   pool_random_effects()     DerSimonian-Laird pooling of the validation sets (step 10)
#   pool_reml_hk()            pooling over few cohorts (step 30): REML between-cohort variance, Hartung-Knapp-Sidik-Jonkman interval, prediction interval; DerSimonian-Laird beside it
#   pool_bayes_hn()           the same pooling as a Bayesian random-effects model with a weakly informative half-normal prior on tau (sensitivity, step 30)
# Recalibration is fitted on the external data itself, so its performance is optimistic and is reported separately from the frozen result.
# ==============================================================================
calibration_curve <- function(y, p, n_bins = 10L) {
  b <- cut(p, quantile(p, seq(0, 1, length.out = n_bins + 1L)), include.lowest = TRUE, labels = FALSE)
  d <- data.table(y = y, p = p, bin = b)[!is.na(bin), .(n = .N, predicted = mean(p), observed = mean(y), events = sum(y)), by = bin][order(bin)]
  d[, se := sqrt(pmax(observed * (1 - observed), 1e-9) / n)][] }

recalibrate <- function(y, p, method = c("intercept", "intercept_slope"), eps = 1e-6) {
  method <- match.arg(method); lp <- qlogis(pmin(pmax(p, eps), 1 - eps))
  fit <- if (method == "intercept") suppressWarnings(glm(y ~ offset(lp), family = binomial)) else suppressWarnings(glm(y ~ lp, family = binomial))
  p_new <- as.numeric(predict(fit, type = "response")); co <- unname(coef(fit))
  before <- calibration(y, p); after <- calibration(y, p_new)
  list(p = p_new, intercept = co[1], slope = if (method == "intercept") 1 else co[2],
       performance = data.table(stage = c("frozen", "recalibrated"), auroc = auroc(y, c(p)) , brier = c(brier(y, p), brier(y, p_new)), cal_slope = c(before[["slope"]], after[["slope"]]), cal_intercept = c(before[["intercept"]], after[["intercept"]]), oe = c(before[["oe"]], after[["oe"]]))) }

subgroup_delta <- function(y, p0, p1, patient, subgroup, min_events = 10L, n_boot = 1000L, seed = 1L) {
  rbindlist(lapply(sort(unique(subgroup[!is.na(subgroup)])), function(g) { i <- which(subgroup == g & !is.na(subgroup)); ev <- sum(y[i])
    if (length(i) < 30 || ev < min_events || ev > length(i) - min_events) return(data.table(level = as.character(g), n = length(i), events = ev, auroc_base = NA_real_, auroc_larger = NA_real_, delta = NA_real_, lo = NA_real_, hi = NA_real_))
    d <- paired_delta(y[i], p0[i], p1[i], patient[i], n = n_boot, seed = seed)
    data.table(level = as.character(g), n = length(i), events = ev, auroc_base = auroc(y[i], p0[i]), auroc_larger = auroc(y[i], p1[i]), delta = d[["estimate"]], lo = d[["lo"]], hi = d[["hi"]]) })) }

#' @param drop character vector of groups to remove one at a time (default: every group of the full set except G0).
ablate_groups <- function(tab, groups, cfg, drop = setdiff(unique(groups), "G0")) {
  tab <- as.data.table(tab); cv <- cfg$models$cv; g0 <- names(groups)[groups == "G0"]
  pred <- function(gr) rowMeans(cv_predict(tab, names(groups)[groups %in% gr], y = "y", patient = "patient", impute = g0, k = cv$folds, repeats = cv$repeats, seed = cfg$seed, inner_k = cv$inner_folds))
  full <- pred(unique(groups))
  rbindlist(lapply(drop, function(g) { without <- pred(setdiff(unique(groups), g)); d <- paired_delta(tab$y, without, full, tab$patient, n = cfg$models$n_boot, seed = cfg$seed)
    data.table(removed = g, auroc_without = auroc(tab$y, without), auroc_full = auroc(tab$y, full), delta_full_minus_without = d[["estimate"]], lo = d[["lo"]], hi = d[["hi"]]) })) }

add_quality_columns <- function(groups, quality = c("valid_frac", "n_blocks_fitted", "frac_ectopic")) c(groups, setNames(rep("G0", length(quality)), quality))

#' Random-effects pooling (DerSimonian-Laird) of paired AUROC differences from several datasets, from their estimates and bootstrap intervals (SE = interval width / 3.92). With three or more datasets a
#' 95% prediction interval for a new setting (t distribution, k - 2 degrees of freedom) is added; with fewer it is NA, not a made-up number.
pool_random_effects <- function(estimate, lo, hi) {
  ok <- is.finite(estimate) & is.finite(lo) & is.finite(hi) & hi > lo; estimate <- estimate[ok]; se <- (hi[ok] - lo[ok]) / (2 * qnorm(0.975)); k <- length(estimate)
  if (k < 2) return(data.table(k = k, pooled = if (k == 1) estimate else NA_real_, lo = NA_real_, hi = NA_real_, tau2 = NA_real_, I2 = NA_real_, pred_lo = NA_real_, pred_hi = NA_real_))
  w <- 1 / se^2; fixed <- sum(w * estimate) / sum(w); Q <- sum(w * (estimate - fixed)^2); C <- sum(w) - sum(w^2) / sum(w); tau2 <- max(0, (Q - (k - 1)) / C)
  wr <- 1 / (se^2 + tau2); pooled <- sum(wr * estimate) / sum(wr); se_p <- sqrt(1 / sum(wr)); pred <- if (k >= 3) qt(0.975, k - 2) * sqrt(tau2 + se_p^2) else NA_real_
  data.table(k = k, pooled = pooled, lo = pooled - qnorm(0.975) * se_p, hi = pooled + qnorm(0.975) * se_p, tau2 = tau2, I2 = if (Q > 0) max(0, (Q - (k - 1)) / Q) else 0, pred_lo = pooled - pred, pred_hi = pooled + pred) }

#' Random-effects pooling for few cohorts, from estimates and their 95% intervals (SE = interval width / 3.92; on the log scale when log = TRUE, for odds ratios). The between-cohort variance tau^2 is the
#' restricted maximum likelihood (REML) estimate, by the fixed-point iteration tau^2 = sum(w^2 ((y - mu)^2 - v)) / sum(w^2) + 1 / sum(w), truncated at 0. The 95% interval is that of Hartung-Knapp-Sidik-Jonkman
#' (t with k - 1 degrees of freedom), with its variance never below the standard one (the modification for few studies), because the normal interval of DerSimonian-Laird is too narrow with few cohorts.
#' The 95% prediction interval for a new setting uses t with k - 2 degrees of freedom and tau^2 plus the variance of the adjusted interval (NA with fewer than three cohorts). Returns one row with the
#' estimate, interval, tau^2, tau, I^2, Cochran's Q and its p value, the prediction interval, the DerSimonian-Laird estimate and normal interval for comparison, and the weight of each cohort (list column).
pool_reml_hk <- function(estimate, lo, hi, log = FALSE, tol = 1e-12, maxit = 500L) {
  f <- if (log) base::log else identity; b <- if (log) exp else identity; na <- NA_real_
  y <- f(estimate); l <- f(lo); h <- f(hi); ok <- is.finite(y) & is.finite(l) & is.finite(h) & h > l; y <- y[ok]; v <- ((h[ok] - l[ok]) / (2 * qnorm(0.975)))^2; k <- length(y)
  if (k < 2) return(data.table(k = k, estimate = if (k == 1) b(y) else na, lo = na, hi = na, tau2 = na, tau = na, I2 = na, Q = na, p_het = na, pred_lo = na, pred_hi = na, dl_estimate = na, dl_lo = na, dl_hi = na, weights = list(if (k == 1) 1 else numeric())))
  w0 <- 1 / v; mu0 <- sum(w0 * y) / sum(w0); Q <- sum(w0 * (y - mu0)^2); t2_dl <- max(0, (Q - (k - 1)) / (sum(w0) - sum(w0^2) / sum(w0)))
  t2 <- t2_dl; for (it in seq_len(maxit)) { w <- 1 / (v + t2); mu <- sum(w * y) / sum(w); new <- max(0, sum(w^2 * ((y - mu)^2 - v)) / sum(w^2) + 1 / sum(w)); done <- abs(new - t2) < tol; t2 <- new; if (done) break }
  w <- 1 / (v + t2); mu <- sum(w * y) / sum(w); q <- sum(w * (y - mu)^2) / (k - 1); se <- sqrt(max(1, q) / sum(w)); half <- qt(0.975, k - 1) * se
  pr <- if (k >= 3) qt(0.975, k - 2) * sqrt(t2 + se^2) else na
  wd <- 1 / (v + t2_dl); md <- sum(wd * y) / sum(wd); sd_ <- sqrt(1 / sum(wd)); wt <- numeric(length(ok)); wt[!ok] <- NA_real_; wt[ok] <- w / sum(w)
  data.table(k = k, estimate = b(mu), lo = b(mu - half), hi = b(mu + half), tau2 = t2, tau = sqrt(t2), I2 = if (Q > 0) max(0, (Q - (k - 1)) / Q) else 0, Q = Q, p_het = pchisq(Q, k - 1, lower.tail = FALSE),
             pred_lo = b(mu - pr), pred_hi = b(mu + pr), dl_estimate = b(md), dl_lo = b(md - qnorm(0.975) * sd_), dl_hi = b(md + qnorm(0.975) * sd_), weights = list(wt)) }

#' Bayesian random-effects pooling for few cohorts (sensitivity to pool_reml_hk): normal likelihood with the SE of each cohort from its 95% interval (log scale when log = TRUE), a flat prior on the
#' pooled mean and a half-normal prior on the between-cohort SD tau (scale 0.5 for log odds ratios, a common weakly informative choice; 0.05 for AUROC differences, so that a between-cohort SD
#' above 0.1 has a prior probability of about 5%). tau is integrated on a grid (its marginal posterior is exact up to the grid); given tau the mean is normal, so the posterior of the mean and the
#' predictive distribution of the effect in a new setting are mixtures of normals. Returns the posterior median and 95% credible interval of the mean, the 95% predictive interval and the posterior
#' median of tau.
pool_bayes_hn <- function(estimate, lo, hi, log = FALSE, scale = if (log) 0.5 else 0.05, n_tau = 3000L) {
  f <- if (log) base::log else identity; b <- if (log) exp else identity; na <- NA_real_
  y <- f(estimate); l <- f(lo); h <- f(hi); ok <- is.finite(y) & is.finite(l) & is.finite(h) & h > l; y <- y[ok]; v <- ((h[ok] - l[ok]) / (2 * qnorm(0.975)))^2; k <- length(y)
  if (k < 2) return(data.table(k = k, estimate = na, lo = na, hi = na, pred_lo = na, pred_hi = na, tau = na, prior_scale = scale))
  tau <- seq(0, 8 * scale, length.out = n_tau)
  m <- vapply(tau, function(t) { w <- 1 / (v + t^2); sum(w * y) / sum(w) }, 0); vm <- vapply(tau, function(t) 1 / sum(1 / (v + t^2)), 0)
  lp <- vapply(seq_along(tau), function(i) { s2 <- v + tau[i]^2; 0.5 * log(vm[i]) - 0.5 * sum(log(s2)) - 0.5 * sum((y - m[i])^2 / s2) }, 0) + dnorm(tau, 0, scale, log = TRUE)
  pw <- exp(lp - max(lp)); pw <- pw / sum(pw)
  q <- function(p, sd) { span <- range(m) + c(-12, 12) * max(sd); uniroot(function(x) sum(pw * pnorm(x, m, sd)) - p, span, tol = 1e-10)$root }
  sm <- sqrt(vm); sp <- sqrt(vm + tau^2)
  data.table(k = k, estimate = b(q(0.5, sm)), lo = b(q(0.025, sm)), hi = b(q(0.975, sm)), pred_lo = b(q(0.025, sp)), pred_hi = b(q(0.975, sp)),
             tau = tau[which(cumsum(pw) >= 0.5)[1]], prior_scale = scale) }
