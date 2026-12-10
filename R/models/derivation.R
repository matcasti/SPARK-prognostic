# ==============================================================================
# R/models/derivation.R -- the primary analysis (pipeline steps 09 and 10) as testable functions.
#   run_derivation()      nested models M0..M5 by repeated patient-grouped CV in the derivation dataset: performance, paired differences with cluster-bootstrap intervals, the criteria for the gain and for calibration
#   fit_frozen()          fit one model on the whole derivation set (penalty chosen by inner CV, imputation medians kept) and keep everything needed to apply it unchanged
#   predict_frozen()      apply a frozen model to another dataset (no refitting, no re-standardisation, training medians for imputation)
#   evaluate_frozen()     frozen M-models on an external set: AUROC, calibration, paired differences between models, with and without recalibration of the intercept
# Gain: paired AUROC gain M1 -> M3 >= cfg$criteria$primary$min_delta with the lower bound of the interval above 0. Calibration: slope 0.9-1.1 and intercept within 0.1 for M3, and net benefit of M3 above M1 over
# 0.5-2 times the prevalence. The verdicts are computed, never edited: a failed criterion is reported as failed.
# ==============================================================================
.nested_present <- function(nested, groups) Filter(function(g) all(g %in% groups), nested)

run_derivation <- function(tab, groups, cfg, g0_impute = names(groups)[groups == "G0"], pairs = NULL) {
  tab <- as.data.table(tab); nested <- .nested_present(cfg$models$nested, unique(groups)); cv <- cfg$models$cv
  preds <- nested_cv(tab, groups, nested, y = "y", patient = "patient", impute = g0_impute, k = cv$folds, repeats = cv$repeats, seed = cfg$seed, inner_k = cv$inner_folds)
  nm <- names(nested); if (is.null(pairs)) pairs <- c(if (all(c("M1", "M3") %in% nm)) list(cfg$criteria$primary$comparison), lapply(seq_len(length(nm) - 1L), function(i) nm[c(i, i + 1L)]))
  sm <- nested_summary(preds, tab$y, tab$patient, pairs = pairs, n_boot = cfg$models$n_boot, seed = cfg$seed); prev <- mean(tab$y); pr <- cfg$criteria$primary
  h1 <- sm$deltas[base == pr$comparison[1] & larger == pr$comparison[2]]; if (nrow(h1)) h1[, `:=`(min_delta = pr$min_delta, pass = lo > 0 & delta_auroc >= pr$min_delta)]
  p3 <- if ("M3" %in% nm) rowMeans(preds$M3) else NULL; p1 <- if ("M1" %in% nm) rowMeans(preds$M1) else NULL
  cal <- sm$performance[model == "M3"]; thr <- seq(0.5, 2, length.out = 8) * prev
  nb <- if (!is.null(p3) && !is.null(p1)) { a <- net_benefit(tab$y, p3, thr); b <- net_benefit(tab$y, p1, thr); data.table(threshold = thr, nb_m3 = a$model, nb_m1 = b$model, nb_all = a$all, gain = a$model - b$model) }
  h2 <- if (nrow(cal)) data.table(cal_slope = cal$cal_slope, cal_intercept = cal$cal_intercept, slope_ok = cal$cal_slope >= cfg$criteria$calibration$slope[1] & cal$cal_slope <= cfg$criteria$calibration$slope[2],
                                  intercept_ok = abs(cal$cal_intercept) <= cfg$criteria$calibration$intercept_abs_max, net_benefit_mean_gain = if (!is.null(nb)) mean(nb$gain) else NA_real_, net_benefit_positive_share = if (!is.null(nb)) mean(nb$gain > 0) else NA_real_)
  ab <- if (!is.null(p3)) rbindlist(lapply(cfg$criteria$alert_sensitivities, function(s) alert_burden(tab$y, p3, s)))
  list(performance = sm$performance, deltas = sm$deltas, h1 = h1, h2 = h2, net_benefit = nb, alert_burden = ab, prevalence = prev, n = nrow(tab), events = sum(tab$y), preds = lapply(preds, rowMeans),
       features = lapply(nested, function(g) names(groups)[groups %in% g]))
}

fit_frozen <- function(train, features, y = "y", patient = "patient", impute = character(), alphas = c(0.1, 0.5, 1), inner_k = 5L, seed = 1L) {
  train <- as.data.table(train); yy <- as.numeric(train[[y]]); X <- as.matrix(train[, ..features]); med <- setNames(vapply(features, function(f) median(X[, f], na.rm = TRUE), numeric(1)), features)
  for (col in intersect(impute, features)) X[is.na(X[, col]), col] <- med[[col]]; if (anyNA(X)) stop("Missing values in non-imputable feature(s) of the training set.", call. = FALSE)
  pad <- ncol(X) == 1L; if (pad) X <- cbind(X, pad = 0)
  k <- max(3L, min(inner_k, sum(yy == 1) %/% 3L, sum(yy == 0) %/% 3L)); foldid <- grouped_folds(train[[patient]], yy, k = k, repeats = 1L, seed = seed)[, 1]
  fits <- lapply(alphas, function(a) glmnet::cv.glmnet(X, yy, family = "binomial", alpha = a, foldid = foldid)); best <- which.min(vapply(fits, function(f) min(f$cvm), numeric(1)))
  list(model = fits[[best]], features = features, medians = med, impute = intersect(impute, features), pad = pad, alpha = alphas[best], lambda = fits[[best]]$lambda.min, n_train = nrow(train), events_train = sum(yy == 1))
}

predict_frozen <- function(frozen, new) {
  new <- as.data.table(new); miss <- setdiff(frozen$features, names(new)); if (length(miss)) stop("The new data lack feature(s) of the frozen model: ", paste(miss, collapse = ", "), call. = FALSE)
  X <- as.matrix(new[, frozen$features, with = FALSE]); for (col in frozen$impute) X[is.na(X[, col]), col] <- frozen$medians[[col]]; if (anyNA(X)) stop("Missing values in non-imputable feature(s) of the new data.", call. = FALSE)
  if (frozen$pad) X <- cbind(X, pad = 0); as.numeric(predict(frozen$model, X, s = "lambda.min", type = "response"))
}

#' @param frozen named list of frozen models (M1, M3, ...); @param ext external table (`y`, `patient`, the features); @param pairs list of c(base, larger).
evaluate_frozen <- function(frozen, ext, pairs = list(c("M1", "M3")), n_boot = 2000L, seed = 1L) {
  ext <- as.data.table(ext); P <- lapply(frozen, predict_frozen, new = ext)
  recal <- lapply(P, function(p) { lp <- qlogis(pmin(pmax(p, 1e-6), 1 - 1e-6)); a <- coef(suppressWarnings(glm(ext$y ~ offset(lp), family = binomial)))[[1]]; plogis(lp + a) })
  perf <- rbindlist(lapply(names(P), function(m) { cal <- calibration(ext$y, P[[m]]); data.table(model = m, auroc = auroc(ext$y, P[[m]]), auprc = auprc(ext$y, P[[m]]), brier = brier(ext$y, P[[m]]), brier_recalibrated = brier(ext$y, recal[[m]]), cal_slope = cal[["slope"]], cal_intercept = cal[["intercept"]], oe = cal[["oe"]]) }))
  d <- rbindlist(lapply(pairs, function(pr) { x <- paired_delta(ext$y, P[[pr[1]]], P[[pr[2]]], ext$patient, n = n_boot, seed = seed); data.table(base = pr[1], larger = pr[2], delta_auroc = x[["estimate"]], lo = x[["lo"]], hi = x[["hi"]]) }))
  list(performance = perf, deltas = d, preds = P, n = nrow(ext), events = sum(ext$y))
}
