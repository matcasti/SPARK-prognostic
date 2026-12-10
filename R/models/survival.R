# ==============================================================================
# R/models/survival.R -- time-to-event models (pipeline step 11, secondary analysis): elastic-net Cox models on the nested feature sets, evaluated out of fold.
#   cindex()              Harrell's concordance of a risk score with (time, event)
#   td_auroc()            cumulative/dynamic AUROC at time t: cases = event by t, controls = still event-free after t; patients censored before t are left out (no IPCW: stated limitation)
#   fit_predict_cox()     elastic-net Cox (glmnet) fitted on `train` (penalty by inner patient-grouped CV, median imputation of the listed columns), linear predictor for `test`
#   nested_cv_cox()       out-of-fold linear predictors of M0..M5 by repeated patient-grouped CV
#   survival_summary()    per model: mean C-index and time-dependent AUROC at the horizons; paired C-index differences with a patient-cluster bootstrap interval
# Time is in days from the time origin (the end of the recording); an event is death; transplant and loss to follow-up are censored. A patient whose time is 0 or less is not analysed.
# ==============================================================================
cindex <- function(time, event, score) {
  ok <- is.finite(time) & is.finite(score) & !is.na(event); if (sum(ok & event == 1) < 2) return(NA_real_)
  unname(survival::concordance(survival::Surv(time[ok], event[ok]) ~ score[ok], reverse = TRUE)$concordance) }

td_auroc <- function(time, event, score, t) {
  case <- event == 1 & time <= t; control <- time > t; keep <- case | control; if (sum(case) < 2 || sum(control) < 2) return(NA_real_)
  auroc(as.numeric(case[keep]), score[keep]) }

fit_predict_cox <- function(train, test, features, time = "time_days", event = "event", patient = "patient", impute = character(), alphas = c(0.1, 0.5, 1), inner_k = 5L, seed = 1L) {
  train <- as.data.table(train); test <- as.data.table(test); if (!length(features)) return(rep(0, nrow(test)))
  Xtr <- as.matrix(train[, ..features]); Xte <- as.matrix(test[, ..features])
  for (col in intersect(impute, features)) { m <- median(Xtr[, col], na.rm = TRUE); Xtr[is.na(Xtr[, col]), col] <- m; Xte[is.na(Xte[, col]), col] <- m }
  bad <- features[colSums(is.na(Xtr)) > 0L | colSums(is.na(Xte)) > 0L]; if (length(bad)) stop("Missing values in non-imputable feature(s): ", paste(bad, collapse = ", "), call. = FALSE)
  if (ncol(Xtr) == 1L) { Xtr <- cbind(Xtr, pad = 0); Xte <- cbind(Xte, pad = 0) }
  y <- survival::Surv(train[[time]], train[[event]]); ev <- as.numeric(train[[event]]); k <- max(3L, min(inner_k, sum(ev == 1) %/% 3L))
  foldid <- grouped_folds(train[[patient]], ev, k = k, repeats = 1L, seed = seed)[, 1]
  fits <- lapply(alphas, function(a) glmnet::cv.glmnet(Xtr, y, family = "cox", alpha = a, foldid = foldid)); best <- which.min(vapply(fits, function(f) min(f$cvm), numeric(1)))
  as.numeric(predict(fits[[best]], Xte, s = "lambda.min", type = "link")) }

nested_cv_cox <- function(data, groups, nested, time = "time_days", event = "event", patient = "patient", impute = character(), k = 5L, repeats = 20L, seed = 1L, ...) {
  data <- as.data.table(data); sets <- nested_feature_sets(groups, nested); folds <- grouped_folds(data[[patient]], data[[event]], k = k, repeats = repeats, seed = seed)
  setNames(lapply(sets, function(cols) { out <- matrix(NA_real_, nrow(data), repeats)
    for (r in seq_len(repeats)) for (f in seq_len(k)) { te <- which(folds[, r] == f); out[te, r] <- fit_predict_cox(data[-te], data[te], cols, time, event, patient, impute, seed = seed + 1000L * r + f, ...) }
    out }), names(sets)) }

#' @param horizons_days time points (e.g. 365.25 * 1:3); @param pairs list of c(base, larger).
survival_summary <- function(preds, time, event, patient, horizons_days = 365.25 * 1:3, pairs = NULL, n_boot = 2000L, seed = 1L) {
  perf <- rbindlist(lapply(names(preds), function(m) { P <- preds[[m]]; r <- list(model = m, c_index = mean(apply(P, 2, function(s) cindex(time, event, s))))
    for (h in horizons_days) r[[sprintf("auroc_%gy", round(h / 365.25, 1))]] <- mean(apply(P, 2, function(s) td_auroc(time, event, s, h))); as.data.table(r) }))
  if (is.null(pairs)) pairs <- lapply(seq_len(length(preds) - 1L), function(i) names(preds)[c(i, i + 1L)])
  delta <- rbindlist(lapply(pairs, function(pr) { s0 <- rowMeans(preds[[pr[1]]]); s1 <- rowMeans(preds[[pr[2]]])
    d <- boot_patients(patient, function(r) cindex(time[r], event[r], s1[r]) - cindex(time[r], event[r], s0[r]), n = n_boot, seed = seed); data.table(base = pr[1], larger = pr[2], delta_cindex = d[["estimate"]], lo = d[["lo"]], hi = d[["hi"]]) }))
  list(performance = perf, deltas = delta) }
