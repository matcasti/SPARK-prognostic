# ==============================================================================
# R/models/prediction.R -- elastic-net logistic risk models fitted and evaluated inside patient-grouped folds.
#   fit_predict()      fit on `train`, predict `test`: median imputation of the listed columns and the elastic-net penalty (alpha, lambda) chosen by inner patient-grouped CV, all from `train` only
#   cv_predict()       out-of-fold predicted risks of one feature set: `repeats` repetitions of patient-grouped k-fold CV -> matrix rows x repeats
#   nested_cv()        cv_predict() for every nested model M0..M5 (feature columns from nested_feature_sets())
#   nested_summary()   per model: mean over repetitions of AUROC, AUPRC, Brier, calibration; per pair of models: paired difference with a patient-cluster bootstrap interval
# Nothing from a test fold enters the imputation, the standardisation (glmnet standardises inside the training matrix) or the choice of penalty. SPARK features are never imputed: list only G0 covariates in `impute`.
# ==============================================================================
#' @param train,test data.tables with the feature columns, the outcome `y` (0/1; test may omit it) and the `patient` id; `features`: columns used; `impute`: subset of `features` filled with the training median.
#' @return numeric vector of predicted risks for `test` (attribute "hyper": the chosen alpha and lambda).
fit_predict <- function(train, test, features, y = "y", patient = "patient", impute = character(), alphas = c(0.1, 0.5, 1), inner_k = 5L, seed = 1L) {
  train <- as.data.table(train); test <- as.data.table(test); yy <- as.numeric(train[[y]])
  if (!length(features)) { p <- rep(mean(yy), nrow(test)); attr(p, "hyper") <- c(alpha = NA_real_, lambda = NA_real_); return(p) }
  Xtr <- as.matrix(train[, ..features]); Xte <- as.matrix(test[, ..features])
  for (col in intersect(impute, features)) { m <- median(Xtr[, col], na.rm = TRUE); Xtr[is.na(Xtr[, col]), col] <- m; Xte[is.na(Xte[, col]), col] <- m }
  bad <- features[colSums(is.na(Xtr)) > 0L | colSums(is.na(Xte)) > 0L]
  if (length(bad)) stop("Missing values in non-imputable feature(s): ", paste(bad, collapse = ", "), call. = FALSE)
  if (ncol(Xtr) == 1L) { Xtr <- cbind(Xtr, pad = 0); Xte <- cbind(Xte, pad = 0) }                  # glmnet needs two columns; a constant one never enters the model
  k <- max(3L, min(inner_k, sum(yy == 1) %/% 3L, sum(yy == 0) %/% 3L))                           # each inner fold keeps events and non-events
  foldid <- grouped_folds(train[[patient]], yy, k = k, repeats = 1L, seed = seed)[, 1]
  fits <- lapply(alphas, function(a) glmnet::cv.glmnet(Xtr, yy, family = "binomial", alpha = a, foldid = foldid, type.measure = "deviance"))
  best <- which.min(vapply(fits, function(f) min(f$cvm), numeric(1))); f <- fits[[best]]
  p <- as.numeric(predict(f, Xte, s = "lambda.min", type = "response")); attr(p, "hyper") <- c(alpha = alphas[best], lambda = f$lambda.min); p
}

#' @return matrix (rows of `data` x repeats) of out-of-fold predicted risks; fold assignment from grouped_folds() (a patient is never in train and test of the same fold).
cv_predict <- function(data, features, y = "y", patient = "patient", impute = character(), k = 5L, repeats = 20L, seed = 1L, learner = fit_predict, ...) {
  data <- as.data.table(data); folds <- grouped_folds(data[[patient]], data[[y]], k = k, repeats = repeats, seed = seed); out <- matrix(NA_real_, nrow(data), repeats)
  for (r in seq_len(repeats)) for (f in seq_len(k)) { te <- which(folds[, r] == f)
    out[te, r] <- learner(data[-te], data[te], features, y, patient, impute, seed = seed + 1000L * r + f, ...) }
  out
}

#' @param groups named vector column -> group (G0..G4); @param nested list(M0 = "G0", M1 = c("G0", "G1"), ...) as in cfg$models$nested. @return list of prediction matrices, one per model.
nested_cv <- function(data, groups, nested, ...) { sets <- nested_feature_sets(groups, nested); setNames(lapply(sets, function(cols) cv_predict(data, cols, ...)), names(sets)) }

#' @param preds output of nested_cv(); `pairs`: list of c(base, larger) model names. Performance is the mean over repetitions; the paired difference uses the predictions averaged over repetitions
#' (one prediction per patient) with a patient-cluster bootstrap, so its interval reflects the patients, not the fold assignment.
nested_summary <- function(preds, y, patient, pairs = NULL, n_boot = 2000L, seed = 1L) {
  perf <- rbindlist(lapply(names(preds), function(m) { P <- preds[[m]]
    cal <- rowMeans(vapply(seq_len(ncol(P)), function(r) calibration(y, P[, r]), numeric(3)))
    data.table(model = m, auroc = mean(apply(P, 2, function(p) auroc(y, p))), auprc = mean(apply(P, 2, function(p) auprc(y, p))), brier = mean(apply(P, 2, function(p) brier(y, p))),
               cal_slope = cal[["slope"]], cal_intercept = cal[["intercept"]], oe = cal[["oe"]]) }))
  if (is.null(pairs)) pairs <- lapply(seq_len(length(preds) - 1L), function(i) names(preds)[c(i, i + 1L)])
  delta <- rbindlist(lapply(pairs, function(pr) { d <- paired_delta(y, rowMeans(preds[[pr[1]]]), rowMeans(preds[[pr[2]]]), patient, n = n_boot, seed = seed)
    data.table(base = pr[1], larger = pr[2], delta_auroc = d[["estimate"]], lo = d[["lo"]], hi = d[["hi"]]) }))
  list(performance = perf, deltas = delta)
}
