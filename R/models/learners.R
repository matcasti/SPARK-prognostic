# ==============================================================================
# R/models/learners.R -- alternative learners for the sensitivity analysis of step 15 (gradient boosting on the same features, the flexible ceiling).
#   fit_predict_xgb()   shallow gradient-boosted trees (depth 2, learning rate 0.05, subsample 0.8), number of rounds chosen by an inner patient-grouped CV on the training rows only; same signature as fit_predict()
# Clinical covariates in `impute` are filled with the training median (as in fit_predict()); SPARK features are never imputed. Use with cv_predict(..., learner = fit_predict_xgb).
# ==============================================================================
fit_predict_xgb <- function(train, test, features, y = "y", patient = "patient", impute = character(), inner_k = 5L, seed = 1L, max_rounds = 300L, ...) {
  train <- as.data.table(train); test <- as.data.table(test); yy <- as.numeric(train[[y]]); if (!length(features)) { p <- rep(mean(yy), nrow(test)); attr(p, "hyper") <- c(rounds = NA_real_); return(p) }
  Xtr <- as.matrix(train[, ..features]); Xte <- as.matrix(test[, ..features])
  for (col in intersect(impute, features)) { m <- median(Xtr[, col], na.rm = TRUE); Xtr[is.na(Xtr[, col]), col] <- m; Xte[is.na(Xte[, col]), col] <- m }
  bad <- features[colSums(is.na(Xtr)) > 0L | colSums(is.na(Xte)) > 0L]; if (length(bad)) stop("Missing values in non-imputable feature(s): ", paste(bad, collapse = ", "), call. = FALSE)
  k <- max(3L, min(inner_k, sum(yy == 1) %/% 3L, sum(yy == 0) %/% 3L)); fid <- grouped_folds(train[[patient]], yy, k = k, repeats = 1L, seed = seed)[, 1]
  params <- list(objective = "binary:logistic", eval_metric = "logloss", max_depth = 2L, eta = 0.05, subsample = 0.8, colsample_bytree = 0.8, min_child_weight = 3, nthread = 1L)
  dtr <- xgboost::xgb.DMatrix(Xtr, label = yy); set.seed(seed)
  cvr <- xgboost::xgb.cv(params = params, data = dtr, nrounds = max_rounds, folds = lapply(seq_len(k), function(f) which(fid == f)), early_stopping_rounds = 20L, verbose = 0)
  rounds <- max(10L, cvr$early_stop$best_iteration %||% max_rounds)
  fit <- xgboost::xgb.train(params = params, data = dtr, nrounds = rounds, verbose = 0); p <- as.numeric(predict(fit, xgboost::xgb.DMatrix(Xte))); attr(p, "hyper") <- c(rounds = rounds); p }
`%||%` <- function(a, b) if (is.null(a)) b else a
