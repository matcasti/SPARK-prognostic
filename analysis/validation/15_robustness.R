# ==============================================================================
# 15_robustness.R -- Ablations, quality-adjusted models and an alternative learner, in the derivation dataset.
# Reads: analysis_table, prediction. Writes: results/robustness.rds. Used in: Supplement.
# (a) Leave-one-group-out ablation of the full model (paired difference, full minus without the group). (b) Quality-adjusted M3: the valid share, the number of fitted blocks and the flagged-interval
# share are added to the clinical block, to see whether the gain of SPARK is signal quality in disguise. (c) Gradient boosting on the same feature sets (the flexible ceiling), set against the elastic net.
# Not here yet (they need extra runs): rhythm strata keeping the sinus segments of excluded recordings, sedation and ventilation strata (no data), ABP/PPG beats (VitalDB). Aggregates only.
# ==============================================================================
source("analysis/00_setup.R")
at <- read_result("analysis_table", cfg); pred <- read_result("prediction", cfg); ds <- cfg$models$validation$derivation; tab <- at[[ds]]$table; groups <- at[[ds]]$groups
sp_cols <- names(groups)[groups %in% c("G2", "G3", "G4")]; n_all <- nrow(tab); tab <- tab[complete.cases(tab[, ..sp_cols])]; log_msg("%d of %d patients have every SPARK feature (never imputed); the ablations use them", nrow(tab), n_all)
cv <- cfg$models$cv; g0 <- names(groups)[groups == "G0"]; out <- list(); r2 <- function(d) d[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 4) else x)]
out$ablation <- ablate_groups(tab, groups, cfg); cat("Ablation (full minus without the group):\n"); print(r2(out$ablation))
q <- intersect(c("valid_frac", "n_blocks_fitted", "frac_ectopic"), names(tab))
if (length(q) && "M3" %in% names(cfg$models$nested)) {
  m3 <- names(groups)[groups %in% cfg$models$nested$M3]; run <- function(f) rowMeans(cv_predict(tab, f, impute = g0, k = cv$folds, repeats = cv$repeats, seed = cfg$seed, inner_k = cv$inner_folds))
  base <- run(m3); adj <- run(c(m3, q)); d <- paired_delta(tab$y, base, adj, tab$patient, n = cfg$models$n_boot, seed = cfg$seed)
  out$quality_adjusted <- data.table(auroc_m3 = auroc(tab$y, base), auroc_m3_quality = auroc(tab$y, adj), delta = d[["estimate"]], lo = d[["lo"]], hi = d[["hi"]]); cat("\nQuality-adjusted M3:\n"); print(r2(out$quality_adjusted)) }
feat <- lapply(.nested_present(cfg$models$nested, unique(groups)), function(g) names(groups)[groups %in% g])
gbm <- lapply(feat, function(f) rowMeans(cv_predict(tab, f, impute = g0, k = cv$folds, repeats = max(2L, cv$repeats %/% 4L), seed = cfg$seed, inner_k = cv$inner_folds, learner = fit_predict_xgb)))
en <- lapply(feat, function(f) rowMeans(cv_predict(tab, f, impute = g0, k = cv$folds, repeats = cv$repeats, seed = cfg$seed, inner_k = cv$inner_folds)))      # the elastic net on the same patients as the boosted trees (the saved predictions of step 09 cover more patients)
out$gbm <- rbindlist(lapply(names(gbm), function(m) data.table(model = m, auroc_gbm = auroc(tab$y, gbm[[m]]), auroc_elastic_net = auroc(tab$y, en[[m]]))))
if (all(c("M1", "M3") %in% names(gbm))) { d <- paired_delta(tab$y, gbm$M1, gbm$M3, tab$patient, n = cfg$models$n_boot, seed = cfg$seed); out$gbm_delta_m1_m3 <- data.table(delta = d[["estimate"]], lo = d[["lo"]], hi = d[["hi"]]) }
cat("\nGradient boosting vs elastic net:\n"); print(r2(out$gbm)); if (!is.null(out$gbm_delta_m1_m3)) print(r2(out$gbm_delta_m1_m3))
write_result(out, "robustness", cfg)
