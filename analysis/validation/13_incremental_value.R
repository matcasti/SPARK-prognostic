# ==============================================================================
# 13_incremental_value.R -- Paired differences, calibration curves, decision curves, alert burden, recalibration.
# Reads: prediction, external, analysis_table. Writes: results/incremental.rds. Used in: Results: what each feature group adds; clinical utility.
# Collects, per dataset, the tables the paper reports from the saved predictions: MUSIC (internal CV, full and harmonised G0), UVA (frozen models, with intercept-only and intercept-and-slope
# recalibration reported separately because it is fitted on the UVA data themselves), calibration curves of M1 and M3, net benefit, alert burden. Aggregates only (the curves are binned).
# ==============================================================================
source("analysis/00_setup.R")
at <- read_result("analysis_table", cfg); pred <- read_result("prediction", cfg); ext_all <- read_result("external", cfg, required = FALSE); ext <- if (is.null(ext_all)) NULL else ext_all$frozen; out <- list()
der <- pred$dataset; y <- at[[der]]$table$y; both <- function(p) intersect(c("M1", "M3"), names(p))
out$derivation <- list(dataset = der, primary = pred$primary[c("performance", "deltas", "h1", "h2", "net_benefit", "alert_burden", "prevalence", "n", "events")],
                       harmonised = if (!is.null(pred$harmonised)) pred$harmonised[c("performance", "deltas", "h1", "h2", "net_benefit", "alert_burden")],
                       calibration_curves = lapply(pred$primary$preds[both(pred$primary$preds)], function(p) calibration_curve(y, p, 10L)))
if (!is.null(ext)) {
  ext_t <- at[[ext$external]]$table; sp_e <- intersect(unique(unlist(lapply(ext$frozen_summary, `[[`, "features"))), names(at[[ext$external]]$groups)[at[[ext$external]]$groups %in% c("G2", "G3", "G4")])
  ye <- ext_t[complete.cases(ext_t[, ..sp_e])]$y; ev <- ext$evaluation; m <- both(ev$preds)      # the same patients as step 10 (every SPARK feature of the frozen models)
  if (length(ye) != length(ev$preds[[1]])) stop("The outcome vector and the frozen predictions differ in length.", call. = FALSE)
  rec <- setNames(lapply(m, function(k) list(intercept = recalibrate(ye, ev$preds[[k]], "intercept")[c("intercept", "performance")], intercept_slope = recalibrate(ye, ev$preds[[k]], "intercept_slope")[c("intercept", "slope", "performance")])), m)
  th <- seq(0.5, 2, length.out = 8) * mean(ye)
  out$external <- list(dataset = ext$external, performance = ev$performance, deltas = ev$deltas, n = ev$n, events = ev$events, g0_shared = ext$g0_shared, recalibration = rec,
                       calibration_curves = lapply(ev$preds[m], function(p) calibration_curve(ye, p, 10L)),
                       net_benefit = if (length(m) == 2L) data.table(threshold = th, nb_m3 = net_benefit(ye, ev$preds$M3, th)$model, nb_m1 = net_benefit(ye, ev$preds$M1, th)$model)) }
if (!is.null(ext_all)) { out$refit <- ext_all$refit; out$pooled <- ext_all$pooled }
cat("derivation, gain and calibration:\n"); print(out$derivation$primary$h1); print(out$derivation$primary$h2)
if (!is.null(out$external)) { cat("\nexternal (frozen models):\n"); print(out$external$deltas) }
write_result(out, "incremental", cfg)
