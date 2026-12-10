# ==============================================================================
# 09_prediction.R -- Derivation: nested models M0-M5, repeated patient-grouped cross-validation.
# Reads: analysis_table. Writes: results/prediction.rds. Used in: Results: discrimination, calibration.
# Derivation dataset: cfg$models$validation$derivation (MUSIC); two runs: full G0 (primary) and, when the
# external set shares fewer G0 variables, the harmonised G0 (age, sex) whose models are the ones frozen for step 10. Aggregates are printed; the predictions stay in results/ (patient level, git-ignored).
# ==============================================================================
source("analysis/00_setup.R")
arg <- function(name, default = NULL) { a <- grep(paste0("^--", name, "="), commandArgs(TRUE), value = TRUE); if (length(a)) sub(paste0("^--", name, "="), "", a[1]) else default }
set <- arg("set", "strict"); sfx <- if (set == "sens") "_sens" else ""; ds0 <- cfg$models$validation$derivation; ds <- paste0(ds0, sfx); at <- read_result("analysis_table", cfg)      # --set=sens: the same analysis on the sensitivity set (more patients, block-level validity)
if (is.null(at[[ds]])) stop("No analysis table for the derivation dataset '", ds, "' (prepare it first: tools/run_all.R).", call. = FALSE)
tab <- at[[ds]]$table; groups <- at[[ds]]$groups
if (set == "sens") { sp_cols <- names(groups)[groups %in% c("G2", "G3")]; n0 <- nrow(tab); tab <- tab[complete.cases(tab[, ..sp_cols])]; log_msg("sensitivity set: %d of %d patients have every SPARK feature (circadian features need blocks across the day; SPARK features are never imputed)", nrow(tab), n0) }
out <- list(dataset = ds, primary = run_derivation(tab, groups, cfg))
ext_ds <- paste0(cfg$models$validation$frozen_external, sfx); if (is.null(at[[ext_ds]])) ext_ds <- cfg$models$validation$frozen_external; g0_all <- names(groups)[groups == "G0"]
shared <- if (!is.null(at[[ext_ds]])) intersect(g0_all, names(at[[ext_ds]]$groups)[at[[ext_ds]]$groups == "G0"]) else character()
if (length(shared) && !setequal(shared, g0_all)) { keep <- c(names(groups)[groups != "G0"], shared); out$harmonised <- run_derivation(tab, groups[keep], cfg); out$harmonised_g0 <- shared }
p <- out$primary; cat(sprintf("%s: %d patients, %d events (%.1f%%)\n", ds, p$n, p$events, 100 * p$prevalence))
print(p$performance[, .(model, auroc = round(auroc, 3), auprc = round(auprc, 3), brier = round(brier, 3), cal_slope = round(cal_slope, 2), cal_intercept = round(cal_intercept, 2))])
cat("\nPaired AUROC differences (cluster bootstrap):\n"); print(p$deltas[, .(base, larger, delta = round(delta_auroc, 4), lo = round(lo, 4), hi = round(hi, 4))])
cat("\nH1 (M1 -> M3, gain >= 0.02 and lower bound > 0):\n"); print(p$h1); cat("\nH2:\n"); print(p$h2)
write_result(out, paste0("prediction", sfx), cfg)
