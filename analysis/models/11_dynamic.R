# ==============================================================================
# 11_dynamic.R -- Time-to-event models (Cox, elastic net): C-index and time-dependent AUROC at 1, 2 and 3 years (secondary analysis).
# Reads: analysis_table. Writes: results/dynamic.rds. Used in: Results: time-to-event prediction (secondary).
# For each dataset with a follow-up time (MUSIC, UVA Holter): nested models M0-M4 by repeated patient-grouped CV on the Cox partial likelihood, out-of-fold linear predictors, C-index, cumulative/dynamic
# AUROC (patients censored before t are left out: no IPCW, stated), paired C-index differences with a patient-cluster bootstrap interval. One recording per patient, so there is no landmark updating. Aggregates only.
# ==============================================================================
source("analysis/00_setup.R")
at <- read_result("analysis_table", cfg); out <- list()
for (ds in intersect(c(c(cfg$models$validation$derivation, cfg$models$validation$frozen_external), paste0(c(cfg$models$validation$derivation, cfg$models$validation$frozen_external), "_sens")), names(at))) {
  tab <- at[[ds]]$table; groups <- at[[ds]]$groups; nested <- .nested_present(cfg$models$nested, unique(groups)); g0 <- names(groups)[groups == "G0"]; cv <- cfg$models$cv
  if (!all(c("time_days", "event") %in% names(tab)) || sum(tab$event == 1) < 30) { log_msg("%s: no time-to-event analysis (fewer than 30 events or no time)", ds); next }
  tab <- tab[time_days > 0]; nm <- names(nested)
  sp_cols <- names(groups)[groups %in% c("G2", "G3")]; tab <- tab[complete.cases(tab[, ..sp_cols])]      # sensitivity set: patients without every SPARK feature are left out (never imputed)
  pr <- nested_cv_cox(tab, groups, nested, impute = g0, k = cv$folds, repeats = cv$repeats, seed = cfg$seed, inner_k = cv$inner_folds)
  pairs <- c(if (all(c("M1", "M3") %in% nm)) list(c("M1", "M3")), lapply(seq_len(length(nm) - 1L), function(i) nm[c(i, i + 1L)]))
  sm <- survival_summary(pr, tab$time_days, tab$event, tab$patient, horizons_days = 365.25 * 1:3, pairs = pairs, n_boot = cfg$models$n_boot, seed = cfg$seed)
  out[[ds]] <- c(sm, list(n = nrow(tab), events = sum(tab$event), median_follow_days = median(tab$time_days)))
  cat(sprintf("\n%s: %d patients, %d deaths, median follow-up %.0f days\n", ds, nrow(tab), sum(tab$event), median(tab$time_days))); print(sm$performance[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)]); print(sm$deltas[, .(base, larger, delta_cindex = round(delta_cindex, 4), lo = round(lo, 4), hi = round(hi, 4))]) }
write_result(out, "dynamic", cfg)
