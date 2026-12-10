# ==============================================================================
# 10_external.R -- Frozen models applied to the UVA Holter set; refitted incremental value in VitalDB and MOVER; pooling of the paired differences.
# Reads: analysis_table, prediction. Writes: results/external.rds. Used in: Results: external validation.
# (A) Frozen = derived in MUSIC with the harmonised G0 (age, sex), applied to UVA unchanged: no refitting, no re-standardisation, training medians for imputation of G0 only; the nested set is
# compared with paired differences and cluster-bootstrap intervals (the UVA analysis set has few events: intervals are wide and read as direction). (B) Where the outcome differs (VitalDB: death or ICU stay) the same
# structure is refitted by repeated patient-grouped CV in that dataset and the incremental value M1 -> M3 is compared, not a transported score. (C) Random-effects pooling of the M1 -> M3 differences over the
# validation sets, with a prediction interval when three or more exist. (D) G4 in VitalDB: M3 against M4 on the cases that have all four descriptors. Aggregates only.
# ==============================================================================
source("analysis/00_setup.R")
der <- cfg$models$validation$derivation; ext <- cfg$models$validation$frozen_external; at <- read_result("analysis_table", cfg); pred <- read_result("prediction", cfg); out <- list()
if (is.null(at[[der]])) stop("Needs the analysis table of the derivation dataset '", der, "'.", call. = FALSE)
cmp <- cfg$criteria$primary$comparison
# ---- (A) frozen models on UVA --------------------------------------------------------------------------------------------
if (!is.null(at[[ext]])) {
  g0 <- pred$harmonised_g0; if (is.null(g0)) g0 <- intersect(names(at[[der]]$groups)[at[[der]]$groups == "G0"], names(at[[ext]]$groups)[at[[ext]]$groups == "G0"])
  if (!length(g0)) stop("The two datasets share no G0 variable.", call. = FALSE)
  groups <- at[[der]]$groups; groups <- groups[groups != "G0" | names(groups) %in% g0]; groups <- groups[!groups %in% "G4"]
  nested <- .nested_present(cfg$models$nested, unique(groups)); sets <- lapply(nested, function(g) names(groups)[groups %in% g])
  frozen <- lapply(sets, function(f) fit_frozen(at[[der]]$table, f, impute = intersect(f, g0), seed = cfg$seed))
  pairs <- c(list(cmp), lapply(seq_len(length(sets) - 1L), function(i) names(sets)[c(i, i + 1L)]))
  ext_tab <- at[[ext]]$table; sp_ext <- intersect(unique(unlist(lapply(frozen, `[[`, "features"))), names(at[[ext]]$groups)[at[[ext]]$groups %in% c("G2", "G3", "G4")]); n_ext0 <- nrow(ext_tab)
  ext_tab <- ext_tab[complete.cases(ext_tab[, ..sp_ext])]; log_msg("%s: %d of %d patients have every SPARK feature of the frozen models (SPARK features are never imputed)", ext, nrow(ext_tab), n_ext0)
  ev <- evaluate_frozen(frozen, ext_tab, pairs = pairs, n_boot = cfg$models$n_boot, seed = cfg$seed)
  cat(sprintf("frozen on %s: %d patients, %d events; G0 shared: %s\n", ext, ev$n, ev$events, paste(g0, collapse = ", "))); print(ev$performance[, .(model, auroc = round(auroc, 3), cal_slope = round(cal_slope, 2), cal_intercept = round(cal_intercept, 2), oe = round(oe, 2))]); print(ev$deltas[, .(base, larger, delta = round(delta_auroc, 4), lo = round(lo, 4), hi = round(hi, 4))])
  out$frozen <- list(frozen_summary = lapply(frozen, function(f) f[c("features", "alpha", "lambda", "n_train", "events_train")]), frozen_coefficients = lapply(frozen, function(f) { b <- as.matrix(coef(f$model, s = "lambda.min")); data.table(term = rownames(b), coefficient = b[, 1], training_median = c(NA_real_, unname(f$medians[rownames(b)[-1]]))) }),      # the coefficients on the original scale, for TRIPOD+AI item 22
                       evaluation = ev, g0_shared = g0, derivation = der, external = ext) }
# ---- (B) refitted incremental value in the datasets whose outcome differs ----------------------------------------------------
out$refit <- list()
for (ds in intersect(cfg$models$validation$refitted_external, names(at))) {
  tab <- at[[ds]]$table; groups <- at[[ds]]$groups; g_main <- groups[!groups %in% "G4"]; allna <- names(g_main)[vapply(names(g_main), function(cl) all(is.na(tab[[cl]])), NA)]; if (length(allna)) { log_msg("%s: features that do not exist in this dataset are left out of its models: %s", ds, paste(allna, collapse = ", ")); g_main <- g_main[!names(g_main) %in% allna] }; sp_cols <- names(g_main)[g_main %in% c("G2", "G3")]; n_ds0 <- nrow(tab); tab <- tab[complete.cases(tab[, ..sp_cols])]; log_msg("%s: %d of %d patients have every SPARK feature (never imputed)", ds, nrow(tab), n_ds0)
  r <- run_derivation(tab, g_main, cfg)
  out$refit[[ds]] <- r[c("performance", "deltas", "h1", "h2", "prevalence", "n", "events")]; cat(sprintf("\n%s (refitted): %d cases, %d events (%.1f%%)\n", ds, r$n, r$events, 100 * r$prevalence)); print(r$deltas[, .(base, larger, delta = round(delta_auroc, 4), lo = round(lo, 4), hi = round(hi, 4))])
  # (D) G4 on the complete cases
  if ("G4" %in% groups) { g4 <- names(groups)[groups == "G4"]; cc <- tab[complete.cases(tab[, ..g4])]
    if (nrow(cc) >= 200 && sum(cc$y) >= 30) { sub <- groups[!names(groups) %in% allna]; nested4 <- list(M3 = cfg$models$nested$M3, M4 = cfg$models$nested$M4); cfg4 <- cfg; cfg4$models$nested <- nested4; r4 <- run_derivation(cc, sub, cfg4, pairs = list(c("M3", "M4")))
      out$refit[[ds]]$g4_complete_cases <- list(n = nrow(cc), events = sum(cc$y), performance = r4$performance, delta_m3_m4 = r4$deltas); cat(sprintf("G4 complete cases: %d (%d events)\n", nrow(cc), sum(cc$y))); print(r4$deltas[, .(base, larger, delta = round(delta_auroc, 4), lo = round(lo, 4), hi = round(hi, 4))]) } } }
# ---- (C) random-effects pooling of M1 -> M3 over the validation sets ---------------------------------------------------------------------------
rows <- list(); if (!is.null(out$frozen)) { d <- out$frozen$evaluation$deltas[base == cmp[1] & larger == cmp[2]]; if (nrow(d)) rows[[ext]] <- d[, .(dataset = ext, delta = delta_auroc, lo, hi)] }
for (ds in names(out$refit)) { d <- out$refit[[ds]]$deltas[base == cmp[1] & larger == cmp[2]]; if (nrow(d)) rows[[ds]] <- d[, .(dataset = ds, delta = delta_auroc, lo, hi)] }
if (length(rows)) { tb <- rbindlist(rows); out$pooled <- list(datasets = tb, pooled = pool_random_effects(tb$delta, tb$lo, tb$hi)); cat("\nM1 -> M3 per validation set and pooled (random effects):\n"); print(tb); print(out$pooled$pooled) }
write_result(out, "external", cfg)
