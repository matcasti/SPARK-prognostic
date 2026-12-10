# ==============================================================================
# 02_rr_quality.R -- Beat detection quality, rhythm and ectopy exclusion, per dataset.
# Reads: data (data/<dataset>/prep_qc.csv from tools/data/prepare.R or tools/data/prep_music.py), cohort. Writes: results/rr_qc.rds. Used in: Methods: signal quality; flow diagram.
# Applies the rules of config.R (cohort$min_valid_frac, max_ectopic_frac, max_rhythm_share, AF/paced flags) in a fixed order and reports the patients left after each. The rules never look at an outcome; the outcome
# only defines the second flow (3-year outcome evaluable). For MUSIC the "ectopic share" is the share of intervals the NN screen flags (no beat annotations exist) and the rhythm flags come from the clinical table.
# Minimum sample size (Riley et al.) on the counts of each analysis set, before any outcome-feature relation. Prints aggregates only.
# ==============================================================================
source("analysis/00_setup.R")
cohort_res <- read_result("cohort", cfg); coh <- cohort_res$cohort; tables <- list(); flows <- list(); sizes <- list()
q <- function(x) sprintf("%.2f [%.2f, %.2f]", median(x, na.rm = TRUE), quantile(x, .1, na.rm = TRUE), quantile(x, .9, na.rm = TRUE))
for (ds in unique(coh$dataset)) {
  qc_file <- file.path(cfg$paths$data, ds, "prep_qc.csv")
  if (!file.exists(qc_file)) { log_msg("%s: no %s yet (the preparation is not finished): skipped", ds, qc_file); next }
  ids_cols <- intersect(c("record", "holter_id"), names(fread(qc_file, nrows = 0))); qc <- fread(qc_file, colClasses = list(character = ids_cols))      # ids such as 0012 must stay text
  if ("record" %in% names(qc)) setnames(qc, "record", "holter_id")
  for (cl in c("af_share", "paced_share")) if (!cl %in% names(qc)) qc[, (cl) := NA_real_]      # datasets without rhythm marks (the rhythm comes from the clinical table or the AF screen)
  rules <- cfg$cohort; if (!is.null(cfg$datasets[[ds]]$ectopy_limit)) rules$max_ectopic_frac <- cfg$datasets[[ds]]$ectopy_limit      # without beat annotations the limit applies to the flagged-interval share
  res <- qc_eligibility(coh[dataset == ds], qc, rules); d <- res$table; tables[[ds]] <- d; flows[[ds]] <- res$flow
  cat(sprintf("\n===== %s =====\nFlow (patients left after each rule, in order):\n", ds)); print(res$flow[, .(population, step, n, lost)])
  cat("First rule failed:\n"); print(d[!is.na(first_failed), .N, by = first_failed][order(-N)])
  ok <- d[r_readable == TRUE]; cat(sprintf("readable %d | duration (h) %s | valid share %s | ectopic share %s | max gap (s) %s\n", nrow(ok), q(ok$duration_h), q(ok$valid_frac), q(ok$frac_ectopic), q(ok$max_gap_s)))
  ev <- d[eligible == TRUE & r_evaluable_outcome == TRUE]; cat(sprintf("analysis set for the 3-year outcome: %d patients, %d events (%.1f%%)\n", nrow(ev), sum(ev$death_3y), 100 * mean(ev$death_3y)))
  ss <- riley_table(nrow(ev), sum(ev$death_3y), cfg$features$candidates, cfg$models$nested); sizes[[ds]] <- ss; cat("Riley minimum sample size (anticipated C 0.70 / 0.75 / 0.80):\n")
  print(dcast(ss, model + parameters + epp_available ~ cstat, value.var = "n_required")[, epp_available := round(epp_available, 1)])
  el <- d[eligible == TRUE]; assert_no_leakage(feature_end = el$duration_h * 3600, t0 = el$duration_h * 3600, outcome_time = ifelse(el$death_3y %in% 1, el$follow_days * 86400, Inf)) }
write_result(list(table = rbindlist(tables, fill = TRUE), flow = flows[[1]], flows = flows, rules = cfg$cohort, ectopy_limits = vapply(names(tables), function(d) if (is.null(cfg$datasets[[d]]$ectopy_limit)) cfg$cohort$max_ectopic_frac else cfg$datasets[[d]]$ectopy_limit, numeric(1)), sample_size = sizes[[1]], sample_sizes = sizes), "rr_qc", cfg)
