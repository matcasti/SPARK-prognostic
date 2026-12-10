# ==============================================================================
# 08_assemble.R -- Analysis tables with leakage guards (one row per patient): eligible patients with an evaluable outcome, G0 of the dataset, G1 conventional HRV, G2/G3 SPARK, G4 (VitalDB).
# Reads: cohort, rr_qc, feat_hrv, feat_spark, feat_state (optional) of every dataset that has them, for the strict set and, where its features exist, the sensitivity set (`*_sens`).
# Writes: results/analysis_table.rds, a list with one entry per dataset and set ("music", "music_sens", ...): table, groups, flow; patient level, git-ignored. Used in: Methods: prediction set-up.
# SPARK features are never imputed; patients without them are dropped and counted in the flow (G4 is kept with its NA and analysed on complete cases). assert_no_leakage() runs inside assemble_features(). The
# tables are keyed by the recording id of the preparation (`patient` = recording). The sensitivity set replaces the recording-level valid-share and ectopy limits by block-level validity. Prints counts only.
# ==============================================================================
source("analysis/00_setup.R")
rq <- read_result("rr_qc", cfg)$table; tabs <- list()
as_chr <- function(x) { x <- copy(x); x[, patient := as.character(patient)]; x }
for (ds in c("uvaholter", "music", "vitaldb", "mover", "vitaldb_120")) for (set in c("strict", "sens")) {
  hrv <- read_result(rname("feat_hrv", ds, set = set), cfg, required = FALSE); spark <- read_result(rname("feat_spark", ds, set = set), cfg, required = FALSE)
  key <- if (set == "sens") paste0(ds, "_sens") else ds
  if (is.null(hrv) || is.null(spark) || !nrow(rq[dataset == ds])) { log_msg("%s: features not ready (needs feat_hrv and feat_spark): skipped", key); next }
  state <- if (ds == "vitaldb" && set == "strict") read_result("feat_state", cfg, required = FALSE)
  tab <- copy(rq[dataset == ds]); if (!"sex_m" %in% names(tab)) tab[, sex_m := NA_integer_]; tab[is.na(sex_m) & !is.na(sex), sex_m := as.integer(sex == "M")]; tab[, patient := recording]; tab[, r_evaluable_outcome := !is.na(death_3y)]; if (set == "sens") tab[, eligible := eligible_sens]      # rr_qc stacks the datasets, so sex_m exists (as NA) for those whose adapter does not build it (UVA): it is filled from sex
  st <- if (is.null(state)) NULL else { x <- copy(state$patient); setnames(x, "recording", "patient"); x }
  a <- assemble_features(tab, cfg$datasets[[ds]]$g0, as_chr(hrv$patient), as_chr(spark$patient), state = st)
  cat(sprintf("\n===== %s =====\n", key)); print(a$flow); cat(sprintf("analysis table: %d patients, %d events (%.1f%%), %d columns\n", nrow(a$table), sum(a$table$y), 100 * mean(a$table$y), ncol(a$table)))
  if (length(a$spark_columns_with_missing)) log_msg("WARNING: missing values in SPARK columns (never imputed): %s", paste(a$spark_columns_with_missing, collapse = ", "))
  # quality columns for the quality-adjusted sensitivity model (step 15): valid share, fitted blocks, flagged-interval share
  q <- rq[dataset == ds, .(patient = recording, valid_frac, frac_ectopic)]; a$table <- merge(a$table, q, by = "patient", all.x = TRUE)
  a$table <- merge(a$table, as_chr(spark$patient)[, .(patient, n_blocks_fitted)], by = "patient", all.x = TRUE)
  tabs[[key]] <- list(table = a$table, groups = a$groups, flow = a$flow) }
write_result(tabs, "analysis_table", cfg)
