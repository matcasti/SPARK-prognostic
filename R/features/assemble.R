# ==============================================================================
# R/features/assemble.R -- the analysis table (pipeline step 08): one row per patient, the outcome, the time and event of the time-to-event models, and the feature groups with the group of every column.
#   FEATURE_COLUMNS         which patient-level columns belong to which group (G1 medians of the nine conventional measures; G2 the 12 log-parameter statistics; G3 the ten state summaries)
#   assemble_features()     joins the cohort rows (eligible, outcome evaluable) with the feature tables; SPARK features are never imputed: a patient without them is dropped and counted; leakage guards
# G0 is dataset specific (config$datasets$<d>$g0: UVA has age and sex only; MUSIC adds NYHA, LVEF, NT-proBNP, drugs). The models that are frozen and carried to another dataset must use the G0 columns the two datasets share.
# ==============================================================================
FEATURE_COLUMNS <- list(
  G1 = c("mean_hr_med", "sdnn_ms_med", "rmssd_ms_med", "pnn50_med", "lf_ms2_med", "hf_ms2_med", "lf_hf_med", "dfa_alpha1_med", "sampen_med"),
  G2 = c("log_sd_p_med", "log_sd_p_sd", "log_sd_s_med", "log_sd_s_sd", "log_tau_p_med", "log_tau_p_sd", "log_tau_s_med", "log_tau_s_sd", "log_lambda_p_med", "log_lambda_p_sd", "log_jitter_med", "log_jitter_sd"),
  G3 = c("slope_log_sd_p_per_h", "slope_log_sd_s_per_h", "exceed_p_med", "exceed_s_med", "cor_xp_xs_med", "post_to_stationary_p_med", "post_to_stationary_s_med", "circ_amp_log_sd_p", "circ_amp_hr", "logsdp_rest_minus_active"),
  G4 = c("dmax_incision", "trec_incision", "preturn_incision", "dmax_emergence"))

#' @param cohort_table the `table` of rr_qc (eligible, r_evaluable_outcome, death_3y, clinical columns); @param g0 character: clinical baseline columns of this dataset; @param hrv,spark patient tables (column `patient`).
#' @return list(table, groups (named vector column -> group), flow (patients lost at each join))
assemble_features <- function(cohort_table, g0, hrv, spark, outcome = "death_3y", state = NULL) {
  ct <- as.data.table(cohort_table)[eligible == TRUE & r_evaluable_outcome == TRUE]; n0 <- nrow(ct)
  assert_no_leakage(feature_end = ct$duration_h * 3600, t0 = ct$duration_h * 3600, outcome_time = ifelse(ct[[outcome]] %in% 1, ct$follow_days * 86400, Inf))
  d <- ct[, c("patient", "recording", outcome, g0, "follow_days", "died"), with = FALSE]; setnames(d, c(outcome, "follow_days", "died"), c("y", "time_days", "event"))   # time_days / event feed the time-to-event models (transplant and loss are censored)
  take <- function(d, tab, cols) { tab <- as.data.table(tab); miss <- setdiff(cols, names(tab)); if (length(miss)) stop("Missing feature columns: ", paste(miss, collapse = ", "), call. = FALSE); merge(d, tab[, c("patient", cols), with = FALSE], by = "patient") }
  d1 <- take(d, hrv, FEATURE_COLUMNS$G1); n1 <- nrow(d1); d2 <- take(d1, spark, c(FEATURE_COLUMNS$G2, FEATURE_COLUMNS$G3)); n2 <- nrow(d2)
  d3 <- d2
  # G4 (STATE descriptors, VitalDB): a left join, because only some cases have a usable incision or emergence segment; the columns keep their NA (never imputed) and the analysis of G4 uses the complete cases
  if (!is.null(state)) { st <- as.data.table(state); d3 <- merge(d3, st[, c("patient", FEATURE_COLUMNS$G4), with = FALSE], by = "patient", all.x = TRUE) }
  spark_cols <- c(FEATURE_COLUMNS$G2, FEATURE_COLUMNS$G3); bad <- spark_cols[vapply(spark_cols, function(cn) anyNA(d3[[cn]]), NA)]
  groups <- c(setNames(rep("G0", length(g0)), g0), unlist(lapply(names(FEATURE_COLUMNS), function(g) if (g == "G4" && is.null(state)) NULL else setNames(rep(g, length(FEATURE_COLUMNS[[g]])), FEATURE_COLUMNS[[g]]))))
  list(table = d3[], groups = groups, flow = data.table(step = c("eligible with evaluable outcome", "with conventional HRV", "with SPARK features (>= min blocks)", if (!is.null(state)) "with all four G4 descriptors"), n = c(n0, n1, n2, if (!is.null(state)) sum(complete.cases(d3[, FEATURE_COLUMNS$G4, with = FALSE])))),
       spark_columns_with_missing = bad) }
