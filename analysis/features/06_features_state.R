# ==============================================================================
# 06_features_state.R -- G4 STATE descriptors around timed perturbations (VitalDB only): incision (Dmax, Trec, Preturn) and emergence (Dmax).
# Reads: fit_spark, cohort (the VitalDB cohort and its segments in data/vitaldb_events/, from tools/data/prep_vitaldb_events.py). Writes: results/feat_state.rds. Used in: Features.
# Induction is not used: the anaesthesia start precedes the recording in 98.7% of the cases. A rest-only SPARK fit gives the scale and the time constants; the descriptors come from draws of the states of the full-segment fit
# (R/features/state_events.R). Horizon 540 s for the return. G4 is not imputed: a case without a usable segment has no G4. Prints aggregates only.
# ==============================================================================
source("analysis/00_setup.R")
arg <- function(name, default = NULL) { a <- grep(paste0("^--", name, "="), commandArgs(TRUE), value = TRUE); if (length(a)) sub(paste0("^--", name, "="), "", a[1]) else default }
cores <- as.integer(arg("cores", max(1L, min(cfg$cores, 8L)))); pilot <- as.integer(arg("pilot", NA)); H <- 540
qc <- fread(file.path(cfg$paths$data, "vitaldb_events", "prep_qc.csv")); qc <- qc[status == "ok" & event %in% c("incision", "emergence")]
if (!is.na(pilot)) qc <- qc[case %in% pick_patients(qc$case, pilot, seed = cfg$seed)]
log_msg("%d usable segments (incision %d, emergence %d) in %d cases", nrow(qc), sum(qc$event == "incision"), sum(qc$event == "emergence"), uniqueN(qc$case))
one <- function(i, qc, H) { q <- qc[i]; d <- state_event_descriptors(sprintf("data/vitaldb_events/%04d_%s.csv", q$case, q$event), c(q$rest_start, q$rest_end), c(q$pert_start, q$pert_end), H = H, seed = q$case); d[, `:=`(case = q$case, event = q$event)]; d }
t_run <- system.time(res <- map_recordings(seq_len(nrow(qc)), one, cores = cores, qc = qc, H = H))[["elapsed"]]; res <- drop_failed(res, "segment"); seg <- rbindlist(res, fill = TRUE)
log_msg("%d segments in %.0f s; descriptors computed for %d", nrow(seg), t_run, sum(seg$ok)); print(seg[, .(segments = .N, ok = sum(ok), dmax_median = round(median(dmax, na.rm = TRUE), 2), preturn_mean = round(mean(preturn, na.rm = TRUE), 2)), by = event])
pat <- rbindlist(lapply(split(seg, by = "case"), function(d) { x <- state_patient_features(d[event == "incision"], d[event == "emergence"]); x[, recording := sprintf("%04d", d$case[1])][] }))
cat("cases with each G4 column:\n"); print(colSums(!is.na(pat[, !"recording"])))
write_result(list(patient = pat, segments = seg, horizon_s = H, dataset = "vitaldb"), if (is.na(pilot)) "feat_state" else "feat_state_pilot", cfg)
