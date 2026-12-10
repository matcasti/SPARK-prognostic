# ==============================================================================
# 04_features_hrv.R -- G1 conventional HRV (mean HR, SDNN, RMSSD, pNN50, LF, HF, LF/HF, DFA alpha1, sample entropy) per valid 10-minute block, then per patient.
#   Rscript analysis/features/04_features_hrv.R [--dataset=uvaholter] [--cores=4] [--pilot=20]
# Reads: data, cohort, rr_qc. Writes: results/feat_hrv.rds (UVA; other datasets feat_hrv_<dataset>) with the block table and the patient table (median and SD across valid blocks, window SDNN). Used in: Comparators.
# Same NN intervals, same blocks, same eligibility as SPARK (step 03). Resumable: each recording is saved in results/patient_level/hrv/<dataset>/ when finished, in chunks, a failed chunk does not stop the run. Aggregates only.
# ==============================================================================
source("analysis/00_setup.R")
arg <- function(name, default = NULL) { a <- grep(paste0("^--", name, "="), commandArgs(TRUE), value = TRUE); if (length(a)) sub(paste0("^--", name, "="), "", a[1]) else default }
cores <- as.integer(arg("cores", max(1L, min(cfg$cores, 8L)))); ds <- arg("dataset", "uvaholter"); pilot <- as.integer(arg("pilot", NA)); hours <- cfg$domains[[cfg$datasets[[ds]]$domain]]$feature_h
set <- arg("set", "strict"); elig <- read_result("rr_qc", cfg)$table[dataset == ds & (if (set == "sens") eligible_sens else eligible) == TRUE]; if (!is.na(pilot)) elig <- elig[recording %in% pick_patients(elig$recording, pilot, seed = cfg$seed)]      # --set=sens: the sensitivity set, a superset of the strict one (finished recordings are reused)
elig[, file := file.path(cfg$paths$data, ds, paste0(recording, ".csv"))]; elig[, out := file.path(cfg$paths$results, "patient_level", "hrv", ds, paste0(recording, ".rds"))]
todo <- elig[!file.exists(out)]; log_msg("%s: %d eligible recordings, %d already done, %d to do | %d workers", ds, nrow(elig), nrow(elig) - nrow(todo), nrow(todo), cores)
one <- function(i, todo, hours) { b <- hrv_recording(todo$recording[i], todo$file[i], hours = hours); dir.create(dirname(todo$out[i]), showWarnings = FALSE, recursive = TRUE); tmp <- paste0(todo$out[i], ".tmp"); saveRDS(b, tmp); file.rename(tmp, todo$out[i]); nrow(b) }      # atomic: a crash never leaves a truncated file
t_run <- system.time(for (chunk in split(seq_len(nrow(todo)), ceiling(seq_len(nrow(todo)) / (cores * 8L)))) {
  r <- tryCatch(map_recordings(chunk, one, cores = cores, todo = todo, hours = hours), error = function(e) { log_msg("chunk failed (%s); finished recordings are kept", conditionMessage(e)); list() })
  nfail <- if (length(r)) sum(vapply(r, is_err, NA)) else 0L; if (nfail) log_msg("failed recordings in this chunk: %d", nfail)
  log_msg("%d of %d recordings done", sum(file.exists(todo$out)), nrow(todo)) })[["elapsed"]]
blocks <- rbindlist(lapply(elig$out[file.exists(elig$out)], readRDS), fill = TRUE)
meas <- c("mean_hr", "sdnn_ms", "rmssd_ms", "pnn50", "lf_ms2", "hf_ms2", "lf_hf", "dfa_alpha1", "sampen")
pat <- blocks[, c(list(n_blocks = .N, sdnn_window_ms = sdnn_window_ms[1]), unlist(lapply(.SD, function(x) list(med = median(x, na.rm = TRUE), sd = sd(x, na.rm = TRUE))), recursive = FALSE)), by = patient, .SDcols = meas]
setnames(pat, gsub(".", "_", names(pat), fixed = TRUE)); log_msg("G1 for %d recordings, %d blocks (%.0f s this run)", uniqueN(blocks$patient), nrow(blocks), t_run)
print(blocks[, lapply(.SD, function(x) sprintf("%.3g [%.3g, %.3g]", median(x, na.rm = TRUE), quantile(x, .1, na.rm = TRUE), quantile(x, .9, na.rm = TRUE))), .SDcols = meas])
write_result(list(blocks = blocks, patient = pat, dataset = ds), if (is.na(pilot)) rname("feat_hrv", ds, set = set) else "feat_hrv_pilot", cfg)
