# ==============================================================================
# 03_fit_spark.R -- SPARK M3 fitted in 10-minute blocks of the feature window (frozen release in vendor/spark; three starts).
#   Rscript analysis/features/03_fit_spark.R                 every eligible recording (resumable: finished recordings are kept in results/patient_level/fit_spark/)
#   Rscript analysis/features/03_fit_spark.R --pilot=20      the cost pilot on 20 patients (writes results/fit_spark_pilot.rds, not the pipeline result)
#   options: --every=2 (every second block; a reduction, record it), --cores=8, --dataset=uvaholter
# Reads: data, cohort, rr_qc. Writes: results/fit_spark.rds (block table: parameters and state summaries, no states) and per-recording files with the binned states. Used in: model fitting; diagnostics (supplement).
# Prints aggregates only. Seeds: SPARK's fit is deterministic given the series; nothing random here.
# ==============================================================================
source("analysis/00_setup.R")
arg <- function(name, default = NULL) { a <- grep(paste0("^--", name, "="), commandArgs(TRUE), value = TRUE); if (length(a)) sub(paste0("^--", name, "="), "", a[1]) else default }
pilot <- as.integer(arg("pilot", NA)); every <- as.integer(arg("every", 1)); cores <- as.integer(arg("cores", max(1L, min(cfg$cores, 8L)))); ds <- arg("dataset", "uvaholter")
hours <- cfg$domains[[cfg$datasets[[ds]]$domain]]$feature_h                          # 24 h for the Holter sets, 2 h for the perioperative window
set <- arg("set", "strict"); elig <- read_result("rr_qc", cfg)$table[dataset == ds & (if (set == "sens") eligible_sens else eligible) == TRUE]      # --set=sens: the sensitivity set, a superset of the strict one (finished recordings are reused)
if (!is.na(pilot)) elig <- elig[recording %in% pick_patients(elig$recording, pilot, seed = cfg$seed)]
elig[, file := file.path(cfg$paths$data, ds, paste0(recording, ".csv"))]; elig[, out := file.path(cfg$paths$results, "patient_level", "fit_spark", ds, paste0(recording, ".rds"))]
log_msg("%s: %d eligible recordings to fit%s | every %d block(s) | %d workers", ds, nrow(elig), if (!is.na(pilot)) " (pilot)" else "", every, cores)
todo <- elig[!file.exists(out)]; log_msg("%d already done, %d to do", nrow(elig) - nrow(todo), nrow(todo))
t_all <- system.time({
  for (chunk in split(seq_len(nrow(todo)), ceiling(seq_len(nrow(todo)) / (cores * 6L)))) {
    r <- tryCatch(map_recordings(chunk, function(i, todo, every, hours) fit_spark_recording(todo$recording[i], todo$file[i], todo$out[i], hours = hours, every = every), cores = cores, todo = todo, every = every, hours = hours), error = function(e) { log_msg("chunk failed (%s); the next chunk goes on, finished recordings are kept", conditionMessage(e)); list() })
    nfail <- if (length(r)) sum(vapply(r, is_err, NA)) else 0L; if (nfail) log_msg("failed recordings in this chunk: %d (%s)", nfail, paste(unique(unlist(r[vapply(r, is_err, NA)])), collapse = " | "))
    log_msg("%d of %d recordings fitted", sum(file.exists(todo$out)), nrow(todo)) }
})[["elapsed"]]
blocks <- rbindlist(lapply(elig$out[file.exists(elig$out)], function(f) readRDS(f)$blocks), fill = TRUE)
cost <- blocks[, .(patients = uniqueN(patient), blocks = .N, valid_blocks = sum(valid), fitted_ok = sum(ok %in% TRUE), valid_share = mean(valid), ok_share_of_valid = sum(ok %in% TRUE) / max(1, sum(valid)),
                   converged_share = mean(conv[ok %in% TRUE] == 0, na.rm = TRUE), fit_s_median = median(fit_s[ok %in% TRUE]), fit_s_p90 = quantile(fit_s[ok %in% TRUE], 0.9), cpu_hours = sum(fit_s) / 3600)]
cost[, wall_s_this_run := t_all]; cost[, cpu_h_per_patient := cpu_hours / patients]; print(t(cost))
n_el <- nrow(read_result("rr_qc", cfg)$table[dataset == ds & eligible == TRUE])
if (is.na(pilot)) write_result(list(blocks = blocks, cost = cost, every = every, dataset = ds), rname("fit_spark", ds, set = set), cfg) else {
  write_result(list(blocks = blocks, cost = cost, every = every, dataset = ds), "fit_spark_pilot", cfg)
  log_msg("pilot: %.3f CPU-hours per patient; extrapolated to %d eligible recordings = %.0f CPU-hours (about %.1f h on %d workers at full efficiency)", cost$cpu_h_per_patient, n_el, cost$cpu_h_per_patient * n_el, cost$cpu_h_per_patient * n_el / cores, cores) }
