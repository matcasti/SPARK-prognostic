# ==============================================================================
# 17_feasibility.R -- Runtime, failure rate, eligible-window share and latency of the SPARK features.
# Reads: fit_spark, cohort, rr_qc. Writes: results/feasibility.rds. Used in: Results: feasibility.
# Per dataset present in fit_spark: cost of a 10-minute block (median, p90) on this machine, share of eligible blocks fitted without failure, per-patient CPU time for the 24-h window, share of patients with an eligible window,
# and the latency from the end of a window to its feature vector (one block = the time of one fit; the whole 24 h = the sum). One thread, this machine (i5-12500H, 16 GB). Aggregates only.
# ==============================================================================
source("analysis/00_setup.R")
arg <- function(name, default = NULL) { a <- grep(paste0("^--", name, "="), commandArgs(TRUE), value = TRUE); if (length(a)) sub(paste0("^--", name, "="), "", a[1]) else default }
ds_arg <- arg("dataset", "uvaholter"); sfx <- if ("--pilot" %in% commandArgs(TRUE)) "_pilot" else ""                    # --pilot: dry run on the cost-pilot recordings
fs <- read_result(if (nzchar(sfx)) paste0("fit_spark", sfx) else rname("fit_spark", ds_arg), cfg); rq <- read_result("rr_qc", cfg)$table; b <- fs$blocks; ds <- fs$dataset
per_pat <- b[, .(blocks = .N, valid = sum(valid), fitted = sum(ok %in% TRUE), cpu_s = sum(fit_s)), by = patient]
flow <- rq[dataset == ds, .(adults = .N, readable = sum(r_readable), eligible = sum(eligible), with_fit = sum(recording %in% per_pat$patient))]
feas <- list(dataset = ds, blocks_total = nrow(b), blocks_valid_share = mean(b$valid), fit_ok_share_of_valid = sum(b$ok %in% TRUE) / sum(b$valid), converged_share = mean(b$conv[b$ok %in% TRUE] == 0, na.rm = TRUE),
             block_fit_s = quantile(b$fit_s[b$ok %in% TRUE], c(0.5, 0.9, 0.99)), patient_cpu_min = quantile(per_pat$cpu_s / 60, c(0.5, 0.9, 0.99)), patients_with_eligible_window_share = flow$eligible / flow$adults,
             latency_one_block_s = unname(quantile(b$fit_s[b$ok %in% TRUE], 0.9)), latency_full_window_s = unname(quantile(per_pat$cpu_s, 0.5)), flow = flow, machine = "i5-12500H, 16 GB, one thread per fit")
str(feas[c("blocks_valid_share", "fit_ok_share_of_valid", "converged_share", "block_fit_s", "patient_cpu_min", "patients_with_eligible_window_share", "latency_one_block_s", "latency_full_window_s")])
write_result(feas, if (nzchar(sfx)) paste0("feasibility", sfx) else rname("feasibility", ds_arg), cfg)
