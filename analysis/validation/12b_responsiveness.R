# ==============================================================================
# 12b_responsiveness.R -- Responsiveness of the SPARK features (CAST RR): paired baseline (record a, no drug) against on-drug (record b) in the same patient, by drug and pooled. No outcome is used.
# Reads: rr_qc, feat_spark_castrr, feat_hrv_castrr. Writes: results/responsiveness.rds. Used in: Results: validity and responsiveness (supplement).
# Per feature: the number of pairs, the mean change, the standardised change dz = mean(diff) / sd(diff) with a patient bootstrap interval, and the Wilcoxon signed-rank p value. Reading: convergent
# responsiveness, i.e. the change of log SD_p has the same sign as the change of log RMSSD within each drug group (both are vagal-leaning measures); a different sign is reported as a failure of convergence. The drug effects
# themselves are not a hypothesis of this paper. Aggregates only.
# ==============================================================================
source("analysis/00_setup.R")
rq <- read_result("rr_qc", cfg)$table[dataset == "castrr"]; sp <- read_result("feat_spark_castrr", cfg)$patient; hv <- read_result("feat_hrv_castrr", cfg)$patient
if (!nrow(rq) || !nrow(sp) || !nrow(hv)) stop("Needs the CAST RR quality table and the SPARK and HRV patient tables (--dataset=castrr in steps 03-05).", call. = FALSE)
info <- rq[, .(patient = recording, pair, drug, period)]; feat <- merge(merge(info, sp, by = "patient"), hv[, .(patient, rmssd_ms_med, sdnn_ms_med, mean_hr_med, pnn50_med, lf_hf_med)], by = "patient")
feat[, `:=`(log_rmssd = log(rmssd_ms_med), log_sdnn = log(sdnn_ms_med), hr = mean_hr_med)]
vars <- c("log_sd_p_med", "log_sd_s_med", "log_tau_p_med", "log_jitter_med", "log_rmssd", "log_sdnn", "hr")
wide <- dcast(feat, pair + drug ~ period, value.var = vars); pairs <- wide[complete.cases(wide[, grep("_baseline$|_on_drug$", names(wide)), with = FALSE])]
cat(sprintf("complete pairs: %d (by drug: %s)\n", nrow(pairs), paste(names(table(pairs$drug)), table(pairs$drug), collapse = ", ")))
stat <- function(d) { d <- d[is.finite(d)]; n <- length(d); if (n < 10) return(data.table(n = n, mean_change = NA_real_, dz = NA_real_, lo = NA_real_, hi = NA_real_, p_wilcoxon = NA_real_))
  b <- with_seed(1L, vapply(seq_len(2000L), function(i) { x <- sample(d, replace = TRUE); mean(x) / sd(x) }, numeric(1)))
  data.table(n = n, mean_change = mean(d), dz = mean(d) / sd(d), lo = unname(quantile(b, 0.025)), hi = unname(quantile(b, 0.975)), p_wilcoxon = suppressWarnings(wilcox.test(d)$p.value)) }
res <- rbindlist(lapply(c(list(all = pairs), split(pairs, by = "drug")), function(p) rbindlist(lapply(vars, function(v) cbind(feature = v, stat(p[[paste0(v, "_on_drug")]] - p[[paste0(v, "_baseline")]]))))), use.names = TRUE, idcol = "group")
conv <- dcast(res[feature %in% c("log_sd_p_med", "log_rmssd")], group ~ feature, value.var = "dz")[, same_sign := sign(log_sd_p_med) == sign(log_rmssd)][]
cat("\nStandardised paired change (on drug minus baseline):\n"); print(res[, .(group, feature, n, dz = round(dz, 2), lo = round(lo, 2), hi = round(hi, 2), p = signif(p_wilcoxon, 2))]); cat("\nConvergence of SD_p with RMSSD (same sign of the change):\n"); print(conv)
write_result(list(responsiveness = res, convergence = conv, n_pairs = nrow(pairs)), "responsiveness", cfg)
