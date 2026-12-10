# ==============================================================================
# 05_features_spark.R -- G2 SPARK parameters and G3 latent-state summaries (incl. the clock-free circadian features) per patient.
#   Rscript analysis/features/05_features_spark.R [--dataset=uvaholter|music|vitaldb] [--pilot]
# Reads: fit_spark (fit_spark_<dataset>). Writes: results/feat_spark.rds (feat_spark_<dataset> for the other datasets) (patient table; patients with fewer than cfg$cohort$min_blocks fitted valid blocks have no row) and the reliability inputs (block-level parameters stay in fit_spark).
# SPARK features are never imputed. Prints aggregates only.
# ==============================================================================
source("analysis/00_setup.R")
arg <- function(name, default = NULL) { a <- grep(paste0("^--", name, "="), commandArgs(TRUE), value = TRUE); if (length(a)) sub(paste0("^--", name, "="), "", a[1]) else default }
ds <- arg("dataset", "uvaholter"); set <- arg("set", "strict"); sfx <- if ("--pilot" %in% commandArgs(TRUE)) "_pilot" else ""                    # --pilot: dry run on the cost-pilot recordings (reads fit_spark_pilot, writes feat_spark_pilot)
fs <- read_result(if (nzchar(sfx)) paste0("fit_spark", sfx) else rname("fit_spark", ds, set = set), cfg); pat <- rbindlist(lapply(split(fs$blocks, by = "patient"), spark_patient_features, min_blocks = cfg$cohort$min_blocks, block_min = cfg$windows$block_min), fill = TRUE)
n_in <- uniqueN(fs$blocks$patient); log_msg("%d of %d patients have >= %d fitted valid blocks", nrow(pat), n_in, cfg$cohort$min_blocks)
num <- setdiff(names(pat), "patient"); print(pat[, lapply(.SD, function(x) sprintf("%.3g [%.3g, %.3g]", median(x, na.rm = TRUE), quantile(x, .1, na.rm = TRUE), quantile(x, .9, na.rm = TRUE))), .SDcols = num][, 1:10])
cat("missing values per feature (SPARK features are not imputed):\n"); print(colSums(is.na(pat))[colSums(is.na(pat)) > 0])
write_result(list(patient = pat, dataset = fs$dataset, every = fs$every), if (nzchar(sfx)) paste0("feat_spark", sfx) else rname("feat_spark", ds, set = set), cfg)
