# ==============================================================================
# 29_sampling_rate.R -- What does a 120-Hz electrocardiogram (as in MOVER) change? VitalDB at 500 Hz against the same recordings resampled to 120 Hz.
#   Rscript analysis/models/29_sampling_rate.R
# Reads: analysis_table, spark_centred_vitaldb, spark_centred_vitaldb_120, low_dimensional. Writes: results/sampling_rate.rds. Used in: Results (MOVER); supplement (sampling rate).
# (A) Patients: analysis set at each rate and the overlap. (B) Agreement of every HRV and SPARK feature between the two rates in the patients of both sets: Spearman correlation,
#     median of the paired difference and its interquartile range (feature units). (C) The ladder and the two-number models at both rates: AUROC and paired differences side by side.
# Aggregates only.
# ==============================================================================
source("analysis/00_setup.R")
at <- read_result("analysis_table", cfg); a5 <- at$vitaldb; a1 <- at$vitaldb_120
if (is.null(a5) || is.null(a1)) stop("analysis tables of vitaldb and vitaldb_120 are needed", call. = FALSE)
t5 <- as.data.table(a5$table); t1 <- as.data.table(a1$table); g <- a5$groups
feat <- names(g)[g %in% c("G1", "G2", "G3")]; feat <- intersect(feat, intersect(names(t5), names(t1)))
m <- merge(t5[, c("patient", "y", feat), with = FALSE], t1[, c("patient", feat), with = FALSE], by = "patient", suffixes = c("_500", "_120"))
agree <- rbindlist(lapply(feat, function(f) { x <- m[[paste0(f, "_500")]]; z <- m[[paste0(f, "_120")]]; ok <- is.finite(x) & is.finite(z); if (sum(ok) < 10) return(NULL); d <- z[ok] - x[ok]
  data.table(feature = f, group = unname(g[f]), n = sum(ok), spearman = cor(x[ok], z[ok], method = "spearman"), median_500 = median(x[ok]), median_120 = median(z[ok]), diff_median = median(d), diff_q1 = quantile(d, 0.25, names = FALSE), diff_q3 = quantile(d, 0.75, names = FALSE)) }))
sets <- data.table(rate = c("500 Hz", "120 Hz"), patients = c(nrow(t5), nrow(t1)), events = c(sum(t5$y == 1), sum(t1$y == 1)), both = nrow(m))
s5 <- read_result("spark_centred_vitaldb", cfg); s1 <- read_result("spark_centred_vitaldb_120", cfg)
side <- function(x5, x1, keys) { a <- as.data.table(x5); b <- as.data.table(x1); merge(a, b, by = keys, suffixes = c("_500", "_120")) }
ladder <- side(s5$ladder[, c("label", "auroc", "lo", "hi")], s1$ladder[, c("label", "auroc", "lo", "hi")], "label")
ladder_deltas <- side(as.data.table(s5$ladder_deltas)[, .(base_label, larger_label, delta, lo, hi)], as.data.table(s1$ladder_deltas)[, .(base_label, larger_label, delta, lo, hi)], c("base_label", "larger_label"))
ld <- read_result("low_dimensional", cfg); lowdim <- if (!is.null(ld$vitaldb) && !is.null(ld$vitaldb_120)) side(ld$vitaldb$deltas, ld$vitaldb_120$deltas, c("base", "larger")) else NULL
lrt <- if (!is.null(ld$vitaldb) && !is.null(ld$vitaldb_120)) side(ld$vitaldb$lrt[, .(adjusted_for, lr_chisq, p, lr_chisq_ranked, p_ranked)], ld$vitaldb_120$lrt[, .(adjusted_for, lr_chisq, p, lr_chisq_ranked, p_ranked)], "adjusted_for") else NULL
print(sets); print(agree[, .(feature, group, n, spearman = round(spearman, 3), diff_median = signif(diff_median, 2))])
print(ladder_deltas[, .(base_label, larger_label, d500 = round(delta_500, 3), d120 = round(delta_120, 3))])
cat(sprintf("Spearman over %d features: median %.3f, range %.3f to %.3f; largest absolute difference in a paired ladder delta %.3f\n", nrow(agree), median(agree$spearman), min(agree$spearman), max(agree$spearman), max(abs(ladder_deltas$delta_500 - ladder_deltas$delta_120))))
write_result(list(sets = sets, agreement = agree, ladder = ladder, ladder_deltas = ladder_deltas, lowdim = lowdim, lrt = lrt), "sampling_rate", cfg)
log_msg("written results/sampling_rate.rds")
