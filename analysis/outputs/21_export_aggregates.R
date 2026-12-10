# ==============================================================================
# 21_export_aggregates.R -- Writes every aggregate table of the saved results as CSV (results/aggregate/<result>/<table>.csv), so that the numbers of the paper can be read and checked without R.
#   Rscript analysis/outputs/21_export_aggregates.R
# Reads: every results/*.rds. Writes: results/aggregate/**. Only data frames without a patient-level key and with a modest number of rows are exported (flow, performance, deltas, calibration, permutation nulls, reliability,
# feature associations ...); anything with one row per patient or per block (predictions, block tables, analysis tables) stays in the git-ignored results/*.rds. Aggregates only.
# ==============================================================================
source("analysis/00_setup.R")
files <- list.files(cfg$paths$results, pattern = "\\.rds$", full.names = TRUE); out_dir <- file.path(cfg$paths$results, "aggregate"); dir.create(out_dir, showWarnings = FALSE)
keys <- c("patient", "recording", "holter_id", "case", "record"); n_written <- 0L
walk <- function(x, path, name) {
  if (is.data.frame(x)) {
    if (any(keys %in% names(x)) || nrow(x) > 2000L || !nrow(x)) return(invisible())
    d <- file.path(out_dir, name); dir.create(d, showWarnings = FALSE); fwrite(as.data.table(x), file.path(d, paste0(gsub("[^A-Za-z0-9_.-]+", "_", if (nzchar(path)) path else name), ".csv"))); n_written <<- n_written + 1L
  } else if (is.list(x) && !is.null(names(x))) for (n in setdiff(names(x), c("preds", "table", "blocks", "bins", "segments", "traces", "examples"))) walk(x[[n]], if (nzchar(path)) paste(path, n, sep = "__") else n, name) }
for (f in files) { nm <- sub("\\.rds$", "", basename(f)); if (grepl("^(fit_spark|feat_|analysis_table|cohort|pilot)", nm) || grepl("_pilot$", nm)) next; x <- tryCatch(readRDS(f), error = function(e) NULL); if (!is.null(x)) walk(x, "", nm) }
log_msg("%d aggregate tables written to %s", n_written, out_dir)
