# ==============================================================================
# tools/data/prepare.R -- raw files (data-raw/<dataset>/) -> standard recordings (data/<dataset>/<id>.csv with time, rri) through one adapter per dataset (R/io/, adapter_contract()).
#   Rscript tools/data/prepare.R uvaholter        UVA Holter: adults, first recording per patient; reads each .bea straight from the zip (nothing is extracted)
#   Rscript tools/data/prepare.R                  lists the datasets that have an adapter
# Writes data/<dataset>/<id>.csv, data/<dataset>/prep_qc.csv (one row per recording: counts of beats, ectopy, artefacts, valid share, AF / paced share) and data/<dataset>/clinical.csv
# (patient-level outcome fields). data/ is git-ignored. Only aggregate summaries are printed.
# UVA Holter only (resumable, chunks of 100; about 35 minutes in full, mostly R text parsing); the other datasets are prepared by tools/data/prep_*.py (pipeline.R, steps P2-P7).
# ==============================================================================
source("config.R"); suppressPackageStartupMessages(library(data.table)); source("R/load.R"); load_project_code(c("core", "io"))
args <- commandArgs(trailingOnly = TRUE); adapters <- c("uvaholter")
if (!length(args)) { cat("Adapters:", paste(adapters, collapse = ", "), "\nThe other datasets: tools/data/prep_*.py (pipeline.R, steps P2-P7)\n"); quit(status = 0) }
if (!args[1] %in% adapters) stop("No adapter for '", args[1], "' yet.", call. = FALSE)

prep_uvaholter <- function(cfg) {
  dir_raw <- cfg$datasets$uvaholter$dir; dir_out <- file.path(cfg$paths$data, "uvaholter"); dir.create(dir_out, showWarnings = FALSE, recursive = TRUE)
  zipfile <- file.path(dir_raw, "UVA_Holter_BEA.zip"); info <- fread(file.path(dir_raw, "UVA_Holter_Info.csv"))
  clinical <- uva_clinical(info, cfg$cohort$min_age); fwrite(clinical, file.path(dir_out, "clinical.csv"))
  members <- unzip(zipfile, list = TRUE)$Name; stopifnot(!any(grepl("^/|\\.\\.", members)))
  one <- function(id) {
    member <- members[grepl(paste0("/", id, "\\.bea$"), members, ignore.case = TRUE)]
    if (length(member) != 1L) return(data.table(holter_id = id, status = "no annotation file"))
    lines <- system2("unzip", c("-p", shQuote(zipfile), shQuote(member)), stdout = TRUE)      # streams one member; Info-ZIP is much faster than unz() on a 1.2 GB archive
    r <- bea_to_recording(parse_bea(lines), cfg$io)
    if (nrow(r$recording) < cfg$io$min_beats) return(cbind(data.table(holter_id = id, status = "too few NN intervals"), r$qc))
    fwrite(r$recording, file.path(dir_out, paste0(id, ".csv"))); cbind(data.table(holter_id = id, status = "ok"), r$qc) }
  # Resumable: work in chunks of 100 recordings; a finished chunk leaves data/uvaholter/_qc_part_NNN.csv and is skipped on the next run (a stopped run loses at most one chunk).
  chunks <- split(clinical$holter_id, ceiling(seq_len(nrow(clinical)) / 100)); parts <- list()
  for (k in seq_along(chunks)) { part <- file.path(dir_out, sprintf("_qc_part_%03d.csv", k))
    if (file.exists(part)) { parts[[k]] <- fread(part); next }
    parts[[k]] <- rbindlist(map_recordings(chunks[[k]], one, cores = max(1L, min(cfg$cores, 8L))) |> drop_failed("recording"), fill = TRUE); fwrite(parts[[k]], part); log_msg("chunk %d of %d done", k, length(chunks)) }
  qc <- rbindlist(parts, fill = TRUE); fwrite(qc, file.path(dir_out, "prep_qc.csv")); qc }

qc <- prep_uvaholter(cfg)
cat(sprintf("UVA Holter: %d adult first recordings; status: %s\n", nrow(qc), paste(names(table(qc$status)), table(qc$status), collapse = ", ")))
ok <- qc[status == "ok"]
q <- function(x) sprintf("%.2f [%.2f, %.2f]", median(x, na.rm = TRUE), quantile(x, .1, na.rm = TRUE), quantile(x, .9, na.rm = TRUE))
cat("duration (h):", q(ok$duration_h), "| NN valid share:", q(ok$valid_frac), "| ectopic share:", q(ok$frac_ectopic), "| max gap (s):", q(ok$max_gap_s), "\n")
cat(sprintf("eligible by config (valid share >= %.2f and ectopic share <= %.2f): %d of %d | with AF/AFL share > 0.05: %d | paced share > 0.05: %d | no rhythm marks: %d\n",
            cfg$cohort$min_valid_frac, cfg$cohort$max_ectopic_frac, sum(ok$valid_frac >= cfg$cohort$min_valid_frac & ok$frac_ectopic <= cfg$cohort$max_ectopic_frac, na.rm = TRUE), nrow(ok),
            sum(ok$af_share > 0.05, na.rm = TRUE), sum(ok$paced_share > 0.05, na.rm = TRUE), sum(ok$n_rhythm_marks == 0)))
