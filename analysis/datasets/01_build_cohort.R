# ==============================================================================
# 01_build_cohort.R -- Cohorts, time origins and outcomes per dataset (flow); the first eligible recording per patient.
# Reads: data (the clinical tables in data-raw/). Writes: results/cohort.rds. Used in: Methods: cohorts; flow diagram (Figure 1).
# Datasets with an adapter (R/io/): UVA Holter and MUSIC (adults, first recording, death within 3 years), VitalDB and MOVER (adults, first surgery with a usable ECG, the perioperative composite).
# Prints counts only. The counts expected from the first accesses (UVA, MUSIC) are checked: a difference is recorded before the analysis goes on.
# ==============================================================================
source("analysis/00_setup.R")
horizon <- cfg$domains$holter$horizon_y; flows <- list(); cohorts <- list()

uva_file <- file.path(cfg$datasets$uvaholter$dir, "UVA_Holter_Info.csv")
if (file.exists(uva_file)) {
  info <- fread(uva_file); coh <- cohort_uvaholter(uva_clinical(info, cfg$cohort$min_age), horizon)
  flows$uvaholter <- data.table(dataset = "uvaholter", step = c("recordings in the Info table", "patients", "adults (first recording each)", "with survival data", "3-year outcome evaluable", "  of which died within 3 years"),
                                n = c(nrow(info), uniqueN(info[["Patient ID"]]), nrow(coh), sum(coh$outcome_status != "no survival data"), sum(!is.na(coh$death_3y)), sum(coh$death_3y == 1, na.rm = TRUE)))
  got <- c(nrow(coh), sum(!is.na(coh$death_3y)), sum(coh$death_3y == 1, na.rm = TRUE)); if (any(c(2135L, 1692L, 131L) != got)) log_msg("WARNING: UVA counts differ from the first access (2,135/1,692/131; got %s): record it.", paste(got, collapse = "/")) else log_msg("UVA counts agree with the first access")
  cohorts$uvaholter <- coh }

music_file <- file.path(cfg$datasets$music$dir, "subject-info.csv")
if (file.exists(music_file)) {
  info <- fread(music_file, sep = ";", dec = ",", encoding = "Latin-1"); cl <- music_clinical(info); coh <- cohort_music(cl, horizon, cfg$cohort$min_age)
  flows$music <- data.table(dataset = "music", step = c("patients in the table", "adults with a Holter", "with survival data", "3-year outcome evaluable", "  of which died within 3 years"),
                            n = c(nrow(info), nrow(coh), sum(coh$outcome_status != "no survival data"), sum(!is.na(coh$death_3y)), sum(coh$death_3y == 1, na.rm = TRUE)))
  got <- c(nrow(coh), sum(!is.na(coh$death_3y)), sum(coh$death_3y == 1, na.rm = TRUE)); if (any(c(935L, 906L, 208L) != got)) log_msg("WARNING: MUSIC counts differ from the first access (935/906/208; got %s).", paste(got, collapse = "/")) else log_msg("MUSIC counts agree with the first access")
  cohorts$music <- merge(coh, cl[, .(recording, clock_start_h, sex_m, nyha, lvef, log_probnp, diabetes, ischemic, creatinine, sbp, beta_blocker, raas_inhibitor, loop_diuretic)], by = "recording", all.x = TRUE) }

vdb_file <- file.path(cfg$datasets$vitaldb$dir, "cases.csv")
if (file.exists(vdb_file)) {
  cases <- fread(vdb_file, encoding = "UTF-8"); cl <- vitaldb_clinical(cases); coh <- cohort_vitaldb(cl, cfg$cohort$min_age)
  flows$vitaldb <- data.table(dataset = "vitaldb", step = c("cases", "adults", "outcome available", "composite death or ICU stay", "  of which death in hospital"),
                              n = c(nrow(cases), nrow(coh), sum(!is.na(coh$death_3y)), sum(coh$death_3y == 1, na.rm = TRUE), sum(coh$died == 1, na.rm = TRUE)))
  got <- c(nrow(coh), sum(coh$death_3y == 1, na.rm = TRUE)); if (any(c(6331L, 1196L) != got)) log_msg("WARNING: VitalDB counts differ from the first access (6,331 adults / 1,196 composite among adults; got %s).", paste(got, collapse = "/")) else log_msg("VitalDB counts agree with the first access")
  cohorts$vitaldb <- merge(coh, cl[, c("recording", setdiff(cfg$datasets$vitaldb$g0, c("age"))), with = FALSE], by = "recording", all.x = TRUE)
  # the same patients with their ECG resampled to 120 Hz (tools/data/prep_vitaldb.py --fs 120): a robustness copy, never pooled with VitalDB
  if (file.exists(file.path(cfg$paths$data, "vitaldb_120", "prep_qc.csv"))) cohorts$vitaldb_120 <- copy(cohorts$vitaldb)[, dataset := "vitaldb_120"] }

mov_file <- file.path(cfg$paths$data, "mover", "clinical.csv"); mov_qc <- file.path(cfg$paths$data, "mover", "prep_qc.csv")
if (file.exists(mov_file) && file.exists(mov_qc)) {   # MOVER: clinical table from tools/data/prep_mover_clinical.py; one surgery per patient among those with a prepared ECG
  cl <- fread(mov_file, colClasses = list(character = c("LOG_ID", "PAT_ID"))); q <- fread(mov_qc, colClasses = list(character = "record")); coh <- cohort_mover(cl, q, cfg$cohort$min_age)
  flows$mover <- data.table(dataset = "mover", step = c("surgeries in the EPIC table", "patients", "surgeries with a prepared ECG (any patient)", "adults, first such surgery per patient", "outcome available", "composite death or ICU", "  of which death in hospital"),
                            n = c(nrow(cl), uniqueN(cl$PAT_ID), sum(cl$LOG_ID %in% q[status == "ok", record]), nrow(coh), sum(!is.na(coh$death_3y)), sum(coh$death_3y == 1, na.rm = TRUE), sum(coh$died == 1, na.rm = TRUE)))
  cohorts$mover <- coh }

bcn_file <- file.path(cfg$paths$data, "barcelona", "prep_qc.csv")
if (file.exists(bcn_file)) {   # ICU feasibility set: no outcomes, no clinical table; every prepared recording is a row so that the quality rules and the SPARK steps apply
  q <- fread(bcn_file, colClasses = list(character = "record")); coh <- data.table(dataset = "barcelona", patient = as.character(q$record), recording = as.character(q$record), age = NA_real_, sex = NA_character_, died = NA_real_, follow_days = NA_real_, af_flag = FALSE, paced_flag = FALSE,
                                           outcome_status = "no outcome (feasibility only)", death_3y = NA_real_)
  flows$barcelona <- data.table(dataset = "barcelona", step = c("recordings of the sample", "with an ECG track and enough signal"), n = c(nrow(q), sum(q$status %in% c("ok", "too few NN intervals"))))
  cohorts$barcelona <- coh }

cast_file <- file.path(cfg$paths$data, "castrr", "prep_qc.csv")
if (file.exists(cast_file)) {   # CAST RR: baseline and on-drug records of the same patients, no outcomes (responsiveness only)
  q <- fread(cast_file, colClasses = list(character = c("record", "pair")))
  both <- names(which(table(q[status %in% c("ok", "too few NN intervals"), pair]) == 2L)); n_all <- length(both)
  keep_pairs <- with_seed(cfg$seed, sort(sample(both, min(300L, n_all))))      # a seeded random sample of 300 patients with both records usable (cost)
  q_all <- q; q <- q[pair %in% keep_pairs]; coh <- data.table(dataset = "castrr", patient = q$record, recording = q$record, age = NA_real_, sex = q$sex, died = NA_real_, follow_days = NA_real_, af_flag = FALSE, paced_flag = FALSE,
                                                                                           outcome_status = "no outcome (responsiveness only)", death_3y = NA_real_)
  flows$castrr <- data.table(dataset = "castrr", step = c("records in the download", "patients with both records usable", "patients in the random sample", "records of the sample"), n = c(nrow(q_all), n_all, length(keep_pairs), nrow(q)))
  cohorts$castrr <- coh }

flow <- rbindlist(flows); print(flow); coh_all <- rbindlist(cohorts, fill = TRUE); print(coh_all[, .N, by = .(dataset, outcome_status)])
write_result(list(cohort = coh_all, flow = flow, flows = flows), "cohort", cfg)
