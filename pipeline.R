# ==============================================================================
# pipeline.R -- the whole workflow, as data:  raw data -> prepared recordings -> features -> models -> validation -> figures and tables -> manuscript.
#
# This file is the single source of truth for the order of the work and for what each step reads and writes. It is read by
#   tools/run_all.R   (runs it: `Rscript tools/run_all.R --list` prints this table)    and    tests/suites/test_workflow.R (declarations must match the scripts).
# config.R says WHAT is analysed and how; this file says in WHICH ORDER and from what to what.
#
# A step is either a prepare step (a command that turns raw files into data/<dataset>/prep_qc.csv) or an analysis step (an R script that reads results/<name>.rds and writes results/<name>.rds).
# A step with `runs` is run once per dataset (and per set: "strict", or "sens" for the sensitivity set); the names listed in `by_run` get the run's suffix:
#   suffix = "" for UVA, "_<dataset>" for the others, plus "_sens" for the sensitivity set (the same rule as rname() in R/core/utils.R).
# `reads` names the results a step needs ("name?" = used when present). A step is up to date when its outputs exist and are newer than the results it reads.
# ==============================================================================
SETS <- c("strict", "sens")
sfx <- function(ds = NULL, set = "strict") paste0(if (!is.null(ds) && ds != "uvaholter") paste0("_", ds) else "", if (set == "sens") "_sens" else "")

#' One run of a step per dataset (and set). `extra` is appended to the script's arguments.
runs_of <- function(datasets, sets = "strict", extra = character(), by_dataset = TRUE) {
  grid <- expand.grid(set = sets, ds = datasets, stringsAsFactors = FALSE)
  lapply(seq_len(nrow(grid)), function(i) { ds <- grid$ds[i]; set <- grid$set[i]
    list(label = paste0(ds, if (set == "sens") " (sens)" else ""), suffix = if (by_dataset) sfx(ds, set) else sfx(NULL, set),
         args = c(if (by_dataset) paste0("--dataset=", ds), if (set == "sens") "--set=sens", extra)) })
}

ALL <- c("music", "uvaholter", "vitaldb", "mover", "castrr", "barcelona")      # datasets whose recordings go through SPARK
HOLTER_VITALDB <- c("music", "uvaholter", "vitaldb", "mover")                   # datasets with outcomes
ROBUST <- "vitaldb_120"                                                            # VitalDB with the ECG at 120 Hz: features and step 22 only
PY <- Sys.getenv("RETICULATE_PYTHON", unset = if (file.exists(".venv/Scripts/python.exe")) ".venv/Scripts/python.exe" else "python3")

prepare <- function(id, title, done, ...) list(id = id, kind = "prepare", title = title, done = done, commands = list(...))
step <- function(id, script, title, reads, writes, runs = NULL, by_run = writes, cores = FALSE, files = character(), used_in = "") {
  list(id = id, kind = "analysis", script = file.path("analysis", script), title = title, reads = reads, writes = writes, runs = runs, by_run = by_run, cores = cores, files = files, used_in = used_in)
}
# every per-dataset result a step may read, as "name_suffix?" (optional): datasets with outcomes, strict and sensitivity sets
per_ds <- function(name) { g <- expand.grid(d = c(HOLTER_VITALDB, ROBUST), s = SETS, stringsAsFactors = FALSE); paste0(name, mapply(sfx, g$d, g$s), "?") }

PIPELINE <- list(
  # ---- 0  prepare: raw files -> data/<dataset>/<recording>.csv (RR intervals) and prep_qc.csv. Resumable; needs the raw data in data-raw/ (tools/data/data_manifest.json) ----
  prepare("P1", "UVA Holter: beat annotations to RR series",        "data/uvaholter/prep_qc.csv",       c(PY, "-I", "tools/data/uva_info.py"), c("Rscript", "tools/data/prepare.R", "uvaholter")),
  prepare("P2", "MUSIC: R-peak detection on the Holter ECG",        "data/music/prep_qc.csv",           c(PY, "-I", "tools/data/prep_music.py", "--workers", "3"), c(PY, "-I", "tools/data/prep_music.py", "--merge")),
  prepare("P3", "VitalDB: R-peak detection on the intraoperative ECG", "data/vitaldb/prep_qc.csv",       c(PY, "-I", "tools/data/prep_vitaldb.py", "--workers", "1"), c(PY, "-I", "tools/data/prep_vitaldb.py", "--merge")),
  prepare("P8", "VitalDB: R-peak detection on the ECG resampled to 120 Hz (robustness)", "data/vitaldb_120/prep_qc.csv", c(PY, "-I", "tools/data/prep_vitaldb.py", "--workers", "1", "--fs", "120"), c(PY, "-I", "tools/data/prep_vitaldb.py", "--merge", "--fs", "120")),
  prepare("P4", "VitalDB: segments around incision and emergence",  "data/vitaldb_events/prep_qc.csv",  c(PY, "-I", "tools/data/prep_vitaldb_events.py", "--workers", "1"), c(PY, "-I", "tools/data/prep_vitaldb_events.py", "--merge")),
  prepare("P5", "CAST RR: baseline and on-drug records",            "data/castrr/prep_qc.csv",          c(PY, "-I", "tools/data/prep_castrr.py", "--workers", "1")),
  prepare("P6", "Barcelona surgical-ICU waveforms: R-peak detection", "data/barcelona/prep_qc.csv",      c(PY, "-I", "tools/data/prep_barcelona.py", "--workers", "1"), c(PY, "-I", "tools/data/prep_barcelona.py", "--merge")),
  # MOVER: each downloaded waveform archive is read once first (`prep_mover.py extract data-raw/mover/<archive>`); this step detects the beats of every surgery with chunks and builds the clinical table
  prepare("P7", "MOVER: R-peak detection on the intraoperative ECG; clinical table", "data/mover/prep_qc.csv", c(PY, "-I", "tools/data/prep_mover.py", "detect", "--workers", "3"), c(PY, "-I", "tools/data/prep_mover_clinical.py")),

  # ---- 1  cohorts, quality, SPARK fits and features ------------------------------------------------------------------------------------------------------------------
  step("01", "datasets/01_build_cohort.R", "Cohorts, time origins and outcomes of every dataset (flow)", reads = character(), writes = "cohort", used_in = "Methods: cohorts; flow diagram"),
  step("02", "datasets/02_rr_quality.R", "Beat quality, rhythm and ectopy: which recordings are eligible", reads = "cohort", writes = "rr_qc", used_in = "Methods: signal quality; flow diagram"),
  step("03", "features/03_fit_spark.R", "SPARK (variant M3) fitted in 10-minute blocks", reads = c("cohort", "rr_qc"), writes = "fit_spark", cores = TRUE, runs = c(runs_of(ALL), runs_of(ROBUST), runs_of(c("music", "uvaholter"), "sens")), used_in = "Methods: model fitting"),
  step("04", "features/04_features_hrv.R", "G1 conventional HRV (heart rate, SDNN, RMSSD, pNN50, LF/HF, DFA alpha1, entropy)", reads = c("cohort", "rr_qc"), writes = "feat_hrv", cores = TRUE, runs = c(runs_of(ALL), runs_of(ROBUST), runs_of(c("music", "uvaholter"), "sens")), used_in = "Comparators"),
  step("05", "features/05_features_spark.R", "G2 SPARK parameters and G3 latent-state summaries", reads = "fit_spark", writes = "feat_spark", runs = c(runs_of(ALL), runs_of(ROBUST), runs_of(c("music", "uvaholter"), "sens")), used_in = "Features"),
  step("06", "features/06_features_state.R", "G4 STATE descriptors around incision and emergence (VitalDB)", reads = c("cohort", "fit_spark_vitaldb"), writes = "feat_state", cores = TRUE, used_in = "Features"),
  step("08", "features/08_assemble.R", "Analysis tables (one row per patient, leakage guards)", reads = c("cohort", "rr_qc", per_ds("feat_hrv"), per_ds("feat_spark"), "feat_state?"), writes = "analysis_table", used_in = "Methods: prediction set-up"),

  # ---- 2  models ---------------------------------------------------------------------------------------------------------------------------------------------------------
  step("09", "models/09_prediction.R", "Derivation in MUSIC: nested models P0-P4, repeated patient-grouped cross-validation", reads = "analysis_table", writes = "prediction", runs = runs_of("music", SETS, by_dataset = FALSE), used_in = "Results: SPARK on top of the clinical baseline"),
  step("10", "models/10_external.R", "Frozen models in UVA; refits in VitalDB; pooling", reads = c("analysis_table", "prediction"), writes = "external", used_in = "Results: transport and pooled estimate"),
  step("11", "models/11_dynamic.R", "Time-to-event models (Cox): C-index and time-dependent AUROC", reads = "analysis_table", writes = "dynamic", used_in = "Results: time-to-event"),
  step("20", "models/20_spark_centred.R", "What SPARK predicts by itself and combined: all feature combinations, permutation nulls, robustness", reads = "analysis_table", writes = "spark_centred", cores = TRUE,
       runs = list(list(label = "music", suffix = "_music", args = c("--dataset=music", "--perms=200", "--repeats=10")), list(label = "music (sens)", suffix = "_music_sens", args = c("--dataset=music", "--set=sens", "--perms=200", "--repeats=10")),
                   list(label = "uvaholter", suffix = "", args = c("--dataset=uvaholter", "--perms=100", "--repeats=10")), list(label = "vitaldb", suffix = "_vitaldb", args = c("--dataset=vitaldb", "--perms=100", "--repeats=10")),
                   list(label = "mover", suffix = "_mover", args = c("--dataset=mover", "--perms=100", "--repeats=10")),
                   list(label = "vitaldb_120", suffix = "_vitaldb_120", args = c("--dataset=vitaldb_120", "--perms=100", "--repeats=10"))), used_in = "Results: SPARK by itself, with HRV, with age and sex"),

  step("22", "models/22_low_dimensional.R", "A two-number summary of SPARK against age and sex, HRV and the clinical battery; overlap of SPARK with HRV; who the cohort rules leave out", reads = c("analysis_table", "rr_qc"), writes = "low_dimensional", cores = TRUE, used_in = "Results: low-dimensional summary, overlap with HRV; supplement"),

  step("23", "models/23_absolute_values.R", "SPARK values in beats per minute (by outcome, thirds, odds of halving) and the reconstructed states of two illustrative patients chosen for contrast", reads = "analysis_table", writes = "absolute_values", used_in = "Results: the numbers in bpm; Figure 2"),

  step("24", "models/24_complications.R", "Other outcomes than death: postoperative complications in VitalDB (acute kidney injury, severe anaemia, liver injury, long intensive-care and hospital stay) and the mode of death in MUSIC", reads = "analysis_table", writes = "complications", cores = TRUE, used_in = "Results: complications and mode of death; supplement"),
  step("25", "models/25_transport_two_numbers.R", "A score of age, sex and the two SPARK numbers fitted in one cohort, frozen and applied to the other of its setting (MUSIC and UVA; VitalDB and MOVER): discrimination and calibration", reads = "analysis_table", writes = "transport_two_numbers", cores = FALSE, used_in = "Results: transport of a SPARK score; supplement"),
  step("26", "models/26_model_adequacy.R", "Model adequacy: whiteness and shape of the standardised innovations of SPARK in a random sample of blocks of each cohort, against the series before any model", reads = "rr_qc", writes = "model_adequacy", cores = TRUE, used_in = "Results: properties of the instrument; supplement"),
  step("27", "models/27_state_response.R", "SPARK outside the stationary regime: the STATE descriptors of the response to the surgical incision against the outcomes of VitalDB", reads = "analysis_table", writes = "state_response", cores = TRUE, used_in = "Results: response to a surgical stimulus; supplement"),
  step("28", "models/28_state_trajectories.R", "The distance of the two latent drives from their resting region after the incision, by outcome, and two example responses", reads = c("analysis_table", "state_response"), writes = "state_trajectories", cores = TRUE, used_in = "Figure 6"),
  step("29", "models/29_sampling_rate.R", "What a 120-Hz electrocardiogram changes: VitalDB at 500 Hz against the same recordings resampled to 120 Hz (patients, agreement of every feature, ladder and two-number results side by side)", reads = c("analysis_table", "spark_centred_vitaldb", "spark_centred_vitaldb_120", "low_dimensional"), writes = "sampling_rate", used_in = "Results: MOVER; supplement"),
  step("30", "models/30_pooled.R", "One estimate over the cohorts beside each cohort: random-effects pooling (REML, Hartung-Knapp-Sidik-Jonkman interval, prediction interval) of the odds ratios and of the paired AUROC differences",
       reads = c("absolute_values", "low_dimensional", "spark_centred_music", "spark_centred", "spark_centred_vitaldb", "spark_centred_mover", "prediction", "external"), writes = "pooled", used_in = "Results; Figures 3, 4e-f and 5; supplement"),

  # ---- 3  validation -----------------------------------------------------------------------------------------------------------------------------------------------------
  step("12", "validation/12_instrument_properties.R", "Reliability and known-groups validity of the SPARK features", reads = c("cohort", "fit_spark", "feat_hrv", "feat_spark"), writes = "instrument", runs = runs_of(ALL), used_in = "Results: instrument properties"),
  step("12b", "validation/12b_responsiveness.R", "Responsiveness to antiarrhythmic drugs (CAST RR, baseline vs on-drug)", reads = c("fit_spark_castrr", "feat_hrv_castrr", "feat_spark_castrr"), writes = "responsiveness", used_in = "Results: instrument properties"),
  step("13", "validation/13_incremental_value.R", "Paired differences, calibration, decision curves, alert burden", reads = c("prediction", "external"), writes = "incremental", used_in = "Results: what each feature group adds"),
  step("14", "validation/14_subgroups_drift.R", "Subgroups, fairness, temporal drift", reads = c("analysis_table", "prediction", "external"), writes = "subgroups", used_in = "Results and supplement"),
  step("15", "validation/15_robustness.R", "Ablations and strata", reads = c("analysis_table", "prediction"), writes = "robustness", used_in = "Supplement"),
  step("16", "validation/16_pipeline_controls.R", "Synthetic null and positive control of the whole pipeline", reads = character(), writes = "controls", used_in = "Supplement: pipeline validity"),
  step("17", "validation/17_feasibility.R", "Runtime, failure rate, eligible share, latency", reads = c("fit_spark", "cohort", "rr_qc"), writes = "feasibility", runs = runs_of(ALL), used_in = "Results: feasibility"),

  # ---- 4  figures, tables and manuscript ---------------------------------------------------------------------------------------------------------------------
  step("18", "outputs/18_figures.R", "All figures", reads = "*", writes = "figure_info", files = "{figures}", used_in = "Figures"),
  step("19", "outputs/19_summary.R", "One-page summary of every result (results/SUMMARY.md)", reads = "*", writes = character(), files = "SUMMARY.md", used_in = "Reading aid"),
  step("21", "outputs/21_export_aggregates.R", "Every aggregate table as CSV (results/aggregate/)", reads = "*", writes = character(), files = "aggregate", used_in = "Tables; data sharing")
)

pipeline_ids <- function() vapply(PIPELINE, `[[`, "", "id")
pipeline_step <- function(id) PIPELINE[[match(id, pipeline_ids())]]
is_prepare <- function(step) identical(step$kind, "prepare")

#' The runs of a step: its `runs`, or one run with no arguments and no suffix.
step_runs <- function(step) if (length(step$runs)) step$runs else list(list(label = "", suffix = "", args = character()))

#' Names of the results a step reads in one run (`which`: "all", "required" or "optional"). Names in `by_run` are not suffixed twice: a read of "fit_spark" in a per-dataset run is "fit_spark<suffix>".
#' `*` stands for every result an earlier step writes.
pipeline_reads <- function(step, run = step_runs(step)[[1]], which = c("all", "required", "optional")) {
  which <- match.arg(which)
  reads <- step$reads
  if (identical(reads, "*")) reads <- paste0(unique(unlist(lapply(PIPELINE[seq_len(match(step$id, pipeline_ids()) - 1L)], function(s) if (is_prepare(s)) NULL else s$writes))), "?")
  optional <- endsWith(reads, "?")
  names <- sub("\\?$", "", reads)
  per_run <- names %in% c("fit_spark", "feat_hrv", "feat_spark") & length(step$runs) > 0
  names[per_run] <- paste0(names[per_run], run$suffix)
  switch(which, all = names, required = names[!optional], optional = names[optional])
}

#' Files one run of a step produces (project-relative paths; `{results}` and `{figures}` in `files` come from config.R).
pipeline_outputs <- function(step, cfg, run = step_runs(step)[[1]]) {
  if (is_prepare(step)) return(step$done)
  writes <- ifelse(step$writes %in% step$by_run, paste0(step$writes, run$suffix), step$writes)
  files <- sub("{results}", cfg$paths$results, step$files, fixed = TRUE)
  c(if (length(writes)) file.path(cfg$paths$results, paste0(writes, ".rds")),
    if (length(files)) { f <- sub("{figures}", cfg$paths$figures, files, fixed = TRUE); ifelse(grepl("/", f, fixed = TRUE), f, file.path(cfg$paths$results, f)) })
}

#' Is each run up to date? One row per run: state is "missing" (an output does not exist), "stale" (a result it reads is newer than its oldest output) or "fresh".
pipeline_status <- function(cfg) {
  rows <- list()
  for (step in PIPELINE) for (run in step_runs(step)) {
    outputs <- pipeline_outputs(step, cfg, run)
    exists <- file.exists(outputs) | dir.exists(outputs)
    if (!all(exists)) { rows[[length(rows) + 1L]] <- data.frame(id = step$id, run = run$label, state = "missing", because = basename(outputs[!exists][1])); next }
    inputs <- if (is_prepare(step)) character() else file.path(cfg$paths$results, paste0(pipeline_reads(step, run), ".rds"))
    inputs <- inputs[file.exists(inputs)]
    oldest <- min(file.mtime(outputs[!dir.exists(outputs)]), Sys.time())
    newer <- inputs[file.mtime(inputs) > oldest]
    rows[[length(rows) + 1L]] <- data.frame(id = step$id, run = run$label, state = if (length(newer)) "stale" else "fresh", because = if (length(newer)) basename(newer[which.max(file.mtime(newer))]) else "")
  }
  do.call(rbind, rows)
}
