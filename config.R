# ==============================================================================
# config.R -- every setting of the project in one place (what is analysed and how; the order of the steps is in pipeline.R).
#   1. General   2. SPARK dependency   3. Data and roles   4. Cohort and prediction set-up   5. Features   6. Models and validation   7. Success criteria   8. Workload   9. Figures
# Scripts are run from the project root (the folder that contains this file).
# ==============================================================================
cfg <- list(

  # ---- 1. General -----------------------------------------------------------------------------------
  seed  = 20261110L,
  cores = max(1L, parallel::detectCores() - 1L),

  # ---- 2. SPARK dependency (vendored copy of a frozen release; tools/vendor_spark.R) -------------------
  spark = list(repo = "../SPARK-model", tag = "v1.0.0", dir = "vendor/spark"),

  # ---- 3. Data and roles ------------------------------------------------------------------------
  # Open data only: MIMIC-III/IV and MC-MED were dropped because their credentials cannot be obtained. Facts, caveats and the conditional sets: data-raw/README.md.
  # `access`: open | credentialed (PhysioNet data use agreement). Credentialed data never enter the repository and are read
  # only by the project's own scripts (data-raw/README.md). `role`: derivation | temporal | new_setting | new_domain. `status`: candidate | verified | accessed | dropped.
  # `domain` selects the prediction set-up of section 4. Facts and caveats per dataset: data-raw/README.md.
  paths = list(raw = "data-raw", data = "data", results = "results", figures = "manuscript/figures",
               engine = "vendor/spark/engine/model_engine.R", fast = "vendor/spark/engine/fast_filter.cpp"),
  datasets = list(
    music     = list(label = "MUSIC (chronic heart failure, 24-h Holter)", domain = "holter", role = "derivation",      access = "open", status = "accessed", dir = "data-raw/music", ectopy_limit = 0.07,
                     g0 = c("age", "sex_m", "nyha", "lvef", "log_probnp", "diabetes", "ischemic", "creatinine", "sbp", "beta_blocker", "raas_inhibitor", "loop_diuretic")),
    uvaholter = list(label = "UVA Holter (referred cardiology, 24-h)",    domain = "holter", role = "validation",      access = "open", status = "accessed", dir = "data-raw/uvaholter", g0 = c("age", "sex_m"),
                     note = "CC0 with a guestbook form; Info table read 2026-11-10: 2,566 patients, 2,135 adults, 219 deaths; first recording only"),
    vitaldb   = list(label = "VitalDB (non-cardiac surgery)",             domain = "or",     role = "new_domain",      access = "open", status = "accessed", dir = "data-raw/vitaldb", ectopy_limit = 0.07,
                     g0 = c("age", "sex_m", "bmi", "asa", "emop", "preop_htn", "preop_dm", "preop_hb", "preop_cr", "preop_alb", "thoracic", "ane_duration_h")),
    vitaldb_120 = list(label = "VitalDB with the ECG resampled to 120 Hz (robustness to the MOVER sampling rate)", domain = "or", role = "robustness", access = "open", status = "accessed", dir = "data-raw/vitaldb", ectopy_limit = 0.07,
                     g0 = c("age", "sex_m", "bmi", "asa", "emop", "preop_htn", "preop_dm", "preop_hb", "preop_cr", "preop_alb", "thoracic", "ane_duration_h")),
    # instrument properties, no outcomes
    barcelona = list(label = "Barcelona surgical-ICU waveforms",          domain = "icu",    role = "instrument_only", access = "open", status = "verified", dir = "data-raw/barcelona", ectopy_limit = 0.07),
    vitaldb_arrhythmia = list(label = "VitalDB Arrhythmia annotations",   domain = "or",     role = "beat_qc",         access = "open", status = "verified", dir = "data-raw/vitaldb_arrhythmia"),
    castrr    = list(label = "CAST RR intervals (baseline vs on-drug)",   domain = "holter", role = "responsiveness",  access = "open", status = "verified", dir = "data-raw/castrr"),
    mover     = list(label = "MOVER (UC Irvine, EPIC non-cardiac and cardiac surgery)", domain = "or", role = "new_setting", access = "agreement", status = "accessed", dir = "data-raw/mover", ectopy_limit = 0.07,
                     g0 = c("age", "sex_m", "bmi", "asa", "inpatient", "general", "ane_duration_h", "preop_htn", "preop_dm", "preop_cr", "preop_hb", "preop_alb"),
                     note = "data use agreement accepted by the user; ECG at 120 Hz; outcome death in hospital or ICU admission flag")
  ),
  # Standard form of a prepared recording (tools/data/prepare.R): one CSV per patient, columns time (s from the patient's origin), rri (s)
  io = list(file_pattern = "\\.csv$", time_col = "time", rr_col = "rri", rr_range_s = c(0.25, 2.5), min_beats = 60L),

  # ---- 4. Cohort and prediction set-up ---------------------------------------------------
  # Every prediction is made at a time origin t0 using ONLY data recorded before t0 (feature window), for an outcome after t0. Patients whose outcome is at or before t0 are
  # excluded; the unit of splitting is the patient. Primary row = first eligible landmark of the patient; dynamic rows (daily landmarks, ICU) are secondary.
  cohort = list(
    min_age          = 18,
    rhythm_exclusion = c("atrial fibrillation / flutter", "paced rhythm"),   # SPARK models sinus-driven RR; rule validated on the VitalDB Arrhythmia annotations; effect and a sensitivity analysis are reported
    max_ectopic_frac = 0.05,                                                 # of beats in the feature window
    min_valid_frac   = 0.80,                                                 # share of the feature window with usable RR
    min_blocks       = 3L,                                                   # valid 10-minute blocks needed for an eligible window
    max_rhythm_share = 0.05                                                  # share of the recording in AF / flutter (or in paced rhythm) by the Holter's own rhythm marks above which the recording is excluded
  ),
  windows = list(block_min = 10),     # SPARK is fitted in blocks of this many minutes (the unit of the model)
  domains = list(
    holter = list(t0 = "end of the Holter", feature_h = 24, outcome_primary = "death_3y", horizon_y = 3,
                  outcome_secondary = c("cardiac_death", "sudden_cardiac_death", "pump_failure_death", "death_or_transplant", "time_to_death"),
                  circadian = TRUE, first_recording_per_patient = TRUE),
    or     = list(t0 = "end of anaesthesia (aneend)", feature_h = 2, exclude_last_min = 10, outcome_primary = "death_or_icu_stay",
                  outcome_secondary = c("death_inhosp", "icu_stay_ge_2d", "postop_stay_ge_14d"),
                  perturbations = c("anaesthesia_induction", "incision", "emergence")),                       # timed events for the STATE descriptors (G4)
    icu    = list(feature_h = 6, outcome_primary = NA_character_)                                          # open ICU waveforms have no outcomes: feasibility, quality, reliability only
  ),

  # ---- 5. Feature groups (the dictionary is in README.md) -----------------------------------------------------
  # G0 clinical baseline | G1 conventional HRV | G2 SPARK parameters | G3 SPARK latent-state summaries | G4 STATE descriptors
  features = list(groups = c("G0", "G1", "G2", "G3", "G4"),
                  candidates = c(G0 = 12, G1 = 9, G2 = 12, G3 = 10, G4 = 4),    # candidate parameters per group (G0 about 10-15, 12 used for sample size; MUSIC adds its own Holter HRV variables to G1)
                  beats = list(primary = "ecg_rpeaks", sensitivity = c("abp_pulse", "ppg_pulse")),
                  spark = list(model = "M3", starts = 3L, block = list(min_nn = 200L, grid_s = 5, excursion_sd = 1.5)),   # block: minimum NN intervals, grid of the stored states (s), excursion = |state| above this many stationary SDs
                  state = list(smooth_s = 5, hold_s = 15, delta_q = 0.999)),    # descriptors of the SPARK-model project, scale from a rest-only refit

  # ---- 6. Models and validation -------------------------------------------------------------------------
  models = list(
    nested = list(M0 = "G0", M1 = c("G0", "G1"), M2 = c("G0", "G1", "G2"), M3 = c("G0", "G1", "G2", "G3"), M4 = c("G0", "G1", "G2", "G3", "G4")),
    learner = "penalised_logistic",     # elastic net; gradient boosting is a sensitivity analysis (flexible ceiling)
    cv = list(folds = 5L, repeats = 20L, inner_folds = 5L, grouped_by = "patient"),
    validation = list(derivation = "music", frozen_external = "uvaholter", refitted_external = c("vitaldb", "mover"),
                       frozen = TRUE, recalibration = c("none", "intercept", "intercept_slope"),
                      pooling = "random-effects over validation sets", leave_one_dataset_out = TRUE),
    time_to_event = c("discrete_time", "cox"),
    metrics = c("auroc", "auprc", "brier", "calibration_slope", "calibration_intercept", "oe_ratio", "net_benefit", "alert_burden"),
    n_boot = 2000L, alpha = 0.05
  ),

  # ---- 7. Decision criteria -----------------------------------------------------------------------------
  criteria = list(
    primary = list(comparison = c("M1", "M3"), metric = "auroc", min_delta = 0.02, outcome = "death_3y", dataset = "music"),
    calibration = list(slope = c(0.9, 1.1), intercept_abs_max = 0.1),
    net_benefit_thresholds = "0.5 to 2 times the observed 3-year mortality (of the observed 3-year mortality)",
    alert_sensitivities = c(0.5, 0.8),
    reliability_icc_min = 0.4                                           # features below this are reported as not candidate instruments
  ),

  # ---- 8. Workload (reduce for a quick pass) ------------------------------------------------------------------------
  quick = list(max_patients = 50L),
  controls = list(n_null = 200L, n_positive = 200L, positive_effect = list(feature = "SD_p", log_odds_per_sd = 0.4), strong_log_odds_per_sd = 1.0),   # synthetic null and positive control of the whole pipeline

  # ---- 9. Figures ---------------------------------------------------------------------------------------------------
  figures = list(width_mm = 180, dpi = 300, base_size = 9)
)
cfg$is_placeholder <- function(p) grepl("<[^>]+>", p)
