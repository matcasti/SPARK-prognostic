# ==============================================================================
# R/load.R -- loads the project's functions, layer by layer.
#
#   vendor/spark/  the frozen SPARK release (engine, model specifications, fits, simulator, state summaries): never edited here
#   R/core/        helpers every other file may use: logging, results store, parallel map
#   R/io/          dataset adapters: raw files of each public dataset -> the standard recording form
#   R/signals/     what is computed from RR series: extraction, quality control, leakage-safe windows, conventional HRV
#   R/features/    the feature groups: SPARK parameters and states, STATE descriptors, assembly of the analysis table
#   R/models/      prediction: nested models, patient-grouped cross-validation, metrics, calibration, decision curves
#   R/report/      notation, plots, figures and manuscript text built from the saved results
#
# A layer may use the layers before it, not the ones after it. Files load alphabetically within a layer and run no code at load time beyond defining functions and
# constants. tests/suites/test_workflow.R checks that every file of R/ sits in a layer and that no function is defined twice.
# ==============================================================================
PROJECT_LAYERS <- c("core", "io", "signals", "features", "models", "report")

#' Source the SPARK release (engine and model code); needs R/core first (log_msg).
load_spark <- function(cfg) {
  source(file.path(cfg$spark$dir, "engine", "model_engine.R"))
  for (f in sort(list.files(file.path(cfg$spark$dir, "R", "model"), pattern = "\\.R$", full.names = TRUE))) source(f)
  source(file.path(cfg$spark$dir, "R", "signals", "state_summaries.R"))
  invisible(load_fast_filter(cfg))
}

#' Source the functions of the given layers (default: all) in layer order.
load_project_code <- function(layers = PROJECT_LAYERS, root = "R") {
  for (layer in layers) for (file in sort(list.files(file.path(root, layer), pattern = "\\.R$", full.names = TRUE))) source(file)
  invisible(NULL)
}
