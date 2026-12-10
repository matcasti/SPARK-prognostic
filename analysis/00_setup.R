# ==============================================================================
# 00_setup.R -- sourced first by every analysis script.
# Loads: packages -> config.R (`cfg`) -> R/core -> the SPARK release (vendor/spark) -> the rest of R/.
# Scripts must be run from the project root (the folder that contains config.R).
# ==============================================================================
if (!file.exists("config.R")) stop("Run from the project root (the folder containing config.R).", call. = FALSE)
source("config.R")
suppressPackageStartupMessages({ library(data.table); library(ggplot2); for (pkg in c("biwavelet", "numDeriv", "MASS", "Rcpp", "survival")) library(pkg, character.only = TRUE) })
set.seed(cfg$seed)
source("R/load.R"); load_project_code("core")
load_spark(cfg)                                                       # frozen SPARK release
load_project_code(setdiff(PROJECT_LAYERS, "core"))
ensure_dir(cfg$paths$results); ensure_dir(cfg$paths$figures)
log_msg("Setup done | cores = %d | C++ filter = %s", cfg$cores, has_cpp())
