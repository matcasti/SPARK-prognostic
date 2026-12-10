# ==============================================================================
# 14_subgroups_drift.R -- Subgroups, fairness and drift: the paired AUROC difference M1 -> M3 inside subgroups, from the saved predictions.
# Reads: analysis_table, prediction, external. Writes: results/subgroups.rds. Used in: Results and supplement.
# Subgroups: sex, age band (below 65, 65 and older), and in MUSIC NYHA class, LVEF (35% or less vs above) and ischemic etiology. A level with fewer than 10 events (or non-events) is reported as NA.
# Temporal drift by calendar year cannot be examined: neither Holter table carries calendar dates (stated, not imputed). Recalibration is in step 13. Aggregates only.
# ==============================================================================
source("analysis/00_setup.R")
at <- read_result("analysis_table", cfg); pred <- read_result("prediction", cfg); ext_all <- read_result("external", cfg, required = FALSE); ext <- if (is.null(ext_all)) NULL else ext_all$frozen; out <- list()
split_by <- function(tab, pr, vars) rbindlist(lapply(names(vars), function(v) {
  sg <- vars[[v]](tab); if (is.null(sg)) return(NULL)
  r <- subgroup_delta(tab$y, pr$M1, pr$M3, tab$patient, sg, min_events = 10L, n_boot = cfg$models$n_boot, seed = cfg$seed); if (nrow(r)) r[, subgroup := v][] }))
vars_all <- list(sex = function(t) if ("sex_m" %in% names(t)) ifelse(t$sex_m == 1, "male", "female"), age_band = function(t) ifelse(t$age < 65, "<65", ">=65"), nyha = function(t) if ("nyha" %in% names(t)) paste0("NYHA ", t$nyha),
                 lvef_le35 = function(t) if ("lvef" %in% names(t)) ifelse(t$lvef <= 35, "LVEF <=35%", "LVEF >35%"), ischemic = function(t) if ("ischemic" %in% names(t)) ifelse(t$ischemic == 1, "ischemic", "non-ischemic"))
der <- pred$dataset; tab <- at[[der]]$table
if (all(c("M1", "M3") %in% names(pred$primary$preds))) out[[der]] <- split_by(tab, pred$primary$preds, vars_all)
if (!is.null(ext)) { e <- ext$external; te <- at[[e]]$table; if (all(c("M1", "M3") %in% names(ext$evaluation$preds))) out[[e]] <- split_by(te, ext$evaluation$preds, vars_all[c("sex", "age_band")]) }
for (n in names(out)) { cat("\n", n, ":\n", sep = ""); print(out[[n]][, .(subgroup, level, n, events, delta = round(delta, 4), lo = round(lo, 4), hi = round(hi, 4))]) }
write_result(out, "subgroups", cfg)
