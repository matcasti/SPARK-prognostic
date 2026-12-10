# ==============================================================================
# 19_summary.R -- One-page summary of every result that exists (results/SUMMARY.md), generated from results/ with the sentence generators of the manuscript; aggregates only, nothing typed by hand.
# Run after any step; safe to run at any time (missing results are listed as pending). Not part of the 18-step pipeline of pipeline.R.
# ==============================================================================
source("analysis/00_setup.R"); source("R/report/text.R")
res <- function(n) read_result(n, cfg, required = FALSE)
coh <- res("cohort"); rq <- res("rr_qc"); fs <- res("fit_spark"); feas <- res("feasibility"); inst <- res("instrument"); pred <- res("prediction"); ext <- res("external"); dyn <- res("dynamic"); ctr <- res("controls")
rsp <- res("responsiveness"); sens <- res("prediction_sens"); inc <- res("incremental"); sub <- res("subgroups"); rob <- res("robustness")
tab <- function(d) if (is.null(d)) "[pending]" else paste(capture.output(print(d)), collapse = "\n")
done <- function(n) if (file.exists(file.path(cfg$paths$results, paste0(n, ".rds")))) "done" else "pending"
out <- c(sprintf("# Results summary (generated %s)", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
  "## Pipeline status", paste0("- ", c("rr_qc", "fit_spark", "fit_spark_music", "feat_spark_music", "analysis_table", "prediction", "prediction_sens", "external", "dynamic", "incremental", "subgroups", "robustness", "instrument", "instrument_music", "responsiveness", "feasibility", "figure_info"), ": ", vapply(c("rr_qc", "fit_spark", "fit_spark_music", "feat_spark_music", "analysis_table", "prediction", "prediction_sens", "external", "dynamic", "incremental", "subgroups", "robustness", "instrument", "instrument_music", "responsiveness", "feasibility", "figure_info"), done, "")), "",
  "## Cohorts", paste("UVA:", txt_cohort_uva(coh, rq)), "", paste("MUSIC:", txt_cohort_music(coh, rq)), "",
  "## Primary analysis", txt_h1(pred), "", txt_h2(pred), "",
  "## Sensitivity set (block-level validity, more patients)", if (is.null(sens)) "[pending]" else txt_h1(sens), "",
  "## External validation", txt_external(ext), "",
  "## Pooled over the cohorts (step 30: REML, Hartung-Knapp-Sidik-Jonkman interval)", if (is.null(pl <- res("pooled"))) "[pending]" else tab(rbind(pl$odds_ratios$pooled[scale == "per halving" & adjusted != "none", .(what = paste("OR halving", drive, "|", adjusted), k, estimate = signif(estimate, 3), lo = signif(lo, 3), hi = signif(hi, 3), I2 = round(I2, 2))],
    pl$two_numbers$pooled[, .(what = paste(base, "->", larger), k, estimate = signif(estimate, 3), lo = signif(lo, 3), hi = signif(hi, 3), I2 = round(I2, 2))],
    pl$final$four$pooled[, .(what = "P1 -> P3, all cohorts", k, estimate = signif(estimate, 3), lo = signif(lo, 3), hi = signif(hi, 3), I2 = round(I2, 2))])), "",
  "## Time-to-event", txt_dynamic(dyn, "music"), "", txt_dynamic(dyn, "uvaholter"), "",
  "## Instrument properties", txt_reliability(inst), "", txt_feasibility(feas), "",
  "## Responsiveness (CAST RR, convergence of SD_p with RMSSD)", if (is.null(rsp)) "[pending]" else tab(rsp$convergence), "",
  "## Pipeline controls", if (is.null(ctr)) "[pending]" else tab(ctr$checks[, .(control, check = substr(check, 1, 70), value = signif(value, 3), pass)]), "")
dir.create("results", showWarnings = FALSE); writeLines(out, "results/SUMMARY.md"); cat(out, sep = "\n")
