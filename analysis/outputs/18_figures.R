# ==============================================================================
# 18_figures.R -- All figures. Draws every figure whose inputs exist in results/ (the others are listed as pending); numbers come from the results only.
# Reads: * . Writes: results/figure_info.rds and manuscript/figures/*.pdf|png. Used in: All figures.
# ==============================================================================
source("analysis/00_setup.R"); library(patchwork); source("R/report/figures_main.R")
res <- function(n) read_result(n, cfg, required = FALSE)
perf_sets <- function() { p <- res("prediction"); e <- res("external"); s <- list(); if (!is.null(p)) s[[toupper(p$dataset)]] <- p$primary$performance[, .(model, auroc)]
  if (!is.null(e$frozen)) s[["UVA (frozen)"]] <- e$frozen$evaluation$performance[, .(model, auroc)]
  for (ds in names(e$refit)) s[[paste0(c(vitaldb = "VitalDB", mover = "MOVER")[[ds]], " (refitted)")]] <- e$refit[[ds]]$performance[, .(model, auroc)]; s }
sc3 <- function() Filter(Negate(is.null), list(MUSIC = res("spark_centred_music"), UVA = res("spark_centred"), VitalDB = res("spark_centred_vitaldb"), MOVER = res("spark_centred_mover")))
# main text: six figures (R/report/figures_main.R); everything else is a supplementary figure (names figS_*), in the order of the supplement
plan <- list(
  list(name = "fig1_instrument",     need = "instrument",           height = 100, make = function() fig_main_instrument(res("instrument"), res("fit_spark"), res("fit_spark")$blocks, res("analysis_table")$uvaholter$table)),
  list(name = "fig2_map",            need = "analysis_table",       height = 120, make = function() { a <- res("analysis_table"); fig_main_map(list(music = a$music$table, uvaholter = a$uvaholter$table, vitaldb = a$vitaldb$table, mover = a$mover$table), cfg, av = res("absolute_values")) }),
  list(name = "fig3_consistency",    need = "absolute_values",       height = 128, make = function() fig_main_consistency(res("absolute_values"), res("transport_two_numbers"), res("pooled"))),
  list(name = "fig4_ladder",         need = "spark_centred_vitaldb", height = 150, make = function() fig_main_ladder(sc3(), res("pooled"))),
  list(name = "fig5_increment",      need = "spark_centred_vitaldb", height = 90, make = function() fig_main_increment(sc3(), res("prediction"), res("external"), res("pooled"))),
  list(name = "figS10_features",     need = "spark_centred_vitaldb", height = 105, make = function() fig_main_features(sc3())),
  list(name = "fig6_state_response", need = "state_trajectories", height = 125, make = function() fig_state_response(res("state_response"), res("state_trajectories"))),
  list(name = "figS01_controls",     need = "controls",    height = 70,  make = function() fig_controls(res("controls"))),
  list(name = "figS03_ladder_music", need = "spark_centred_music", height = 150, make = function() fig_ladder(res("spark_centred_music"))),
  list(name = "figS02_map_tertiles", need = "analysis_table", height = 100, make = function() fig_map(res("analysis_table")$music$table, cfg)),
  list(name = "figS06_nested",       need = "prediction",  height = 65,  make = function() fig_discrimination(perf_sets())),
  list(name = "figS07_calibration",  need = "incremental", height = 80,  make = function() { i <- res("incremental"); fig_calibration(i$derivation$calibration_curves, i$derivation$primary$net_benefit) }),
  list(name = "figS04_screen",       need = "spark_centred_music", height = 110, make = function() fig_screen(res("spark_centred_music"))),
  list(name = "figS05_features_music", need = "spark_centred_music", height = 160, make = function() fig_features(res("spark_centred_music"))),
  list(name = "figS08_survival",     need = "dynamic",     height = 70,  make = function() { d <- res("dynamic"); fig_survival(lapply(d, function(x) x$performance)) }),
  list(name = "figS09_state",        need = "feat_state", height = 70, make = function() fig_state(res("feat_state")$segments)))
if (!is.null(res("analysis_table"))) { a <- res("analysis_table"); cellsum <- function(t) { d <- as.data.table(t)[is.finite(log_sd_p_med) & is.finite(log_sd_s_med)]; tt <- function(v) cut(v, c(-Inf, quantile(v, c(1 / 3, 2 / 3)), Inf), labels = c("low", "mid", "high")); d[, `:=`(tx = tt(log_sd_p_med), ty = tt(log_sd_s_med))]
    list(low = d[tx == "low" & ty == "low", .(n = .N, mort = mean(y))], high = d[tx == "high" & ty == "high", .(n = .N, mort = mean(y))]) }
  ms <- lapply(list(music = a$music$table, uvaholter = a$uvaholter$table, vitaldb = a$vitaldb$table, mover = a$mover$table), function(t) { m <- .map_data(t, cfg); c(list(auc = m$auc, n = m$n, events = m$events, cor_xy = m$cor_xy), cellsum(t)) }); write_result(ms, "map_summary", cfg) }      # the two-number AUROC quoted in the text
info <- rbindlist(lapply(plan, function(f) { have <- !is.null(res(f$need))
  if (have) { ok <- tryCatch({ save_figure(f$make(), f$name, cfg, f$height); TRUE }, error = function(e) { log_msg("could not draw %s: %s", f$name, conditionMessage(e)); FALSE }); if (ok) log_msg("drawn %s", f$name); have <- ok }
  else log_msg("pending %s (needs results/%s.rds)", f$name, f$need)
  data.table(figure = f$name, drawn = have, needs = f$need) }))
write_result(info, "figure_info", cfg)
