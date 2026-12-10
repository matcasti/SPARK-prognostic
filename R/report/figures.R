# ==============================================================================
# R/report/figures.R -- the figures of the paper as functions of the saved results (each returns a ggplot; analysis/outputs/18_figures.R draws the ones whose inputs exist and saves them).
#   fig_controls()      Fig 9  pipeline controls: distribution of the paired AUROC gain under the null and the positive effects
#   save_figure()       PDF (vector) and PNG at the width of config.R
# Every number shown comes from `results/`; nothing is typed here. Colours and theme: R/report/style.R.
# ==============================================================================
fig_controls <- function(controls) {
  d <- rbindlist(list(data.table(arm = "null (no effect)", gain = controls$null$d_spark), data.table(arm = sprintf("effect %.1f per SD", controls$config$effect), gain = controls$positive$d_spark),
                      data.table(arm = sprintf("effect %.1f per SD", controls$config$effect_strong), gain = controls$strong$d_spark)))
  d[, arm := factor(arm, levels = unique(arm))]
  ggplot(d, aes(gain, arm)) + geom_vline(xintercept = c(0, 0.02), linetype = c(1, 2), colour = "grey40") + geom_boxplot(width = 0.5, outlier.size = 0.6, fill = "#E69F00", alpha = 0.6) +
    labs(x = "Paired AUROC gain of the SPARK parameters (P1 to P2)", y = NULL, title = "Pipeline controls on synthetic cohorts", subtitle = "dashed line: a gain of 0.02, for reference") + theme_icu() }

save_figure <- function(p, name, cfg, height_mm = 90) {
  dir <- ensure_dir(cfg$paths$figures); w <- cfg$figures$width_mm / 25.4; h <- height_mm / 25.4
  ggsave(file.path(dir, paste0(name, ".pdf")), p, width = w, height = h); ggsave(file.path(dir, paste0(name, ".png")), p, width = w, height = h, dpi = cfg$figures$dpi)
  invisible(file.path(dir, paste0(name, c(".pdf", ".png")))) }

# ---- Figures 4-8 (added when the primary results exist) ------------------------------------------------------------------------------
#   fig_discrimination()  Fig 5  AUROC of the nested prediction models P0-P4 in the derivation set (and the frozen/refitted sets), with the paired differences between consecutive models
#   fig_calibration()     Fig 6  calibration curves of P1 and P3 and the net benefit of P3 against P1
#   fig_survival()        Fig 7  C-index and time-dependent AUROC of the Cox models
#   fig_state()           Fig 8  STATE descriptors in VitalDB (incision and emergence)
fig_discrimination <- function(sets) {
  # sets: named list of data.tables with columns model, auroc, lo, hi (lo/hi may be NA) for each dataset
  d <- rbindlist(lapply(names(sets), function(n) cbind(dataset = n, as.data.table(sets[[n]])[, .(model, auroc, lo = if ("lo" %in% names(sets[[n]])) lo else NA_real_, hi = if ("hi" %in% names(sets[[n]])) hi else NA_real_)])))
  ggplot(d, aes(model, auroc, colour = dataset, group = dataset)) + geom_line(linewidth = 0.4) + geom_point(size = 1.4) + geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.15, na.rm = TRUE) +
    scale_colour_manual(values = setNames(COL_DS[sub(" .*", "", unique(d$dataset))], unique(d$dataset))) + scale_x_discrete(labels = function(x) sub("^M", "P", x)) + labs(x = "P0 clinical; P1 + HRV; P2 + SPARK parameters; P3 + latent states", y = "AUROC", colour = NULL, title = "Discrimination of the nested models") + theme_icu() }

fig_calibration <- function(curves, net_benefit) {
  cc <- rbindlist(lapply(names(curves), function(m) cbind(model = m, as.data.table(curves[[m]]))))
  a <- ggplot(cc, aes(predicted, observed, colour = model)) + geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey50") + geom_line() + geom_point(aes(size = n), alpha = 0.7) + scale_size(range = c(1, 3), guide = "none") +
    scale_colour_manual(values = c(M1 = "#0072B2", M3 = "#D55E00"), labels = c(M1 = "P1", M3 = "P3")) + labs(x = "Predicted risk", y = "Observed share", colour = NULL, title = "Calibration (deciles of risk)") + theme_icu()
  if (is.null(net_benefit)) return(a)
  nb <- melt(as.data.table(net_benefit)[, .(threshold, M1 = nb_m1, M3 = nb_m3)], id.vars = "threshold", variable.name = "model", value.name = "net_benefit")
  b <- ggplot(nb, aes(threshold, net_benefit, colour = model)) + geom_hline(yintercept = 0, colour = "grey50") + geom_line() + scale_colour_manual(values = c(M1 = "#0072B2", M3 = "#D55E00"), labels = c(M1 = "P1", M3 = "P3")) + labs(x = "Risk threshold", y = "Net benefit", colour = NULL, title = "Decision curve") + theme_icu()
  patchwork::wrap_plots(a, b, nrow = 1) }

fig_survival <- function(summary_tables) {
  lab <- c(music = "MUSIC", uvaholter = "UVA", music_sens = "MUSIC, sensitivity set", uvaholter_sens = "UVA, sensitivity set")
  mlab <- c(c_index = "C-index", auroc_1y = "AUROC at 1 year", auroc_2y = "AUROC at 2 years", auroc_3y = "AUROC at 3 years")
  d <- rbindlist(lapply(names(summary_tables), function(n) cbind(dataset = n, melt(as.data.table(summary_tables[[n]]), id.vars = "model", variable.name = "metric", value.name = "value"))))
  d[, `:=`(dataset = factor(ifelse(dataset %in% names(lab), lab[dataset], dataset), levels = unique(ifelse(dataset %in% names(lab), lab[dataset], dataset))), metric = factor(mlab[as.character(metric)], levels = mlab), model = sub("^M", "P", model))]
  ggplot(d, aes(model, value, colour = dataset, group = dataset)) + geom_line(linewidth = 0.4) + geom_point(size = 1.4) + facet_wrap(~metric, nrow = 1) + scale_colour_manual(values = c("#0072B2", "#D55E00", "#56B4E9", "#E69F00")[seq_along(levels(d$dataset))]) +
    labs(x = NULL, y = NULL, colour = NULL, title = "Time-to-event models (out-of-fold C-index and time-dependent AUROC)") + theme_icu() }

fig_state <- function(segments) {
  d <- as.data.table(segments)[ok == TRUE & is.finite(dmax)]
  ggplot(d, aes(dmax)) + geom_histogram(bins = 50, fill = "#CC79A7") + facet_wrap(~event, scales = "free_y") + scale_x_continuous(trans = "log10") +
    labs(x = "Dmax (stationary SDs, log scale)", y = "Segments", title = "STATE descriptors around incision and emergence (VitalDB)") + theme_icu() }

# ---- Figures 5-7 (SPARK-centred; step 20) ------------------------------------------------------------------
#   fig_ladder()    Fig 5  AUROC of SPARK alone, with HRV, with age and sex and with everything, against the benchmarks, and the paired differences along the ladder; the permutation null as a band
#   fig_screen()    Fig 6  gain from SPARK in every combination of feature blocks, and the label-permutation null of the SPARK-only models
#   fig_features()  Fig 7  one-feature-at-a-time AUROC of the SPARK and HRV features and the bootstrap selection frequency of the elastic net
fig_ladder <- function(sc) {
  grp <- c("Age + sex" = "Benchmark", "Clinical" = "Benchmark", "HRV" = "Benchmark", "Clinical + HRV" = "Benchmark", "SPARK parameters (G2)" = "SPARK alone", "SPARK states (G3)" = "SPARK alone",
           "SPARK all (G2+G3)" = "SPARK alone", "Age + sex + SPARK all" = "SPARK + age and sex", "SPARK all + HRV" = "SPARK + HRV", "Age + sex + HRV" = "Benchmark", "Age + sex + HRV + SPARK all" = "SPARK + everything cheap", "Clinical + SPARK all" = "SPARK + clinical", "Everything" = "SPARK + everything")
  ord <- c("Age + sex", "Clinical", "HRV", "Age + sex + HRV", "Clinical + HRV", "SPARK parameters (G2)", "SPARK states (G3)", "SPARK all (G2+G3)", "SPARK all + HRV", "Age + sex + SPARK all", "Age + sex + HRV + SPARK all", "Clinical + SPARK all", "Everything")      # the order of the narrative: benchmarks, SPARK alone, with HRV, with age and sex, with everything
  d <- as.data.table(sc$ladder)[label %in% names(grp)]; d[, group := grp[label]]; d[, label := factor(label, levels = rev(ord[ord %in% label]))]
  cols <- c(Benchmark = "grey35", `SPARK alone` = "#D55E00", `SPARK + age and sex` = "#E69F00", `SPARK + HRV` = "#CC79A7", `SPARK + everything cheap` = "#009E73", `SPARK + clinical` = "#0072B2", `SPARK + everything` = "#56B4E9")
  null_hi <- max(sc$perm_label$null_q95, na.rm = TRUE)
  a <- ggplot(d, aes(auroc, label, colour = group)) + annotate("rect", xmin = -Inf, xmax = null_hi, ymin = -Inf, ymax = Inf, fill = "grey85", alpha = 0.6) + geom_vline(xintercept = 0.5, colour = "grey50", linewidth = 0.3) + geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.35) +
    scale_colour_manual(values = cols) + coord_cartesian(xlim = c(0.5, max(d$hi) + 0.01)) + labs(x = "Cross-validated AUROC (95% CI); grey: 95th percentile of permuted-outcome fits", y = NULL, colour = NULL, title = "What each feature set predicts") + guides(colour = guide_legend(nrow = 3)) + theme_icu() + theme(legend.position = "bottom", legend.text = element_text(size = 7))
  dd <- as.data.table(sc$ladder_deltas); dd[, pair := factor(paste(base_label, "->", larger_label), levels = rev(paste(base_label, "->", larger_label)))]
  b <- ggplot(dd, aes(delta, pair)) + geom_vline(xintercept = 0, colour = "grey50") + geom_pointrange(aes(xmin = lo, xmax = hi), colour = "grey25", size = 0.35) + labs(x = "Paired AUROC difference (95% CI)", y = NULL, title = "Differences along the ladder") + theme_icu()
  patchwork::wrap_plots(a, b, ncol = 1, heights = c(1.3, 1)) }

fig_screen <- function(sc) {
  s <- as.data.table(sc$screen); s[, pair := paste(base, "->", larger)]; s <- s[order(delta)]; s[, pair := factor(pair, levels = pair)]
  a <- ggplot(s, aes(delta, pair)) + geom_vline(xintercept = 0, colour = "grey50") + geom_pointrange(aes(xmin = lo, xmax = hi), colour = "#CC79A7", size = 0.25) + labs(x = "Paired AUROC gain (95% CI)", y = NULL, title = "Gain from SPARK in every combination") + theme_icu() + theme(axis.text.y = element_text(size = 5))
  p <- as.data.table(sc$perm_label); p[, model := factor(model, levels = rev(model))]
  b <- ggplot(p, aes(observed, model)) + geom_linerange(aes(xmin = null_mean, xmax = null_q95), linewidth = 3, colour = "grey75") + geom_point(colour = "#D55E00", size = 2) + geom_vline(xintercept = 0.5, colour = "grey50", linewidth = 0.3) +
    labs(x = "AUROC; bar: null, mean to 95th pct", y = NULL, title = "Permutation null") + theme_icu()
  patchwork::wrap_plots(a, b, nrow = 1, widths = c(1.3, 1)) }

fig_features <- function(sc) {
  u <- as.data.table(sc$univariable); u[, strength := pmax(auroc, 1 - auroc)]; u <- u[order(strength)]; u[, feature := factor(feature, levels = feature)]; u[, adj := ifelse(q_clinical < 0.05, "q < 0.05 after clinical adjustment", ifelse(q_age_sex < 0.05, "q < 0.05 after age and sex", ifelse(q_wilcoxon < 0.05, "q < 0.05 unadjusted", "q >= 0.05")))]
  a <- ggplot(u, aes(strength, feature, colour = block, shape = adj)) + geom_vline(xintercept = 0.5, colour = "grey50") + geom_point(size = 1.4) + scale_shape_manual(values = c(`q >= 0.05` = 1, `q < 0.05 unadjusted` = 2, `q < 0.05 after age and sex` = 17, `q < 0.05 after clinical adjustment` = 16)) +
    scale_colour_manual(values = c(G1 = "grey35", G2 = "#D55E00", G3 = "#0072B2")) + labs(x = "One-feature AUROC (orientation free)", y = NULL, colour = "Block", shape = NULL, title = "Each feature alone") + guides(colour = guide_legend(nrow = 1, order = 1), shape = guide_legend(ncol = 1, order = 2)) + theme_icu() + theme(axis.text.y = element_text(size = 6), legend.box = "vertical", legend.text = element_text(size = 6.5))
  st <- as.data.table(sc$stability)[set == "SPARK all"][order(selection_freq)]; st[, feature := factor(feature, levels = feature)]
  b <- ggplot(st, aes(selection_freq, feature, fill = block)) + geom_col() + scale_fill_manual(values = c(G2 = "#D55E00", G3 = "#0072B2")) + labs(x = "Selection frequency (100 bootstrap fits)", y = NULL, fill = "Block", title = "Elastic-net stability, SPARK only") + theme_icu() + theme(axis.text.y = element_text(size = 6))
  patchwork::wrap_plots(a, b, nrow = 1) }

# ---- The autonomic map (main-text figure) --------------------------------------------------------------------
#   fig_map()   each patient is a point on the plane of the two SPARK drives (variability of the vagal-like state SD_p and of the sympathetic-like state SD_s, median over the recording, standardised within the cohort);
#               the background is the observed 3-year mortality smoothed over the plane (Gaussian kernel, cells with too little support left blank); the grid on the right gives mortality and n by tertile of each drive.
#               The axes are the amplitude of model-conditional latent states, not tone or neural activity; the two features alone are also fitted by the same cross-validation as the models (AUROC in the subtitle).
fig_map <- function(tab, cfg, bw = 0.55, min_support = 15, ds_label = "MUSIC") {
  tab <- as.data.table(tab); xv <- "log_sd_p_med"; yv <- "log_sd_s_med"
  d <- tab[is.finite(get(xv)) & is.finite(get(yv))]; dd <- data.table(x = as.numeric(scale(d[[xv]])), y = as.numeric(scale(d[[yv]])), died = d$y, patient = d$patient)
  cv <- cv_predict(d[, .(patient, y, lx = get(xv), ly = get(yv))], c("lx", "ly"), y = "y", patient = "patient", repeats = 10L, seed = cfg$seed, inner_k = cfg$models$cv$inner_folds); a2 <- mean(apply(cv, 2, function(p) auroc(d$y, p)))
  rx <- quantile(dd$x, c(0.01, 0.99)); ry <- quantile(dd$y, c(0.01, 0.99)); g <- CJ(x = seq(rx[[1]], rx[[2]], length.out = 70), y = seq(ry[[1]], ry[[2]], length.out = 70))
  w <- function(gx, gy) { k <- exp(-((dd$x - gx)^2 + (dd$y - gy)^2) / (2 * bw^2)); c(sum(k * dd$died) / sum(k), sum(k)) }
  sm <- t(mapply(w, g$x, g$y)); g[, `:=`(risk = sm[, 1], support = sm[, 2])]; g[support < max(min_support, 0.03 * nrow(dd)), risk := NA]
  pal <- c("#F3F0E8", "#F4D9A8", "#EC9F5B", "#C8483B", "#6E1A2E")
  a <- ggplot() + geom_raster(data = g, aes(x, y, fill = risk), interpolate = TRUE) + geom_contour(data = g[!is.na(risk)], aes(x, y, z = risk), colour = "white", alpha = 0.55, linewidth = 0.25, bins = 6) +
    geom_point(data = dd[died == 0], aes(x, y), colour = "grey30", alpha = 0.35, size = 0.7) + geom_point(data = dd[died == 1], aes(x, y), shape = 21, fill = "#1B1B1B", colour = "white", size = 1.9, stroke = 0.4) +
    scale_fill_gradientn(colours = pal, na.value = "grey96", labels = scales::percent_format(accuracy = 1), name = "3-year mortality\n(smoothed)", limits = c(0, NA)) +
    labs(x = "Vagal-like drive variability, SD_p  (standardised log, median over 24 h)", y = "Sympathetic-like drive variability, SD_s", title = "The autonomic map", subtitle = sprintf("%s: each point a patient (black: died within 3 years). These two numbers alone: cross-validated AUROC %.2f", ds_label, a2)) +
    coord_cartesian(xlim = range(g$x), ylim = range(g$y), expand = FALSE) + theme_icu() + theme(panel.grid = element_blank(), legend.position = "right")
  tt <- function(v) cut(v, c(-Inf, quantile(v, c(1 / 3, 2 / 3)), Inf), labels = c("low", "mid", "high")); dd[, `:=`(tx = tt(x), ty = tt(y))]
  cells <- dd[, .(n = .N, mort = mean(died)), by = .(tx, ty)]; cells[, lab := sprintf("%.0f%%\nn=%d", 100 * mort, n)]
  b <- ggplot(cells, aes(tx, ty, fill = mort)) + geom_tile(colour = "white", linewidth = 1) + geom_text(aes(label = lab), size = 2.9, colour = "grey10", lineheight = 0.9) + scale_fill_gradientn(colours = pal, limits = c(0, NA), guide = "none") +
    labs(x = "SD_p (vagal-like), tertile", y = "SD_s (sympathetic-like), tertile", title = "Mortality by tertile") + coord_equal(expand = FALSE) + theme_icu() + theme(panel.grid = element_blank())
  patchwork::wrap_plots(a, b, nrow = 1, widths = c(1.7, 1)) }
