# ==============================================================================
# R/report/figures_main.R -- the six figures of the main text (the other figures go to the supplement). Each carries one message, few elements, one palette.
#   fig_main_instrument()   Fig 1  SPARK is a measurement: split-half reliability, known-groups validity with age, cost of one 24-h recording
#   fig_main_map()          Fig 2  the autonomic map in two cohorts (axes in bpm) and the reconstructed states of two illustrative patients chosen for contrast (90th percentile of the survivors, 10th of those who died)
#   fig_main_consistency()  Fig 3  lower amplitudes, higher risk in every cohort (odds ratio per halving; per SD beside SDNN and RMSSD) and a score that travels frozen between cohorts
#   fig_main_ladder()       Fig 4  what each feature set predicts, in the four cohorts (SPARK alone, with HRV, with age and sex, with everything), against the permutation null
#   fig_main_increment()    Fig 5  the gain from SPARK by what it is added to (from little to much clinical information), in the four cohorts, with the pooled estimate
#   fig_main_features()     Fig S  which aspects of SPARK carry the signal: one-feature AUROC of the SPARK and HRV features across cohorts (supplement)
# ==============================================================================
COL <- c(spark = "#D55E00", spark_light = "#F2B58A", hrv = "#0072B2", clin = "#5B5B5B", combo = "#009E73", grid = "grey92", ink = "#1B1B1B")
COL_DS <- c(MUSIC = "#D55E00", UVA = "#0072B2", VitalDB = "#009E73", MOVER = "#CC79A7", Pooled = "#1B1B1B")     # one colour and one filled shape per cohort, the same in every figure
SHAPE_DS <- c(MUSIC = 21, UVA = 24, VitalDB = 22, MOVER = 25, Pooled = 23)
# Print sizes (Nature-like): 7-pt text, 6.5-pt tick labels, bold 8-pt lower-case panel letters, thin lines; the messages are in the captions, so the panels carry short headings only.
.theme_main <- function(base_size = 7) theme_minimal(base_size = base_size) + theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = COL[["grid"]], linewidth = 0.25), axis.line = element_line(colour = "grey35", linewidth = 0.3),
  axis.ticks = element_line(colour = "grey35", linewidth = 0.25), axis.ticks.length = grid::unit(1, "mm"), axis.text = element_text(colour = "grey20", size = base_size - 0.5), axis.title = element_text(size = base_size),
  strip.text = element_text(face = "bold", hjust = 0, size = base_size, lineheight = 1.05), plot.title = element_text(face = "bold", size = base_size, margin = margin(b = 2)), plot.subtitle = element_text(colour = "grey30", size = base_size - 0.5),
  legend.position = "bottom", legend.text = element_text(size = base_size - 0.5), legend.title = element_text(size = base_size - 0.5), legend.key.size = grid::unit(3, "mm"), legend.margin = margin(0, 0, 0, 0),
  plot.title.position = "plot", plot.tag = element_text(face = "bold", size = base_size + 1), plot.margin = margin(3, 4, 3, 3))
.tags <- function() patchwork::plot_annotation(tag_levels = "a")
# letters on the line of the panel heading: the heading is indented and the letter sits at its left
.tagged <- function(p) (p + .tags()) & theme(plot.tag.position = c(0, 1), plot.tag = element_text(face = "bold", size = 8, hjust = 0, vjust = 1), plot.title = element_text(face = "bold", size = 7, margin = margin(l = 9, b = 2)))

# ---- Fig 1 -------------------------------------------------------------------------------------------------------------------------------
fig_main_instrument <- function(instrument, fit_spark, blocks, tab = NULL) {
  r <- as.data.table(instrument$reliability); nice <- c(log_sd_p = "SD_p (vagal-like)", log_sd_s = "SD_s (sympathetic-like)", log_tau_p = "tau_p", log_tau_s = "tau_s", log_jitter = "RR jitter", exceed_p = "Excursions of x_p", exceed_s = "Excursions of x_s", cor_xp_xs = "Correlation x_p, x_s",
    mean_hr_bpm = "Mean heart rate", log_sdnn = "SDNN", log_rmssd = "RMSSD", log_lf = "LF power", log_hf = "HF power", log_lf_hf = "LF/HF ratio", dfa_alpha1 = "DFA alpha1", pnn50 = "pNN50", sampen = "Sample entropy")
  r[, label := ifelse(feature %in% names(nice), nice[feature], feature)]; r[, kind := ifelse(group == "SPARK", "SPARK", "Conventional HRV")]; r <- r[order(icc_first_vs_second_half)]; r[, label := factor(label, levels = label)]
  r[, amp := feature %in% c("log_sd_p", "log_sd_s")]
  kc <- c(SPARK = COL[["spark"]], `Conventional HRV` = COL[["hrv"]])
  a <- ggplot(r, aes(icc_first_vs_second_half, label, colour = kind)) + annotate("rect", xmin = 0, xmax = 0.4, ymin = -Inf, ymax = Inf, fill = "grey95") +
    geom_segment(aes(x = 0, xend = icc_first_vs_second_half, yend = label), linewidth = 0.4, alpha = 0.55) + geom_point(aes(size = amp)) + scale_size_manual(values = c(`FALSE` = 1.3, `TRUE` = 2.4), guide = "none") +
    scale_colour_manual(values = kc) + scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2), expand = expansion(mult = c(0, 0.02))) +
    labs(x = "ICC, first vs second half of the recording", y = NULL, colour = NULL, title = "Reliable over 24 hours") + .theme_main() + theme(panel.grid.major.y = element_blank())
  b <- NULL
  if (!is.null(tab)) {                       # mean z-score of each index by age band (UVA): an aggregate curve, unadjusted
    t <- as.data.table(tab)[is.finite(log_sd_p_med) & is.finite(log_sd_s_med) & rmssd_ms_med > 0 & sdnn_ms_med > 0]; z <- function(x) (x - mean(x)) / sd(x)
    br <- c(17, 30, 40, 50, 60, 70, 80, 120); mid <- c(25, 35, 45, 55, 65, 75, 85); t[, band := cut(age, br, labels = FALSE)]
    ix <- list(SD_p = t$log_sd_p_med, SD_s = t$log_sd_s_med, SDNN = log(t$sdnn_ms_med), RMSSD = log(t$rmssd_ms_med))
    g <- rbindlist(lapply(names(ix), function(n) { v <- z(ix[[n]]); data.table(index = n, band = t$band, v = v)[, .(m = mean(v), se = sd(v) / sqrt(.N), n = .N), by = .(index, band)] }))
    g[, age := mid[band]]; g[, index := factor(index, levels = c("SD_p", "SD_s", "SDNN", "RMSSD"))]; setorder(g, index, age)
    ci <- c(SD_p = COL[["spark"]], SD_s = "#E69F00", SDNN = COL[["hrv"]], RMSSD = "#56B4E9")
    rho <- vapply(ix, function(v) cor(v, t$age, method = "spearman"), 0)
    lab <- g[, .SD[.N], by = index]; lab[, txt := sprintf("%s  (rho %.2f)", index, rho[as.character(index)])]; setorder(lab, -m)
    for (k in seq_len(nrow(lab))[-1]) if (lab$m[k - 1] - lab$m[k] < 0.17) lab$m[k] <- lab$m[k - 1] - 0.17          # labels at least one line apart
    b <- ggplot(g, aes(age, m, colour = index, fill = index)) + geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.25) + geom_ribbon(aes(ymin = m - 1.96 * se, ymax = m + 1.96 * se), alpha = 0.15, colour = NA) +
      geom_line(linewidth = 0.6) + geom_point(size = 1.1) + geom_text(data = lab, aes(label = txt), hjust = -0.08, size = 2.2, show.legend = FALSE) +
      scale_colour_manual(values = ci, guide = "none") + scale_fill_manual(values = ci, guide = "none") + scale_x_continuous(breaks = mid, labels = c("<30", "30s", "40s", "50s", "60s", "70s", "80+"), expand = expansion(mult = c(0.03, 0.42))) +
      labs(x = "Age (UVA)", y = "Mean z-score", title = "Falls steadily with age, unlike RMSSD") + .theme_main() }
  k <- as.data.table(instrument$known_groups)[feature %in% c("log_sd_p", "log_sd_s", "log_rmssd", "log_sdnn")]; k[, label := c(log_sd_p = "SD_p", log_sd_s = "SD_s", log_rmssd = "RMSSD", log_sdnn = "SDNN")[feature]]; k[, kind := ifelse(grepl("sd_p|sd_s", feature), "SPARK", "Conventional HRV")]; k <- k[order(-r)]; k[, label := factor(label, levels = label)]
  c_ <- ggplot(k, aes(r, label, colour = kind)) + geom_vline(xintercept = 0, colour = "grey50", linewidth = 0.3) + geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.3, linewidth = 0.45) + scale_colour_manual(values = kc) + guides(colour = "none") +
    scale_x_continuous(limits = c(NA, 0)) + labs(x = "Partial correlation with age,\nadjusted for heart rate", y = NULL, title = "Validity") + .theme_main() + theme(panel.grid.major.y = element_blank())
  bl <- as.data.table(blocks)[ok %in% TRUE]; pp <- as.data.table(blocks)[, .(cpu_min = sum(fit_s) / 60), by = patient]
  d_ <- ggplot(pp, aes(cpu_min)) + geom_histogram(bins = 40, fill = COL[["spark"]], colour = "white", linewidth = 0.1, alpha = 0.9) + geom_vline(xintercept = median(pp$cpu_min), colour = COL[["ink"]], linetype = 2, linewidth = 0.3) +
    annotate("text", x = median(pp$cpu_min), y = Inf, label = sprintf("median %.1f min", median(pp$cpu_min)), vjust = 1.4, hjust = 1.08, size = 2.2, colour = COL[["ink"]]) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.08))) + labs(x = "CPU-minutes per recording", y = "Recordings", title = "About a minute to compute") + .theme_main()
  right <- if (is.null(b)) patchwork::wrap_plots(c_, d_, ncol = 1) else patchwork::wrap_plots(b, patchwork::wrap_plots(c_, d_, nrow = 1), ncol = 1, heights = c(1.15, 1))
  patchwork::wrap_plots(a, right, nrow = 1, widths = c(0.9, 1.25), guides = "collect") |> .tagged() & theme(legend.position = "bottom") }

# ---- Fig 2 -------------------------------------------------------------------------------------------------------------------------------
.map_data <- function(tab, cfg, bw = 0.55, min_support = 15) {
  tab <- as.data.table(tab); xv <- "log_sd_p_med"; yv <- "log_sd_s_med"; d <- tab[is.finite(get(xv)) & is.finite(get(yv))]
  dd <- data.table(x = as.numeric(scale(d[[xv]])), y = as.numeric(scale(d[[yv]])), died = d$y)
  cv <- cv_predict(d[, .(patient, y, lx = get(xv), ly = get(yv))], c("lx", "ly"), y = "y", patient = "patient", repeats = 10L, seed = cfg$seed, inner_k = cfg$models$cv$inner_folds); auc <- mean(apply(cv, 2, function(p) auroc(d$y, p)))
  rx <- quantile(dd$x, c(0.01, 0.99)); ry <- quantile(dd$y, c(0.01, 0.99)); g <- CJ(x = seq(rx[[1]], rx[[2]], length.out = 70), y = seq(ry[[1]], ry[[2]], length.out = 70))
  w <- function(gx, gy) { k <- exp(-((dd$x - gx)^2 + (dd$y - gy)^2) / (2 * bw^2)); c(sum(k * dd$died) / sum(k), sum(k)) }; sm <- t(mapply(w, g$x, g$y)); g[, `:=`(risk = sm[, 1], support = sm[, 2])]; g[support < max(min_support, 0.03 * nrow(dd)), risk := NA]
  list(dd = dd, g = g, auc = auc, prev = mean(dd$died), n = nrow(dd), events = sum(dd$died), cor_xy = cor(dd$x, dd$y), mx = mean(d[[xv]]), sx = sd(d[[xv]]), my = mean(d[[yv]]), sy = sd(d[[yv]])) }

fig_main_map <- function(tabs, cfg, av = NULL, labels = c(music = "MUSIC \u00b7 heart failure", uvaholter = "UVA \u00b7 referred cardiology", vitaldb = "VitalDB \u00b7 surgery, Korea", mover = "MOVER \u00b7 surgery, USA")) {
  bpm <- c(0.25, 0.5, 1, 1.5, 2, 3, 4, 6, 8, 12)
  axis_bpm <- function(m, which) { mu <- m[[paste0("m", which)]]; sdv <- m[[paste0("s", which)]]; rg <- range(m$g[[which]]); z <- (log(bpm) - mu) / sdv; k <- z >= rg[1] & z <= rg[2]; list(breaks = z[k], labels = bpm[k]) }
  pal <- c("#2B5C8A", "#8DB0D0", "#F4F1EA", "#E8956A", "#9E1B32")          # risk relative to the cohort's own rate, one scale for every cohort; cream is exactly 1
  one <- function(m, lab, ds, first = FALSE) { g <- copy(m$g); g[, lrr := pmin(pmax(log2(risk / m$prev), -2), 2)]; ax <- axis_bpm(m, "x"); ay <- axis_bpm(m, "y"); big <- m$n > 2000
    ev <- if (ds %in% c("vitaldb", "mover")) "events" else "deaths"
    ggplot() + geom_raster(data = g, aes(x, y, fill = lrr), interpolate = TRUE) +
      geom_contour(data = g[!is.na(lrr)], aes(x, y, z = lrr), breaks = c(-1, 1), colour = "white", alpha = 0.7, linewidth = 0.25) +
      geom_contour(data = g[!is.na(lrr)], aes(x, y, z = lrr), breaks = 0, colour = "grey20", linetype = 2, linewidth = 0.3) +
      geom_point(data = m$dd[died == 0], aes(x, y), colour = "grey20", alpha = if (m$n > 5000) 0.05 else if (big) 0.08 else 0.22, size = if (big) 0.15 else 0.3) +
      geom_point(data = m$dd[died == 1], aes(x, y), colour = COL[["ink"]], alpha = if (m$n > 5000) 0.18 else if (big) 0.3 else 0.9, size = if (big) 0.22 else 0.7) +
      { ex <- .examples_on_map(av, ds, m); if (is.null(ex)) NULL else list(geom_point(data = ex, aes(x, y), shape = 21, size = 3, stroke = 0.9, colour = "white", fill = NA),
          geom_point(data = ex, aes(x, y), shape = 21, size = 3, stroke = 0.45, colour = "black", fill = NA), geom_label(data = ex, aes(x, y, label = tag), nudge_x = 0.32, size = 2.4, fontface = "bold",
          linewidth = 0, label.padding = grid::unit(1, "pt"), fill = "white", alpha = 0.85)) } +
      scale_fill_gradientn(colours = pal, values = scales::rescale(-2:2), limits = c(-2, 2), breaks = -2:2, labels = c("\u00bc", "\u00bd", "1", "2", "4"), na.value = "white", name = "Risk relative\nto the cohort") +
      scale_x_continuous(breaks = ax$breaks, labels = ax$labels) + scale_y_continuous(breaks = ay$breaks, labels = ay$labels) + coord_cartesian(xlim = range(g$x), ylim = range(g$y), expand = FALSE) +
      labs(x = "SD_p, vagal-like (bpm)", y = if (first) "SD_s, sympathetic-like (bpm)" else NULL, title = lab, subtitle = sprintf("n = %s, %s %s
AUROC of the two amplitudes %.2f", format(m$n, big.mark = ","), format(m$events, big.mark = ","), ev, m$auc)) +
      .theme_main() + theme(panel.grid.major = element_blank(), panel.border = element_rect(colour = "grey35", fill = NA, linewidth = 0.3), axis.line = element_blank(),
                            legend.key.height = grid::unit(9, "mm"), legend.key.width = grid::unit(2.2, "mm"), plot.subtitle = element_text(size = 6.3, lineheight = 1.05)) }
  ms <- lapply(tabs, .map_data, cfg = cfg); top <- patchwork::wrap_plots(Map(one, ms, labels[names(ms)], names(ms), seq_along(ms) == 1), nrow = 1, guides = "collect") & theme(legend.position = "right")
  if (is.null(av)) return(top)
  .tagged(top / fig_main_states(av) + patchwork::plot_layout(heights = c(1.15, 1))) }

#' The two illustrative patients of a cohort (step 23) on its map, in the standardised plane of the map, with the letter of their panel below (e, f for MUSIC; g, h for UVA).
.examples_on_map <- function(av, ds, m, tags = list(music = c(survived = "e", died = "f"), uvaholter = c(survived = "g", died = "h"))) {
  tr <- if (is.null(av)) NULL else av[[ds]]$traces; if (is.null(tr) || is.null(tags[[ds]])) return(NULL)
  rbindlist(lapply(names(tags[[ds]]), function(g) data.table(x = (log(tr[[g]]$patient_median_sd_p) - m$mx) / m$sx, y = (log(tr[[g]]$patient_median_sd_s) - m$my) / m$sy, tag = tags[[ds]][[g]]))) }

#' Reconstructed states of the two illustrative patients of each Holter cohort, chosen for contrast (results/absolute_values.rds, step 23): the survivor near the 90th percentile of both amplitudes and
#' the patient who died near the 10th percentile; same vertical scale within a cohort.
fig_main_states <- function(av) {
  lab <- c(music = "MUSIC", uvaholter = "UVA"); who <- c(survived = "survived", died = "died"); cols <- c(`Vagal-like drive` = COL[["hrv"]], `Sympathetic-like drive` = COL[["spark"]]); ps <- list()
  for (ds in intersect(names(lab), names(av))) { tr <- av[[ds]]$traces; if (is.null(tr)) next; lim <- max(vapply(tr, function(x) max(abs(c(x$trace$xp, x$trace$xs))) + max(x$trace$sp, x$trace$ss), 0))
    for (g in names(who)) { x <- tr[[g]]; d <- rbind(x$trace[, .(t_min, state = "Vagal-like drive", v = xp, s = sp)], x$trace[, .(t_min, state = "Sympathetic-like drive", v = xs, s = ss)])
      ps[[paste(ds, g)]] <- ggplot(d, aes(t_min, v, colour = state, fill = state)) + geom_hline(yintercept = 0, colour = "grey75", linewidth = 0.25) + geom_ribbon(aes(ymin = v - s, ymax = v + s), alpha = 0.18, colour = NA) + geom_line(linewidth = 0.3) +
        scale_colour_manual(values = cols, name = NULL) + scale_fill_manual(values = cols, name = NULL) + scale_x_continuous(breaks = c(0, 5, 10)) + coord_cartesian(ylim = c(-lim, lim), xlim = c(0, 10), expand = FALSE) +
        labs(x = "Minutes", y = if (g == "survived") "State (bpm)" else NULL, title = sprintf("%s, %s", lab[[ds]], who[[g]]),
             subtitle = sprintf("%s amplitudes (%s percentile)
SD_p %.1f, SD_s %.1f bpm", if (g == "survived") "High" else "Low", if (isTRUE(x$percentile > 0.5)) "90th" else "10th", x$sd_p_bpm, x$sd_s_bpm)) +
        .theme_main() + theme(legend.position = "bottom", plot.subtitle = element_text(size = 6.3, lineheight = 1.05)) } }
  patchwork::wrap_plots(ps, nrow = 1, guides = "collect") & theme(legend.position = "bottom") }

# ---- forest panel with a pooled row (step 30), shared by Figures 3 and 4 ---------------------------------------------------------------------------
.num <- function(x, d) sub("^-", "−", formatC(round(x, d) + 0, format = "f", digits = d))      # a true minus sign, never a negative zero
.tick_lab <- function(b) { k <- is.finite(b); d <- if (all(abs(b[k] - round(b[k])) < 1e-9)) 0 else max(1, min(2, ceiling(-log10(min(abs(diff(sort(b[k]))), 1))))); out <- rep(NA_character_, length(b)); out[k] <- .num(b[k], d); out }
#' One forest: a row per cohort (marker area proportional to its random-effects weight, colour and shape of the cohort), then, in a shaded row, the pooled estimate as a black diamond as wide as
#' its 95% CI over a soft grey bar for the 95% prediction interval, and under it a bracket over the range of the pooled estimates with one cohort left out. A column beside it gives the numbers.
#' rows: cohort, estimate, lo, hi, weight; po: one row of a pooled table (estimate, lo, hi, pred_lo, pred_hi, I2, loo_min, loo_max).
.forest_pooled <- function(rows, po, title, xlab, log = FALSE, d = 2, breaks = waiver(), head = "Estimate [95% CI]", tw = 0.8, ts = 2.1) {
  rows <- as.data.table(rows); co <- names(COL_DS)[names(COL_DS) %in% rows$cohort]; rows[, cohort := factor(cohort, levels = co)]
  nc <- length(co); rows[, y := nc + 1 - as.integer(cohort)]; yp <- -0.3; ysep <- 0.42; ylim <- c(yp - 0.78, nc + 0.62); ref <- if (log) 1 else 0
  dia <- data.table(x = c(po$lo, po$estimate, po$hi, po$estimate), y = yp + c(0, 0.27, 0, -0.27)); has_loo <- isTRUE(is.finite(po$loo_min))
  g <- ggplot(rows, aes(estimate, y)) + annotate("rect", xmin = if (log) 0 else -Inf, xmax = Inf, ymin = ylim[1], ymax = ysep, fill = "grey95") +
    geom_vline(xintercept = ref, colour = "grey40", linewidth = 0.3) +
    annotate("rect", xmin = po$pred_lo, xmax = po$pred_hi, ymin = yp - 0.075, ymax = yp + 0.075, fill = "grey78") +
    geom_linerange(aes(xmin = lo, xmax = hi, colour = cohort), linewidth = 0.55) + geom_point(aes(colour = cohort, fill = cohort, shape = cohort, size = weight), stroke = 0.3) +
    geom_polygon(data = dia, aes(x, y), fill = COL_DS[["Pooled"]], colour = COL_DS[["Pooled"]], linewidth = 0.2, inherit.aes = FALSE)
  if (has_loo) g <- g + annotate("segment", x = po$loo_min, xend = po$loo_max, y = yp - 0.5, yend = yp - 0.5, colour = "grey20", linewidth = 0.4) +
    annotate("segment", x = c(po$loo_min, po$loo_max), xend = c(po$loo_min, po$loo_max), y = yp - 0.5, yend = yp - 0.38, colour = "grey20", linewidth = 0.4)
  g <- g + scale_size_area(max_size = 4.2, limits = c(0, 1), guide = "none") + scale_colour_manual(values = COL_DS, guide = "none") + scale_fill_manual(values = COL_DS, guide = "none") +
    scale_shape_manual(values = SHAPE_DS, guide = "none") + scale_y_continuous(breaks = c(rows$y, yp), labels = c(as.character(rows$cohort), expression(bold(Pooled))), limits = ylim, expand = c(0, 0)) +
    (if (log) scale_x_log10(breaks = breaks, labels = .tick_lab) else scale_x_continuous(breaks = breaks, labels = .tick_lab)) +
    labs(x = xlab, y = NULL, title = title) + .theme_main() + theme(panel.grid.major.y = element_blank(), panel.grid.minor.y = element_blank(), plot.title = element_text(face = "bold", size = 7, margin = margin(l = 9, b = 2)))
  tx <- rbind(rows[, .(y, a = sprintf("%s [%s, %s]", .num(estimate, d), .num(lo, d), .num(hi, d)), b = sprintf("%.0f%%", 100 * weight), f = "plain")],
              data.table(y = yp, a = sprintf("%s [%s, %s]", .num(po$estimate, d), .num(po$lo, d), .num(po$hi, d)), b = sprintf("I² %.0f%%", 100 * po$I2), f = "bold"),
              if (has_loo) data.table(y = yp - 0.5, a = sprintf("one cohort out: %s to %s", .num(po$loo_min, d), .num(po$loo_max, d)), b = "", f = "plain"))
  tp <- ggplot(tx, aes(y = y)) + annotate("rect", xmin = -Inf, xmax = Inf, ymin = ylim[1], ymax = ysep, fill = "grey95") +
    geom_text(aes(x = 0, label = a, fontface = f), hjust = 0, size = ts, colour = "grey10") + geom_text(aes(x = 1, label = b, fontface = f), hjust = 1, size = ts, colour = "grey10") +
    annotate("text", x = c(0, 1), y = nc + 0.5, label = c(head, "Weight"), hjust = c(0, 1), vjust = 0.5, size = ts, fontface = "bold", colour = "grey35") +
    scale_y_continuous(limits = ylim, expand = c(0, 0)) + scale_x_continuous(limits = c(0, 1), expand = expansion(add = c(0.02, 0.02))) + labs(title = " ", x = " ") + .theme_main() +
    theme(axis.text = element_blank(), axis.ticks = element_blank(), axis.line = element_blank(), axis.title.y = element_blank(), panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
          plot.margin = margin(3, 3, 3, 0))
  patchwork::wrap_plots(g, tp, nrow = 1, widths = c(1, tw)) }
.pooled_rows <- function(tab, ...) { x <- as.data.table(tab); cond <- list(...); for (n in names(cond)) x <- x[x[[n]] == cond[[n]]]; x }

# ---- Fig 3: consistency ---------------------------------------------------------------------------------------------------------------------
fig_main_consistency <- function(av, tr, pl = NULL) {
  ds_lab <- c(music = "MUSIC", uvaholter = "UVA", vitaldb = "VitalDB", mover = "MOVER")
  v <- rbindlist(lapply(intersect(names(ds_lab), names(av)), function(ds) { x <- as.data.table(av[[ds]]$values); x[, cohort := ds_lab[[ds]]]; x }), fill = TRUE)
  lv <- intersect(ds_lab, v$cohort); ny <- length(lv); v[, cohort := factor(cohort, levels = c(lv, "Pooled"))]; v[, y := ny + 2 - as.integer(cohort)]     # cohorts at y = ny + 1 ... 2, the pooled row below a separator
  po <- if (!is.null(pl)) as.data.table(pl$odds_ratios$pooled) else NULL; yp <- 0.55; ysep <- 1.35
  pget <- function(dr, sc, ad) po[drive == dr & scale == sc & adjusted == ad]
  y_scale <- function() scale_y_continuous(breaks = c(seq(ny + 1, 2), if (!is.null(po)) yp), labels = if (is.null(po)) lv else c(lv, expression(bold(Pooled))), expand = expansion(add = c(0.42, 0.45)))
  pooled_band <- function() if (!is.null(po)) list(annotate("rect", xmin = 0, xmax = Inf, ymin = yp - 0.6, ymax = ysep - 0.02, fill = "grey95"), geom_hline(yintercept = ysep, colour = "grey70", linewidth = 0.25, linetype = "22"))
  # (a, b) one forest per amplitude: odds ratio for halving it, adjusted for age and sex, in each cohort and pooled
  amp_forest <- function(dr, title) {
    if (is.null(po)) { x <- v[drive == dr]; return(ggplot(x, aes(or_halving_adj, y)) + geom_pointrange(aes(xmin = or_halving_adj_lo, xmax = or_halving_adj_hi)) + scale_x_log10() + labs(title = title) + .theme_main()) }
    rows <- .pooled_rows(pl$odds_ratios$cohorts, drive = dr, scale = "per halving", adjusted = "age, sex")
    .forest_pooled(rows, pget(dr, "per halving", "age, sex"), title, sprintf("Odds ratio for halving %s (bpm), adjusted for age and sex", ifelse(dr == "sd_p", "SD_p", "SD_s")), log = TRUE, d = 2,
                   breaks = c(0.5, 1, 2, 4), head = "OR [95% CI]") }
  a <- amp_forest("sd_p", "Lower vagal-like amplitude, higher risk"); b <- amp_forest("sd_s", "Lower sympathetic-like amplitude, higher risk")
  # (c) per SD lower, so that indices with different spreads compare; circle: age and sex; arrow head: also heart rate
  ix <- c(sd_p = "SD_p", sd_s = "SD_s", sdnn = "SDNN", rmssd = "RMSSD"); ci <- c(SD_p = COL[["spark"]], SD_s = "#E69F00", SDNN = COL[["hrv"]], RMSSD = "#56B4E9")
  sdd <- v[drive %in% names(ix)]; sdd[, index := factor(ix[drive], levels = ix)]
  if (!is.null(sdd$or_halving_adj_hr)) sdd[, or_sd_hr := or_halving_adj_hr^sd_log2] else sdd[, or_sd_hr := NA_real_]     # per SD lower, adjusted also for heart rate
  if (!is.null(po)) sdd <- rbind(sdd, rbindlist(lapply(names(ix), function(dr) data.table(cohort = "Pooled", drive = dr, index = factor(ix[[dr]], levels = ix), y = yp,
    or_sd_adj = pget(dr, "per SD lower", "age, sex")$estimate, or_sd_hr = pget(dr, "per SD lower", "age, sex, heart rate")$estimate))), fill = TRUE)
  sdd[, pooled := cohort == "Pooled"]; sdd[, yy := y + (as.numeric(factor(index, levels = rev(ix))) - 2.5) * ifelse(pooled, 0.27, 0.18)]      # the pooled row is spread wider: it carries labels
  hr_lab <- if (!is.null(po)) sdd[pooled == TRUE, .(yy, index, lab = sprintf("%s → %s", .num(or_sd_adj, 2), .num(or_sd_hr, 2)))] else NULL; xr <- max(c(sdd$or_sd_adj, sdd$or_sd_hr), na.rm = TRUE) * 1.06
  c_ <- ggplot(sdd) + pooled_band() + geom_vline(xintercept = 1, colour = "grey45", linewidth = 0.3) +
    geom_segment(aes(x = or_sd_adj, xend = or_sd_hr, y = yy, yend = yy, colour = index, linewidth = pooled), arrow = grid::arrow(length = grid::unit(1.2, "mm"), type = "closed")) +
    geom_point(data = sdd[pooled == FALSE], aes(x = or_sd_adj, y = yy, colour = index), shape = 21, fill = "white", size = 1.5, stroke = 0.5) +
    geom_point(data = sdd[pooled == TRUE], aes(x = or_sd_adj, y = yy, colour = index, fill = index), shape = 21, size = 1.8, stroke = 0.5, show.legend = FALSE) +
    { if (!is.null(hr_lab)) geom_text(data = hr_lab, aes(x = xr, y = yy, label = lab, colour = index), hjust = 0, size = 2, fontface = "bold", show.legend = FALSE) } +
    scale_linewidth_manual(values = c(`FALSE` = 0.45, `TRUE` = 0.75), guide = "none") + y_scale() + scale_x_log10(breaks = c(1, 1.25, 1.5, 2, 2.5), expand = expansion(mult = c(0.04, 0.3))) +
    scale_colour_manual(values = ci, name = NULL) + scale_fill_manual(values = ci, guide = "none") + labs(x = "Odds ratio per SD lower
(circle: age and sex; arrow: + heart rate)", y = NULL, title = "Not heart rate in disguise") + .theme_main() +
    theme(panel.grid.major.y = element_blank(), panel.grid.minor.y = element_blank(), legend.position = "bottom") + guides(colour = guide_legend(nrow = 1, override.aes = list(linewidth = 0.45)))
  # (d) the frozen score of age, sex and the two amplitudes moved to the other cohort of its setting
  keys <- c(music_to_uvaholter = "MUSIC to UVA", uvaholter_to_music = "UVA to MUSIC", vitaldb_to_mover = "VitalDB to MOVER", mover_to_vitaldb = "MOVER to VitalDB")
  tt <- rbindlist(lapply(intersect(names(keys), names(tr)), function(k) { d <- as.data.table(tr[[k]]$deltas)[base == "Age + sex" & larger == "Age + sex + two numbers"]
    p <- as.data.table(tr[[k]]$performance); data.table(dir = keys[[k]], target = ds_lab[[tr[[k]]$to]], delta = d$delta, lo = d$lo, hi = d$hi, a0 = p[model == "Age + sex"]$auroc, a1 = p[model == "Age + sex + two numbers"]$auroc) }))
  tt[, dir := factor(dir, levels = rev(keys))]; tt[, target := factor(target, levels = ds_lab)]; tt[, lab := sprintf("%.2f to %.2f", a0, a1)]
  d_ <- ggplot(tt, aes(delta, dir, colour = target, fill = target, shape = target)) + geom_vline(xintercept = 0, colour = "grey45", linewidth = 0.3) +
    geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.4, linewidth = 0.6) + geom_text(aes(x = hi, label = lab), hjust = -0.12, size = 2.1, colour = "grey30", show.legend = FALSE) +
    scale_colour_manual(values = COL_DS) + scale_fill_manual(values = COL_DS) + scale_shape_manual(values = SHAPE_DS) + guides(colour = "none", fill = "none", shape = "none") +
    scale_x_continuous(expand = expansion(mult = c(0.05, 0.6))) + labs(x = "Gain in AUROC over age and sex
(score frozen in the source cohort)", y = NULL, title = "A frozen score that travels") +
    .theme_main() + theme(panel.grid.major.y = element_blank())
  if (is.null(po)) return(patchwork::wrap_plots(a, b, c_, d_, nrow = 2) |> .tagged())
  W <- patchwork::wrap_elements
  ((W(full = a) | W(full = b)) / (c_ | d_) + patchwork::plot_layout(heights = c(1, 1.08))) |> .tagged() }

# ---- Fig 4: ladder -------------------------------------------------------------------------------------------------------------------------------
fig_main_ladder <- function(scs, pl = NULL) {
  keep <- c("Age + sex", "HRV", "SPARK all (G2+G3)", "SPARK all + HRV", "Age + sex + SPARK all", "Clinical", "Clinical + HRV", "Everything")
  lab <- c("Age + sex" = "Age and sex", "HRV" = "Conventional HRV", "SPARK all (G2+G3)" = "SPARK alone", "SPARK all + HRV" = "SPARK + HRV", "Age + sex + SPARK all" = "SPARK + age and sex", "Clinical" = "Clinical battery", "Clinical + HRV" = "Clinical + HRV", "Everything" = "Clinical + HRV + SPARK")
  grp <- c("Age + sex" = "ref", "HRV" = "hrv", "SPARK all (G2+G3)" = "spark", "SPARK all + HRV" = "combo", "Age + sex + SPARK all" = "combo", "Clinical" = "clin", "Clinical + HRV" = "clin", "Everything" = "combo")
  d <- rbindlist(lapply(names(scs), function(n) { x <- as.data.table(scs[[n]]$ladder)[label %in% keep]
    if (n == "UVA") x <- x[label != "Clinical"]      # UVA has age and sex only: its "clinical battery" is the age-and-sex model
    x[, `:=`(dataset = n, null_hi = max(scs[[n]]$perm_label$null_q95, na.rm = TRUE), group = grp[label], name = lab[label])] }))
  d[dataset == "UVA" & label == "Clinical + HRV", name := "Age and sex + HRV"]; d[dataset == "UVA" & label == "Everything", name := "Age and sex + HRV + SPARK"]
  lv <- c(rev(lab[keep]), "Age and sex + HRV", "Age and sex + HRV + SPARK"); d[, name := factor(name, levels = unique(c(lv[!(lv %in% c("Clinical + HRV", "Clinical + HRV + SPARK"))], "Clinical + HRV", "Clinical + HRV + SPARK")))]
  single <- c("Age and sex", "Clinical battery", "Conventional HRV", "SPARK alone"); combos <- c("SPARK + age and sex", "SPARK + HRV", "Age and sex + HRV", "Clinical + HRV", "Age and sex + HRV + SPARK", "Clinical + HRV + SPARK")
  d[, name := factor(as.character(name), levels = rev(c(single, combos)))]                                              # one source at a time on top, combinations below
  setting <- c(MUSIC = "heart failure", UVA = "referred cardiology", VitalDB = "surgery, Korea", MOVER = "surgery, USA")
  strips <- vapply(seq_along(scs), function(i) { n <- names(scs)[i]; sprintf("%s   %s, %s\n     n = %s, %s %s", letters[i], n, setting[[n]], format(scs[[n]]$n, big.mark = ","), format(scs[[n]]$events, big.mark = ","), if (n %in% c("VitalDB", "MOVER")) "events" else "deaths") }, "")
  names(strips) <- names(scs); d[, dataset := factor(strips[dataset], levels = strips)]
  cols <- c(ref = "#8A8A8A", hrv = COL[["hrv"]], spark = COL[["spark"]], combo = COL[["combo"]], clin = COL[["clin"]])
  hv <- d[label == "HRV", .(dataset, auroc)]; ny <- nlevels(d$name); sy <- which(levels(d$name) == "SPARK alone"); sep <- length(combos) + 0.5
  ggplot(d, aes(auroc, name, colour = group)) + geom_rect(aes(xmin = -Inf, xmax = null_hi, ymin = -Inf, ymax = Inf), fill = "grey93", colour = NA, inherit.aes = FALSE) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = sy - 0.45, ymax = sy + 0.45, fill = COL[["spark_light"]], alpha = 0.25) + geom_vline(xintercept = 0.5, colour = "grey60", linewidth = 0.3) +
    geom_vline(data = hv, aes(xintercept = auroc), colour = COL[["hrv"]], linetype = 2, linewidth = 0.35) +
    geom_hline(yintercept = sep, colour = "grey55", linewidth = 0.3) +
    geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.3, linewidth = 0.5) + facet_wrap(~dataset, nrow = 1, scales = "free_x") + scale_colour_manual(values = cols, guide = "none") +
    scale_x_continuous(breaks = seq(0.5, 0.9, 0.1)) + labs(x = "Cross-validated AUROC (95% CI)", y = NULL) + .theme_main() + theme(panel.spacing.x = grid::unit(3, "mm"), strip.clip = "off") -> p
  if (is.null(pl)) return(p)
  # (e, f) SPARK alone minus each of the two references that, like it, need no clinical work-up, in each cohort and pooled over the four (step 30), as forests with the numbers beside them.
  # The clinical battery is left out here: it needs a work-up, and with three cohorts its prediction interval spans most of the axis (it is in the text and Figure 5).
  spk <- "SPARK all (G2+G3)"; one <- function(b, title, letter, br) {
    rows <- as.data.table(pl$ladder$cohorts)[base == b & larger == spk]; po <- as.data.table(pl$ladder$pooled)[base == b & larger == spk]
    .forest_pooled(rows, po, sprintf("%s   %s", letter, title), "AUROC difference, SPARK alone minus the reference", log = FALSE, d = 3, breaks = br, head = "Difference [95% CI]", tw = 1.05, ts = 1.95) }
  e <- one("Age + sex", "SPARK alone against age and sex", "e", seq(-0.05, 0.15, 0.05)); f <- one("HRV", "SPARK alone against nine HRV indices", "f", seq(-0.1, 0.1, 0.1))
  ef <- patchwork::wrap_plots(patchwork::wrap_elements(full = e), patchwork::wrap_elements(full = f), nrow = 1); patchwork::wrap_plots(p, ef, ncol = 1, heights = c(1, 0.6)) }

# ---- Fig 5: increment -------------------------------------------------------------------------------------------------------------------------------
fig_main_increment <- function(scs, pred, ext, pl = NULL) {
  # One column per reference model, from left to right as it holds more clinical information: the gain in cross-validated AUROC when SPARK is added, in each cohort (markers side by side with their
  # intervals, no joining lines; a cohort keeps its place in every column) and pooled over the cohorts of the column (black marker of fixed size with a thicker interval; the values are printed at the top).
  # One thin dashed line joins the pooled estimates to show the trend. A dotted line marks a gain of 0.02, the reference for clinical relevance of the text.
  cols <- c("Age and sex", "Conventional\nHRV", "Clinical\nbattery", "Clinical battery\n+ HRV", "Clinical battery + HRV\n(parameters and states,\nP1 → P3)")
  want <- data.table(base = c("Age + sex", "HRV", "Clinical", "Clinical + HRV"), larger = c("Age + sex + SPARK all", "SPARK all + HRV", "Clinical + SPARK all", "Everything"), col = cols[1:4])
  d <- rbindlist(lapply(names(scs), function(n) { x <- as.data.table(scs[[n]]$ladder_deltas)[want, on = c(base_label = "base", larger_label = "larger"), nomatch = NULL]; if (!nrow(x)) return(NULL)
    if (n == "UVA") x <- x[!grepl("^Clinical", col)]; x[, .(dataset = n, col, delta, lo, hi)] }))      # UVA has no clinical battery beyond age and sex
  m13 <- function(z, n) if (is.null(z)) NULL else { z <- as.data.table(z)[base == "M1" & larger == "M3"]; data.table(dataset = n, col = cols[5], delta = z$delta_auroc, lo = z$lo, hi = z$hi) }
  d <- rbind(d, if (!is.null(pred)) data.table(dataset = "MUSIC", col = cols[5], delta = pred$primary$h1$delta_auroc, lo = pred$primary$h1$lo, hi = pred$primary$h1$hi),
             m13(ext$frozen$evaluation$deltas, "UVA"), m13(ext$refit$vitaldb$deltas, "VitalDB"), m13(ext$refit$mover$deltas, "MOVER"), fill = TRUE)
  po <- if (is.null(pl)) NULL else rbind(as.data.table(pl$ladder$pooled)[want, on = c(base = "base", larger = "larger"), nomatch = NULL][, .(col, estimate, lo, hi)],
                                         as.data.table(pl$final$four$pooled)[, .(col = cols[5], estimate, lo, hi)])
  co <- intersect(c("MUSIC", "UVA", "VitalDB", "MOVER"), unique(d$dataset)); off <- setNames(seq(-0.33, by = 0.13, length.out = length(co)), co)
  xc <- setNames(seq_along(cols), cols); d[, x := xc[col] + off[dataset]]; d[, dataset := factor(dataset, levels = co)]
  ytop <- max(c(d$hi, po$hi), na.rm = TRUE); ylab <- ytop + 0.035
  g <- ggplot(d, aes(x, delta)) + annotate("rect", xmin = xc[seq(2, length(cols), 2)] - 0.5, xmax = xc[seq(2, length(cols), 2)] + 0.5, ymin = -Inf, ymax = Inf, fill = "grey97") +
    geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.3) + geom_hline(yintercept = 0.02, colour = "grey55", linewidth = 0.3, linetype = "22") +
    annotate("text", x = length(cols) + 0.48, y = 0.02, label = "gain of 0.02", hjust = 1, vjust = -0.5, size = 2, colour = "grey40") +
    geom_linerange(aes(ymin = lo, ymax = hi, colour = dataset), linewidth = 0.45) + geom_point(aes(colour = dataset, fill = dataset, shape = dataset), size = 1.5, stroke = 0.3)
  if (!is.null(po)) { po[, x := xc[col] + 0.27]
    g <- g + geom_line(data = po, aes(x, estimate), colour = "grey45", linewidth = 0.3, linetype = "42") +
      geom_linerange(data = po, aes(x, ymin = lo, ymax = hi, y = NULL), colour = COL_DS[["Pooled"]], linewidth = 0.8) +
      geom_point(data = po, aes(x, estimate), shape = 23, size = 2.3, stroke = 0.3, colour = "white", fill = COL_DS[["Pooled"]]) +
      geom_text(data = po, aes(x = xc[col], y = ylab, label = sprintf("Pooled %s\n[%s, %s]", .num(estimate, 3), .num(lo, 3), .num(hi, 3))), vjust = 0, size = 2, lineheight = 0.9, fontface = "bold", colour = COL_DS[["Pooled"]]) }
  g + scale_x_continuous(breaks = xc, labels = names(xc), expand = expansion(add = 0.02)) + scale_y_continuous(breaks = seq(-0.04, 0.16, 0.04), labels = .tick_lab, expand = expansion(mult = c(0.03, 0.02))) +
    coord_cartesian(xlim = c(0.5, length(cols) + 0.5), ylim = c(NA, ylab + 0.03), clip = "off") +
    scale_colour_manual(values = COL_DS, name = NULL) + scale_fill_manual(values = COL_DS, name = NULL) + scale_shape_manual(values = SHAPE_DS, name = NULL) +
    labs(x = "SPARK added to (more clinical information to the right →)", y = "Gain in cross-validated AUROC (95% CI)", title = NULL) + .theme_main() +
    theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(), legend.position = "bottom", axis.title.x = element_text(size = 6.5, colour = "grey30", margin = margin(t = 3))) +
    guides(colour = guide_legend(nrow = 1, override.aes = list(size = 2))) }

# ---- Fig S: features -------------------------------------------------------------------------------------------------------------------------------
fig_main_features <- function(scs, top = 12L) {
  u <- rbindlist(lapply(names(scs), function(n) { x <- as.data.table(scs[[n]]$univariable); x[, dataset := n]; x }), fill = TRUE); u[, dataset := factor(dataset, levels = names(scs))]
  nice <- c(log_sd_s_med = "SD_s, median (sympathetic-like)", log_sd_p_med = "SD_p, median (vagal-like)", post_to_stationary_s_med = "Uncertainty of x_s", post_to_stationary_p_med = "Uncertainty of x_p", log_lambda_p_med = "Variance ratio, median", log_lambda_p_sd = "Variance ratio, variability", log_tau_s_sd = "tau_s, variability", log_tau_p_sd = "tau_p, variability", log_sd_p_sd = "SD_p, variability", log_sd_s_sd = "SD_s, variability", slope_log_sd_p_per_h = "Trend of SD_p", slope_log_sd_s_per_h = "Trend of SD_s", circ_amp_log_sd_p = "Circadian amplitude of SD_p", circ_amp_hr = "Circadian amplitude of heart rate", logsdp_rest_minus_active = "SD_p, rest minus active", log_tau_p_med = "tau_p, median", log_tau_s_med = "tau_s, median",
    log_jitter_sd = "RR jitter, variability", log_jitter_med = "RR jitter, median", exceed_s_med = "Excursions of x_s", exceed_p_med = "Excursions of x_p", cor_xp_xs_med = "Correlation x_p, x_s",
    sdnn_ms_med = "SDNN", rmssd_ms_med = "RMSSD", lf_ms2_med = "LF power", dfa_alpha1_med = "DFA alpha1", mean_hr_med = "Mean heart rate", hf_ms2_med = "HF power", lf_hf_med = "LF/HF", pnn50_med = "pNN50", sampen_med = "Sample entropy")
  sp <- u[block %in% c("G2", "G3"), .(s = mean(abs(auroc - 0.5))), by = feature][order(-s)][seq_len(top), feature]; hr <- c("sdnn_ms_med", "rmssd_ms_med", "lf_ms2_med", "dfa_alpha1_med")
  d <- u[feature %in% c(sp, hr)]; d[, label := ifelse(feature %in% names(nice), nice[feature], feature)]; d[, kind := ifelse(feature %in% hr, "Conventional HRV", "SPARK")]
  ord <- d[kind == "SPARK", .(s = mean(abs(auroc - 0.5))), by = label][order(s)]$label; d[, label := factor(label, levels = c(rev(nice[hr]), ord))]
  d[, mark := ifelse(!is.na(q_clinical) & q_clinical < 0.05, "*", ifelse(!is.na(q_age_sex) & q_age_sex < 0.05, "+", ""))]
  nh <- length(hr); ns <- length(unique(d[kind == "SPARK"]$label))
  ggplot(d, aes(dataset, label, fill = auroc)) + geom_tile(colour = "white", linewidth = 0.6) + geom_text(aes(label = sprintf("%.2f%s", auroc, mark)), size = 2.2, colour = COL[["ink"]]) +
    geom_hline(yintercept = nh + 0.5, colour = "grey30", linewidth = 0.35) +
    annotate("text", x = 0.42, y = c(nh / 2 + 0.5, nh + ns / 2 + 0.5), label = c("Conventional HRV", "SPARK"), angle = 90, size = 2.4, fontface = "bold", colour = c(COL[["hrv"]], COL[["spark"]])) +
    scale_fill_gradient2(low = "#2B6CB0", mid = "#F7F7F2", high = COL[["spark"]], midpoint = 0.5, limits = c(0.3, 0.7), oob = scales::squish, name = "AUROC of the feature alone",
                         guide = guide_colourbar(title.position = "top", barwidth = grid::unit(40, "mm"), barheight = grid::unit(2.5, "mm"))) +
    scale_x_discrete(position = "top", expand = expansion(add = c(0.75, 0))) + labs(x = NULL, y = NULL) + coord_cartesian(clip = "off") +
    .theme_main() + theme(panel.grid.major = element_blank(), axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x = element_text(face = "bold", colour = COL[["ink"]], size = 7)) }
