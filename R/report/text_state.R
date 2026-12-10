# ==============================================================================
# R/report/text_state.R -- text, table and figure of the response to the surgical incision (steps 27 and 28: results/state_response.rds, results/state_trajectories.rds).
#   sr_n(), sr_med(), sr_or(), sr_lrt(), sr_auc(), sr_dl(), sr_rho(), tj_med(), tj_cross()   numbers for the text, "[PENDING]" when the result is missing
#   tbl_state(sr)                                                       Table 6: gain from the STATE descriptors, by outcome
#   fig_state_response(sr, tj)                                          Figure 6: what is measured, the response by outcome, odds ratios and the change in AUROC
# ==============================================================================
.EDGE_REST <- sqrt(-2 * log(0.001))                                               # the edge of rest of the descriptors, DELTA_MODEL of R/features/state_descriptors.R (the report does not load the feature code)
.sr_keys <- c(dmax = 1L, trec = 2L, preturn = 3L)
.sr_out <- function(sr, outcome) if (is.null(sr)) NULL else if (outcome == "composite") sr$composite else sr$complications[[outcome]]
sr_n <- function(sr) if (is.null(sr)) "[PENDING]" else sprintf("%s patients, %s events", format(sr$n, big.mark = ","), format(sr$events, big.mark = ","))

#' Median (quartiles) of one descriptor in patients without ("no_event") or with ("event") the outcome.
sr_med <- function(sr, key = c("dmax", "trec", "preturn"), group = c("no_event", "event")) { key <- match.arg(key); group <- match.arg(group); if (is.null(sr)) return("[PENDING]"); r <- sr$descriptors[.sr_keys[[key]]]
  f <- function(x) switch(key, dmax = sprintf("%.1f", x), trec = sprintf("%.0f", x), preturn = sprintf("%.2f", x)); sprintf("%s (%s to %s)", f(r[[paste0(group, "_med")]]), f(r[[paste0(group, "_q1")]]), f(r[[paste0(group, "_q3")]])) }

#' Odds ratio per standard deviation of a descriptor, adjusted for "none", "age and sex" or "age, sex and the two amplitudes".
sr_or <- function(sr, key = c("dmax", "trec", "preturn"), adj = "age, sex and the two amplitudes", ci = TRUE) { key <- match.arg(key); if (is.null(sr)) return("[PENDING]"); r <- sr$odds_per_sd[descriptor == sr$descriptors$descriptor[.sr_keys[[key]]] & adjusted_for == adj]
  if (!nrow(r)) "[PENDING]" else if (ci) sprintf("%.2f (95%% CI %.2f to %.2f)", r$or, r$lo, r$hi) else sprintf("%.2f", r$or) }

sr_lrt <- function(sr, adj = "age and sex") { if (is.null(sr)) return("[PENDING]"); r <- sr$lrt[adjusted_for == adj]; if (!nrow(r)) "[PENDING]" else sprintf("chi-square %.1f on %d df, P %s", r$lr_chisq, r$df, if (r$p < 0.001) "<0.001" else sprintf("%.3f", r$p)) }
sr_auc <- function(sr, model, outcome = "composite", d = 3) { o <- .sr_out(sr, outcome); if (is.null(o)) return("[PENDING]"); m <- model; r <- o$performance[model == m]; if (!nrow(r)) "[PENDING]" else sprintf("%.*f", d, r$auroc) }
sr_dl <- function(sr, base, larger, outcome = "composite", d = 3) { o <- .sr_out(sr, outcome); if (is.null(o)) return("[PENDING]"); b <- base; l <- larger; r <- o$deltas[base == b & larger == l]
  if (!nrow(r)) "[PENDING]" else sprintf("%.*f (95%% CI %.*f to %.*f)", d, round(r$delta, d) + 0, d, round(r$lo, d) + 0, d, round(r$hi, d) + 0) }
sr_rho <- function(sr, key = c("dmax", "trec", "preturn"), drive = c("log_sd_p", "log_sd_s")) { key <- match.arg(key); drive <- match.arg(drive); if (is.null(sr)) "[PENDING]" else sprintf("%.2f", sr$spearman[.sr_keys[[key]]][[drive]]) }

#' Table 6: for the composite outcome and each complication, the AUROC of the three descriptors alone and the change when they are added to age and sex, to age, sex and the two amplitudes and to the clinical battery with HRV and SPARK.
tbl_state <- function(sr) { if (is.null(sr)) return(NULL); f <- function(o, b, l) { r <- o$deltas[base == b & larger == l]; if (nrow(r)) sprintf("%.3f (%.3f, %.3f)", round(r$delta, 3) + 0, round(r$lo, 3) + 0, round(r$hi, 3) + 0) else "–" }
  rows <- c(list(sr$composite), unname(sr$complications)); short <- c(composite = "Death or ICU stay (composite)", aki = "Acute kidney injury", anaemia = "Severe anaemia", liver = "Liver injury", icu2 = "ICU stay of 2 days or more", stay14 = "Hospital stay of 14 days or more")
  rbindlist(lapply(rows, function(o) data.table(Outcome = short[[o$name]], `n (events)` = sprintf("%s (%s)", format(o$n, big.mark = ","), o$events), `STATE alone` = sprintf("%.3f", o$performance[model == "STATE"]$auroc),
    `To age, sex` = f(o, "Age + sex", "Age + sex + STATE"), `To age, sex, amplitudes` = f(o, "Age + sex + two numbers", "Age + sex + two numbers + STATE"),
    `To clinical, HRV, SPARK` = f(o, "Clinical + HRV + SPARK", "Clinical + HRV + SPARK + STATE")))) }

#' Figure 6, four panels that read in order: (a) what is measured, on two example patients (the distance of the two drives from their resting region, the windows in which Dmax and Trec are read);
#' (b) the median response of patients with and without the outcome; (c) odds ratio per SD of each descriptor under three adjustments; (d) the change in AUROC when the descriptors are added, composite outcome.
fig_state_response <- function(sr, tj) {
  win <- function(g, top = TRUE) g + annotate("rect", xmin = -10, xmax = -2, ymin = -Inf, ymax = Inf, fill = "#EEF3F8") + annotate("rect", xmin = 0, xmax = 5, ymin = -Inf, ymax = Inf, fill = "grey91") +
    annotate("rect", xmin = 5, xmax = 14, ymin = -Inf, ymax = Inf, fill = "grey97") + geom_vline(xintercept = 0, colour = "grey30", linewidth = 0.3) +
    geom_hline(yintercept = .EDGE_REST, linetype = "22", colour = "grey40", linewidth = 0.3)
  xs <- scale_x_continuous(breaks = c(-10, -5, 0, 5, 10, 14), labels = c("-10", "-5", "0", "5", "10", "14"))
  # (a) the two example patients: the distance traces with the windows labelled, and the values of the two descriptors (as analysed: median over draws of the states)
  ex <- rbindlist(lapply(names(tj$examples), function(nm) { x <- tj$examples[[nm]]; if (is.null(x)) NULL else x[, .(tm = t / 60, d, who = nm, trec = trec[1], dmax = dmax[1])] }))
  ex[, who := factor(who, levels = c("no return", "quick return"))]; ce <- c(`no return` = "#1B1B1B", `quick return` = "#8A8A8A")
  ytop <- max(ex$d, na.rm = TRUE) * 1.32                                         # the labels of the two traces sit where nothing is drawn: above the rising trace, and under the flat one
  lab <- ex[, .(txt = sprintf(c(`no return` = "Did not return\nDmax %.1f, Trec %s", `quick return` = "Stayed near rest: Dmax %.1f, Trec %s")[[as.character(who[1])]], dmax[1],
    if (trec[1] >= 540) "> 540 s" else sprintf("%.0f s", trec[1]))), by = who]
  lab[, `:=`(tm = ifelse(who == "no return", 8.6, 14.6), d = ifelse(who == "no return", 0.7 * ytop, 0.25), vj = ifelse(who == "no return", 0.5, 0))]
  a <- win(ggplot(ex, aes(tm, d, colour = who))) + geom_line(linewidth = 0.4, na.rm = TRUE) +
    geom_text(data = lab, aes(x = tm, y = d, label = txt, vjust = vj), hjust = 1, size = 2, lineheight = 0.9) +
    annotate("text", x = c(-6, 2.5, 5.3), y = ytop, vjust = 1, hjust = c(0.5, 0.5, 0), size = 1.95, lineheight = 0.9, colour = "grey25",
             label = c("Rest window\n(sets the scale)", "Dmax\n(largest\ndistance)", "Trec: time until the distance is\nback under the edge for 15 s\n(horizon 540 s)")) +
    annotate("text", x = 14.6, y = .EDGE_REST, label = "edge of rest", hjust = 1, vjust = -0.5, size = 1.95, colour = "grey30") +
    scale_colour_manual(values = ce, guide = "none") + xs + coord_cartesian(xlim = c(-10, 15), ylim = c(0, ytop), expand = FALSE) +
    labs(x = "Minutes from the skin incision", y = "Distance from rest (resting SDs)", title = "What is measured", subtitle = "Distance of the two drives from their resting region in two patients") + .theme_main()
  # (b) median response by outcome
  cols <- c(`without the outcome` = "#2E6DA4", `with the outcome` = "#B2182B"); cv <- copy(tj$curves); cv[, tm := t / 60]; cv[, group := factor(group, levels = names(cols))]
  nn <- if (is.null(tj$shares)) NULL else setNames(tj$shares$n, tj$shares$group); lg <- if (is.null(nn)) names(cols) else sprintf("%s (n = %d)", names(cols), nn[names(cols)])
  b <- win(ggplot(cv, aes(tm, median, colour = group, fill = group))) + geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.22, colour = NA, na.rm = TRUE) + geom_line(linewidth = 0.5, na.rm = TRUE) +
    scale_colour_manual(values = cols, labels = lg, name = NULL) + scale_fill_manual(values = cols, labels = lg, name = NULL) + xs + coord_cartesian(xlim = c(-10, 15), ylim = c(0, NA), expand = FALSE) +
    labs(x = "Minutes from the skin incision", y = "Distance from rest (resting SDs)", title = "Response by outcome", subtitle = "Median (95% CI): with the outcome, the drives stayed further from rest") + .theme_main() +
    theme(legend.position = "inside", legend.position.inside = c(0.01, 0.99), legend.justification = c(0, 1), legend.background = element_rect(fill = "white", colour = NA), legend.direction = "vertical")
  # (c) odds ratio per SD of each descriptor, three adjustments
  dn <- setNames(c("Time to return (Trec)", "Return within 540 s (Preturn)", "Largest distance (Dmax)"), sr$descriptors$descriptor[c(2, 3, 1)])
  adj <- c(none = "none", `age and sex` = "age, sex", `age, sex and the two amplitudes` = "age, sex, amplitudes")
  o <- as.data.table(sr$odds_per_sd)[adjusted_for %in% names(adj) & descriptor %in% names(dn)]; o[, row := factor(dn[descriptor], levels = rev(dn))]; o[, adj := factor(adj[adjusted_for], levels = adj)]
  pa <- c("grey62", "grey38", "#1B1B1B")
  cc <- ggplot(o, aes(or, row, colour = adj, shape = adj)) + scale_y_discrete() + geom_vline(xintercept = 1, colour = "grey40", linewidth = 0.3) +
    geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = -0.6), size = 0.22, linewidth = 0.45, fill = "white") +
    annotate("text", x = c(0.97, 1.03), y = 3.55, label = c("← lower risk", "higher risk →"), hjust = c(1, 0), size = 1.95, colour = "grey35") +
    scale_x_log10(breaks = c(0.7, 0.8, 0.9, 1, 1.1, 1.2, 1.3), labels = .tick_lab) + scale_colour_manual(values = setNames(pa, adj), name = "Adjusted for") + scale_shape_manual(values = setNames(c(21, 17, 15), adj), name = "Adjusted for") +
    coord_cartesian(ylim = c(0.6, 3.7)) + labs(x = "Odds ratio of the outcome per SD (95% CI)", y = NULL, title = "Association with the outcome", subtitle = "A slower return went with a higher risk; the size of the departure did not") +
    .theme_main() + theme(panel.grid.major.y = element_blank(), legend.position = "bottom", legend.direction = "horizontal", legend.title.position = "left", legend.key.width = grid::unit(3, "mm"))
  # (d) change in AUROC, composite outcome, every reference model of the analysis
  ref <- c(`Age + sex` = "Age and sex", HRV = "Conventional HRV", SPARK = "SPARK", `Age + sex + two numbers` = "Age, sex and two amplitudes", `Age + sex + SPARK` = "Age, sex and SPARK", `Clinical + HRV + SPARK` = "Clinical + HRV + SPARK")
  dd <- as.data.table(sr$composite$deltas)[base %in% names(ref) & larger == paste(base, "+ STATE")]; dd[, row := factor(ref[base], levels = rev(ref))]
  d <- ggplot(dd, aes(delta, row)) + scale_y_discrete() + geom_vline(xintercept = 0, colour = "grey40", linewidth = 0.3) + geom_vline(xintercept = 0.02, colour = "grey55", linewidth = 0.3, linetype = "22") +
    annotate("text", x = 0.02, y = length(ref) + 0.45, label = "gain of 0.02", hjust = -0.08, size = 1.95, colour = "grey40") +
    geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.22, linewidth = 0.45, colour = COL[["ink"]], shape = 23, fill = COL[["ink"]]) +
    geom_text(aes(x = Inf, label = sprintf("%s [%s, %s]", .num(delta, 3), .num(lo, 3), .num(hi, 3))), hjust = 1.02, size = 2, colour = "grey20") +
    scale_x_continuous(breaks = seq(-0.01, 0.03, 0.01), labels = .tick_lab, expand = expansion(mult = c(0.04, 0.85))) + coord_cartesian(ylim = c(0.6, length(ref) + 0.6)) +
    labs(x = "Change in cross-validated AUROC (95% CI)", y = NULL, title = "Added discrimination", subtitle = "Death or ICU stay, descriptors added to each model: no measurable gain") +
    .theme_main() + theme(panel.grid.major.y = element_blank())
  patchwork::wrap_plots(a, b, patchwork::free(cc), patchwork::free(d), ncol = 2) |> .tagged() }     # free(): the long row labels below do not push the axes of the panels above

#' Seconds after the incision from which the median distance of the group with or without the outcome stays above the edge of rest up to the end of the curve (step 28), as "70".
tj_cross <- function(tj, group = c("with", "without")) { group <- match.arg(group); if (is.null(tj)) return("[PENDING]"); cv <- as.data.frame(tj$curves); z <- cv[cv$group == paste(group, "the outcome") & cv$t >= 0, ]
  below <- which(!(z$median > .EDGE_REST)); if (!nrow(z) || length(below) == nrow(z)) "[PENDING]" else sprintf("%.0f", z$t[if (length(below)) max(below) + 1L else 1L]) }

#' Median distance from rest (stationary SD) at `t` seconds from the incision in the group with or without the outcome (step 28), as "5.9".
tj_med <- function(tj, group = c("with", "without"), at = 450) { group <- match.arg(group); if (is.null(tj)) return("[PENDING]"); cv <- as.data.frame(tj$curves); r <- cv[cv$group == paste(group, "the outcome") & cv$t == at, ]
  if (!nrow(r)) "[PENDING]" else sprintf("%.1f", r$median) }
