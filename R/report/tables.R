# ==============================================================================
# R/report/tables.R -- the tables of the paper as functions of the saved results (aggregates only; same rule as text.R: nothing typed by hand).
#   tbl_characteristics()  Table 1  baseline variables of an analysis set, overall and by outcome (median and quartiles, or n and %), with the share missing
#   tbl_ladder()           Table 2  cross-validated AUROC of every named feature set with its interval, the Brier score and the paired difference against a reference
# ==============================================================================
.fmt_num <- function(x) { x <- x[!is.na(x)]; if (!length(x)) return("-"); q <- quantile(x, c(0.5, 0.25, 0.75)); d <- if (max(abs(q)) >= 100) 0 else if (max(abs(q)) >= 10) 1 else 2; sprintf(paste0("%.", d, "f (%.", d, "f to %.", d, "f)"), q[1], q[2], q[3]) }
.fmt_bin <- function(x) { x <- x[!is.na(x)]; if (!length(x)) return("-"); sprintf("%s (%.0f%%)", format(sum(x == 1), big.mark = ","), 100 * mean(x == 1)) }

#' @param at one element of the analysis_table result (list(table, groups)); @param groups_show feature groups to describe (default G0).
tbl_characteristics <- function(at, groups_show = "G0", outcome_label = "death within 3 years") {
  tab <- as.data.table(at$table); cols <- names(at$groups)[at$groups %in% groups_show]; cols <- cols[cols %in% names(tab)]
  one <- function(x, f) if (all(x[!is.na(x)] %in% c(0, 1))) .fmt_bin(f(x)) else .fmt_num(f(x))
  rows <- rbindlist(lapply(cols, function(cl) { x <- tab[[cl]]; bin <- all(x[!is.na(x)] %in% c(0, 1)); fm <- if (bin) .fmt_bin else .fmt_num
    data.table(variable = paste0(cl, if (bin) ", n (%)" else ", median (quartiles)"), overall = fm(x), died = fm(x[tab$y == 1]), alive = fm(x[tab$y == 0]), missing = sprintf("%.0f%%", 100 * mean(is.na(x)))) }))
  head <- data.table(variable = "Patients", overall = format(nrow(tab), big.mark = ","), died = format(sum(tab$y == 1), big.mark = ","), alive = format(sum(tab$y == 0), big.mark = ","), missing = "")
  out <- rbind(head, rows); setnames(out, c("variable", "overall", "died", "alive", "missing"), c("Variable", "Overall", paste("With", outcome_label), "Without", "Missing")); out[] }

tbl_ladder <- function(sc, reference = "Clinical + HRV") {
  if (is.null(sc)) return(NULL); l <- as.data.table(sc$ladder); d <- as.data.table(sc$ladder_deltas)
  l[, `AUROC (95% CI)` := sprintf("%.3f (%.3f to %.3f)", auroc, lo, hi)]; l[, Brier := sprintf("%.3f", brier)]
  out <- l[, .(`Feature set` = label, Features = n_features, `AUROC (95% CI)`, Brier)]
  if (reference %in% l$label) { b <- l[label == reference, auroc]; out[, `Difference in AUROC from the reference` := sprintf("%+.3f", round(l$auroc - b, 3) + 0)] }   # + 0: never a negative zero
  out[] }
