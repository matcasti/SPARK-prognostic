# ==============================================================================
# R/report/supplement.R -- table helpers of the supplementary material: one number format, readable column names, automatic table numbers.
#   supp_table()   a result table as markdown with its caption ("Table S<n>. ..."), the number taken from the order of appearance
#   tn()           the number of a table already shown ("S7"), for cross-references in later text
#   supp_figure()  a figure of figures/ with its caption ("Figure S<n>. ..."), numbered in order of appearance; fn() gives its number
#   supp_stack()   several result tables one under the other with a leading column that names each
#   supp_wide()    several result tables side by side, joined on a key, one text column per table (the name of the key column is `name`)
#   supp_repo()    a detail table kept in the repository and not printed (results/aggregate/); supp_repo_index() lists them all in one table at the end, so that every result stays reported
# Numbers: counts as integers, p and q values as <0.001 or three decimals, everything else with `digits` decimals; missing values as an en dash; model names M0-M4 are shown as P0-P4.
# ==============================================================================
suppressPackageStartupMessages(library(data.table))
.supp <- new.env(); .supp$n <- 0L; .supp$keys <- list(); .supp$nf <- 0L; .supp$figs <- list(); .supp$repo <- list()
supp_reset <- function() { .supp$n <- 0L; .supp$keys <- list(); .supp$nf <- 0L; .supp$figs <- list(); .supp$repo <- list(); invisible(NULL) }
tn <- function(key) { k <- .supp$keys[[key]]; if (is.null(k)) "S?" else paste0("S", k) }

.pretty_names <- c(spark = "SPARK model", model = "Model", label = "Feature set", n_features = "Features", has_spark = "Contains SPARK", auroc = "AUROC", auprc = "AUPRC", brier = "Brier", cal_slope = "Calibration slope",
  cal_intercept = "Calibration intercept", oe = "O/E", c_index = "C-index", auroc_1y = "AUROC 1 y", auroc_2y = "AUROC 2 y", auroc_3y = "AUROC 3 y", delta = "Difference", delta_auroc = "Difference in AUROC",
  delta_cindex = "Difference in C-index", base = "Reference", larger = "Compared", base_label = "Reference", larger_label = "Compared", null_mean = "Null, mean", null_q95 = "Null, 95th percentile",
  observed_gain = "Observed gain", n_models = "Models", n_required = "Patients required", events_required = "Events required", n_available = "Patients available", events_available = "Events available",
  epp_available = "Events per parameter", or_per_sd = "OR per SD", or_age_sex = "OR, adjusted for age and sex", or_clinical = "OR, adjusted for clinical battery", q_wilcoxon = "q",
  q_age_sex = "q, adjusted for age and sex", q_clinical = "q, adjusted for clinical battery", p_wilcoxon = "P (Wilcoxon)", n_patients = "Patients", n_blocks = "Blocks", icc_all_blocks = "ICC, all blocks",
  icc_adjacent_pair = "ICC, adjacent blocks", icc_first_vs_second_half = "ICC, first vs second half", sem = "SEM", nb_m3 = "Net benefit P3", nb_m1 = "Net benefit P1", nb_all = "Net benefit, treat all",
  auroc_base = "AUROC, reference", auroc_larger = "AUROC, compared", threshold = "Risk threshold", training_median = "Training median", term = "Term", coefficient = "Coefficient",
  brier_recalibrated = "Brier, recalibrated", dataset = "Dataset", blocks = "Blocks", valid_share = "Valid blocks (share)", converged_share = "Converged fits (share)", block_fit_median_s = "Fit time per block, median (s)",
  block_fit_p90_s = "Fit time per block, 90th percentile (s)", cpu_min_per_recording_median = "CPU per recording, median (min)", eligible_window_share = "Patients with an eligible window (share)",
  log_rmssd = "Change in log RMSSD", log_sd_p_med = "Change in log SD_p", same_sign = "Same sign", group = "Group", feature = "Feature", vs = "Against", subgroup = "Subgroup", level = "Level",
  events = "Events", patients = "Patients", deaths = "Deaths", auroc_without = "AUROC without the group", auroc_full = "AUROC, full model", delta_full_minus_without = "Full minus without",
  auroc_gbm = "AUROC, boosted trees", auroc_elastic_net = "AUROC, elastic net", auroc_m3 = "AUROC, P3", auroc_m3_quality = "AUROC, P3 with quality variables", removed = "Group removed", freq = "Recordings",
  mean_change = "Mean change", threshold_sens = "Sensitivity", lr_chisq = "Likelihood-ratio chi-square", df = "df", ppv = "PPV", sens = "Target sensitivity", slope_ok = "Slope within target",
  intercept_ok = "Intercept within target", net_benefit_mean_gain = "Mean net benefit gain", net_benefit_positive_share = "Share of thresholds with a positive gain", or_halving = "OR for halving", or_halving_adj = "OR for halving, adjusted", or_sd_adj = "OR per SD lower of the log value, adjusted", or_halving_adj_hr = "OR for halving, adjusted also for heart rate", or = "OR", or_adj = "OR, adjusted", dz = "Standardised change", expected_direction = "Expected direction", r = "Rank partial correlation", n = "n", lo = "Lower", hi = "Upper", p = "P")

#' Readable column name: from the dictionary above, else the name with underscores as spaces and a capital first letter.
supp_names <- function(x) vapply(x, function(n) if (!is.na(.pretty_names[n])) .pretty_names[[n]] else { s <- gsub("_", " ", n); s <- paste0(toupper(substring(s, 1, 1)), substring(s, 2)); s <- gsub("\\bAuroc\\b", "AUROC", s); gsub("\\bCpu\\b", "CPU", s) }, "", USE.NAMES = FALSE)

.sfmt_num <- function(x, digits) ifelse(is.na(x), "–", formatC(round(x, digits) + 0, format = "f", digits = digits))
.sfmt_p <- function(x) ifelse(is.na(x), "–", ifelse(x < 0.001, "<0.001", formatC(x, format = "f", digits = 3)))
.sfmt_int <- function(x) ifelse(is.na(x), "–", formatC(x, format = "d", big.mark = ","))

#' Format a result table for printing. `ci` is a list of c(est = , lo = , hi = ) column names merged into "est (lo to hi)"; `sep` is the word between the bounds.
supp_format <- function(d, ci = NULL, digits = 3L, sep = " to ") {
  d <- copy(as.data.table(d)); left <- !vapply(d, is.numeric, NA)
  for (cl in intersect(c("model", "base", "larger", "reference", "spark", "comparison"), names(d))) if (is.character(d[[cl]])) set(d, j = cl, value = gsub("\\bM([0-5])\\b", "P\\1", d[[cl]]))
  for (s in ci) { v <- ifelse(is.na(d[[s[["est"]]]]), "–", sprintf("%s (%s%s%s)", formatC(round(d[[s[["est"]]]], digits) + 0, format = "f", digits = digits), formatC(round(d[[s[["lo"]]]], digits) + 0, format = "f", digits = digits), sep, formatC(round(d[[s[["hi"]]]], digits) + 0, format = "f", digits = digits)))
    set(d, j = s[["est"]], value = v); d[, c(s[["lo"]], s[["hi"]]) := NULL]; left <- left[names(left) %in% names(d)]; left[s[["est"]]] <- FALSE }
  for (cl in names(d)) { x <- d[[cl]]
    if (is.logical(x)) set(d, j = cl, value = ifelse(is.na(x), "–", ifelse(x, "yes", "no")))
    else if (is.numeric(x)) set(d, j = cl, value = if (grepl("^(p|q)(_|$)", cl)) .sfmt_p(x) else if (all(is.na(x) | x == round(x))) .sfmt_int(x) else .sfmt_num(x, digits))
    else if (is.character(x) || is.factor(x)) { x <- as.character(x); x[is.na(x) | x == "NA"] <- "–"; set(d, j = cl, value = x) } }
  align <- ifelse(left[names(d)], "l", "r"); align[is.na(align)] <- "r"
  list(table = setNames(d, supp_names(names(d))), align = unname(align)) }

#' Pipe table with column widths set from the content: pandoc takes the relative widths from the number of dashes in the separator row, so a column is as wide as its longest cell (at most 45
#' characters) and never narrower than its longest header word (two characters of margin in both cases). Without this a short first column is squeezed and its words are hyphenated.
.supp_md <- function(d, cap, align) {
  esc <- function(x) gsub("|", "\\|", as.character(x), fixed = TRUE); cells <- lapply(d, esc); hdr <- esc(names(d))
  w <- vapply(seq_along(d), function(j) max(min(max(nchar(cells[[j]]), 0L), 45L), max(nchar(strsplit(hdr[j], " ")[[1]])) + 1L, 11L), 1L)
  if (sum(w) + length(w) + 1L < 80L) w <- ceiling(w * 80 / sum(w))           # pandoc only uses the dashes as relative widths when some line exceeds 72 characters; short tables would otherwise get automatic widths and hyphenated words
  sep <- paste0("|", paste(mapply(function(a, wj) if (a == "r") paste0(strrep("-", wj - 1L), ":") else paste0(":", strrep("-", wj - 1L)), align, w), collapse = "|"), "|")
  rows <- if (nrow(d)) paste0("| ", do.call(paste, c(unname(cells), sep = " | ")), " |") else character()
  knitr::asis_output(paste0("\n\n**", cap, "**\n\n", paste(c(paste0("| ", paste(hdr, collapse = " | "), " |"), sep, rows), collapse = "\n"), "\n\n")) }

#' A table of the supplement with an automatic number. `d` NULL or empty gives a visible placeholder, never a silent gap. `cap` has no number.
supp_table <- function(key, d, cap, ci = NULL, digits = 3L, sep = " to ", align = NULL) {
  if (is.null(d) || (is.data.frame(d) && !nrow(d))) return(knitr::asis_output(paste0("\n\n[PENDING: ", cap, "]\n\n")))
  .supp$n <- .supp$n + 1L; .supp$keys[[key]] <- .supp$n
  f <- supp_format(d, ci = ci, digits = digits, sep = sep); .supp_md(f$table, sprintf("Table S%d. %s", .supp$n, cap), if (is.null(align)) f$align else align) }

#' Tables one under the other: `l` is a named list (the name goes into the first column, called `idcol`); NULL entries are skipped.
supp_stack <- function(l, idcol = "Cohort") rbindlist(lapply(l[!vapply(l, function(x) is.null(x) || !nrow(as.data.table(x)), NA)], as.data.table), idcol = idcol, fill = TRUE)

#' Tables side by side: `l` is a named list of tables that share the column `key`; `value(dt)` returns the text shown for each row of one table. One column per list entry, rows in the order of the first table.
supp_wide <- function(l, key, value, name = "Comparison") {
  l <- l[!vapply(l, is.null, NA)]; out <- NULL
  for (nm in names(l)) { x <- as.data.table(l[[nm]]); k <- if (is.function(key)) key(x) else do.call(paste, c(x[, key, with = FALSE], sep = " → "))
    cur <- data.table(.key = k, v = value(x)); setnames(cur, "v", nm); out <- if (is.null(out)) cur else merge(out, cur, by = ".key", all = TRUE, sort = FALSE) }
  setnames(out, ".key", name); out }

#' A supplementary figure: the image, then a bold caption with the next figure number. `file` is a file of manuscript/figures/.
supp_figure <- function(key, file, cap) { .supp$nf <- .supp$nf + 1L; .supp$figs[[key]] <- .supp$nf
  knitr::asis_output(sprintf("\n\n![](figures/%s){width=100%%}\n\n**Figure S%d.** %s\n\n", file, .supp$nf, cap)) }
fn <- function(key) { k <- .supp$figs[[key]]; if (is.null(k)) "Figure S?" else paste0("Figure S", k) }

#' A detail table that is not printed but kept in the repository as CSV (results/aggregate/<result>/<table>.csv, written by step 21 from the same result objects): `what` says what it holds, `files`
#' where it is (a path below results/aggregate/, wildcards allowed) and `summary` where the printed document or the main text summarises it. Nothing is printed here; supp_repo_index() lists them.
supp_repo <- function(what, files, summary = "") { code <- paste0("`", strsplit(files, "; ", fixed = TRUE)[[1]], "`", collapse = "; ")      # code font: wildcards (*) must not turn into italics
  .supp$repo[[length(.supp$repo) + 1L]] <- data.table(Content = what, `Summarised in` = summary, `File in the repository` = code); invisible(NULL) }
#' The table of the detail tables kept in the repository, in the order in which they would have appeared.
supp_repo_index <- function(cap) { if (!length(.supp$repo)) return(invisible(NULL)); supp_table("repo_index", rbindlist(.supp$repo), cap) }
