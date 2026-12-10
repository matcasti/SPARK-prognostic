# ==============================================================================
# tools/data/prep_castrr.R -- CAST RR Interval Sub-Study (PhysioNet crisdb): beat annotations of 24-h Holter recordings of post-infarction patients, one
# baseline record (suffix a, no drug) and one on-drug record (suffix b) per patient; folders e (encainide), f (flecainide), m (moricizine). Used for
# RESPONSIVENESS only: outcomes are not in the download.
#   Rscript tools/data/prep_castrr.R [--limit=N] [--merge] [--out=data/castrr]
# Per record: the annotated beats (N normal; V, A and other labels ectopic; Q unclassifiable; | artefact) -> normal-to-normal intervals (both beats N,
# consecutive, 0.25-2.5 s) exactly as the UVA adapter; <out>/<record>.csv with time (s from the first beat) and rri; QC fields as UVA (n_beats, duration_h,
# frac_ectopic from the labels, valid_frac, max_gap_s) plus pair (patient id), drug (folder), medication and age range from the header comments and the
# clock start of the first beat. Resumable: a record with a QC file in <out>/qc/ is skipped; --merge only rebuilds <out>/prep_qc.csv.
# The files are written as the earlier Python version wrote them (CRLF, four decimals; the QC table with shortest round-trip decimals): every RR file is
# byte-identical; in the QC table only valid_frac of the 17 records whose sampling rate is not a power of two (125.44 Hz) differs, in the 16th
# significant digit (R sums in extended precision, numpy pairwise; at most 2.2e-16, no record changes side of the 0.8 limit).
# ==============================================================================
source("R/io/wfdb_annotations.R")
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) { a <- grep(paste0("^--", name, "="), args, value = TRUE); if (length(a)) sub("^[^=]*=", "", a[1]) else default }
raw <- "data-raw/castrr"; out <- opt("out", "data/castrr")
EXCLUDED <- c("|", "~", "+", "\"", "x", "!")                     # artefact or non-beat marks
DRUG <- c(e = "encainide", f = "flecainide", m = "moricizine")

write_crlf <- function(lines, path) { con <- file(path, "wb"); on.exit(close(con)); writeLines(lines, con, sep = "\r\n") }   # binary mode: no newline translation
py_repr <- function(v) {   # as Python's repr: the shortest decimal that reads back to the same number (checked with C's correctly rounded strtod), ".0" on whole numbers
  out <- rep("", length(v)); ok <- which(!is.na(v)); x <- v[ok]
  parse_exact <- function(s) jsonlite::fromJSON(paste0("[", paste(s, collapse = ","), "]"))
  res <- sprintf("%.17g", x)
  for (k in 16:15) { s <- sprintf("%.*g", k, x); hit <- parse_exact(s) == x; res[hit] <- s[hit] }
  out[ok] <- ifelse(grepl("[.e]", res), res, paste0(res, ".0")); out }

one <- function(rec) {
  rid <- basename(rec); qc_file <- file.path(out, "qc", paste0(rid, ".rds"))
  if (file.exists(qc_file)) return("skipped")
  qc <- list(record = rid, drug = DRUG[[substr(rid, 1, 1)]], period = if (endsWith(rid, "a")) "baseline" else "on_drug", pair = sub(".$", "", rid))  # `pair`, not `patient`: the cohort table has its own patient column
  qc <- tryCatch({
    h <- read_wfdb_header(file.path(raw, paste0(rec, ".hea")))
    for (c in h$comments) {
      m <- regmatches(c, regexec("First beat=(\\d+):(\\d+):(\\d+)", c, perl = TRUE))[[1]]
      if (length(m)) qc$clock_start_h <- as.integer(m[2]) + as.integer(m[3]) / 60 + as.integer(m[4]) / 3600
      m <- regmatches(c, regexec("<age-range>: ([^,]+), <sex>: (\\w+), <medication>: (\\w+)", c, perl = TRUE))[[1]]
      if (length(m)) qc[c("age_range", "sex", "medication")] <- as.list(m[2:4])
    }
    a <- read_wfdb_annotations(file.path(raw, paste0(rec, ".atr")))
    a <- a[!a$symbol %in% EXCLUDED, ]
    t <- a$sample / h$fs; sym <- a$symbol; n <- length(t)
    if (n < 100) c(qc, status = "too few beats") else {
      rr <- diff(t); normal <- sym == "N"
      nn <- normal[-1] & normal[-n] & rr >= 0.25 & rr <= 2.5
      tt <- t[-1][nn] - t[1]; rrr <- rr[nn]; dur <- t[n] - t[1]
      dir.create(out, recursive = TRUE, showWarnings = FALSE)
      write_crlf(c("time,rri", sprintf("%.4f,%.4f", tt, rrr)), file.path(out, paste0(rid, ".csv")))
      c(qc, status = if (length(rrr) >= 60) "ok" else "too few NN intervals", n_beats = n, duration_h = dur / 3600, frac_normal = sum(normal) / n,
        frac_ectopic = sum(!normal & sym != "Q") / n, frac_unclassified = sum(sym == "Q") / n, n_nn = length(rrr),
        valid_frac = if (dur > 0) min(1, sum(rrr) / dur) else 0, max_gap_s = if (length(tt) > 1) max(diff(tt)) else NA_real_)
    }
  }, error = function(e) c(qc, status = substr(paste0("error: ", conditionMessage(e)), 1, 200)))
  dir.create(dirname(qc_file), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(qc_file, ".tmp"); saveRDS(qc, tmp); file.rename(tmp, qc_file)
  qc$status }

merge_qc <- function() {
  rows <- lapply(sort(list.files(file.path(out, "qc"), pattern = "\\.rds$", full.names = TRUE), method = "radix"), readRDS)
  cols <- unique(unlist(lapply(rows, names)))
  cell <- function(r, c) { v <- r[[c]]; if (is.null(v)) NA else v }
  tab <- lapply(setNames(cols, cols), function(c) lapply(rows, cell, c = c))
  fmt <- lapply(tab, function(v) { x <- unlist(v)
    if (is.character(x)) ifelse(is.na(x), "", x)
    else if (is.numeric(x) && !anyNA(x) && all(vapply(v, is.integer, TRUE))) as.character(x)          # an integer column without gaps, as pandas
    else py_repr(as.numeric(x)) })
  lines <- c(paste(cols, collapse = ","), do.call(paste, c(fmt, sep = ",")))
  write_crlf(lines, file.path(out, "prep_qc.csv"))
  st <- vapply(rows, `[[`, "", "status"); ok <- rows[st == "ok"]
  cat(length(rows), "records; status:", paste(names(table(st)), table(st), collapse = ", "), "\n")
  if (length(ok)) {
    g <- function(c) vapply(ok, `[[`, 0, c)
    print(table(drug = vapply(ok, `[[`, "", "drug"), period = vapply(ok, `[[`, "", "period")))
    q <- function(x, p) unname(quantile(x, p, type = 7))
    cat(sprintf("duration (h) median: %.2f | valid share median/10th pct: %.3f %.3f | ectopic share median/90th pct: %.4f %.4f\n",
                median(g("duration_h")), median(g("valid_frac")), q(g("valid_frac"), 0.1), median(g("frac_ectopic")), q(g("frac_ectopic"), 0.9)))
  }
}

if (!"--merge" %in% args) {
  recs <- sort(method = "radix", unlist(lapply(c("e", "f", "m"), function(d) { s <- sub("\\.hea$", "", list.files(file.path(raw, d), pattern = "\\.hea$")); file.path(d, s[grepl("^[efm][0-9]+[ab]$", s)]) })))
  todo <- recs[!file.exists(file.path(out, "qc", paste0(basename(recs), ".rds")))]
  if (!is.null(opt("limit"))) todo <- head(todo, as.integer(opt("limit")))
  cat(length(recs), "records,", length(todo), "to process\n")
  for (i in seq_along(todo)) { st <- one(todo[i]); if (i %% 200 == 0 || startsWith(st, "error")) cat(sprintf("  %d/%d %s %s\n", i, length(todo), basename(todo[i]), st)) }
}
merge_qc()
