# ==============================================================================
# tools/vendor_spark.R -- copies the SPARK implementation at a fixed release into vendor/spark/ and records what was copied.
#   Rscript tools/vendor_spark.R            uses cfg$spark (repository, tag) from config.R
# Why a copy and not a link: the results of this project must be reproducible from this repository alone, and the SPARK release v1.0.0 is frozen
# (the tag is never moved). vendor/spark/VENDOR.txt has the tag, the commit and the md5 of every file; tests/suites/test_workflow.R checks it.
# What is copied: engine/ (reference implementation and C++ filter), R/model/ (specifications, fits, simulator), R/signals/state_summaries.R and R/core/stats.R helpers are NOT copied
# (this project has its own core layer). Run again only to move to another release (then record the reason).
# ==============================================================================
if (!file.exists("config.R")) stop("Run from the project root.", call. = FALSE)
source("config.R")
repo <- normalizePath(cfg$spark$repo, mustWork = TRUE); tag <- cfg$spark$tag; dest <- "vendor/spark"
paths <- c("engine", "R/model", "R/signals/state_summaries.R", "LICENSE")
commit <- system2("git", c("-C", shQuote(repo), "rev-parse", paste0(tag, "^{commit}")), stdout = TRUE)
if (!length(commit)) stop("Tag not found in ", repo, ": ", tag, call. = FALSE)
unlink(dest, recursive = TRUE); dir.create(dest, recursive = TRUE)
tarfile <- tempfile(fileext = ".tar")
status <- system2("git", c("-C", shQuote(repo), "archive", "-o", shQuote(tarfile), tag, paths)); if (status != 0) stop("git archive failed", call. = FALSE)
utils::untar(tarfile, exdir = dest); unlink(tarfile)
files <- sort(list.files(dest, recursive = TRUE, full.names = TRUE)); md5 <- unname(tools::md5sum(files))
writeLines(c(sprintf("source: %s", basename(repo)), sprintf("tag: %s", tag), sprintf("commit: %s", commit), sprintf("copied: %s", format(Sys.Date())), "", sprintf("%s  %s", md5, sub("^vendor/spark/", "", files))), file.path(dest, "VENDOR.txt"))
cat(sprintf("Vendored %d files from %s @ %s (%s)\n", length(files), basename(repo), tag, substr(commit, 1, 7)))
