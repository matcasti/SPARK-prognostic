# ==============================================================================
# tests/run_tests.R -- runs the test suites and prints one line per suite.
#   Rscript tests/run_tests.R            every suite
#   Rscript tests/run_tests.R --quick    structure and unit checks that need neither SPARK fits nor data (seconds)
# Exit status 1 when a suite fails; the tail of its output is shown. Run from the project root.
# ==============================================================================
args <- commandArgs(trailingOnly = TRUE)
suites <- data.frame(
  script = c("tests/suites/test_workflow.R", "tests/suites/test_core.R", "tests/suites/test_spark.R"),
  what = c("structure, pipeline.R vs scripts, vendored SPARK release", "windows and leakage guards, metrics, grouped folds, recording contract", "vendored SPARK fit on a synthetic recording; ported STATE module"),
  quick = c(TRUE, TRUE, FALSE), stringsAsFactors = FALSE)
if ("--quick" %in% args) suites <- suites[suites$quick, ]
results <- lapply(seq_len(nrow(suites)), function(i) {
  log <- tempfile(fileext = ".log"); started <- Sys.time()
  status <- system2("Rscript", shQuote(suites$script[i]), stdout = log, stderr = log)
  cat(sprintf("%-8s %-22s %5.0f s  %s\n", if (status != 0) "FAILED" else "ok", basename(suites$script[i]), as.numeric(difftime(Sys.time(), started, units = "secs")), suites$what[i]))
  if (status != 0) cat(paste0("         ", tail(readLines(log, warn = FALSE), 8)), sep = "\n")
  status })
failed <- sum(unlist(results) != 0)
cat(sprintf("\n%d of %d suites passed.\n", nrow(suites) - failed, nrow(suites)))
if (failed) quit(status = 1)
