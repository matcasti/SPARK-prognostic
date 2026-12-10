# ==============================================================================
# tools/run_all.R -- runs the whole workflow of pipeline.R: prepare data -> features -> models -> validation -> figures and tables -> manuscript.
#
#   Rscript tools/run_all.R                  everything that is missing, in order (resumable: finished work is skipped; nothing that exists is recomputed)
#   Rscript tools/run_all.R --update         also what is out of date (stale); see --status first: re-fitting SPARK on a large dataset takes hours
#   Rscript tools/run_all.R --list           the steps, what each reads and writes; runs nothing
#   Rscript tools/run_all.R --status         fresh / stale / missing for every run of every step; runs nothing
#   Rscript tools/run_all.R --only=05,09     only these steps   (--from=05  --to=09  --skip=P2,06)
#   Rscript tools/run_all.R --redo=03        delete the result files of these steps and run them again (what depends on them becomes stale and is re-run too)
#   Rscript tools/run_all.R --cores=6        workers for the steps that use them (default: the script's own)
#   Rscript tools/run_all.R --no-render      do not render the manuscript at the end
#   Rscript tools/run_all.R --dry-run        with any of the above: print what would run
#
# A run is "missing" when an output does not exist, "stale" when a result it reads is newer than its oldest output (informative: it is not re-run unless you ask), "fresh" otherwise. Output of every run goes to results/logs/<step><run>.log.
# After the steps, results/ gets run_log.csv (last run of each step), provenance.txt (commit, R and package versions, md5 of config.R, engine and data) and MANIFEST.csv.
# Run from the project root.
# ==============================================================================
if (!file.exists("config.R")) stop("Run from the project root (the folder containing config.R).", call. = FALSE)
source("config.R"); source("pipeline.R"); source("tools/checks/check_env.R")

args <- commandArgs(trailingOnly = TRUE)
option <- function(name) { hit <- grep(paste0("^--", name, "="), args, value = TRUE); if (length(hit)) strsplit(sub("^[^=]*=", "", hit[1]), ",")[[1]] else NULL }
flag <- function(name) paste0("--", name) %in% args
unknown <- setdiff(sub("=.*", "", args), c("--list", "--status", "--dry-run", "--only", "--from", "--to", "--skip", "--redo", "--update", "--cores", "--no-render"))
if (length(unknown)) stop("Unknown option(s): ", paste(unknown, collapse = " "), call. = FALSE)
ids <- pipeline_ids()
check_ids <- function(x) { bad <- setdiff(x, ids); if (length(bad)) stop("Unknown step(s): ", paste(bad, collapse = ", "), call. = FALSE); x }

# ---- Listing and status (nothing runs) ------------------------------------------------------------------------------
if (flag("list")) {
  for (step in PIPELINE) {
    if (is_prepare(step)) { cat(sprintf("%-4s %s\n       makes %s\n", step$id, step$title, step$done)); next }
    cat(sprintf("%-4s %s   [%s]\n       reads  %s\n       writes %s%s\n", step$id, step$title, basename(step$script), paste(step$reads, collapse = ", "), paste(c(step$writes, step$files), collapse = ", "),
                if (length(step$runs)) sprintf("   (%d runs: %s)", length(step$runs), paste(vapply(step$runs, `[[`, "", "label"), collapse = ", ")) else ""))
  }
  quit(status = 0)
}
status <- pipeline_status(cfg)
if (flag("status")) { print(status, row.names = FALSE); quit(status = 0) }

# ---- What to run ------------------------------------------------------------------------------------------------------------
selected <- ids
if (!is.null(option("only"))) selected <- intersect(selected, check_ids(option("only")))
if (!is.null(option("from"))) selected <- selected[match(selected, ids) >= match(check_ids(option("from")), ids)]
if (!is.null(option("to")))   selected <- selected[match(selected, ids) <= match(check_ids(option("to")), ids)]
if (!is.null(option("skip"))) selected <- setdiff(selected, check_ids(option("skip")))
redo <- if (is.null(option("redo"))) character() else check_ids(option("redo"))
if (length(redo) && !flag("dry-run")) for (id in redo) for (run in step_runs(pipeline_step(id))) { out <- pipeline_outputs(pipeline_step(id), cfg, run); unlink(out[file.exists(out) & !dir.exists(out)]) }
if (length(redo)) status <- pipeline_status(cfg)
selected <- union(intersect(selected, redo), selected)
todo <- list()      # (step, run) pairs to run, in order
for (id in selected) { step <- pipeline_step(id); st <- status[status$id == id, ]
  for (i in seq_along(step_runs(step))) if (id %in% redo || st$state[i] == "missing" || (flag("update") && st$state[i] == "stale")) todo[[length(todo) + 1L]] <- list(step = step, run = step_runs(step)[[i]], why = st$state[i]) }
if (!length(todo)) cat("Nothing to run: every selected step has its outputs (use --status to see what is stale, --update or --redo=<step> to recompute).\n")
if (flag("dry-run")) { for (t in todo) cat(sprintf("would run %-4s %-14s (%s)\n", t$step$id, t$run$label, t$why)); if (!flag("no-render")) cat("and render the manuscript if its inputs changed\n"); quit(status = 0) }

# ---- Run ---------------------------------------------------------------------------------------------------------------------
report <- check_environment(verbose = FALSE)
if (any(!report$ok[report$group == "required"])) stop("Missing required packages: ", paste(report$item[report$group == "required" & !report$ok], collapse = ", "), call. = FALSE)
dir.create(file.path(cfg$paths$results, "logs"), showWarnings = FALSE, recursive = TRUE)
run_command <- function(cmd, args, log) {                      # exit status 139 at R shutdown after a clean run is a known Windows quirk: accepted when the log shows no error
  n0 <- if (file.exists(log)) length(readLines(log, warn = FALSE)) else 0L
  status <- system2(cmd, shQuote(args), stdout = log, stderr = log)
  new <- if (file.exists(log)) tail(readLines(log, warn = FALSE), -n0) else character()
  if (status == 139L && !any(grepl("Execution halted|^Error", new))) status <- 0L
  status }
log_rows <- list()
for (t in todo) {
  step <- t$step; run <- t$run; tag <- gsub("[^a-z0-9]+", "_", tolower(paste(step$id, run$label)))
  cat(sprintf("[%s] %s %s  %s\n", format(Sys.time(), "%H:%M:%S"), step$id, run$label, step$title)); started <- Sys.time()
  log <- file.path(cfg$paths$results, "logs", paste0(sub("_$", "", tag), ".log"))
  if (is_prepare(step)) { status <- 0L; for (cmd in step$commands) { status <- run_command(cmd[1], cmd[-1], log); if (status != 0L) break } }
  else status <- run_command("Rscript", c(step$script, run$args, if (step$cores && !is.null(option("cores"))) paste0("--cores=", option("cores"))), log)
  outputs <- pipeline_outputs(step, cfg, run)
  written <- file.exists(outputs) & (dir.exists(outputs) | file.mtime(outputs) >= started - 1)
  state <- if (status != 0) "failed" else if (!all(written)) "outputs missing" else "ok"
  log_rows[[length(log_rows) + 1L]] <- data.frame(step = step$id, run = run$label, status = state, seconds = round(as.numeric(difftime(Sys.time(), started, units = "secs")), 1), finished = format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
  if (state != "ok") { cat(paste0("   ", tail(readLines(log, warn = FALSE), 12)), sep = "\n")
    stop(sprintf("Step %s %s failed (%s). Full log: %s. Fix it and run the same command again: finished work is skipped.", step$id, run$label, if (status != 0) "the script stopped with an error" else paste("not written:", paste(outputs[!written], collapse = ", ")), log), call. = FALSE) }
}

# ---- Manuscript ----------------------------------------------------------------------------------------------------------------
html <- "manuscript/render/manuscript.html"
inputs <- c(list.files(cfg$paths$results, pattern = "\\.rds$", full.names = TRUE), list.files(cfg$paths$figures, full.names = TRUE), list.files("manuscript", pattern = "\\.qmd$", full.names = TRUE), list.files("R/report", full.names = TRUE))
if (!flag("no-render") && (length(todo) || !file.exists(html) || any(file.mtime(inputs) > file.mtime(html)))) {
  cat("Rendering the manuscript and the supplement (HTML and PDF)\n"); if (run_command("quarto", c("render", "manuscript"), file.path(cfg$paths$results, "logs", "manuscript.log")) != 0L) stop("quarto render failed: see results/logs/manuscript.log", call. = FALSE)
  dir.create("manuscript/render", showWarnings = FALSE); file.copy(file.path("manuscript/_site", c("manuscript.html", "supplementary.html", "manuscript.pdf", "supplementary.pdf")), "manuscript/render", overwrite = TRUE) }

# ---- Record the run ------------------------------------------------------------------------------------------------------------
md5 <- function(files) unname(tools::md5sum(files))
git <- function(...) tryCatch(system2("git", c(...), stdout = TRUE, stderr = FALSE), error = function(e) character(), warning = function(w) character())
data_files <- sort(list.files(cfg$paths$data, pattern = "\\.csv$", full.names = TRUE, recursive = TRUE))
packages <- c("data.table", "ggplot2", "patchwork", "biwavelet", "numDeriv", "MASS", "Rcpp", "survival", "glmnet", "ragg")
writeLines(c(
  sprintf("run_finished: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  sprintf("steps_run: %s", paste(unique(vapply(todo, function(t) t$step$id, "")), collapse = " ")),
  sprintf("git_commit: %s", paste(git("rev-parse", "HEAD"), collapse = "")),
  sprintf("git_code_files_changed_since_commit: %d", length(git("status", "--porcelain", "--", "R", "analysis", "vendor", "config.R", "pipeline.R", "tools"))),
  sprintf("R: %s | %s", R.version.string, R.version$platform),
  sprintf("packages: %s", paste0(packages, " ", vapply(packages, function(p) if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "-", ""), collapse = ", ")),
  sprintf("seed: %s", cfg$seed), sprintf("config_md5: %s", md5("config.R")),
  sprintf("spark_release: %s", paste(readLines(file.path(cfg$spark$dir, "VENDOR.txt"), n = 3)[2:3], collapse = " ")), sprintf("engine_md5: %s", md5(cfg$paths$engine)),
  sprintf("data_files: %d | data_md5: %s", length(data_files), if (length(data_files)) { h <- tempfile(); writeLines(md5(data_files), h); md5(h) } else "-")), file.path(cfg$paths$results, "provenance.txt"))
if (length(log_rows)) {
  log_file <- file.path(cfg$paths$results, "run_log.csv"); previous <- if (file.exists(log_file)) read.csv(log_file, colClasses = "character") else NULL
  now <- do.call(rbind, lapply(log_rows, function(r) { r$seconds <- as.character(r$seconds); r }))
  if (!is.null(previous)) { if (!"run" %in% names(previous)) previous$run <- ""; previous <- previous[!paste(previous$step, previous$run) %in% paste(now$step, now$run), names(now), drop = FALSE] }
  write.csv(rbind(previous, now)[order(c(previous$step, now$step)), ], log_file, row.names = FALSE) }
writeLines(capture.output(sessionInfo()), file.path(cfg$paths$results, "sessionInfo.txt"))
result_files <- sort(list.files(c(cfg$paths$results, cfg$paths$figures), recursive = TRUE, full.names = TRUE)); result_files <- result_files[!basename(result_files) %in% c("MANIFEST.csv", ".DS_Store") & !grepl("/logs/|/patient_level/", result_files)]
write.csv(data.frame(file = result_files, bytes = file.size(result_files), md5 = md5(result_files)), file.path(cfg$paths$results, "MANIFEST.csv"), row.names = FALSE)
cat(sprintf("\nDone: %d run(s) of %d step(s). Provenance, run_log and MANIFEST are in %s/\n", length(todo), length(unique(vapply(todo, function(t) t$step$id, ""))), cfg$paths$results))
