# Structure and bookkeeping, not numbers: what pipeline.R declares matches the scripts, R/ is laid out as R/load.R says, the vendored SPARK release is untouched.
#   Rscript tests/suites/test_workflow.R      (seconds; no data needed)
source("config.R"); source("pipeline.R"); source("R/load.R")
check <- function(name, cond, detail = NULL) { if (!isTRUE(cond)) stop("FAILED: ", name, if (length(detail)) paste0("\n    ", paste(detail, collapse = "\n    ")), call. = FALSE); cat(sprintf("ok   %s\n", name)) }

# ---- R/ layout -----------------------------------------------------------------------------------------------------------
r_files <- setdiff(list.files("R", pattern = "\\.R$", recursive = TRUE), "load.R")
check("every R file sits in a layer of R/load.R", all(dirname(r_files) %in% PROJECT_LAYERS), r_files[!dirname(r_files) %in% PROJECT_LAYERS])
names_itself <- vapply(r_files, function(f) any(startsWith(readLines(file.path("R", f), n = 8), paste0("# R/", f, " --"))), NA)
check("every R file names itself in its first lines", all(names_itself), r_files[!names_itself])
defined <- do.call(rbind, lapply(r_files, function(f) { e <- parse(file.path("R", f), keep.source = FALSE)
  n <- vapply(e, function(x) if (is.call(x) && as.character(x[[1]])[1] %in% c("<-", "=") && is.name(x[[2]])) as.character(x[[2]]) else NA_character_, ""); data.frame(file = f, name = n[!is.na(n)]) }))
dup <- unique(defined$name[duplicated(defined$name)]); check("no function or constant is defined twice in R/", !length(dup), dup)
spark_names <- unique(unlist(lapply(list.files("vendor/spark", pattern = "\\.R$", recursive = TRUE, full.names = TRUE), function(f) { e <- parse(f, keep.source = FALSE)
  n <- vapply(e, function(x) if (is.call(x) && as.character(x[[1]])[1] %in% c("<-", "=") && is.name(x[[2]])) as.character(x[[2]]) else NA_character_, ""); n[!is.na(n)] })))
check("the project does not redefine anything of the vendored SPARK release", !length(intersect(defined$name, spark_names)), intersect(defined$name, spark_names))

# ---- pipeline.R ----------------------------------------------------------------------------------------------------------
source("R/core/utils.R")
ids <- pipeline_ids(); check("step ids are unique", !anyDuplicated(ids))
analysis <- Filter(function(s) !is_prepare(s), PIPELINE)
check("every declared script exists", all(file.exists(vapply(analysis, `[[`, "", "script"))), vapply(analysis, `[[`, "", "script")[!file.exists(vapply(analysis, `[[`, "", "script"))])
check("the suffix of pipeline.R is the rname() of R/core/utils.R", all(vapply(list(c("uvaholter", "strict"), c("music", "strict"), c("music", "sens"), c("uvaholter", "sens"), c("vitaldb", "sens")), function(x) identical(paste0("r", sfx(x[1], x[2])), rname("r", x[1], set = x[2])), NA)))
written_by <- function(i) unique(unlist(lapply(PIPELINE[seq_len(i - 1L)], function(s) if (is_prepare(s)) NULL else unlist(lapply(step_runs(s), function(r) ifelse(s$writes %in% s$by_run, paste0(s$writes, r$suffix), s$writes))))))
bad <- unlist(lapply(seq_along(PIPELINE), function(i) { s <- PIPELINE[[i]]; if (is_prepare(s) || identical(s$reads, "*")) return(NULL); setdiff(unlist(lapply(step_runs(s), function(r) pipeline_reads(s, r, "required"))), written_by(i)) }))
check("every required result is written by an earlier step", !length(bad), unique(bad))
check("no step stops with a 'planned' message", all(vapply(analysis, function(s) !any(grepl("planned, not implemented", readLines(s$script))), NA)))
check("no script or config refers to a protocol gate", !any(vapply(c(vapply(analysis, `[[`, "", "script"), "config.R", "R/core/utils.R"), function(f) any(grepl("require_frozen_protocol|protocol_frozen|PRE-SPEC", readLines(f))), NA)))

# ---- vendored SPARK ------------------------------------------------------------------------------------------------------
v <- readLines(file.path(cfg$spark$dir, "VENDOR.txt")); rows <- grep("^[0-9a-f]{32}  ", v, value = TRUE)
rec <- setNames(sub("^[0-9a-f]{32}  ", "", rows), substr(rows, 1, 32))
# md5 of the content with CR removed: Git for Windows may check files out with CRLF; the frozen content is the LF one recorded in VENDOR.txt
md5_lf <- function(f) { b <- readBin(f, "raw", file.size(f)); tmp <- tempfile(); writeBin(b[b != as.raw(13L)], tmp); on.exit(unlink(tmp)); unname(tools::md5sum(tmp)) }
now <- unname(vapply(file.path(cfg$spark$dir, rec), md5_lf, ""))
check("vendored SPARK files match VENDOR.txt (never edit them; re-vendor a release instead)", identical(now, names(rec)), rec[now != names(rec)])
check("vendored release is the tag of config.R", any(grepl(paste0("^tag: ", cfg$spark$tag, "$"), v)))
check("no patient-level data folder is tracked by git", !length(tryCatch(system2("git", c("ls-files", "data-raw", "data"), stdout = TRUE, stderr = FALSE), error = function(e) character(), warning = function(w) character())[
  !grepl("\\.gitkeep$|README|SHA256", tryCatch(system2("git", c("ls-files", "data-raw", "data"), stdout = TRUE, stderr = FALSE), error = function(e) character(), warning = function(w) character()))]))
# ---- data tooling (no network, no data) ----------------------------------------------------------------------------------
py <- Sys.getenv("RETICULATE_PYTHON", unset = if (file.exists(".venv/Scripts/python.exe")) ".venv/Scripts/python.exe" else Sys.which("python3"))
mf <- jsonlite::fromJSON("tools/data/data_manifest.json", simplifyVector = FALSE)$items
check("every manifest item belongs to a dataset of config.R and names its licence", all(vapply(mf, function(i) i$dataset %in% names(cfg$datasets) && nzchar(i$license), NA)))
check("manifest items are open-data downloads only (no credentialed source)", !any(vapply(mf, function(i) grepl("mimic|mc-med|credential", tolower(paste(unlist(i), collapse = " "))), NA)))
if (nzchar(py) && file.exists(py)) {
  st <- suppressWarnings(system2(py, c("-I", "tools/data/fetch.py", "get", "--batch", "1"), stdout = FALSE, stderr = FALSE)); check("the downloader refuses to download without --yes", st != 0L)
  check("beat detector self-test on a synthetic ECG (sensitivity, PPV, timing error)", suppressWarnings(system2(py, c("-I", "tools/data/beats.py", "selftest"), stdout = FALSE, stderr = FALSE)) == 0L)
} else cat("skip  Python checks (no project Python found)\n")
cat("workflow checks passed\n")
