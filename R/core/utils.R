# ==============================================================================
# R/core/utils.R -- small helpers used everywhere.
#   logging           log_msg()
#   results store     write_result(), read_result(), ensure_dir()
#   reproducibility   id_seed(), with_seed()
#   parallel map      map_recordings(), is_err()
#   summaries         median_range(), format_median_range()
#   subsetting        pick_patients()
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })

# ---- Logging ----------------------------------------------------------------
log_msg <- function(...) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), sprintf(...)))
}

# ---- Results store (results/<name>.rds) -----------------------------------------
ensure_dir <- function(path) {
  dir.create(path, showWarnings = FALSE, recursive = TRUE)
  path
}

write_result <- function(object, name, cfg) {
  file <- file.path(ensure_dir(cfg$paths$results), paste0(name, ".rds"))
  saveRDS(object, file)
  invisible(object)
}

#' Read results/<name>.rds; stops with a hint if missing unless `required = FALSE`.
read_result <- function(name, cfg, required = TRUE) {
  file <- file.path(cfg$paths$results, paste0(name, ".rds"))
  if (file.exists(file)) return(readRDS(file))
  if (required) {
    stop(sprintf("Missing results/%s.rds: run the script that creates it first.", name), call. = FALSE)
  }
  NULL
}

# ---- Reproducibility ------------------------------------------------------------
#' Stable integer seed for each element of `id`, combined with a base seed. A polynomial hash of the characters modulo the prime
#' 2^31 - 1 (every intermediate value is exact in double precision); the earlier position-weighted sum of character codes gave only
#' about 37 distinct seeds for 100 consecutive indices, so simulated "independent" recordings were repeated.
id_seed <- function(id, base = 1L) {
  modulus <- 2147483647
  seed_of <- function(x) {
    hash <- (as.numeric(base) * 7919) %% modulus
    for (code in utf8ToInt(x)) hash <- (hash * 131 + code) %% modulus
    as.integer(hash)
  }
  vapply(as.character(id), seed_of, integer(1), USE.NAMES = FALSE)
}

#' Evaluate `expr` under a temporary seed and restore the RNG state afterwards.
with_seed <- function(seed, expr) {
  previous <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv()) else NULL
  on.exit(if (!is.null(previous)) assign(".Random.seed", previous, globalenv()), add = TRUE)
  set.seed(seed)
  force(expr)
}

# ---- Parallel map over recordings ---------------------------------------------------
#' lapply over `X`, in parallel when `cores > 1` (forked on Unix, a PSOCK cluster on Windows; `init` runs once per PSOCK worker). An error in one
#' item does not stop the others: that item becomes a "spark_error" string (see is_err()). On Unix an item whose worker died
#' (no result delivered) is run again once in the calling process.
map_recordings <- function(X, FUN, cores = 1L, ..., init = worker_init) {
  force(FUN); force(init)                 # a promise for FUN would be evaluated on the worker, where the caller's functions do not exist
  dots <- list(...)                       # forced here: a lazy promise would be evaluated on the worker, where the caller's variables do not exist
  safe_FUN <- function(x) {
    tryCatch(do.call(FUN, c(list(x), dots)), error = function(e) structure(conditionMessage(e), class = "spark_error"))
  }
  if (cores > 1L && .Platform$OS.type != "windows") {
    out <- parallel::mclapply(X, safe_FUN, mc.cores = cores, mc.preschedule = FALSE)
    lost <- which(vapply(out, is.null, logical(1)))        # a worker died without delivering (a crash in compiled code): retry in this process
    for (i in lost) out[[i]] <- safe_FUN(X[[i]])
    out
  } else if (cores > 1L && length(X) > 1L) {
    # Windows has no fork: a PSOCK cluster. Each worker loads the project and SPARK once (worker_init), which includes compiling the C++ filter.
    cl <- parallel::makeCluster(min(cores, length(X)))
    on.exit(parallel::stopCluster(cl), add = TRUE)
    wd <- getwd(); parallel::clusterCall(cl, function(wd) setwd(wd), wd)
    parallel::clusterCall(cl, init)
    parallel::parLapplyLB(cl, X, safe_FUN, chunk.size = 1L)
  } else {
    lapply(X, safe_FUN)
  }
}

#' What a PSOCK worker runs once before it receives recordings: the project's code and the frozen SPARK release, as analysis/00_setup.R does (without logging or output folders).
worker_init <- function() {
  source("config.R"); suppressPackageStartupMessages({ library(data.table); for (pkg in c("biwavelet", "numDeriv", "MASS", "Rcpp", "survival")) library(pkg, character.only = TRUE) })
  source("R/load.R"); load_project_code("core"); load_spark(cfg); load_project_code(setdiff(PROJECT_LAYERS, "core")); invisible(TRUE)
}

is_err <- function(x) inherits(x, "spark_error") || inherits(x, "try-error")

# ---- Summaries across recordings --------------------------------------------------------
#' Median and 2.5-97.5 percentile range across recordings (between-recording dispersion).
median_range <- function(x, probs = c(0.025, 0.975)) {
  x <- x[is.finite(x)]
  if (!length(x)) return(c(med = NA_real_, lo = NA_real_, hi = NA_real_))
  q <- quantile(x, c(probs[1], 0.5, probs[2]), names = FALSE)
  c(med = q[2], lo = q[1], hi = q[3])
}

#' "median [lo, hi]" as text, e.g. "0.42 ms [0.30, 0.65]".
format_median_range <- function(x, digits = 3, unit = "") {
  r <- median_range(x)
  if (anyNA(r)) return("NA")
  template <- paste0("%.", digits, "f%s [%.", digits, "f, %.", digits, "f]")
  sprintf(template, r["med"], unit, r["lo"], r["hi"])
}

# ---- Subsetting ------------------------------------------------------------------------------
#' Deterministic subset of at most `n` patient ids (quick passes; the unit is always the patient).
pick_patients <- function(ids, n, seed = 1L) { ids <- sort(unique(ids)); if (length(ids) <= n) ids else with_seed(seed, sort(sample(ids, n))) }

# ---- Combining per-recording results ---------------------------------------------------------------

#' Drop failed items (see map_recordings()) and report them.
drop_failed <- function(results, label = "recording") {
  failed <- vapply(results, is_err, logical(1))
  if (any(failed)) {
    log_msg("failed %s(s): %s", label, paste(as.character(results[failed]), collapse = " | "))
  }
  results[!failed]
}

# ---- Result names per dataset -----------------------------------------------------------------------------------------
#' Name of a dataset-specific result: the UVA Holter set keeps the plain name (it was produced first and pipeline.R declares it), every other dataset gets a suffix (fit_spark_music, ...).
rname <- function(base, ds, default = "uvaholter", set = "strict") { x <- if (identical(ds, default)) base else paste0(base, "_", ds); if (identical(set, "sens")) paste0(x, "_sens") else x }   # set = "sens": the sensitivity set (eligible_sens)
