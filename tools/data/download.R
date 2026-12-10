# ==============================================================================
# tools/data/download.R -- thin wrapper of tools/data/fetch.py (the downloader is Python, standard library only). Manifest: tools/data/data_manifest.json.
#   Rscript tools/data/download.R list [--batch N]          sizes and state; reads file lists only, no data
#   Rscript tools/data/download.R get --batch N --yes       downloads a batch the user has approved (refuses without --yes)
# Files go to data-raw/<dataset>/ and checksums to data-raw/SHA256SUMS.txt. Open datasets only.
# ==============================================================================
py <- Sys.getenv("RETICULATE_PYTHON", unset = if (file.exists(".venv/Scripts/python.exe")) ".venv/Scripts/python.exe" else Sys.which("python3"))
if (!nzchar(py)) stop("No Python found: set RETICULATE_PYTHON or create a .venv with Python 3.", call. = FALSE)
status <- system2(py, c("-I", "tools/data/fetch.py", commandArgs(trailingOnly = TRUE)))
quit(status = status)
