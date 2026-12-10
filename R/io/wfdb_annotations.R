# ==============================================================================
# R/io/wfdb_annotations.R -- reader of WFDB (PhysioNet) annotation files in the MIT format and of the header comments, in base R.
#   read_wfdb_annotations(path)  data.frame(sample, symbol) of the annotations (beats and other marks), in file order
#   read_wfdb_header(path)       list(fs, comments) of a .hea file
# The MIT format is a sequence of 16-bit little-endian words: the top 6 bits are the annotation code, the low 10 bits the time increment in samples.
# Codes 1-49 are annotations; 59 (SKIP) carries a longer increment in the next two words (high word first); 60-62 (NUM, SUB, CHN) set fields of the
# annotation and 63 (AUX) is followed by its text, padded to an even number of bytes; a zero word ends the file.
# ==============================================================================
WFDB_LABELS <- c("N", "L", "R", "a", "V", "F", "J", "A", "S", "E", "j", "/", "Q", "~", "[15]", "|", "[17]", "s", "T", "*", "D", "\"", "=", "p", "B", "^", "t", "+", "u",
                 "?", "!", "[", "]", "e", "n", "@", "x", "f", "(", ")", "r", paste0("[", 42:49, "]"))   # codes 1-49 (wfdb's standard label table)

read_wfdb_annotations <- function(path) {
  w <- readBin(path, "integer", n = file.size(path) %/% 2, size = 2, signed = FALSE, endian = "little")
  code <- w %/% 1024L; incr <- w %% 1024L
  data <- logical(length(w)); skip <- numeric(length(w)); last <- length(w); used <- 0L
  for (k in which(code >= 59L | w == 0L)) {          # walk the special words in order; words that are the data of an earlier one are passed over
    if (k <= used) next
    if (w[k] == 0L) { last <- k - 1L; break }
    if (code[k] == 59L) { v <- w[k + 1L] * 65536 + w[k + 2L]; skip[k] <- if (v >= 2^31) v - 2^32 else v; data[k + 1:2] <- TRUE; used <- k + 2L }
    else if (code[k] == 63L) { nb <- (incr[k] + 1L) %/% 2L; if (nb > 0L) data[k + seq_len(nb)] <- TRUE; used <- k + nb }
  }
  i <- seq_len(last); ann <- i[!data[i] & code[i] >= 1L & code[i] <= 49L]
  step <- skip[i]; step[ann] <- incr[ann]
  data.frame(sample = cumsum(step)[ann], symbol = WFDB_LABELS[code[ann]], stringsAsFactors = FALSE)
}

read_wfdb_header <- function(path) {
  l <- readLines(path, warn = FALSE)
  rec <- strsplit(trimws(l[!startsWith(l, "#")][1]), "\\s+")[[1]]
  list(fs = as.numeric(sub("/.*", "", rec[3])), comments = sub("^#\\s*", "", l[startsWith(l, "#")]))
}
