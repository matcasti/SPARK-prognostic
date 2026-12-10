# UVA Holter `Info` table -> CSV, the first part of preparation step P1 (pipeline.R), before tools/data/prepare.R reads the CSV. Reads
# data-raw/uvaholter/UVA_Holter_Info.xlsx as XML (an .xlsx is a zip of XML; nothing is executed), writes the same table as CSV next to it,
# with each cell exactly as stored, and prints AGGREGATES only: columns, types, missingness, ranges, counts.
# Run:  Rscript tools/data/uva_info.R
suppressPackageStartupMessages({ library(xml2); library(data.table) })
src <- "data-raw/uvaholter/UVA_Holter_Info.xlsx"; dst <- "data-raw/uvaholter/UVA_Holter_Info.csv"
tmp <- tempfile(); dir.create(tmp); on.exit(unlink(tmp, recursive = TRUE))
members <- unzip(src, list = TRUE)$Name
sheet <- sort(grep("^xl/worksheets/sheet", members, value = TRUE))[1]
unzip(src, files = intersect(c(sheet, "xl/sharedStrings.xml"), members), exdir = tmp)
text_of <- function(node) paste(xml_text(xml_find_all(node, ".//d1:t")), collapse = "")   # rich text is split over several <t>
shared <- if ("xl/sharedStrings.xml" %in% members) vapply(xml_find_all(read_xml(file.path(tmp, "xl/sharedStrings.xml")), "d1:si"), text_of, "") else character()
col_index <- function(ref) { l <- utf8ToInt(sub("[0-9]+$", "", ref)) - 64L; sum(l * 26L^(rev(seq_along(l)) - 1L)) }
rows <- lapply(xml_find_all(read_xml(file.path(tmp, sheet)), "d1:sheetData/d1:row"), function(r) {
  cells <- xml_find_all(r, "d1:c")
  val <- vapply(cells, function(c) {
    v <- xml_find_first(c, "d1:v")
    if (is.na(v)) { is <- xml_find_first(c, "d1:is"); if (is.na(is)) "" else text_of(is) }
    else if (identical(xml_attr(c, "t"), "s")) shared[as.integer(xml_text(v)) + 1L] else xml_text(v) }, "")
  setNames(val, vapply(xml_attr(cells, "r"), col_index, 0)) })
width <- max(unlist(lapply(rows, function(d) as.numeric(names(d)))))
table <- t(vapply(rows, function(d) { out <- rep("", width); out[as.numeric(names(d))] <- d; out }, character(width)))
out <- as.data.table(table); for (k in names(out)) set(out, which(out[[k]] == ""), k, NA_character_)   # empty cells unquoted, as Python csv
fwrite(out, dst, col.names = FALSE, na = "", eol = "\r\n")
header <- table[1, ]; body <- table[-1, , drop = FALSE]
cat(sprintf("rows (recordings): %d; columns: %d\n", nrow(body), length(header)))
g <- function(x) format(x, digits = 6, trim = TRUE)
for (j in seq_along(header)) {
  vals <- body[, j]; filled <- vals[vals != ""]; num <- suppressWarnings(as.numeric(filled))
  kind <- if (length(filled) && !anyNA(num)) "numeric" else "text"
  line <- sprintf("- '%s': %s, missing %d (%.1f%%), distinct %d", header[j], kind, length(vals) - length(filled), 100 * (length(vals) - length(filled)) / length(vals), length(unique(filled)))
  if (kind == "numeric") { q <- quantile(num, c(0.25, 0.5, 0.75), type = 6, names = FALSE); line <- sprintf("%s, min %s, Q1 %s, median %s, Q3 %s, max %s", line, g(min(num)), g(q[1]), g(q[2]), g(q[3]), g(max(num))) }
  else if (length(filled) && length(unique(filled)) <= 8) { tb <- table(factor(filled, levels = unique(filled))); line <- paste0(line, ", values {", paste(sprintf("'%s': %d", names(tb), tb), collapse = ", "), "}") }
  cat(line, "\n", sep = "")
}
