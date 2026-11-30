#!/usr/bin/env Rscript
# House rule: no non-ASCII character inside a string literal in R/.
#
# Usage (from the repository root):
#   Rscript tools/check_ascii_strings.R [path ...]
#
# Checks every .R file under the given files or directories (default: R).
# Prints file:line for each string literal that contains a non-ASCII byte and
# exits with status 1 if there is any. Comments and roxygen may contain
# non-ASCII text. An escape such as "\u0394" is ASCII in the source file and
# passes; write non-ASCII text that way (R CMD check wants ASCII code), and
# keep text drawn on a plot pdf()-safe (plotmath for symbols).

args = commandArgs(trailingOnly = TRUE)
if (length(args) == 0L) args = "R"

files = unlist(lapply(args, function(p) {
  if (dir.exists(p)) {
    list.files(p, pattern = "\\.[Rr]$", recursive = TRUE, full.names = TRUE)
  } else if (file.exists(p)) {
    p
  } else {
    stop("Not found: ", p, call. = FALSE)
  }
}))

check_file = function(f) {
  exprs = parse(f, keep.source = TRUE, encoding = "UTF-8")
  pd = utils::getParseData(exprs, includeText = TRUE)
  strs = pd[pd$token == "STR_CONST", , drop = FALSE]
  if (nrow(strs) == 0L) return(character(0))
  # getParseData() truncates long tokens; getParseText() returns them whole
  txt = utils::getParseText(pd, strs$id)
  bad = grepl("[^\001-\177]", txt, useBytes = TRUE)
  if (!any(bad)) return(character(0))
  sprintf("%s:%d: non-ASCII character in string literal: %s",
          f, strs$line1[bad], substr(txt[bad], 1L, 60L))
}

hits = unlist(lapply(files, check_file))
if (length(hits) > 0L) {
  writeLines(hits)
  cat(sprintf(
    "\n%d string literal(s) with non-ASCII characters. Use an escape such as ",
    length(hits)
  ), "\"\\u2026\" in code, and plotmath or ASCII for text drawn on a plot ",
  "(the default pdf() device cannot draw many Unicode characters).\n",
  sep = "")
  quit(status = 1L)
}
cat(sprintf(
  "ASCII string check: %d file(s), no non-ASCII character in string literals.\n",
  length(files)
))
