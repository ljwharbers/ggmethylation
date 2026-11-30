#!/usr/bin/env Rscript
# Test coverage per file, printed and (in GitHub Actions) appended to the job
# summary. Informational: never exits with an error.
#
# Usage (from the repository root; needs covr):
#   Rscript tools/coverage_summary.R

summary_file = Sys.getenv("GITHUB_STEP_SUMMARY")
out = function(...) {
  line = paste0(...)
  cat(line, "\n", sep = "")
  if (nzchar(summary_file)) cat(line, "\n", sep = "", file = summary_file, append = TRUE)
}

out("## Test coverage")
out("")
tryCatch({
  cov = covr::package_coverage(type = "tests", quiet = TRUE)
  tally = covr::tally_coverage(cov, by = "line")
  tally$covered = tally$value > 0
  lines = tapply(tally$covered, tally$filename, length)
  covered = tapply(tally$covered, tally$filename, sum)
  tab = data.frame(file = names(lines), lines = as.integer(lines),
                   covered = as.integer(covered[names(lines)]),
                   stringsAsFactors = FALSE)
  tab$percent = 100 * tab$covered / tab$lines
  tab = tab[order(tab$percent, tab$file), , drop = FALSE]
  total = 100 * sum(tab$covered) / sum(tab$lines)

  out(sprintf("**Total: %.1f%%** of %d lines (unit tests; `covr::package_coverage()`).",
              total, sum(tab$lines)))
  out("")
  out("| File | Lines | Covered | % |")
  out("|---|---:|---:|---:|")
  for (i in seq_len(nrow(tab))) {
    out(sprintf("| `%s` | %d | %d | %.1f |", tab$file[i], tab$lines[i],
                tab$covered[i], tab$percent[i]))
  }
}, error = function(e) {
  out("Coverage could not be computed: ", conditionMessage(e))
})
invisible(NULL)
