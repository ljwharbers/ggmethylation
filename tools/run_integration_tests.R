#!/usr/bin/env Rscript
# Run tests/testthat/test-integration.R and fail when any test fails, errors
# or is skipped, or when no expectation ran: a skipped integration test must
# not look like a pass.
#
# Usage (from the repository root):
#   GGMETHYLATION_TEST_BAM=$PWD/inst/extdata/synthetic.bam \
#   GGMETHYLATION_TEST_REGION=chr1:1000-7000 \
#   Rscript tools/run_integration_tests.R
#
# The BAM path must be absolute: the tests run from tests/testthat.

bam = Sys.getenv("GGMETHYLATION_TEST_BAM")
if (!nzchar(bam)) {
  stop("Set GGMETHYLATION_TEST_BAM (and GGMETHYLATION_TEST_REGION).", call. = FALSE)
}
if (!file.exists(bam)) stop("GGMETHYLATION_TEST_BAM not found: ", bam, call. = FALSE)
cat("Integration tests on", bam, Sys.getenv("GGMETHYLATION_TEST_REGION"), "\n")

res = testthat::test_local(
  filter = "integration",
  reporter = testthat::ProgressReporter$new(show_praise = FALSE),
  stop_on_failure = FALSE
)
df = as.data.frame(res)
n_tests = nrow(df)
n_expect = sum(df$nb)
n_failed = sum(df$failed > 0L | df$error)
n_skipped = sum(df$skipped)

cat(sprintf("\n%d test(s), %d expectation(s), %d failed, %d skipped\n",
            n_tests, n_expect, n_failed, n_skipped))
problems = c(
  if (n_tests == 0L || n_expect == 0L) "no integration test ran",
  if (n_failed > 0L) sprintf("%d test(s) failed: %s", n_failed,
                             paste(df$test[df$failed > 0L | df$error], collapse = "; ")),
  if (n_skipped > 0L) sprintf("%d test(s) skipped: %s", n_skipped,
                              paste(df$test[df$skipped], collapse = "; "))
)
if (length(problems) > 0L) {
  cat("Integration tests FAILED:", problems, sep = "\n  ")
  quit(status = 1L)
}
cat("Integration tests passed.\n")
