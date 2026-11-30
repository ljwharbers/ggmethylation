# Extracted from test-read_annotations_download.R:73

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "ggmethylation", path = "..")
attach(test_env, warn.conflicts = FALSE)

# test -------------------------------------------------------------------------
skip_if_not_installed("GenomicFeatures")
bad = tempfile(fileext = ".gtf.gz")
writeLines("not a gtf", bad)
local_mocked_bindings(
    .fetch_genome_gtf = function(genome) bad,
    .get_or_build_txdb = function(gtf) stop("truncated file")
  )
