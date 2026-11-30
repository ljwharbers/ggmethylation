# The genome GTF cache of read_annotations(): no network, the download is
# mocked through the internal .download_file() seam.

test_that("an interrupted GTF download leaves no cache file behind", {
  skip_if(utils::packageVersion("testthat") < "3.1.7")
  cache = file.path(tempfile("gtfcache"))
  old_opts = options(ggmethylation.cache_dir = cache, timeout = 60)
  on.exit(options(old_opts), add = TRUE)
  dest = file.path(cache, basename(ggmethylation:::.genome_gtf_urls$hg38))

  seen_timeout = NULL
  local_mocked_bindings(.download_file = function(url, destfile) {
    seen_timeout <<- getOption("timeout")
    writeLines("truncated", destfile)  # partial content, then the failure
    stop("Timeout of 60 seconds was reached")
  })
  expect_error(
    suppressMessages(ggmethylation:::.fetch_genome_gtf("hg38")),
    "Failed to download GTF for genome 'hg38'"
  )
  expect_false(file.exists(dest))
  expect_false(file.exists(paste0(dest, ".part")))
  # The timeout is raised for the download only
  expect_gte(seen_timeout, 3600)
  expect_equal(getOption("timeout"), 60)
})

test_that("a complete GTF download is moved into the cache and then reused", {
  skip_if(utils::packageVersion("testthat") < "3.1.7")
  cache = file.path(tempfile("gtfcache"))
  old_opts = options(ggmethylation.cache_dir = cache)
  on.exit(options(old_opts), add = TRUE)
  dest = file.path(cache, basename(ggmethylation:::.genome_gtf_urls$chm13))

  n_calls = 0L
  local_mocked_bindings(.download_file = function(url, destfile) {
    n_calls <<- n_calls + 1L
    writeLines("complete", destfile)
    0L
  })
  expect_message(path <- ggmethylation:::.fetch_genome_gtf("chm13"), "Downloading")
  expect_identical(path, dest)
  expect_identical(readLines(dest), "complete")
  expect_false(file.exists(paste0(dest, ".part")))

  expect_message(ggmethylation:::.fetch_genome_gtf("chm13"), "Using cached GTF")
  expect_identical(n_calls, 1L)
})

test_that("a download that reports a non-zero status is not cached", {
  skip_if(utils::packageVersion("testthat") < "3.1.7")
  cache = file.path(tempfile("gtfcache"))
  old_opts = options(ggmethylation.cache_dir = cache)
  on.exit(options(old_opts), add = TRUE)
  dest = file.path(cache, basename(ggmethylation:::.genome_gtf_urls$hg38))

  local_mocked_bindings(.download_file = function(url, destfile) {
    writeLines("truncated", destfile)
    1L
  })
  expect_error(suppressMessages(ggmethylation:::.fetch_genome_gtf("hg38")),
               "Failed to download GTF")
  expect_false(file.exists(dest))
  expect_false(file.exists(paste0(dest, ".part")))
})

test_that("an unreadable genome cache file is removed with a clear error", {
  skip_if_not_installed("GenomicFeatures")
  skip_if_not_installed("rtracklayer")
  bad = tempfile(fileext = ".gtf.gz")
  writeLines("not a gtf", bad)
  local_mocked_bindings(
    .fetch_genome_gtf = function(genome) bad,
    .import_gtf = function(gtf) stop("truncated file")
  )
  expect_error(read_annotations(genome = "hg38", region = "chr1:1-100"),
               "could not be read and was removed")
  expect_false(file.exists(bad))
})

test_that("a failure after the import keeps the genome cache file", {
  skip_if_not_installed("GenomicFeatures")
  skip_if_not_installed("rtracklayer")
  good = tempfile(fileext = ".gtf.gz")
  writeLines("stands in for a valid cache file", good)
  local_mocked_bindings(
    .fetch_genome_gtf = function(genome) good,
    .import_gtf = function(gtf) GenomicRanges::GRanges(),
    # e.g. txdbmaker is not installed
    .make_txdb_from_granges = function(gr) stop("package 'txdbmaker' is required")
  )
  expect_error(read_annotations(genome = "hg38", region = "chr1:1-100"),
               "txdbmaker")
  expect_true(file.exists(good))
})

test_that("a user-supplied GTF that cannot be imported is never removed", {
  skip_if_not_installed("GenomicFeatures")
  skip_if_not_installed("rtracklayer")
  mine = tempfile(fileext = ".gtf")
  writeLines("not a gtf", mine)
  local_mocked_bindings(.import_gtf = function(gtf) stop("bad file"))
  expect_error(read_annotations(gtf = mine, region = "chr1:1-100"), "bad file")
  expect_true(file.exists(mine))
})
