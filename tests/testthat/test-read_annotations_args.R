# Argument checks of read_annotations(): they run before any download or
# import. No network: the GTF fetch is mocked so that a test fails if it is
# reached.

.no_fetch = function(...) stop("download reached")

test_that("`genome` must be one supported shorthand", {
  skip_if(utils::packageVersion("testthat") < "3.1.7")
  local_mocked_bindings(.fetch_genome_gtf = .no_fetch)
  for (bad in list(1, c("hg38", "chm13"), NA_character_, "")) {
    expect_error(read_annotations(genome = bad, region = "chr1:1-100"),
                 "`genome` must be a single non-empty character string")
  }
  expect_error(read_annotations(genome = "hg19", region = "chr1:1-100"),
               "`genome` must be one of \"hg38\", \"chm13\"")
})

test_that("`gtf` must name an existing file or a URL", {
  skip_if(utils::packageVersion("testthat") < "3.1.7")
  local_mocked_bindings(.get_or_build_txdb = .no_fetch)
  expect_error(read_annotations(gtf = c("a.gtf", "b.gtf"), region = "chr1:1-100"),
               "`gtf` must be a single non-empty character string")
  expect_error(read_annotations(gtf = 1, region = "chr1:1-100"),
               "`gtf` must be a single non-empty character string")
  missing_gtf = tempfile(fileext = ".gtf")
  expect_error(read_annotations(gtf = missing_gtf, region = "chr1:1-100"),
               "`gtf` file not found")
  # A URL passes the check and reaches the import
  expect_error(read_annotations(gtf = "https://example.org/a.gtf.gz",
                                region = "chr1:1-100"),
               "download reached")
})

test_that("`txdb` must be a TxDb object", {
  for (bad in list("TxDb.Hsapiens", data.frame(a = 1), 1)) {
    expect_error(read_annotations(txdb = bad, region = "chr1:1-100"),
                 "`txdb` must be a TxDb object")
  }
})

test_that("`region` is parsed before the GTF is downloaded or imported", {
  skip_if(utils::packageVersion("testthat") < "3.1.7")
  local_mocked_bindings(.fetch_genome_gtf = .no_fetch,
                        .get_or_build_txdb = .no_fetch)
  gtf = tempfile(fileext = ".gtf")
  writeLines("", gtf)
  for (bad_region in list("chr1:100", "chr1-1-100", NA_character_)) {
    err = tryCatch(read_annotations(genome = "hg38", region = bad_region),
                   error = conditionMessage)
    expect_false(grepl("download reached", err))
    err = tryCatch(read_annotations(gtf = gtf, region = bad_region),
                   error = conditionMessage)
    expect_false(grepl("download reached", err))
  }
})
