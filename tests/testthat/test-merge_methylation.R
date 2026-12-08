# Tests for merge_methylation() in R/merge_methylation.R
# merge_methylation(..., .list = NULL) -> multi_methylation_data

# Helper: build a minimal methylation_data without reading a BAM
make_methylation_data = function(chrom = "chr1", start = 1000L, end = 2000L,
                                  mod_code = "m", n_reads = 3L) {
  gr = GenomicRanges::GRanges(
    seqnames = chrom,
    ranges   = IRanges::IRanges(start = start, end = end)
  )

  reads = data.frame(
    read_name = paste0("r", seq_len(n_reads)),
    start     = rep(start, n_reads),
    end       = rep(end,   n_reads),
    strand    = rep("+",   n_reads),
    stringsAsFactors = FALSE
  )

  sites = data.frame(
    position  = integer(0L),
    mod_prob  = numeric(0L),
    read_name = character(0L),
    mod_code  = character(0L),
    stringsAsFactors = FALSE
  )

  structure(
    list(
      reads        = reads,
      sites        = sites,
      region       = gr,
      mod_code     = mod_code,
      group_tag    = NULL,
      snv_position = NULL,
      sequences    = setNames(character(0L), character(0L)),
      cigars       = setNames(character(0L), character(0L))
    ),
    class = "methylation_data"
  )
}

# --- Test 1: merging two valid objects returns correct structure ---

test_that("merge_methylation returns multi_methylation_data with correct structure", {
  md1 = make_methylation_data(n_reads = 3L)
  md2 = make_methylation_data(n_reads = 5L)

  merged = merge_methylation(sampleA = md1, sampleB = md2)

  expect_s3_class(merged, "multi_methylation_data")
  expect_named(merged, c("samples", "region", "mod_code"))
  expect_named(merged$samples, c("sampleA", "sampleB"))
  expect_equal(merged$mod_code, "m")
})

# --- Test 2: per-sample read counts are correct ---

test_that("merge_methylation preserves per-sample read counts", {
  md1 = make_methylation_data(n_reads = 3L)
  md2 = make_methylation_data(n_reads = 7L)

  merged = merge_methylation(s1 = md1, s2 = md2)

  expect_equal(nrow(merged$samples$s1$reads), 3L)
  expect_equal(nrow(merged$samples$s2$reads), 7L)
})

# --- Test 3: error when samples have different regions ---

test_that("merge_methylation errors on different regions", {
  md1 = make_methylation_data(chrom = "chr1", start = 1000L, end = 2000L)
  md2 = make_methylation_data(chrom = "chr2", start = 1000L, end = 2000L)

  expect_error(
    merge_methylation(a = md1, b = md2),
    regexp = "same genomic region"
  )
})

test_that("merge_methylation errors when start positions differ", {
  md1 = make_methylation_data(start = 1000L, end = 2000L)
  md2 = make_methylation_data(start = 3000L, end = 4000L)

  expect_error(
    merge_methylation(a = md1, b = md2),
    regexp = "same genomic region"
  )
})

# --- Test 4: error when samples have different mod_code ---

test_that("merge_methylation errors on different mod_code", {
  md1 = make_methylation_data(mod_code = "m")
  md2 = make_methylation_data(mod_code = "h")

  expect_error(
    merge_methylation(a = md1, b = md2),
    regexp = "mod_code"
  )
})

test_that("merge_methylation accepts the same mod codes in another order", {
  md1 = make_methylation_data(mod_code = c("m", "h"))
  md2 = make_methylation_data(mod_code = c("h", "m"))
  merged = merge_methylation(a = md1, b = md2)
  # The first sample's order is used for the merged object and every sample,
  # so read strips and smooth lines are ordered alike in every panel.
  expect_identical(merged$mod_code, c("m", "h"))
  expect_identical(merged$samples$a$mod_code, c("m", "h"))
  expect_identical(merged$samples$b$mod_code, c("m", "h"))

  # A real subset or superset of codes is still an error.
  expect_error(merge_methylation(a = md1, b = make_methylation_data(mod_code = "m")),
               "All samples must use the same modification code")
})

# --- Test 5: error when samples are unnamed ---

test_that("merge_methylation errors when samples are unnamed", {
  md1 = make_methylation_data()
  md2 = make_methylation_data()

  expect_error(
    merge_methylation(md1, md2),
    regexp = "must be named"
  )
})

test_that("merge_methylation errors when some names are empty strings", {
  md1 = make_methylation_data()
  md2 = make_methylation_data()
  lst = list(md1, md2)
  names(lst) = c("a", "")

  expect_error(
    merge_methylation(.list = lst),
    regexp = "must be named"
  )
})

# --- Test 6: print() method runs without error ---

test_that("print.multi_methylation_data runs without error", {
  md1 = make_methylation_data(n_reads = 2L)
  md2 = make_methylation_data(n_reads = 4L)
  merged = merge_methylation(x = md1, y = md2)

  expect_output(print(merged), "x: 2 reads")
  utils::capture.output(expect_invisible(print(merged)))
})

test_that("summary.multi_methylation_data covers every sample without printing", {
  merged = merge_methylation(x = make_methylation_data(n_reads = 2L),
                             y = make_methylation_data(n_reads = 4L))
  expect_silent(s <- summary(merged))
  expect_s3_class(s, "summary.multi_methylation_data")
  expect_equal(vapply(s, `[[`, integer(1L), "n_reads"), c(x = 2L, y = 4L))
  expect_output(print(s), "=== Sample: y ===")
})

# --- Test 7: names must be unique and present; clear errors for bad input ---

test_that("merge_methylation rejects duplicated sample names", {
  md1 = make_methylation_data()
  md2 = make_methylation_data()
  expect_error(merge_methylation(A = md1, A = md2), "unique.*'A'")
  expect_error(merge_methylation(.list = list(A = md1, A = md2)), "unique")
})

test_that("merge_methylation rejects NA sample names", {
  md1 = make_methylation_data()
  md2 = make_methylation_data()
  lst = list(md1, md2)
  names(lst) = c("A", NA)
  expect_error(merge_methylation(.list = lst), "must be named")
})

test_that("merge_methylation without samples says so", {
  expect_error(merge_methylation(), "at least one")
  expect_error(merge_methylation(.list = list()), "at least one")
})

test_that("merge_methylation explains that .list must be a list of objects", {
  md1 = make_methylation_data()
  expect_error(merge_methylation(.list = md1), "`.list` must be a named list")
})

# --- implicit_unmodified across samples ---

test_that("samples without implicit_unmodified merge and print as before", {
  md1 = make_methylation_data(n_reads = 2L)
  md2 = make_methylation_data(n_reads = 4L)
  expect_silent(merged <- merge_methylation(x = md1, y = md2))
  expect_named(merged, c("samples", "region", "mod_code"))
  expect_identical(
    utils::capture.output(print(merged)),
    c("multi_methylation_data object",
      "Region:   chr1:1000-2000",
      "Samples:  2",
      "Mod code: m",
      "",
      "Per-sample summary:",
      "  x: 2 reads",
      "  y: 4 reads")
  )
})

test_that("samples agreeing on implicit_unmodified merge silently and print the codes", {
  md1 = make_methylation_data(mod_code = c("m", "a"), n_reads = 2L)
  md2 = make_methylation_data(mod_code = c("a", "m"), n_reads = 4L)
  md1$implicit_unmodified = "a"
  md2$implicit_unmodified = "a"
  expect_silent(merged <- merge_methylation(x = md1, y = md2))
  expect_named(merged, c("samples", "region", "mod_code"))
  out = utils::capture.output(print(merged))
  expect_identical(out[5L], "Unlisted bases counted as unmodified for: a")
  expect_false(any(grepl("differ", out)))
})

test_that("samples differing in implicit_unmodified give one warning naming them", {
  md1 = make_methylation_data(mod_code = c("m", "a"), n_reads = 2L)
  md2 = make_methylation_data(mod_code = c("m", "a"), n_reads = 4L)
  md3 = make_methylation_data(mod_code = c("m", "a"), n_reads = 1L)
  md1$implicit_unmodified = "a"
  md3$implicit_unmodified = c("m", "a")
  # md2 lacks the slot (read without the option, or by an older version).
  expect_false("implicit_unmodified" %in% names(md2))
  w = testthat::capture_warnings(merged <- merge_methylation(x = md1, y = md2, z = md3))
  expect_length(w, 1L)
  expect_match(w, "`implicit_unmodified`", fixed = TRUE)
  expect_match(w, "x: a; y: none; z: m, a", fixed = TRUE)
  expect_match(w, "code(s) m, a", fixed = TRUE)
  expect_s3_class(merged, "multi_methylation_data")
  out = utils::capture.output(print(merged))
  expect_identical(
    out[5L],
    "Unlisted bases counted as unmodified: differs between samples (x: a; y: none; z: m, a)"
  )

  # Only the codes that differ are named.
  md2$implicit_unmodified = "a"
  w = testthat::capture_warnings(merge_methylation(x = md1, y = md2, z = md3))
  expect_length(w, 1L)
  expect_match(w, "code(s) m ", fixed = TRUE)
})
