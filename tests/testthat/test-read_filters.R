# Read-level filters and downsampling of read_methylation() on the fixture.

read_all = function(...) {
  suppressWarnings(read_methylation(fixture_bam(), "chr1:1000-7000", ...))
}

read_all_region = function(region, ...) {
  suppressWarnings(read_methylation(fixture_bam(), region, ...))
}

test_that("strand_filter keeps only the requested strand", {
  both = read_all(max_reads = Inf)
  plus = read_all(max_reads = Inf, strand_filter = "+")
  minus = read_all(max_reads = Inf, strand_filter = "-")

  expect_true(all(c("+", "-") %in% both$reads$strand))
  expect_true(all(plus$reads$strand == "+"))
  expect_true(all(minus$reads$strand == "-"))
  expect_equal(nrow(plus$reads) + nrow(minus$reads), nrow(both$reads))
  # Calls follow their reads
  expect_true(all(plus$sites$read_name %in% plus$reads$read_name))
})

test_that("strand_filter = NULL keeps both strands", {
  both = read_all(max_reads = Inf)
  null = read_all(max_reads = Inf, strand_filter = NULL)
  expect_setequal(unique(null$reads$strand), c("+", "-"))
  expect_identical(null$reads$read_name, both$reads$read_name)
  # Order and repeats do not matter
  expect_identical(read_all(max_reads = Inf, strand_filter = c("-", "+", "-"))$reads$read_name,
                   both$reads$read_name)
})

test_that("strand_filter is validated", {
  msg = "`strand_filter` must be NULL or one or more of \"\\+\", \"-\""
  expect_error(read_all(strand_filter = "x"), msg)
  expect_error(read_all(strand_filter = character(0)), msg)
  expect_error(read_all(strand_filter = c("+", NA)), msg)
  expect_error(read_all(strand_filter = 1), msg)
  expect_error(read_all(strand_filter = ""), msg)
})

test_that("per_group_downsample caps every group and drops ungrouped reads", {
  full = read_all(group_tag = "HP", max_reads = Inf)
  sizes = table(full$reads$group)
  expect_true(all(sizes > 5L))
  expect_true(anyNA(full$reads$group))

  per_group = read_all(group_tag = "HP", max_reads = 5, per_group_downsample = TRUE,
                       seed = 1)
  expect_false(anyNA(per_group$reads$group))
  expect_equal(as.integer(table(per_group$reads$group)), rep(5L, length(sizes)))
  expect_setequal(unique(per_group$sites$group), names(sizes))

  # Without it the cap is global, over all reads including ungrouped ones.
  global = read_all(group_tag = "HP", max_reads = 5, seed = 1)
  expect_equal(nrow(global$reads), 5L)
})

test_that("per_group_downsample warns when no read with a group is left", {
  # chr1:320-360 holds read036 (HP 1, minus strand) and read063 (no HP, plus
  # strand): the strand filter leaves only the unphased read, which
  # per-group downsampling drops.
  expect_warning(
    md <- read_methylation(fixture_bam(), "chr1:320-360", group_tag = "HP",
                           strand_filter = "+", per_group_downsample = TRUE),
    "No reads with a group remain for `per_group_downsample = TRUE`"
  )
  expect_s3_class(md, "methylation_data")
  expect_equal(nrow(md$reads), 0L)
  expect_equal(nrow(md$sites), 0L)
  expect_identical(md$group_tag, "HP")
  expect_true("group" %in% names(md$reads))
  # The same filter without per-group downsampling keeps the unphased read.
  expect_equal(nrow(read_all_region("chr1:320-360", group_tag = "HP",
                                    strand_filter = "+")$reads), 1L)
})

test_that("a max_reads beyond the integer range means no cap", {
  expect_equal(nrow(read_all(max_reads = 1e10)$reads),
               nrow(read_all(max_reads = Inf)$reads))
  expect_equal(nrow(read_all(group_tag = "HP", max_reads = 1e10,
                             per_group_downsample = TRUE)$reads),
               nrow(read_all(group_tag = "HP", max_reads = Inf,
                             per_group_downsample = TRUE)$reads))
})

test_that("per_group_downsample is ignored for ungrouped data", {
  md = read_all(max_reads = 7, per_group_downsample = TRUE, seed = 1)
  expect_equal(nrow(md$reads), 7L)
})
