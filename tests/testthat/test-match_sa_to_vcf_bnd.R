# Tests for match_sa_to_vcf_bnd() in R/variant_overlay_bnd.R
# Internal function — call via ggmethylation:::match_sa_to_vcf_bnd()
#
# Signature:
#   match_sa_to_vcf_bnd(reads, bnd_df, tol = 50L)
#
# reads:  data.frame with columns read_name, sa_chrom, sa_pos (and optionally
#         others). sa_chrom / sa_pos are NA for non-SA reads.
# bnd_df: data.frame with columns position (int), mate_chrom (chr),
#         mate_pos (int). May be NULL or zero-row.
# tol:    integer position tolerance in bp (default 50L).
#
# Returns: reads with new logical column vcf_validated.
#
# A read's SA tag gives a coordinate on the SA chromosome, i.e. on the BND's
# *mate* side, so sa_pos must be compared with mate_pos. The helpers below put
# the BND's local position (chr1:6000) and its mate (chr7:1010) far apart and on
# different chromosomes so that a comparison against the wrong column fails.

# Helpers --------------------------------------------------------------------

make_reads = function(read_name = "r1",
                       sa_chrom  = "chr7",
                       sa_pos    = 1000L) {
  data.frame(
    read_name = read_name,
    sa_chrom  = sa_chrom,
    sa_pos    = as.integer(sa_pos),
    stringsAsFactors = FALSE
  )
}

make_bnd = function(position   = 6000L,
                     mate_chrom = "chr7",
                     mate_pos   = 1010L) {
  data.frame(
    position   = as.integer(position),
    mate_chrom = mate_chrom,
    mate_pos   = as.integer(mate_pos),
    stringsAsFactors = FALSE
  )
}

# --- NULL / empty bnd_df -------------------------------------------------------

test_that("match_sa_to_vcf_bnd returns vcf_validated FALSE for NULL bnd_df", {
  reads  = make_reads()
  result = ggmethylation:::match_sa_to_vcf_bnd(reads, NULL)

  expect_true("vcf_validated" %in% names(result))
  expect_false(any(result$vcf_validated))
})

test_that("match_sa_to_vcf_bnd returns vcf_validated FALSE for 0-row bnd_df", {
  reads  = make_reads()
  bnd_df = data.frame(
    position   = integer(0L),
    mate_chrom = character(0L),
    mate_pos   = integer(0L),
    stringsAsFactors = FALSE
  )
  result = ggmethylation:::match_sa_to_vcf_bnd(reads, bnd_df)

  expect_true("vcf_validated" %in% names(result))
  expect_false(any(result$vcf_validated))
})

# --- Matching against the mate coordinate -------------------------------------

test_that("match_sa_to_vcf_bnd sets vcf_validated TRUE when sa_pos is near mate_pos", {
  reads  = make_reads(sa_chrom = "chr7", sa_pos = 1000L)
  bnd_df = make_bnd(position = 6000L, mate_chrom = "chr7", mate_pos = 1010L)  # |1000 - 1010| = 10

  result = ggmethylation:::match_sa_to_vcf_bnd(reads, bnd_df, tol = 50L)

  expect_true(result$vcf_validated[1L])
})

test_that("match_sa_to_vcf_bnd ignores the BND's local position", {
  # sa_pos equals the local position exactly but is 4990 bp from the mate.
  reads  = make_reads(sa_chrom = "chr7", sa_pos = 6000L)
  bnd_df = make_bnd(position = 6000L, mate_chrom = "chr7", mate_pos = 1010L)

  result = ggmethylation:::match_sa_to_vcf_bnd(reads, bnd_df, tol = 50L)

  expect_false(result$vcf_validated[1L])
})

test_that("match_sa_to_vcf_bnd returns FALSE when chrom does not match", {
  reads  = make_reads(sa_chrom = "chr8", sa_pos = 1000L)
  bnd_df = make_bnd(mate_chrom = "chr7", mate_pos = 1010L)  # delta 10, wrong chrom

  result = ggmethylation:::match_sa_to_vcf_bnd(reads, bnd_df, tol = 50L)

  expect_false(result$vcf_validated[1L])
})

test_that("match_sa_to_vcf_bnd returns FALSE when position is out of tolerance", {
  reads  = make_reads(sa_chrom = "chr7", sa_pos = 1000L)
  bnd_df = make_bnd(mate_chrom = "chr7", mate_pos = 1100L)  # delta = 100 > 50

  result = ggmethylation:::match_sa_to_vcf_bnd(reads, bnd_df, tol = 50L)

  expect_false(result$vcf_validated[1L])
})

test_that("match_sa_to_vcf_bnd returns FALSE for reads with no SA tag", {
  reads = data.frame(
    read_name = c("r1", "r2"),
    sa_chrom  = c(NA_character_, NA_character_),
    sa_pos    = c(NA_integer_,   NA_integer_),
    stringsAsFactors = FALSE
  )
  bnd_df = make_bnd()

  result = ggmethylation:::match_sa_to_vcf_bnd(reads, bnd_df, tol = 50L)

  expect_false(any(result$vcf_validated))
})

test_that("match_sa_to_vcf_bnd handles exact boundary: |delta| == tol -> TRUE", {
  reads  = make_reads(sa_chrom = "chr7", sa_pos = 1000L)
  bnd_df = make_bnd(mate_chrom = "chr7", mate_pos = 1050L)  # delta = 50 == tol

  result = ggmethylation:::match_sa_to_vcf_bnd(reads, bnd_df, tol = 50L)

  expect_true(result$vcf_validated[1L])
})

test_that("match_sa_to_vcf_bnd handles exact boundary: |delta| == tol + 1 -> FALSE", {
  reads  = make_reads(sa_chrom = "chr7", sa_pos = 1000L)
  bnd_df = make_bnd(mate_chrom = "chr7", mate_pos = 1051L)  # delta = 51 > tol

  result = ggmethylation:::match_sa_to_vcf_bnd(reads, bnd_df, tol = 50L)

  expect_false(result$vcf_validated[1L])
})

test_that("match_sa_to_vcf_bnd tolerates BND rows whose mate could not be parsed", {
  reads  = make_reads(sa_chrom = "chr7", sa_pos = 1000L)
  bnd_df = rbind(
    make_bnd(mate_chrom = NA_character_, mate_pos = NA_integer_),
    make_bnd(mate_chrom = "chr7", mate_pos = 1010L)
  )

  result = ggmethylation:::match_sa_to_vcf_bnd(reads, bnd_df, tol = 50L)
  expect_true(result$vcf_validated[1L])

  result_na = ggmethylation:::match_sa_to_vcf_bnd(reads, bnd_df[1L, ], tol = 50L)
  expect_false(result_na$vcf_validated[1L])
})

test_that("match_sa_to_vcf_bnd always produces a logical vcf_validated column", {
  reads  = make_reads()
  bnd_df = make_bnd()

  result = ggmethylation:::match_sa_to_vcf_bnd(reads, bnd_df)

  expect_type(result$vcf_validated, "logical")
})

test_that("match_sa_to_vcf_bnd handles mixed SA and non-SA reads correctly", {
  reads = data.frame(
    read_name = c("r1", "r2", "r3"),
    sa_chrom  = c("chr7", NA_character_, "chr7"),
    sa_pos    = c(1000L,   NA_integer_,   2000L),
    stringsAsFactors = FALSE
  )
  # Only r1 should match (correct chrom + within tol of mate_pos 1010);
  # r2 has no SA; r3 is 990 bp from the mate.
  bnd_df = make_bnd(mate_chrom = "chr7", mate_pos = 1010L)

  result = ggmethylation:::match_sa_to_vcf_bnd(reads, bnd_df, tol = 50L)

  expect_true(result$vcf_validated[1L])   # r1: match
  expect_false(result$vcf_validated[2L])  # r2: no SA
  expect_false(result$vcf_validated[3L])  # r3: wrong position
})

test_that("SA reads on the fixture are validated against the BND mate", {
  skip_if_not_installed("VariantAnnotation")
  bam = testthat::test_path("fixtures", "synthetic.bam")
  vcf = testthat::test_path("fixtures", "synthetic.vcf.gz")
  md  = read_methylation(bam, "chr1:1000-7000")
  vd  = read_variants(vcf, "chr1:1000-7000")

  # The fixture BND is chr1:6000 -> chr7:5000. Six primary reads carry
  # SA:chr7,5000; five carry SA:chr3,12000 and one supplementary read carries
  # SA:chr1,4000, neither of which matches.
  bnd = vd$variants[vd$variants$type %in% "BND", , drop = FALSE]
  res = ggmethylation:::match_sa_to_vcf_bnd(md$reads, bnd, tol = vd$bnd_match_tol)
  validated = res$read_name[res$vcf_validated]
  expect_setequal(
    validated,
    c("read011", "read022", "read033", "read044", "read055", "read066")
  )
})

# --- Either end of the partner: both bracket orientations --------------------
#
# A breakend's mate piece either starts at the mate position p (ALT `t[p[` /
# `[p[t`: the partner extends to the right of p, its POS is p) or ends there
# (ALT `t]p]` / `]p]t`: the partner extends to the left of p, its last
# reference base is p). The second kind starts far from p, so a partner of
# any length must match by its end.

flank_reads = function(cigar, sa) {
  cbind(data.frame(read_name = paste0("r", seq_along(cigar)), stringsAsFactors = FALSE),
        ggmethylation:::.sa_columns(cigar, rep("+", length(cigar)), sa))
}

test_that(".sa_columns stores each partner's last reference base", {
  cols = flank_reads(c("1000M400S", "400S1000M", "300S1000M300S", "1000M"),
                     c("chr7,4601,-,400M,60,0;",
                       "chr7,4601,+,400M,60,0;",
                       "chr3,100,+,1300S300M,60,0;chr7,4601,+,10M2D390M1200H,60,0;",
                       "chr7,4601,+,400M,60,0;"))
  # sa_end belongs to the first entry; an unclipped alignment's partner has
  # an end but no flank.
  expect_identical(cols$sa_end, c(5000L, 5000L, 399L, 5000L))
  expect_identical(cols$sa_end_right, c(5000L, NA, 399L, NA))
  expect_identical(cols$sa_end_left, c(NA, 5000L, 5002L, NA))
  # An unparseable SA CIGAR gives no end, but keeps its POS.
  bad = flank_reads(c("1000M400S", "1000M400S"),
                    c("chr7,4601,-,garbage,60,0;", "chr7,4601,-,400S,60,0;"))
  expect_identical(bad$sa_pos, c(4601L, 4601L))
  expect_identical(bad$sa_end, c(NA_integer_, NA_integer_))
  expect_identical(bad$sa_end_right, c(NA_integer_, NA_integer_))
})

test_that("a t]p] partner ending at the mate position validates (right flank)", {
  # BND A]chr7:5000]: the read continues on chr7 in a piece that ends at 5000.
  reads = flank_reads("1000M400S", "chr7,4601,-,400M,60,0;")
  bnd = make_bnd(mate_pos = 5000L)
  res = ggmethylation:::match_sa_to_vcf_bnd(reads, bnd, tol = 50L)
  expect_true(res$vcf_validated)
  expect_true(res$vcf_validated_right)
  expect_false(res$vcf_validated_left)
  # 399 bp from POS: without the end it would not match.
  expect_gt(abs(5000L - reads$sa_pos), 50L)
})

test_that("a ]p]t partner ending at the mate position validates (left flank)", {
  # BND ]chr7:5000]A: the read comes from a chr7 piece that ends at 5000.
  reads = flank_reads("400S1000M", "chr7,4601,+,400M,60,0;")
  res = ggmethylation:::match_sa_to_vcf_bnd(reads, make_bnd(mate_pos = 5020L), tol = 50L)
  expect_true(res$vcf_validated)
  expect_true(res$vcf_validated_left)
  expect_false(res$vcf_validated_right)
})

test_that("partners starting at the mate position still validate by POS", {
  # t[p[ (right flank) and [p[t (left flank): the piece starts at p.
  reads = flank_reads(c("1000M400S", "400S1000M"),
                      c("chr7,5000,+,400M,60,0;", "chr7,5000,-,400M,60,0;"))
  res = ggmethylation:::match_sa_to_vcf_bnd(reads, make_bnd(mate_pos = 5000L), tol = 50L)
  expect_equal(res$vcf_validated, c(TRUE, TRUE))
  expect_equal(res$vcf_validated_right, c(TRUE, FALSE))
  expect_equal(res$vcf_validated_left, c(FALSE, TRUE))
})

test_that("a partner with neither end near the mate does not validate", {
  reads = flank_reads("1000M400S", "chr7,4601,-,400M,60,0;")
  res = ggmethylation:::match_sa_to_vcf_bnd(reads, make_bnd(mate_pos = 4800L), tol = 50L)
  expect_false(res$vcf_validated)
  expect_false(res$vcf_validated_right)
})

test_that("objects without the end columns match by POS only, silently", {
  reads = flank_reads(c("1000M400S", "1000M400S"),
                      c("chr7,4601,-,400M,60,0;", "chr7,4990,-,400M,60,0;"))
  bnd = make_bnd(mate_pos = 5000L)
  # Older / hand-built: per-flank columns, no *_end columns
  old = reads[, setdiff(names(reads), c("sa_end", "sa_end_left", "sa_end_right"))]
  expect_silent(res <- ggmethylation:::match_sa_to_vcf_bnd(old, bnd, tol = 50L))
  expect_equal(res$vcf_validated, c(FALSE, TRUE))
  expect_equal(res$vcf_validated_right, c(FALSE, TRUE))
  # First-partner columns only
  res = ggmethylation:::match_sa_to_vcf_bnd(old[, c("read_name", "sa_chrom", "sa_pos")],
                                            bnd, tol = 50L)
  expect_equal(res$vcf_validated, c(FALSE, TRUE))
  # sa_end alone (no flank columns) is used for the first partner
  res = ggmethylation:::match_sa_to_vcf_bnd(reads[, c("read_name", "sa_chrom", "sa_pos",
                                                      "sa_end")], bnd, tol = 50L)
  expect_equal(res$vcf_validated, c(TRUE, TRUE))
})

test_that("several reads and BND rows are matched together", {
  reads = flank_reads(c("1000M400S", "1000M400S", "400S1000M", "1000M"),
                      c("chr7,4601,-,400M,60,0;", "chr3,11701,+,300M,60,0;",
                        "chr3,20000,+,300M,60,0;", NA))
  bnd = data.frame(position = c(6000L, 6500L, 7000L),
                   mate_chrom = c("chr7", "chr3", NA),
                   mate_pos = c(5000L, 12000L, NA), stringsAsFactors = FALSE)
  res = ggmethylation:::match_sa_to_vcf_bnd(reads, bnd, tol = 50L)
  expect_equal(res$vcf_validated, c(TRUE, TRUE, FALSE, FALSE))
})

# --- Tests for build_bnd_layer() ---------------------------------------------

test_that("build_bnd_layer returns NULL for NULL input", {
  expect_null(ggmethylation:::build_bnd_layer(NULL))
})

test_that("build_bnd_layer returns a single mate-label layer for a one-row bnd_df", {
  bnd_df = data.frame(
    position   = 1000L,
    mate_chrom = "chr7",
    mate_pos   = 5000L,
    stringsAsFactors = FALSE
  )
  result = ggmethylation:::build_bnd_layer(bnd_df)

  expect_type(result, "list")
  expect_length(result, 1L)
})

test_that("build_bnd_layer labels a breakend without a mate with the bare symbol", {
  bnd_df = data.frame(
    position   = c(1000L, 2000L),
    mate_chrom = c("chr7", NA),
    mate_pos   = c(1234567L, NA),
    stringsAsFactors = FALSE
  )
  result = ggmethylation:::build_bnd_layer(bnd_df)
  expect_identical(result[[1]]$data$mate_label,
                   c("BND chr7:1,234,567", "BND"))
})
