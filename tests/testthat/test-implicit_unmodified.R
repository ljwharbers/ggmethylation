# `implicit_unmodified`: unlisted canonical bases of the named codes become
# mod_prob = 0 sites, as with the MM `.` flag, whatever the entry's flag.

# --- A hand-built read with unflagged A+a and T-a entries -----------------
#
# POS 100, CIGAR 2S4M1D3M2I5M, SEQ TAACTGATCATGACTA (16 bases):
#
#   query  1 2 | 3   4   5   6   | D   | 7   8   9   | 10 11 | 12  13  14  15  16
#   base   T A | A   C   T   G   |     | A   T   C   | A  T  | G   A   C   T   A
#   ref    S S | 100 101 102 103 | 104 | 105 106 107 | I  I  | 108 109 110 111 112
#
# A (query 2, 3, 7, 10, 13, 16) and T (query 1, 5, 8, 11, 15) with a
# reference position: A at 100, 105, 109, 112 and T at 102, 106, 111. The
# A at query 2 and the T at query 1 are soft-clipped; the A at query 10 and
# the T at query 11 are inserted.
at_seq   = "TAACTGATCATGACTA"
at_cigar = "2S4M1D3M2I5M"
at_ref_a = c(100L, 105L, 109L, 112L)   # reference-aligned A of SEQ
at_ref_t = c(102L, 106L, 111L)         # reference-aligned T of SEQ

# Sites sorted by code and position, without row names, for comparisons that
# do not depend on the order rows are emitted in.
sorted_sites = function(s) {
  s = s[order(s$mod_code, s$position), , drop = FALSE]
  rownames(s) = NULL
  s
}

parse_at = function(mm, ml, strand, implicit = character(0)) {
  .parse_mods(at_seq, mm, as.integer(ml), "a", strand, at_cigar, 100L,
              implicit_unmodified = implicit)
}

test_that("plus strand: unflagged A+a / T-a give only listed calls by default", {
  # A+a: skip 2 A -> query 7 (ref 105); skip 0 -> query 10 (inserted).
  # T-a: skip 4 T -> query 15 (ref 111).
  res = parse_at("A+a,2,0;T-a,4;", c(250, 240, 230), "+")
  expect_equal(sorted_sites(res$sites)$position, c(105L, 111L))
  expect_equal(sorted_sites(res$sites)$mod_prob, c(250, 230) / 255)
  expect_equal(res$insertion_sites$query_pos, 10L)
  expect_equal(res$insertion_sites$mod_prob, 240 / 255)
})

test_that("plus strand: implicit_unmodified fills every other reference-aligned A and T", {
  mm = "A+a,2,0;T-a,4;"
  ml = c(250, 240, 230)
  base = parse_at(mm, ml, "+")
  res = parse_at(mm, ml, "+", implicit = "a")
  s = sorted_sites(res$sites)
  # One row per reference-aligned A and T; none for clipped or inserted bases.
  expect_equal(s$position, sort(c(at_ref_a, at_ref_t)))
  expect_false(anyDuplicated(s$position) > 0L)
  listed = s$position %in% c(105L, 111L)
  expect_equal(s$mod_prob[listed], c(250, 230) / 255)
  expect_true(all(s$mod_prob[!listed] == 0))
  expect_true(all(s$mod_code == "a"))
  # Listed calls unchanged, insertion sites unchanged (no zero rows there).
  expect_identical(sorted_sites(res$sites[res$sites$mod_prob > 0, ]),
                   sorted_sites(base$sites))
  expect_identical(res$insertion_sites, base$insertion_sites)
})

test_that("minus strand: the complement is searched from the end, and filled", {
  # Reverse strand: A+a counts T of SEQ from the end (query 15, 11, 8, 5, 1),
  # T-a counts A of SEQ from the end (query 16, 13, 10, 7, 3, 2).
  # A+a,0,1 -> query 15 (ref 111), query 8 (ref 106). T-a,2 -> query 10
  # (inserted).
  mm = "A+a,0,1;T-a,2;"
  ml = c(200, 210, 220)
  base = parse_at(mm, ml, "-")
  expect_equal(sorted_sites(base$sites)$position, c(106L, 111L))
  expect_equal(sorted_sites(base$sites)$mod_prob, c(210, 200) / 255)
  expect_equal(base$insertion_sites$query_pos, 10L)

  res = parse_at(mm, ml, "-", implicit = "a")
  s = sorted_sites(res$sites)
  # The same reference-aligned A and T of SEQ: on the original read they are
  # T and A.
  expect_equal(s$position, sort(c(at_ref_a, at_ref_t)))
  listed = s$position %in% c(106L, 111L)
  expect_equal(s$mod_prob[listed], c(210, 200) / 255)
  expect_true(all(s$mod_prob[!listed] == 0))
  expect_identical(res$insertion_sites, base$insertion_sites)
})

test_that("each entry of a two-strand code is filled on its own base", {
  # Only the A+a entry: zeros at A only. Only T-a: zeros at T only.
  a_only = sorted_sites(parse_at("A+a,2,0;", c(250, 240), "+", implicit = "a")$sites)
  expect_equal(a_only$position, at_ref_a)
  t_only = sorted_sites(parse_at("T-a,4;", 230, "+", implicit = "a")$sites)
  expect_equal(t_only$position, at_ref_t)
  # An entry listing no base: every reference-aligned base is a zero.
  none = sorted_sites(parse_at("A+a;T-a;", integer(0), "+", implicit = "a")$sites)
  expect_equal(none$position, sort(c(at_ref_a, at_ref_t)))
  expect_true(all(none$mod_prob == 0))
})

test_that("a read without an entry for the code gets nothing", {
  res = .parse_mods("ACGTACGT", "C+m,0;", 200L, c("m", "a"), "+", "8M", 1L,
                    implicit_unmodified = "a")
  expect_identical(unique(res$sites$mod_code), "m")
  expect_equal(nrow(res$sites), 1L)
})

test_that("in a combined C+mh entry only the implicit code is filled", {
  # C at query 2, 5, 6, 9 (CIGAR 10M at 1: query = reference). C+mh,0,2
  # lists C 1 and C 4 (query 2 and 9); ML interleaves m, h per base.
  args = list(seq = "ACGTCCGACG", mm_tag = "C+mh,0,2;", ml_tag = c(10L, 20L, 30L, 40L),
              mod_codes = c("m", "h"), strand = "+", cigar = "10M", pos = 1L)
  base = do.call(.parse_mods, args)
  res = do.call(.parse_mods, c(args, list(implicit_unmodified = "h")))
  m_base = base$sites[base$sites$mod_code == "m", ]
  m_res = res$sites[res$sites$mod_code == "m", ]
  expect_identical(m_res, m_base)
  h = sorted_sites(res$sites[res$sites$mod_code == "h", ])
  expect_equal(h$position, c(2L, 5L, 6L, 9L))
  expect_equal(h$mod_prob, c(20, 0, 0, 40) / 255)
  # Rows still grouped by code in mod_codes order.
  expect_identical(rle(res$sites$mod_code)$values, c("m", "h"))
})

test_that("the option overrides an explicit `?`; a `.` entry is unchanged", {
  q = .parse_mods("ACGTCCGACG", "C+m?,0;", 200L, "m", "+", "10M", 1L,
                  implicit_unmodified = "m")
  expect_equal(sorted_sites(q$sites)$position, c(2L, 5L, 6L, 9L))
  expect_equal(sorted_sites(q$sites)$mod_prob, c(200, 0, 0, 0) / 255)
  q0 = .parse_mods("ACGTCCGACG", "C+m?,0;", 200L, "m", "+", "10M", 1L)
  expect_equal(q0$sites$position, 2L)

  dot = .parse_mods("ACGTCCGACG", "C+m.,0;", 200L, "m", "+", "10M", 1L)
  expect_identical(.parse_mods("ACGTCCGACG", "C+m.,0;", 200L, "m", "+", "10M", 1L,
                               implicit_unmodified = "m"), dot)
  expect_equal(nrow(dot$sites), 4L)
})

test_that("parse_mm_ml() takes a logical implicit_unmodified, default FALSE", {
  expect_identical(
    parse_mm_ml(at_seq, "A+a,2,0;T-a,4;", c(250L, 240L, 230L), "a", "+", at_cigar, 100L),
    parse_mm_ml(at_seq, "A+a,2,0;T-a,4;", c(250L, 240L, 230L), "a", "+", at_cigar, 100L,
                implicit_unmodified = FALSE)
  )
  res = parse_mm_ml(at_seq, "A+a,2,0;T-a,4;", c(250L, 240L, 230L), "a", "+", at_cigar,
                    100L, implicit_unmodified = TRUE)
  expect_equal(sort(res$sites$position), sort(c(at_ref_a, at_ref_t)))
  expect_error(parse_mm_ml(at_seq, "A+a,2;", 250L, "a", "+", at_cigar, 100L,
                           implicit_unmodified = "a"),
               "`implicit_unmodified` must be TRUE or FALSE")
})

# --- read_methylation() on a tiny m6A BAM ---------------------------------

iu_sam_record = function(qname, flag, pos, cigar, seq, tags = character(0)) {
  paste(c(qname, flag, "chr1", pos, 60, cigar, "*", 0, 0, seq, "*", tags),
        collapse = "\t")
}

# Two reads with the hand-built SEQ/CIGAR above: one on each strand, with
# unflagged A+a / T-a entries.
iu_bam = function() {
  sam = tempfile(fileext = ".sam")
  writeLines(c(
    "@HD\tVN:1.6\tSO:unsorted",
    "@SQ\tSN:chr1\tLN:10000",
    iu_sam_record("plus", 0, 100, at_cigar, at_seq,
                  c("MM:Z:A+a,2,0;T-a,4;", "ML:B:C,250,240,230")),
    iu_sam_record("minus", 16, 100, at_cigar, at_seq,
                  c("MM:Z:A+a,0,1;T-a,2;", "ML:B:C,200,210,220"))
  ), sam)
  Rsamtools::asBam(sam, tempfile("implicit"), indexDestination = TRUE)
}

test_that("read_methylation() validates implicit_unmodified", {
  bam = iu_bam()
  expect_error(read_methylation(bam, "chr1:90-120", mod_code = "a", implicit_unmodified = 1),
               "`implicit_unmodified` must be NULL or one or more of \"a\"")
  expect_error(read_methylation(bam, "chr1:90-120", mod_code = "a", implicit_unmodified = "m"),
               "`implicit_unmodified`")
  expect_error(read_methylation(bam, "chr1:90-120", mod_code = "a",
                                implicit_unmodified = NA_character_),
               "`implicit_unmodified`")
  expect_error(read_methylation(bam, "chr1:90-120", mod_code = "a",
                                implicit_unmodified = character(0)),
               "`implicit_unmodified`")
})

test_that("read_methylation() fills unlisted A/T of both reads and stores the codes", {
  bam = iu_bam()
  md0 = read_methylation(bam, "chr1:90-120", mod_code = "a")
  md = read_methylation(bam, "chr1:90-120", mod_code = "a",
                        implicit_unmodified = c("a", "a"))
  expect_identical(md$implicit_unmodified, "a")
  expect_null(md0$implicit_unmodified)
  expect_false("implicit_unmodified" %in% names(md0))

  expect_equal(nrow(md0$sites), 4L)
  for (rn in c("plus", "minus")) {
    s = md$sites[md$sites$read_name == rn, ]
    expect_equal(sort(s$position), sort(c(at_ref_a, at_ref_t)))
  }
  # The calls of the default object are all still there, unchanged.
  key = function(s) paste(s$read_name, s$position, s$mod_prob)
  expect_true(all(key(md0$sites) %in% key(md$sites)))
  expect_identical(md$insertion_sites, md0$insertion_sites)
  expect_identical(md$reads, md0$reads)

  # Restricted to the region like any other call.
  md_win = read_methylation(bam, "chr1:104-108", mod_code = "a", implicit_unmodified = "a")
  expect_equal(sort(unique(md_win$sites$position)), c(105L, 106L))
  expect_equal(nrow(md_win$sites), 4L)
})

test_that("print() and summary() name the implicit codes only when set", {
  bam = iu_bam()
  md = read_methylation(bam, "chr1:90-120", mod_code = "a", implicit_unmodified = "a")
  expect_output(print(md), "Unlisted bases counted as unmodified for: a$")
  s = summary(md)
  expect_identical(s$implicit_unmodified, "a")
  expect_output(print(s), "Implicit zeros: +a \\(unlisted bases counted as unmodified\\)")
  expect_equal(s$overall_mean_mod_prob, round(mean(md$sites$mod_prob), 4L))

  md0 = read_methylation(bam, "chr1:90-120", mod_code = "a")
  expect_false(any(grepl("unmodified|Implicit", utils::capture.output(print(md0)))))
  s0 = summary(md0)
  expect_false("implicit_unmodified" %in% names(s0))
  expect_false(any(grepl("Implicit", utils::capture.output(print(s0)))))
})

test_that("an empty result keeps the implicit codes", {
  bam = iu_bam()
  expect_warning(
    md <- read_methylation(bam, "chr1:5000-5100", mod_code = "a", implicit_unmodified = "a"),
    "No reads found"
  )
  expect_identical(md$implicit_unmodified, "a")
  expect_output(print(md), "Unlisted bases counted as unmodified for: a")
})

test_that("objects with and without the slot print, summarise, merge and write", {
  bam = iu_bam()
  md = read_methylation(bam, "chr1:90-120", mod_code = "a", implicit_unmodified = "a")
  # An object made before the option existed has no such element.
  old = md
  old$implicit_unmodified = NULL
  old$sites = old$sites[old$sites$mod_prob > 0, ]
  expect_false("implicit_unmodified" %in% names(old))
  expect_silent(utils::capture.output(print(old), print(summary(old))))

  expect_warning(merged <- merge_methylation(new = md, old = old),
                 "new: a; old: none")
  expect_s3_class(merged, "multi_methylation_data")
  out = utils::capture.output(print(merged), print(summary(merged)))
  expect_equal(sum(grepl("Implicit zeros:", out, fixed = TRUE)), 1L)
  expect_no_error(plot_methylation(md))
  expect_no_error(plot_methylation(merged))

  prefix = file.path(tempdir(), "implicit_unmodified_write")
  expect_no_error(suppressMessages(write_methylation(md, prefix)))
  expect_no_error(suppressMessages(write_methylation(old, paste0(prefix, "_old"))))

  # A hand-built object without the slot (as made by older versions).
  hand = make_test_data(
    reads_df = data.frame(read_name = "r1", start = 1000L, end = 1100L, strand = "+",
                          stringsAsFactors = FALSE),
    sites_df = data.frame(read_name = "r1", position = 1050L, mod_prob = 0.5,
                          mod_code = "m", stringsAsFactors = FALSE)
  )
  expect_silent(utils::capture.output(print(hand), print(summary(hand))))
})
