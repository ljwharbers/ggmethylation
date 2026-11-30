# Which flank of a read carries its supplementary-alignment (SA) partner:
# .query_extent(), .sa_partner_sides(), .sa_columns() and .with_sa_sides() in
# R/utils.R, the per-flank BND match, the markers drawn by build_read_panel()
# and the packing gap.
#
# The hand-built CIGAR/SA pairs describe one physical read of 1000 bases (read
# coordinates 0..999 as sequenced), split over alignments whose aligned parts
# do not overlap in the read. A minus-strand record is stored reversed, so its
# CIGAR reads the read from base 999 down to 0: the bases i..j of the read
# give a CIGAR "<999 - j>{S,H} <len>M <i>{S,H}".

sides = function(cigar, strand, sa) {
  ggmethylation:::.sa_partner_sides(cigar, strand, sa)
}

sa_cols = function(cigar, strand, sa) {
  ggmethylation:::.sa_columns(cigar, strand, sa)
}

# --- .query_extent ------------------------------------------------------------

test_that(".query_extent places an alignment on the read as sequenced", {
  ext = ggmethylation:::.query_extent
  expect_equal(ext("100S500M400H", "+"), list(start = 100, end = 599, qlen = 1000))
  # minus strand: the trailing clip is the read-5' offset
  expect_equal(ext("100S500M400H", "-"), list(start = 400, end = 899, qlen = 1000))
  # a hard clip outside a soft clip on the same end, and an insertion
  expect_equal(ext("5H3S10M2I10M", "+"), list(start = 8, end = 29, qlen = 30))
  # deletions do not consume the read
  expect_equal(ext("10M50D10M", "+")$end, 19)
  expect_null(ext("*", "+"))
  expect_null(ext(NA_character_, "+"))
  expect_null(ext("garbage", "+"))
  expect_null(ext("10S", "+"))
})

# --- .sa_partner_sides: one partner -------------------------------------------

test_that("plus-strand read: a downstream hard-clipped partner is on the right", {
  # read 50..599 here (+), 600..999 on chr7 (+, supplementary, hard-clipped)
  s = sides("50S550M400S", "+", "chr7,5000,+,600H400M,60,0;")
  expect_equal(s$side, "right")
  expect_equal(s$rname, "chr7")
  expect_equal(s$pos, 5000L)
})

test_that("plus-strand read: an upstream soft-clipped partner is on the left", {
  # read 400..949 here (+), 0..399 on chr7 (+)
  s = sides("400S550M50S", "+", "chr7,5000,+,400M600S,60,0;")
  expect_equal(s$side, "left")
})

test_that("minus-strand read: an upstream partner is on the right", {
  # read 0..399 on chr7 (+); here (-) read 400..949 -> 50S550M400S
  s = sides("50S550M400S", "-", "chr7,5000,+,400M600S,60,0;")
  expect_equal(s$side, "right")
})

test_that("minus-strand read: a downstream hard-clipped minus partner is on the left", {
  # here (-) read 50..599 -> 400S550M50S; chr7 (-) read 600..999 -> 400M600H
  s = sides("400S550M50S", "-", "chr7,5000,-,400M600H,60,0;")
  expect_equal(s$side, "left")
})

test_that("a hard-clipped minus-strand supplementary record points back correctly", {
  # Primary chr1 (+) read 0..599 = 600M400S; the supplementary record on chr7
  # (-) holds read 600..999 = 400M600H and its SA tag points at the primary.
  # The junction (read base 599/600) is its reference right end.
  s = sides("400M600H", "-", "chr1,1000,+,600M400S,60,0;")
  expect_equal(s$side, "right")
  # Hard-clipped at both ends (read 300..699 = 300H400M300H on -): partners
  # chr1 (+, read 0..299) and chr3 (+, read 700..999).
  s2 = sides("300H400M300H", "-",
             "chr1,1000,+,300M700S,60,0;chr3,2000,+,700S300M,60,0;")
  expect_equal(s2$side, c("right", "left"))
  # and through .sa_columns(), as read_methylation() does for a FLAG 0x800 record
  cols = sa_cols("300H400M300H", "-",
                 "chr1,1000,+,300M700S,60,0;chr3,2000,+,700S300M,60,0;")
  expect_equal(cols$sa_side, "both")
  expect_equal(cols$sa_chrom_left, "chr3")
  expect_equal(cols$sa_chrom_right, "chr1")
})

test_that("a read clipped at both ends with one partner gets exactly one side", {
  # The regression: clip_side is "both" (trimming), the partner is on the right.
  cigar = "30S570M400S"
  expect_equal(ggmethylation:::detect_clip_side(cigar), "both")
  cols = sa_cols(cigar, "+", "chr7,5000,+,600S400M,60,0;")
  expect_equal(cols$sa_side, "right")
  expect_equal(cols$sa_chrom_right, "chr7")
  expect_equal(cols$sa_pos_right, 5000L)
  expect_true(is.na(cols$sa_chrom_left))
  expect_true(is.na(cols$sa_pos_left))
  expect_equal(cols$sa_chrom, "chr7")
})

# --- two partners --------------------------------------------------------------

test_that("two partners on different flanks each get their own flank", {
  # read 0..299 on chr3 (+), 300..699 here (+), 700..999 on chr7 (-)
  sa = "chr3,100,+,300M700S,60,0;chr7,5000,-,300M700S,60,0;"
  expect_equal(sides("300S400M300S", "+", sa)$side, c("left", "right"))
  cols = sa_cols("300S400M300S", "+", sa)
  expect_equal(cols$sa_side, "both")
  expect_equal(cols[, c("sa_chrom_left", "sa_pos_left", "sa_chrom_right", "sa_pos_right")],
               data.frame(sa_chrom_left = "chr3", sa_pos_left = 100L,
                          sa_chrom_right = "chr7", sa_pos_right = 5000L))
  # sa_chrom / sa_pos stay the first SA entry
  expect_equal(cols$sa_chrom, "chr3")
  expect_equal(cols$sa_pos, 100L)
  # the same read on the minus strand: the flanks swap
  cols_minus = sa_cols("300S400M300S", "-",
                       "chr3,100,+,700S300M,60,0;chr7,5000,+,300M700S,60,0;")
  expect_equal(cols_minus$sa_chrom_left, "chr3")   # read 700..999, downstream
  expect_equal(cols_minus$sa_chrom_right, "chr7")  # read 0..299, upstream
})

test_that("of two partners on one flank, the one adjacent in the read is kept", {
  # read 0..299 here (+), 300..599 on chr3, 600..999 on chr7; chr7 listed first
  sa = "chr7,5000,+,600H400M,60,0;chr3,100,+,300S300M400S,60,0;"
  cols = sa_cols("300M700S", "+", sa)
  expect_equal(cols$sa_side, "right")
  expect_equal(cols$sa_chrom_right, "chr3")
  expect_equal(cols$sa_chrom, "chr7")  # first entry, whatever its flank
})

test_that("a partner partly overlapping the alignment at the junction is placed", {
  # Aligners often let the two parts of a chimeric read overlap by a few bases:
  # here (+) read 50..599, chr7 (+) read 590..999.
  s = sides("50S550M400S", "+", "chr7,5000,+,590S410M,60,0;")
  expect_equal(s$side, "right")
  # upstream partner overlapping by 10 bases: read 0..409 against 400..949
  expect_equal(sides("400S550M50S", "+", "chr7,5000,+,410M590S,60,0;")$side, "left")
  # the same junction seen from the minus strand
  expect_equal(sides("400S550M50S", "-", "chr7,5000,+,590S410M,60,0;")$side, "left")
  # Of two partners on one flank the overlapping one is the adjacent one:
  # here read 0..299, chr3 read 290..599 (overlaps by 10), chr7 read 600..999.
  cols = sa_cols("300M700S", "+",
                 "chr7,5000,+,600H400M,60,0;chr3,100,+,290S310M400S,60,0;")
  expect_equal(cols$sa_side, "right")
  expect_equal(cols$sa_chrom_right, "chr3")
})

# --- undecidable and malformed ------------------------------------------------

test_that("one clipped end decides when the SA CIGAR is abbreviated", {
  # Like the fixture: SA CIGARs without clips are on a different read axis.
  expect_equal(sides("2414M400S", "+", "chr7,5000,+,400M,60,0;")$side, "right")
  expect_equal(sides("2414M400S", "-", "chr7,5000,+,400M,60,0;")$side, "right")
  expect_equal(sides("300S2510M", "-", "chr3,12000,-,300M,60,0;")$side, "left")
})

test_that("an unclipped alignment or a containing partner has no side", {
  cols = sa_cols("600M", "+", "chr1,4000,+,600M,60,0;")
  expect_true(is.na(cols$sa_side))
  expect_equal(cols$sa_chrom, "chr1")  # still recorded as the first partner
  # both ends clipped, partner contains this alignment in the read
  expect_true(is.na(sides("50S550M400S", "+", "chr7,5000,+,1000M,60,0;")$side))
  # both ends clipped, an SA CIGAR without clips (a 400-base "read" against
  # this 1000-base one) is on another axis
  expect_true(is.na(sides("30S570M400S", "+", "chr7,5000,+,400M,60,0;")$side))
})

test_that("malformed SA entries are skipped or left without a side", {
  # unparseable CIGAR: kept as a partner without a side
  s = sides("50S550M400S", "+", "chr7,5000,+,garbage,60,0;")
  expect_equal(nrow(s), 1L)
  expect_true(is.na(s$side))
  # too few fields, or a non-numeric position: no entry, silently
  expect_silent(cols <- sa_cols(c("50S550M400S", "50S550M400S"), c("+", "+"),
                                c("chr7,5000;", "chr7,abc,+,600H400M,60,0;")))
  expect_true(all(is.na(cols$sa_chrom)))
  expect_true(all(is.na(cols$sa_side)))
  # one bad entry does not spoil a good one
  cols2 = sa_cols("50S550M400S", "+", "bad;chr7,5000,+,600H400M,60,0;")
  expect_equal(cols2$sa_side, "right")
  expect_equal(cols2$sa_chrom, "chr7")
})

test_that("a side is always a clipped end of the alignment", {
  cases = list(
    c("50S550M400S", "+", "chr7,5000,+,600H400M,60,0;"),
    c("400S550M50S", "-", "chr7,5000,-,400M600H,60,0;"),
    c("400M600H", "-", "chr1,1000,+,600M400S,60,0;"),
    c("300S400M300S", "+", "chr3,100,+,300M700S,60,0;chr7,5000,-,300M700S,60,0;"),
    c("2414M400S", "+", "chr7,5000,+,400M,60,0;")
  )
  for (cs in cases) {
    clip = ggmethylation:::detect_clip_side(cs[1L])
    got = stats::na.omit(sides(cs[1L], cs[2L], cs[3L])$side)
    expect_true(all(clip == "both" | got == clip), info = cs[1L])
  }
})

test_that(".sa_columns gives all-NA columns without SA tags", {
  cols = sa_cols(c("10M", "5S10M"), c("+", "-"), NULL)
  expect_equal(nrow(cols), 2L)
  expect_true(all(is.na(cols$sa_side)))
  cols = sa_cols(c("10M", "5S10M"), c("+", "-"), c(NA, NA))
  expect_true(all(is.na(cols$sa_chrom)))
  expect_equal(nrow(sa_cols(character(0), character(0), NULL)), 0L)
})

test_that(".empty_reads has the SA flank columns in read_methylation()'s order", {
  empty = ggmethylation:::.empty_reads()
  expect_true(all(c("sa_side", "sa_chrom_left", "sa_pos_left",
                    "sa_chrom_right", "sa_pos_right") %in% names(empty)))
  md = suppressWarnings(read_methylation(fixture_bam(), "chr1:1000-7000"))
  expect_identical(names(md$reads), names(empty))
  expect_identical(vapply(md$reads, class, ""), vapply(empty, class, ""))
})

# --- .with_sa_sides: objects without sa_side ----------------------------------

test_that("objects without sa_side get the old clip-based sides, silently", {
  reads = data.frame(read_name = c("a", "b", "c", "d"), strand = c("+", "-", "-", "+"),
                     clip_side = c("both", "left", NA, "right"),
                     sa_chrom = c("chr7", "chr3", "chr5", NA),
                     stringsAsFactors = FALSE)
  expect_silent(out <- ggmethylation:::.with_sa_sides(reads))
  expect_equal(out$sa_side, c("both", "left", "left", NA))  # NA clip: arrowhead end
  expect_equal(out$sa_chrom_left, c("chr7", "chr3", "chr5", NA))
  expect_equal(out$sa_chrom_right, c("chr7", NA, NA, NA))
  expect_true(all(is.na(out$sa_pos_left)))
  # idempotent, and a no-op for objects from read_methylation()
  expect_identical(ggmethylation:::.with_sa_sides(out), out)
  # no SA columns at all: unchanged
  plain = reads[, c("read_name", "strand")]
  expect_identical(ggmethylation:::.with_sa_sides(plain), plain)
  # Without sa_end no end columns are made up ...
  expect_false(any(c("sa_end_left", "sa_end_right") %in% names(out)))
  # ... with it, they are filled per flank like sa_pos.
  reads$sa_pos = c(100L, 200L, 300L, NA)
  reads$sa_end = c(199L, 299L, 399L, NA)
  out = ggmethylation:::.with_sa_sides(reads)
  expect_identical(out$sa_end_left, c(199L, 299L, 399L, NA))
  expect_identical(out$sa_end_right, c(199L, NA, NA, NA))
})

# --- BND matching per flank ---------------------------------------------------

test_that("each flank is validated by its own partner", {
  reads = cbind(data.frame(read_name = c("r1", "r2", "r3"), stringsAsFactors = FALSE),
                sa_cols(c("300S400M300S", "300S400M300S", "30S570M400S"), rep("+", 3L),
                        c("chr3,100,+,300M700S,60,0;chr7,5000,-,300M700S,60,0;",
                          "chr7,5000,+,300M700S,60,0;chr3,100,-,300M700S,60,0;",
                          "chr3,100,+,600S400M,60,0;")))
  bnd = data.frame(position = 6000L, mate_chrom = "chr7", mate_pos = 5010L,
                   stringsAsFactors = FALSE)
  res = ggmethylation:::match_sa_to_vcf_bnd(reads, bnd, tol = 50L)
  # r1: chr7 on the right (not its first entry) -> validated, right flank only
  expect_equal(res$vcf_validated, c(TRUE, TRUE, FALSE))
  expect_equal(res$vcf_validated_left, c(FALSE, TRUE, FALSE))
  expect_equal(res$vcf_validated_right, c(TRUE, FALSE, FALSE))
  # without the flank columns, the old contract (first partner only)
  old = ggmethylation:::match_sa_to_vcf_bnd(reads[, c("read_name", "sa_chrom", "sa_pos")],
                                            bnd, tol = 50L)
  expect_equal(old$vcf_validated, c(FALSE, TRUE, FALSE))
  expect_false("vcf_validated_left" %in% names(old))
})

# --- Markers on the read panel ------------------------------------------------

# Reads from CIGAR/SA pairs, laid out as read_methylation() would.
sa_reads = function(read_name, start, end, strand, cigar, sa, clip = TRUE) {
  reads = data.frame(read_name = read_name, start = as.integer(start),
                     end = as.integer(end), strand = strand, lane = seq_along(read_name),
                     stringsAsFactors = FALSE)
  reads$clip_side = ggmethylation:::detect_clip_side(cigar)
  cbind(reads, sa_cols(cigar, strand, sa))
}

read_panel = function(reads, variant_overlay = NULL, region_end = 3000L) {
  sites = data.frame(read_name = reads$read_name, position = 1500L, mod_prob = 0.5,
                     mod_code = "m", stringsAsFactors = FALSE)
  ggmethylation:::build_read_panel(
    data = make_test_data(reads, sites, 1000L, region_end),
    separator_lanes = numeric(0), region_start = 1000L, region_end = region_end,
    colour_low = "blue", colour_high = "red", line_width = 1,
    colour_strand = FALSE, strand_colours = c("+" = "grey60", "-" = "grey60"),
    group_colours = NULL, show_supplementary = TRUE,
    variant_overlay = variant_overlay
  )
}

# The SA marker polygons of a read panel (bars are the first polygon layer),
# without the zero-area legend placeholders.
sa_markers = function(p) {
  k = which(vapply(p$layers, function(l) inherits(l$geom, "GeomPolygon"), logical(1L)))[2L]
  d = p$layers[[k]]$data
  d[!startsWith(d$polygon_id, ".legend_"), , drop = FALSE]
}

test_that("a read clipped at both ends with one partner gets one marker, on its flank", {
  reads = sa_reads("r1", 1200L, 1800L, "+", "30S570M400S", "chr7,5000,+,600S400M,60,0;")
  m = sa_markers(read_panel(reads))
  expect_equal(length(unique(m$polygon_id)), 1L)
  expect_true(all(m$x >= 1800))
  expect_equal(unique(m$sa_chrom), "chr7")
  # a minus-strand read with the partner upstream: one marker, on the right
  reads = sa_reads("r2", 1200L, 1800L, "-", "50S550M400S", "chr7,5000,+,400M600S,60,0;")
  m = sa_markers(read_panel(reads))
  expect_equal(length(unique(m$polygon_id)), 1L)
  expect_true(all(m$x >= 1800))
})

test_that("two flanks with different partners get different fills", {
  reads = sa_reads("r1", 1200L, 1800L, "+", "300S400M300S",
                   "chr3,100,+,300M700S,60,0;chr7,5000,-,300M700S,60,0;")
  p = read_panel(reads)
  m = sa_markers(p)
  left  = m[m$x <= 1200, , drop = FALSE]
  right = m[m$x >= 1800, , drop = FALSE]
  expect_equal(length(unique(m$polygon_id)), 2L)
  expect_equal(unique(left$sa_chrom), "chr3")
  expect_equal(unique(right$sa_chrom), "chr7")
  k = which(vapply(p$layers, function(l) inherits(l$geom, "GeomPolygon"), logical(1L)))[2L]
  built = ggplot2::ggplot_build(p)$data[[k]]
  fills = tapply(built$fill, built$x <= 1200, unique)
  expect_false(identical(fills[["TRUE"]], fills[["FALSE"]]))
})

test_that("only the marker whose own partner matches a BND gets a border", {
  reads = sa_reads("r1", 1200L, 1800L, "+", "300S400M300S",
                   "chr3,100,+,300M700S,60,0;chr7,5000,-,300M700S,60,0;")
  bnd = data.frame(position = 6000L, mate_chrom = "chr7", mate_pos = 5000L,
                   stringsAsFactors = FALSE)
  ov = list(sa_reads = ggmethylation:::match_sa_to_vcf_bnd(reads, bnd, tol = 50L))
  p = read_panel(reads, variant_overlay = ov)
  polys = which(vapply(p$layers, function(l) inherits(l$geom, "GeomPolygon"), logical(1L)))
  expect_length(polys, 3L)  # bars, markers, validated border
  border = p$layers[[polys[3L]]]$data
  expect_equal(length(unique(border$polygon_id)), 1L)
  expect_true(all(border$x >= 1800))
  expect_equal(unique(border$sa_chrom), "chr7")
})

test_that("a read without a decidable side gets no marker", {
  reads = sa_reads("r1", 1200L, 1800L, "+", "600M", "chr1,4000,+,600M,60,0;")
  expect_true(is.na(reads$sa_side))
  p = read_panel(reads)
  polys = which(vapply(p$layers, function(l) inherits(l$geom, "GeomPolygon"), logical(1L)))
  expect_length(polys, 1L)  # bars only
})

test_that("an object without sa_side falls back to clip-based markers, silently", {
  reads = data.frame(read_name = "r1", start = 1200L, end = 1800L, strand = "+",
                     lane = 1L, clip_side = "both", sa_chrom = "chr7",
                     stringsAsFactors = FALSE)
  expect_no_warning(p <- read_panel(reads))
  m = sa_markers(p)
  expect_equal(length(unique(m$polygon_id)), 2L)  # both clipped ends, as before
  expect_true(any(m$x <= 1200) && any(m$x >= 1800))
  expect_equal(unique(m$sa_chrom), "chr7")
})

# --- Packing gap --------------------------------------------------------------

test_that("the wide packing gap follows sa_side, not clip_side", {
  # Two reads 50 bp apart, both clipped at both ends, no SA partner: they share
  # a lane. With a partner on the facing flank they do not.
  reads = data.frame(read_name = c("a", "b"), start = c(1000L, 1550L),
                     end = c(1500L, 2000L), strand = "+", clip_side = "both",
                     sa_chrom = NA_character_, sa_pos = NA_integer_,
                     sa_side = NA_character_, sa_chrom_left = NA_character_,
                     sa_pos_left = NA_integer_, sa_chrom_right = NA_character_,
                     sa_pos_right = NA_integer_, stringsAsFactors = FALSE)
  sites = data.frame(read_name = c("a", "b"), position = c(1200L, 1800L),
                     mod_prob = 0.5, mod_code = "m", stringsAsFactors = FALSE)
  md = make_test_data(reads, sites)
  lanes = ggmethylation:::.prepare_reads(md, sites)$data$reads$lane
  expect_equal(lanes, c(1L, 1L))

  md$reads$sa_side[1L] = "right"
  md$reads$sa_chrom[1L] = "chr7"
  md$reads$sa_chrom_right[1L] = "chr7"
  lanes = ggmethylation:::.prepare_reads(md, sites)$data$reads$lane
  expect_equal(lanes, c(1L, 2L))
})

# --- The synthetic fixture ----------------------------------------------------

test_that("fixture SA reads are marked on the clipped flank the script gives them", {
  # data-raw/make_test_fixture.R: read k (k = 1..70) gets a 400 bp right soft
  # clip with SA chr7:5000 when k %% 11 == 0, and a 300 bp left soft clip with
  # SA chr3:12000 when k %% 13 == 0 (the SA CIGARs carry no clips). The
  # supplementary record of read011 (600M, no clips) points at chr1:4000; with
  # no clipped end it has no side.
  md = suppressWarnings(read_methylation(fixture_bam(), "chr1:1000-7000",
                                         group_tag = "HP"))
  r = md$reads
  k = suppressWarnings(as.integer(sub("^read", "", r$read_name)))
  right = !is.na(k) & k %% 11L == 0L
  left  = !is.na(k) & k %% 13L == 0L
  expect_true(any(right) && any(left))
  expect_true(all(r$sa_side[right] == "right"))
  expect_true(all(r$sa_chrom_right[right] == "chr7"))
  expect_true(all(r$sa_pos_right[right] == 5000L))
  expect_true(all(r$sa_side[left] == "left"))
  expect_true(all(r$sa_chrom_left[left] == "chr3"))
  expect_true(all(r$sa_pos_left[left] == 12000L))
  expect_true(all(is.na(r$sa_side[!right & !left])))
  expect_equal(r$sa_chrom[r$read_name == "read011_supp1"], "chr1")

  # Through plot_methylation(): one marker per SA read, on that flank.
  p = plot_methylation(md, show_supplementary = TRUE)
  m = sa_markers(p[[1L]])
  expect_equal(length(unique(m$polygon_id)), sum(right | left))
  prep = ggmethylation:::.prepare_reads(md, md$sites)$data$reads
  for (pid in unique(m$polygon_id)) {
    poly = m[m$polygon_id == pid, , drop = FALSE]
    on_lane = prep[prep$lane == poly$lane[1L], , drop = FALSE]
    at_right = on_lane$end == min(poly$x)
    at_left  = on_lane$start == max(poly$x)
    expect_equal(sum(at_right | at_left), 1L)
    owner = on_lane[at_right | at_left, , drop = FALSE]
    owner_k = as.integer(sub("^read", "", owner$read_name))
    if (any(at_right)) {
      expect_equal(owner_k %% 11L, 0L, info = owner$read_name)
      expect_equal(unique(poly$sa_chrom), "chr7")
    } else {
      expect_equal(owner_k %% 13L, 0L, info = owner$read_name)
      expect_equal(unique(poly$sa_chrom), "chr3")
    }
  }
  # Legend: exactly the two partner chromosomes that are drawn
  k_sa = which(vapply(p[[1L]]$layers, function(l) inherits(l$geom, "GeomPolygon"),
                      logical(1L)))[2L]
  expect_setequal(unique(p[[1L]]$layers[[k_sa]]$data$sa_chrom), c("chr3", "chr7"))
})

test_that("the fixture's BND validates only the right-flank chr7 markers", {
  skip_if_not_installed("VariantAnnotation")
  md = suppressWarnings(read_methylation(fixture_bam(), "chr1:1000-7000"))
  vd = read_variants(fixture_vcf(), "chr1:1000-7000")
  bnd = vd$variants[vd$variants$type %in% "BND", , drop = FALSE]
  res = ggmethylation:::match_sa_to_vcf_bnd(md$reads, bnd, tol = vd$bnd_match_tol)
  expect_setequal(res$read_name[res$vcf_validated_right],
                  c("read011", "read022", "read033", "read044", "read055", "read066"))
  expect_false(any(res$vcf_validated_left))
})
