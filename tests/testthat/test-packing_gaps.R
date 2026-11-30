# The lane-packing gaps follow the widths of what is drawn past a read's ends
# (arrowhead, SA marker), which scale with the region: in a wide region a
# fixed 10 bp gap let an arrowhead cover the start of the next read in the
# lane. One helper gives the widths to both the packing and the drawing.

gap_reads = function(start2, sa_side = c(NA_character_, NA_character_),
                     strand = "+", group = NULL) {
  reads = data.frame(
    read_name = c("a", "b"), start = c(1000L, start2), end = c(20000L, 40000L),
    strand = strand, clip_side = NA_character_,
    sa_chrom = ifelse(is.na(sa_side), NA_character_, "chr7"),
    sa_pos = ifelse(is.na(sa_side), NA_integer_, 5000L),
    sa_side = sa_side, stringsAsFactors = FALSE
  )
  if (!is.null(group)) reads$group = group
  reads
}

gap_data = function(reads, region_end = 51000L) {
  sites = data.frame(read_name = reads$read_name, position = reads$start + 10L,
                     mod_prob = 0.5, mod_code = "m", stringsAsFactors = FALSE)
  if (!is.null(reads$group)) sites$group = reads$group
  md = make_test_data(reads, sites, region_start = 1000L, region_end = region_end)
  if (!is.null(reads$group)) md$group_tag = "HP"
  md
}

lanes_of = function(md) {
  .prepare_reads(md, md$sites)$data$reads$lane
}

test_that("the mark widths scale with the region and the SA marker with grouping", {
  w = .read_mark_widths(1000, 51000, grouped = FALSE)
  expect_equal(w$arrow, 150)
  expect_equal(w$sa_marker, 150)
  expect_equal(.read_mark_widths(1000, 51000, grouped = TRUE)$sa_marker, 225)
  g = .packing_gaps(w)
  # Two marks can face each other in one gap, so twice the width.
  expect_equal(g$gap, 300)
  expect_equal(g$clip_gap, 300)
  expect_equal(.packing_gaps(.read_mark_widths(1000, 51000, grouped = TRUE))$clip_gap, 450)
  # Small regions keep the fixed minimum gaps.
  g_small = .packing_gaps(.read_mark_widths(1000, 2000, grouped = TRUE))
  expect_equal(g_small$gap, 10)
  expect_equal(g_small$clip_gap, 100)
})

test_that("in a 50 kb region a read does not share a lane under an arrowhead", {
  # Read a (+ strand) ends at 20000; its arrowhead reaches 20150, and a "-"
  # read after it would draw its own 150 bp arrowhead towards it.
  expect_equal(lanes_of(gap_data(gap_reads(20050L))), c(1L, 2L))
  expect_equal(lanes_of(gap_data(gap_reads(20151L))), c(1L, 2L))
  expect_equal(lanes_of(gap_data(gap_reads(20301L))), c(1L, 1L))
})

test_that("in a 50 kb region the SA gap leaves room for two facing marks", {
  # A right SA marker (150 bp ungrouped, 225 grouped) and room for a second
  # one facing it.
  sides = c("right", NA_character_)
  expect_equal(lanes_of(gap_data(gap_reads(20250L, sides))), c(1L, 2L))
  expect_equal(lanes_of(gap_data(gap_reads(20301L, sides))), c(1L, 1L))
  grouped = gap_reads(20301L, sides, group = c("1", "1"))
  expect_equal(lanes_of(gap_data(grouped)), c(1L, 2L))
  grouped$start[2L] = 20451L
  expect_equal(lanes_of(gap_data(grouped)), c(1L, 1L))
})

test_that("small regions pack as before", {
  md = gap_data(gap_reads(20011L), region_end = 2500L)  # arrow_w = 4.5
  expect_equal(lanes_of(md), c(1L, 1L))
  md = gap_data(gap_reads(20010L), region_end = 2500L)
  expect_equal(lanes_of(md), c(1L, 2L))
  md = gap_data(gap_reads(20101L, c("right", NA)), region_end = 2500L)
  expect_equal(lanes_of(md), c(1L, 1L))
})

test_that("the drawn arrowhead and SA marker use the same widths", {
  md = gap_data(gap_reads(25000L, c("right", NA)))
  p = plot_methylation(md, show_supplementary = TRUE)
  layers = p[[1]]$layers
  polys = Filter(function(l) inherits(l$geom, "GeomPolygon"), layers)
  bars = polys[[1]]$data
  marker = polys[[2]]$data
  marker = marker[!startsWith(marker$polygon_id, ".legend_"), ]
  w = .read_mark_widths(1000, 51000, grouped = FALSE)
  expect_equal(max(bars$x[bars$read_name == "a"]) - 20000, w$arrow)
  expect_equal(max(marker$x) - 20000, w$sa_marker)
})
