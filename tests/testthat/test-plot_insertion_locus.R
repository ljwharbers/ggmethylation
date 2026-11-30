# Plot-content tests for plot_insertion_locus().
#
# Stitched x convention (hand-derived, see R/plot_insertion_locus.R): with
# anchor A (the reference base right after the insertion) and drawn insertion
# width W, reference base p < A is drawn at x = p, inserted base k (1-based) at
# x = A + k - 1, and reference base p >= A at x = p + W. The boundaries sit
# half-way between bases, at A - 0.5 and A + W - 0.5.

# Synthetic locus at A = 1000: carriers c1, c2 (50 bp) and c3 (55 bp, anchored
# at 1001), so W = median(50, 50, 55) = 50 and c3 overflows; non-carriers n1, n2
# span the locus. All reads cover 800-1200.
pil_md = function(codes = "m") {
  rn = c("c1", "c2", "c3", "n1", "n2")
  reads = data.frame(
    read_name = rn, start = 800L, end = 1200L, bam_pos = 800L, strand = "+",
    is_supplementary = FALSE, sa_chrom = NA_character_, sa_pos = NA_integer_,
    clip_side = NA_character_, stringsAsFactors = FALSE
  )
  cf = data.frame(
    type = "I", ref_start = c(1000L, 1000L, 1001L), ref_end = NA_integer_,
    query_start = 201L, query_end = 200L + c(50L, 50L, 55L),
    length = c(50L, 50L, 55L), read_name = c("c1", "c2", "c3"),
    stringsAsFactors = FALSE
  )
  sites = expand.grid(position = c(990L, 999L, 1000L, 1010L), read_name = rn,
                      mod_code = codes, stringsAsFactors = FALSE)
  sites$mod_prob = 0.5
  ins = data.frame(
    read_name  = c("c1", "c1", "c2", "c3", "c3"),
    ref_anchor = c(1000L, 1000L, 1000L, 1001L, 1001L),
    ins_offset = c(1L, 50L, 25L, 1L, 53L),
    ins_length = c(50L, 50L, 50L, 55L, 55L),
    mod_prob   = 0.5,
    mod_code   = codes[1L],
    stringsAsFactors = FALSE
  )
  ins$query_pos = 200L + ins$ins_offset
  structure(
    list(reads = reads, sites = sites, insertion_sites = ins,
         region = GenomicRanges::GRanges("chr1", IRanges::IRanges(1L, 2000L)),
         mod_code = codes, group_tag = NULL, cigar_features = cf),
    class = "methylation_data"
  )
}

pil_locus = function(md) {
  loci = list_insertion_loci(md, tol_pos = 10L, tol_len = 0.2, min_reads = 2L)
  stopifnot(nrow(loci) == 1L)
  loci[1L, ]
}

layer_of = function(p, geom) {
  i = which(vapply(p$layers, function(l) inherits(l$geom, geom), logical(1L)))
  ggplot2::layer_data(p, i[1L])
}

test_that("synthetic locus is what the tests assume", {
  locus = pil_locus(pil_md())
  expect_equal(locus$anchor_pos, 1000L)
  expect_equal(locus$median_length, 50L)
  expect_equal(locus$carriers[[1L]], c(c1 = 50L, c2 = 50L, c3 = 55L))
  expect_equal(locus$noncarriers[[1L]], c("n1", "n2"))
})

# --- I3: reference base at the anchor is not drawn on the first inserted base ---

test_that("reference base at the anchor goes to the right flank (I3)", {
  md = pil_md()
  p = plot_insertion_locus(md, pil_locus(md), show_smoothed = FALSE)
  sites = layer_of(p, "GeomSegment")
  # 999 stays at 999, inserted base 1 is at 1000, reference 1000 moves to 1050
  # and reference 1010 to 1060.
  expect_true(all(c(999, 1000, 1050, 1060) %in% sites$x))
  # No two calls of the same read share a column.
  expect_false(any(duplicated(sites[, c("x", "y")])))
})

# --- I4: over-length inserted bases are clipped at the insertion boundary ---

test_that("inserted bases beyond the drawn width are not drawn in the right flank (I4)", {
  md = pil_md()
  p = plot_insertion_locus(md, pil_locus(md), show_smoothed = FALSE)
  sites = layer_of(p, "GeomSegment")
  # Expected columns, derived by hand: flanks 990, 999, 1050, 1060; inserted
  # offsets 1, 25, 50 -> 1000, 1024, 1049. c3's offset 53 (x = 1052) is clipped.
  expect_setequal(unique(sites$x), c(990, 999, 1000, 1024, 1049, 1050, 1060))
})

test_that("each smooth line stays inside one region (I3, I4)", {
  md = pil_md()
  p = plot_insertion_locus(md, pil_locus(md))
  sm = layer_of(p[[2]], "GeomLine")
  sm = sm[!is.na(sm$y), ]
  region = cut(sm$x, c(799.5, 999.5, 1049.5, 1249.5), labels = FALSE)
  expect_false(anyNA(region))
  expect_true(all(tapply(region, sm$group, function(r) length(unique(r))) == 1L))
  # The insertion's own line spans offsets 1..50 only.
  mid = sm[region == 2L, ]
  expect_equal(range(mid$x), c(1000, 1049))
})

# --- I5: non-carriers below carriers, centred separator, no lane numbers ---

test_that("non-carriers are drawn below carriers with a centred separator (I5)", {
  md = pil_md()
  p = plot_insertion_locus(md, pil_locus(md), show_smoothed = FALSE)
  polys = layer_of(p, "GeomPolygon")
  is_carrier = polys$fill == "#0072B2"
  expect_true(any(!is_carrier))
  # Larger built y is higher on the page whatever the scale direction.
  expect_gt(min(polys$y[is_carrier]), max(polys$y[!is_carrier]))
  # The separator sits in the middle of the gap between the two blocks.
  c_y = range(polys$y[is_carrier])
  n_y = range(polys$y[!is_carrier])
  gap = if (c_y[1L] > n_y[2L]) c(n_y[2L], c_y[1L]) else c(c_y[2L], n_y[1L])
  expect_equal(layer_of(p, "GeomHline")$yintercept, mean(gap))
  # Lane numbers are not shown.
  built_theme = ggplot2::calc_element("axis.text.y.left", ggplot2::theme_get() + p$theme)
  expect_s3_class(built_theme, "element_blank")
})

# --- I6: identical x ranges in the stacked panels ---

test_that("read and smooth panels share the same x range (I6)", {
  md = pil_md()
  p = plot_insertion_locus(md, pil_locus(md))
  xr = function(q) ggplot2::ggplot_build(q)$layout$panel_params[[1L]]$x.range
  expect_equal(xr(p[[1L]]), xr(p[[2L]]))
  # Window: 200 reference bases per flank plus the 50 bp insertion.
  expect_equal(xr(p[[1L]]), c(799.5, 1249.5))
})

# --- I7: stitched axis labels, mod codes, argument validation ---

test_that("x axis labels give reference coordinates in the flanks (I7)", {
  md = pil_md()
  check_axis = function(q) {
    pp = ggplot2::ggplot_build(q)$layout$panel_params[[1L]]
    br = pp$x$get_breaks()
    lab = pp$x$get_labels()
    keep = !is.na(br)
    br = br[keep]
    lab = lab[keep]
    left  = br < 999.5
    right = br > 1049.5
    mid   = !left & !right
    expect_true(any(left) && any(right) && sum(mid) == 1L)
    expect_equal(as.numeric(gsub(",", "", lab[left])), br[left])
    expect_equal(as.numeric(gsub(",", "", lab[right])), br[right] - 50)
    expect_match(lab[mid], "+1", fixed = TRUE)
    expect_match(lab[mid], "+50 bp", fixed = TRUE)
    el = ggplot2::calc_element("axis.text.x.bottom", ggplot2::theme_get() + q$theme)
    expect_false(inherits(el, "element_blank"))
  }
  p = plot_insertion_locus(md, pil_locus(md))
  check_axis(p[[2L]])
  check_axis(plot_insertion_locus(md, pil_locus(md), show_smoothed = FALSE))
})

test_that("different modification codes are not averaged together (I7)", {
  md = pil_md(codes = c("m", "h"))
  md$sites$mod_prob = ifelse(md$sites$mod_code == "m", 0.9, 0.1)
  md$insertion_sites$mod_prob = 0.9  # all inserted-base calls are code "m"
  p =plot_insertion_locus(md, pil_locus(md))
  sm = layer_of(p[[2L]], "GeomLine")
  sm = sm[!is.na(sm$y), ]
  expect_true(all(abs(sm$y - 0.9) < 1e-8 | abs(sm$y - 0.1) < 1e-8))
  expect_true(any(abs(sm$y - 0.1) < 1e-8))
  # One linetype per code.
  expect_equal(length(unique(sm$linetype)), 2L)
})

test_that("plot_insertion_locus() validates its arguments (I7)", {
  md = pil_md()
  locus = pil_locus(md)
  for (bad in list(NA, "a", -1, 0, c(10, 20))) {
    expect_error(plot_insertion_locus(md, locus, flank = bad), "flank")
  }
  for (bad in list(NA, "yes", c(TRUE, FALSE))) {
    expect_error(plot_insertion_locus(md, locus, include_noncarriers = bad),
                 "include_noncarriers")
    expect_error(plot_insertion_locus(md, locus, show_smoothed = bad),
                 "show_smoothed")
  }
})

# --- Calls drawn as in plot_methylation() ---

test_that("calls of different codes occupy disjoint strips of a lane", {
  md = pil_md(codes = c("m", "h"))
  md$sites$mod_prob = ifelse(md$sites$mod_code == "m", 1, 0)
  p = plot_insertion_locus(md, pil_locus(md), show_smoothed = FALSE)
  seg = layer_of(p, "GeomSegment")
  # Flank columns only (inserted-base calls are all code "m" here).
  seg = seg[seg$x %in% c(990, 999, 1050, 1060), ]
  seg$code = ifelse(seg$colour == "#C62828", "m", "h")
  expect_setequal(unique(seg$code), c("m", "h"))
  # Lane of each segment: its midpoint, rounded (sign-agnostic for the
  # reversed y scale).
  seg$lane = round(abs(seg$y + seg$yend) / 2)
  for (ln in unique(seg$lane)) {
    s = seg[seg$lane == ln, ]
    lo = function(cd) range(abs(c(s$y[s$code == cd], s$yend[s$code == cd])))
    rm = lo("m")
    rh = lo("h")
    expect_true(rm[2L] <= rh[1L] || rh[2L] <= rm[1L])
  }
  # Two calls at one column of one read no longer overplot each other.
  expect_false(any(duplicated(seg[, c("x", "y", "yend")])))
  # The strips are named on the y axis, as in plot_methylation().
  expect_match(p$labels$y, "m, h", fixed = TRUE)
})

test_that("call_threshold gives binary calls and a fraction-methylated panel", {
  md = pil_md()
  md$sites$mod_prob = rep(c(0.9, 0.1), length.out = nrow(md$sites))
  md$insertion_sites$mod_prob = 0.9
  locus = pil_locus(md)
  p = plot_insertion_locus(md, locus, call_threshold = 0.5)
  sc = p[[1L]]$scales$get_scales("colour")
  expect_s3_class(sc, "ScaleDiscrete")
  seg = layer_of(p[[1L]], "GeomSegment")
  expect_setequal(unique(seg$colour), c("#C62828", "#BDBDBD"))

  sm = layer_of(p[[2L]], "GeomLine")
  sm = sm[!is.na(sm$y), ]
  expect_true(all(sm$y >= 0 & sm$y <= 1))
  # Inserted bases are all called methylated: their line is exactly 1.
  mid = sm[sm$x >= 1000 & sm$x <= 1049, ]
  expect_true(nrow(mid) > 0L && all(abs(mid$y - 1) < 1e-8))
  expect_equal(p[[2L]]$scales$get_scales("y")$name, "Fraction\nmethylated")

  # The continuous panel averages the raw probabilities instead.
  p_cont = plot_insertion_locus(md, locus)
  expect_equal(p_cont[[2L]]$scales$get_scales("y")$name, "Mean modification\nprobability")
  expect_s3_class(p_cont[[1L]]$scales$get_scales("colour"), "ScaleContinuous")

  # Ambiguous calls get their own colour.
  md$sites$mod_prob[1:4] = 0.52
  p_amb = plot_insertion_locus(md, locus, call_threshold = 0.5,
                               call_ambiguous = 0.1, colour_ambiguous = "black",
                               show_smoothed = FALSE)
  expect_true("black" %in% layer_of(p_amb, "GeomSegment")$colour)
})

test_that("smooth-panel linetypes follow .linetype_values()", {
  codes = c("m", "h", "a")
  md = pil_md(codes = codes)
  md$sites$mod_prob = unname(c(m = 0.9, h = 0.5, a = 0.1)[md$sites$mod_code])
  md$insertion_sites$mod_prob = 0.9  # inserted-base calls are code "m"
  p =plot_insertion_locus(md, pil_locus(md))
  sm = layer_of(p[[2L]], "GeomLine")
  sm = sm[!is.na(sm$y), ]
  code_of_y = c("0.9" = "m", "0.5" = "h", "0.1" = "a")
  sm$code = code_of_y[format(round(sm$y, 1))]
  expected = .linetype_values(codes, "modification codes")
  got = vapply(codes, function(cd) unique(sm$linetype[sm$code == cd]), character(1L))
  expect_equal(got, expected[codes])
})

test_that("colour defaults are written out and match .PROB_GRADIENT", {
  f = formals(plot_insertion_locus)
  expect_type(f$colour_low, "character")
  expect_type(f$colour_high, "character")
  expect_equal(f$colour_low, .PROB_GRADIENT$low)
  expect_equal(f$colour_high, .PROB_GRADIENT$high)
})

test_that("plot_insertion_locus() validates the call and colour arguments", {
  md = pil_md()
  locus = pil_locus(md)
  for (bad in list(-0.1, 1.5, NA, "a", c(0.2, 0.4))) {
    expect_error(plot_insertion_locus(md, locus, call_threshold = bad),
                 "`call_threshold`")
  }
  expect_error(plot_insertion_locus(md, locus, call_ambiguous = 0.1),
               "`call_ambiguous`.*`call_threshold`")
  for (bad in list(-0.1, NA, "a")) {
    expect_error(plot_insertion_locus(md, locus, call_threshold = 0.5,
                                      call_ambiguous = bad), "`call_ambiguous`")
  }
  for (bad in list(0, -1, NA, "a")) {
    expect_error(plot_insertion_locus(md, locus, line_width = bad), "`line_width`")
  }
  expect_error(plot_insertion_locus(md, locus, colour_low = "notacolour"), "`colour_low`")
  expect_error(plot_insertion_locus(md, locus, colour_high = c("red", "blue")),
               "`colour_high`")
  expect_error(plot_insertion_locus(md, locus, colour_ambiguous = NA_character_),
               "`colour_ambiguous`")
})

# --- B1: chained loci ---

# Four 300 bp carriers at anchors 100, 109, 118, 127 (one locus, median anchor
# A = 113, W = 300); each has one inserted-base call, carrier k at offset k,
# and reference calls at 105 and 120. n1 spans the locus.
chain_md = function() {
  rn = c("c1", "c2", "c3", "c4", "n1")
  reads = data.frame(
    read_name = rn, start = 1L, end = 400L, bam_pos = 1L, bam_end = 400L,
    strand = "+", is_supplementary = FALSE, sa_chrom = NA_character_,
    sa_pos = NA_integer_, clip_side = NA_character_, stringsAsFactors = FALSE
  )
  anchors = c(100L, 109L, 118L, 127L)
  cf = data.frame(
    type = "I", ref_start = anchors, ref_end = NA_integer_,
    query_start = anchors, query_end = anchors + 299L, length = 300L,
    read_name = rn[1:4], stringsAsFactors = FALSE
  )
  sites = expand.grid(position = c(105L, 120L), read_name = rn,
                      stringsAsFactors = FALSE)
  sites$mod_prob = 0.5
  sites$mod_code = "m"
  ins = data.frame(
    read_name = rn[1:4], ref_anchor = anchors, query_pos = anchors + 1:4,
    ins_offset = 1:4, ins_length = 300L, mod_prob = 0.5, mod_code = "m",
    stringsAsFactors = FALSE
  )
  structure(
    list(reads = reads, sites = sites, insertion_sites = ins,
         region = GenomicRanges::GRanges("chr1", IRanges::IRanges(1L, 2000L)),
         mod_code = "m", group_tag = NULL, cigar_features = cf),
    class = "methylation_data"
  )
}

test_that("every carrier of a chained locus has its inserted bases drawn (B1)", {
  md = chain_md()
  locus = list_insertion_loci(md, tol_pos = 10L, min_reads = 2L)
  expect_equal(locus$anchor_pos, 113L)
  p = plot_insertion_locus(md, locus, flank = 100L, show_smoothed = FALSE)
  seg = layer_of(p, "GeomSegment")
  # Inserted base k of carrier k sits at A + k - 1, whatever the carrier's
  # own anchor; reference calls keep the locus-wide mapping (105 stays at 105,
  # 120 >= A moves to 420) for every read.
  expect_setequal(unique(seg$x), c(105, 113, 114, 115, 116, 420))
  ins_x = seg[seg$x %in% 113:116, ]
  expect_equal(nrow(ins_x), 4L)
  expect_equal(length(unique(round(abs(ins_x$y)))), 4L)  # one per carrier lane

  # A row without the new columns (older output) still plots, silently, with
  # the old selection: calls within tol_pos of A only (carriers at 109, 118).
  old_row = locus[, setdiff(names(locus), c("carrier_anchors", "anchor_min",
                                            "anchor_max"))]
  expect_silent(p_old <- plot_insertion_locus(md, old_row, flank = 100L,
                                                  show_smoothed = FALSE))
  seg_old = layer_of(p_old, "GeomSegment")
  expect_setequal(unique(seg_old$x), c(105, 114, 115, 420))
})

# --- B3: the window stops at the region ---

test_that("the window is clipped to the region of `data` (B3)", {
  md = pil_md()
  locus = pil_locus(md)
  xr = function(q) ggplot2::ggplot_build(q)$layout$panel_params[[1L]]$x.range
  # The default object's region (1-2000) holds the whole window: no message.
  expect_no_message(plot_insertion_locus(md, locus))

  # Region ends at 1100: reads (aligned 800-1200, `end` clipped to 1100) have
  # calls only up to 1100, i.e. x = 1150 in the right flank.
  md$region = GenomicRanges::GRanges("chr1", IRanges::IRanges(1L, 1100L))
  md$reads$bam_end = 1200L
  md$reads$end = 1100L
  expect_message(p <- plot_insertion_locus(md, locus), "shortened.*chr1:800-1100")
  expect_equal(xr(p[[1L]]), c(799.5, 1150.5))
  expect_equal(xr(p[[2L]]), c(799.5, 1150.5))
  polys = layer_of(p[[1L]], "GeomPolygon")
  expect_equal(max(polys$x), 1150.5)
  sm = layer_of(p[[2L]], "GeomLine")
  expect_lte(max(sm$x), 1150.5)
  # The right flank's axis breaks stay inside the shortened window.
  br = ggplot2::ggplot_build(p[[2L]])$layout$panel_params[[1L]]$x$get_breaks()
  expect_true(all(br[!is.na(br)] <= 1150.5))
  # A short flank does not crowd its labels: breaks at least 6% of the window
  # apart.
  expect_gte(min(diff(sort(br[!is.na(br)]))), 0.06 * 351)
  md$region = GenomicRanges::GRanges("chr1", IRanges::IRanges(1L, 1050L))
  p = suppressMessages(plot_insertion_locus(md, locus, show_smoothed = FALSE))
  br = ggplot2::ggplot_build(p)$layout$panel_params[[1L]]$x$get_breaks()
  expect_gte(min(diff(sort(br[!is.na(br)]))), 0.06 * 301)

  # Region starting at the anchor: no left flank, the insertion block starts
  # the window.
  md = pil_md()
  md$region = GenomicRanges::GRanges("chr1", IRanges::IRanges(1000L, 2000L))
  p = suppressMessages(plot_insertion_locus(md, locus))
  expect_equal(xr(p[[1L]]), c(999.5, 1249.5))
  expect_equal(xr(p[[2L]]), c(999.5, 1249.5))

  # Clipped on the left: region starts at 950.
  md = pil_md()
  md$region = GenomicRanges::GRanges("chr1", IRanges::IRanges(950L, 2000L))
  expect_message(p <- plot_insertion_locus(md, locus, show_smoothed = FALSE),
                 "chr1:950-1199")
  expect_equal(xr(p), c(949.5, 1249.5))
  expect_equal(min(layer_of(p, "GeomPolygon")$x), 949.5)
})

test_that("an unshortened window keeps its flank labels (B3)", {
  # Default flank with a long insertion: 50 bp breaks are not thinned.
  ax = .stitched_axis(1000L, 300L, 800L, 1199L)
  expect_equal(ax$breaks[ax$breaks < 999.5], c(850, 900, 950))
  expect_equal(ax$breaks[ax$breaks > 1299.5] - 300, c(1000, 1050, 1100, 1150))
})

# --- B5: lanes are packed on what is drawn ---

test_that("reads sharing a lane do not overlap as drawn (B5)", {
  # Carriers a (aligned 1-105, insertion at 100) and b (120-400, at 127) do
  # not overlap on the reference, 15 bp apart; with tol_pos 30 they form one
  # locus (A = 113). Drawn, both insertion blocks fill x 112.5-412.5, and a's
  # arrowhead (3% of the window, here 15 bp) reaches past 120.
  md = pil_md()
  md$reads = md$reads[1:2, ]
  md$reads$read_name = c("a", "b")
  md$reads$start = md$reads$bam_pos = c(1L, 120L)
  md$reads$end = c(105L, 400L)
  md$reads$bam_end = md$reads$end
  md$cigar_features = md$cigar_features[1:2, ]
  md$cigar_features$read_name = c("a", "b")
  md$cigar_features$ref_start = c(100L, 127L)
  md$cigar_features$length = 300L
  md$sites = md$sites[0L, ]
  md$insertion_sites = md$insertion_sites[0L, ]
  locus = list_insertion_loci(md, tol_pos = 30L, min_reads = 2L)
  expect_equal(locus$anchor_pos, 113L)
  p = plot_insertion_locus(md, locus, flank = 100L, show_smoothed = FALSE)
  polys = layer_of(p, "GeomPolygon")
  # One row per polygon (read segment, arrowhead included): lane and x range.
  pg = do.call(rbind, lapply(split(polys, polys$group), function(d) {
    data.frame(lane = round(mean(abs(d$y))), lo = min(d$x), hi = max(d$x))
  }))
  expect_equal(length(unique(pg$lane)), 2L)
  # No two polygons of one lane overlap (adjacent segments of a read touch).
  for (ln in unique(pg$lane)) {
    d = pg[pg$lane == ln, ]
    d = d[order(d$lo), ]
    expect_true(all(utils::tail(d$lo, -1L) >= utils::head(d$hi, -1L)))
  }
})

test_that("the lane gap leaves room for the arrowhead (B5)", {
  # Two non-carriers that do not overlap on the reference, 12 bp apart (n1
  # ends at 1010, n2 starts at 1022), on the + strand. Built by hand (the
  # locus row comes from the unmodified object, so its non-carriers need not
  # span the locus) to reach the packing directly.
  md = pil_md()
  md$reads$start = md$reads$bam_pos = c(800L, 800L, 800L, 800L, 1022L)
  md$reads$end = md$reads$bam_end = c(1200L, 1200L, 1200L, 1010L, 1200L)
  locus = pil_locus(pil_md())
  p = plot_insertion_locus(md, locus, show_smoothed = FALSE)
  polys = layer_of(p, "GeomPolygon")
  noncarrier = polys[polys$fill == "#999999", ]
  # The arrowhead is 0.03 * 450 = 13.5 bp wide: n1 is drawn to x = 1060.5
  # plus its arrowhead (1074), n2 from 1071.5. A 10 bp gap shares the lane and
  # the arrowhead covers n2's start; a gap of two arrowheads, max(10, 27), keeps them apart (two
  # arrowheads can face each other).
  expect_equal(length(unique(round(abs(noncarrier$y)))), 2L)
})

test_that("list_insertion_loci() validates its arguments (I7)", {
  md = pil_md()
  for (bad in list(NA, "a", -1, c(1, 2))) {
    expect_error(list_insertion_loci(md, tol_pos = bad), "tol_pos")
    expect_error(list_insertion_loci(md, tol_len = bad), "tol_len")
  }
  for (bad in list(NA, "a", 0, -1)) {
    expect_error(list_insertion_loci(md, min_reads = bad), "min_reads")
    expect_error(list_insertion_loci(md, min_length = bad), "min_length")
  }
})
