# Tests for build_read_panel and related helpers in R/build_read_panel.R

# --- .make_read_polygons ---

test_that(".make_read_polygons produces arrow for + strand", {
  reads = data.frame(
    read_name       = "r1",
    start           = 1000L,
    end             = 1500L,
    strand          = "+",
    lane            = 1L,
    is_first_segment = TRUE,
    is_last_segment  = TRUE,
    stringsAsFactors = FALSE
  )
  polys = ggmethylation:::.make_read_polygons(reads, arrow_w = 10, half_height = 0.35)
  # + strand arrow: 5 vertices (tip extends beyond end)
  expect_equal(nrow(polys), 5L)
  # Arrow tip x is end + arrow_w
  expect_true(any(polys$x > 1500L))
})

test_that(".make_read_polygons produces arrow for - strand", {
  reads = data.frame(
    read_name        = "r1",
    start            = 1000L,
    end              = 1500L,
    strand           = "-",
    lane             = 1L,
    is_first_segment = TRUE,
    is_last_segment  = TRUE,
    stringsAsFactors = FALSE
  )
  polys = ggmethylation:::.make_read_polygons(reads, arrow_w = 10, half_height = 0.35)
  # - strand arrow: 5 vertices (tip extends before start)
  expect_equal(nrow(polys), 5L)
  expect_true(any(polys$x < 1000L))
})

# --- build_read_panel: dots at region boundary ---

test_that("build_read_panel does not warn about removed polygon rows", {
  # Read whose end == region_end: arrowhead tip was previously censored by
  # scale_x_continuous(limits=...) causing the polygon to vanish.
  region_start = 1000L
  region_end   = 2000L

  reads = data.frame(
    read_name = "r1",
    start     = 1000L,
    end       = 2000L,  # right at region boundary
    strand    = "+",
    lane      = 1L,
    stringsAsFactors = FALSE
  )
  sites = data.frame(
    read_name = "r1",
    position  = 1500L,
    mod_prob  = 0.8,
    mod_code  = "m",
    stringsAsFactors = FALSE
  )
  data = make_test_data(reads, sites, region_start, region_end)

  # Should produce a plot without warnings about removed rows
  expect_no_warning(
    p <- ggmethylation:::build_read_panel(
      data            = data,
      separator_lanes = numeric(0),
      region_start    = region_start,
      region_end      = region_end,
      colour_low      = "blue",
      colour_high     = "red",
      line_width      = 1,
      colour_strand   = FALSE,
      strand_colours  = c("+" = "grey60", "-" = "grey60"),
      group_colours   = NULL
    )
  )
  expect_s3_class(p, "gg")
})

# --- build_read_panel: dots in deletion gaps excluded when show_cigar=TRUE ---

test_that("build_read_panel excludes dots in deletion gaps with show_cigar=TRUE", {
  region_start = 1000L
  region_end   = 3000L

  # Read with a large deletion in the middle
  reads = data.frame(
    read_name = "r1",
    start     = 1000L,
    end       = 2500L,
    strand    = "+",
    lane      = 1L,
    stringsAsFactors = FALSE
  )
  # Site at position 1800 — inside the deletion gap (1200:2100)
  sites = data.frame(
    read_name = "r1",
    position  = 1800L,
    mod_prob  = 0.5,
    mod_code  = "m",
    stringsAsFactors = FALSE
  )
  cigar_features = data.frame(
    read_name = "r1",
    type      = "D",
    ref_start = 1200L,
    ref_end   = 2100L,
    length    = 900L,
    stringsAsFactors = FALSE
  )
  data = make_test_data(reads, sites, region_start, region_end)
  data$cigar_features = cigar_features

  # Extract sites_plot by building the panel; the dot at 1800 should be absent
  p = ggmethylation:::build_read_panel(
    data            = data,
    separator_lanes = numeric(0),
    region_start    = region_start,
    region_end      = region_end,
    colour_low      = "blue",
    colour_high     = "red",
    line_width      = 1,
    colour_strand   = FALSE,
    strand_colours  = c("+" = "grey60", "-" = "grey60"),
    group_colours   = NULL,
    show_cigar      = TRUE,
    min_indel_size  = 50L
  )
  # Extract the geom_point layer data
  point_data = ggplot2::layer_data(p, i = 2L)
  expect_equal(nrow(point_data), 0L)
})

test_that("read panels never draw x-axis text; the smooth panel does", {
  # build_read_panel() had a `show_x_axis` argument that was always FALSE.
  expect_false("show_x_axis" %in% names(formals(build_read_panel)))
  reads = data.frame(read_name = "r1", start = 1000L, end = 2000L, strand = "+",
                     stringsAsFactors = FALSE)
  sites = data.frame(read_name = "r1", position = 1500L, mod_prob = 0.8,
                     mod_code = "m", stringsAsFactors = FALSE)
  p = plot_methylation(make_test_data(reads, sites), show_supplementary = FALSE)
  # S3 class name before ggplot2 4.0, S7 class name since.
  is_blank = function(el) inherits(el, c("element_blank", "ggplot2::element_blank"))
  expect_true(is_blank(p[[1]]$theme$axis.text.x))
  expect_true(is_blank(p[[1]]$theme$axis.ticks.x))
  expect_false(is_blank(p[[2]]$theme$axis.text.x))
})
