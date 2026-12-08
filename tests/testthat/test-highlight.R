# plot_methylation(highlight =): user-supplied regions shaded in every panel.

hl_region = "chr1:1000-7000"

hl_data = function(...) {
  read_methylation(fixture_bam(), hl_region, group_tag = "HP", max_reads = 20,
                   seed = 1, ...)
}

hl_genes = function() {
  structure(
    list(
      transcripts = data.frame(
        tx_id = 1L, tx_name = "tx1", gene_name = "GENE1",
        strand = "+", tx_start = 1500L, tx_end = 4500L,
        stringsAsFactors = FALSE
      ),
      exons = data.frame(
        tx_id = 1L, exon_start = c(1500L, 4000L), exon_end = c(1900L, 4500L),
        stringsAsFactors = FALSE
      ),
      cds  = data.frame(tx_id = integer(0), cds_start = integer(0), cds_end = integer(0)),
      utr5 = data.frame(tx_id = integer(0), utr_start = integer(0), utr_end = integer(0)),
      utr3 = data.frame(tx_id = integer(0), utr_start = integer(0), utr_end = integer(0)),
      region = GenomicRanges::GRanges("chr1", IRanges::IRanges(1000, 7000))
    ),
    class = "gene_annotations"
  )
}

panel_list = function(p) lapply(seq_along(p), function(i) p[[i]])
n_layers = function(p) vapply(panel_list(p), function(q) length(q$layers), integer(1L))
first_geom = function(q) class(q$layers[[1L]]$geom)[1L]
panel_ranges = function(p) {
  lapply(panel_list(p), function(q) {
    pp = ggplot2::ggplot_build(q)$layout$panel_params[[1L]]
    list(x = pp$x.range, y = pp$y.range)
  })
}

hl_df = data.frame(start = c(2000, 4500), end = c(2400, 4500))

# The highlight layer: full-height rectangles (ymin -Inf, ymax Inf) in the
# highlight colour. Other panels may start with a GeomRect of their own (e.g.
# exons), so the class alone does not identify it.
is_highlight_layer = function(l) {
  inherits(l$geom, "GeomRect") && is.data.frame(l$data) &&
    all(c("ymin", "ymax") %in% names(l$data)) &&
    all(l$data$ymin == -Inf) && all(l$data$ymax == Inf) &&
    identical(l$aes_params$fill, "#FFD54F")
}

# For each configuration (arguments to plot_methylation()): without
# `highlight` no panel starts with the highlight layer, and every panel has
# exactly one layer fewer than with it.
expect_no_highlight_without_it = function(configs) {
  for (nm in names(configs)) {
    args = configs[[nm]]
    ref = do.call(plot_methylation, args)
    p = do.call(plot_methylation, c(args, list(highlight = hl_df)))
    expect_equal(n_layers(ref), n_layers(p) - 1L, info = nm)
    for (q in panel_list(ref)) expect_false(is_highlight_layer(q$layers[[1L]]), info = nm)
    for (q in panel_list(p)) expect_true(is_highlight_layer(q$layers[[1L]]), info = nm)
  }
}

test_that("without highlight no panel has the highlight layer", {
  skip_if_not(file.exists(fixture_bam()))
  a = read_methylation(fixture_bam(), hl_region, max_reads = 10, seed = 1)
  b = read_methylation(fixture_bam(), hl_region, group_tag = "HP", max_reads = 10, seed = 2)
  expect_no_highlight_without_it(list(
    plain = list(data = a),
    grouped_delta = list(data = hl_data(), show_delta = TRUE, annotations = hl_genes()),
    multi_sample = list(data = merge_methylation(A = a, B = b), smooth_method = "bin")
  ))
})

test_that("without highlight no panel has the highlight layer, with variants", {
  skip_if_not(file.exists(fixture_bam()))
  skip_if_not_installed("VariantAnnotation")
  vd = read_variants(fixture_vcf(), hl_region)
  expect_no_highlight_without_it(list(
    variants = list(data = hl_data(), variants = vd),
    variants_delta = list(data = hl_data(), variants = vd, show_delta = TRUE)
  ))
})

test_that("highlight adds exactly one rectangle layer, first, to every panel", {
  skip_if_not(file.exists(fixture_bam()))
  md = hl_data()
  ref = plot_methylation(md, show_delta = TRUE, annotations = hl_genes())
  expect_silent(p <- plot_methylation(md, show_delta = TRUE, annotations = hl_genes(),
                                      highlight = hl_df))
  expect_equal(length(p), 4L)  # gene track, reads, smooth, delta
  expect_equal(n_layers(p), n_layers(ref) + 1L)
  for (q in panel_list(p)) {
    expect_equal(first_geom(q), "GeomRect")
    rect = q$layers[[1L]]
    # Whole bases: start - 0.5 .. end + 0.5; a 1 bp range is 1 bp wide.
    expect_equal(rect$data$xmin, c(1999.5, 4499.5))
    expect_equal(rect$data$xmax, c(2400.5, 4500.5))
    expect_equal(rect$data$ymin, c(-Inf, -Inf))
    expect_equal(rect$data$ymax, c(Inf, Inf))
    expect_false(rect$inherit.aes)
    expect_false(rect$show.legend)
    expect_equal(rect$aes_params$fill, "#FFD54F")
    expect_true(is.na(rect$aes_params$colour))
    expect_lt(rect$aes_params$alpha, 1)
  }
  # The remaining layers are the original ones, in order.
  for (i in seq_along(p)) {
    geoms = function(q) vapply(q$layers, function(l) class(l$geom)[1L], character(1L))
    expect_equal(unname(geoms(p[[i]])[-1L]), unname(geoms(ref[[i]])))
  }
})

test_that("highlight changes no panel's x or y range", {
  skip_if_not(file.exists(fixture_bam()))
  md = hl_data()
  ref = plot_methylation(md, show_delta = TRUE, annotations = hl_genes())
  wide = data.frame(start = c(1, 6900), end = c(1200, 1e6))
  p = plot_methylation(md, show_delta = TRUE, annotations = hl_genes(), highlight = wide)
  expect_equal(panel_ranges(p), panel_ranges(ref))
})

test_that("highlight works with variants, binary calls and multi-sample data", {
  skip_if_not(file.exists(fixture_bam()))
  skip_if_not_installed("VariantAnnotation")
  md = hl_data()
  vd = read_variants(fixture_vcf(), hl_region)
  ref = plot_methylation(md, variants = vd, call_threshold = 0.5)
  p = plot_methylation(md, variants = vd, call_threshold = 0.5, highlight = hl_df)
  expect_equal(n_layers(p), n_layers(ref) + 1L)
  expect_equal(panel_ranges(p), panel_ranges(ref))
})

test_that("highlight works with multi-sample data and the binned profile", {
  skip_if_not(file.exists(fixture_bam()))
  a = read_methylation(fixture_bam(), hl_region, max_reads = 10, seed = 1)
  b = read_methylation(fixture_bam(), hl_region, group_tag = "HP", max_reads = 10, seed = 2)
  mm = merge_methylation(A = a, B = b)
  ref = plot_methylation(mm, smooth_method = "bin", annotations = hl_genes())
  p = plot_methylation(mm, smooth_method = "bin", annotations = hl_genes(),
                       highlight = hl_df)
  expect_equal(length(p), 4L)  # gene track, two read panels, smooth
  expect_equal(n_layers(p), n_layers(ref) + 1L)
  expect_true(all(vapply(panel_list(p), first_geom, character(1L)) == "GeomRect"))
  expect_equal(panel_ranges(p), panel_ranges(ref))
})

test_that("data frame and GRanges highlights give the same rectangles", {
  skip_if_not(file.exists(fixture_bam()))
  md = hl_data()
  gr = GenomicRanges::GRanges(c("chr1", "chr1", "chr2"),
                              IRanges::IRanges(c(2000, 4500, 3000), c(2400, 4500, 3500)))
  df = data.frame(chrom = c("chr1", "chr1", "chr2"), start = c(2000, 4500, 3000),
                  end = c(2400, 4500, 3500))
  p_gr = plot_methylation(md, highlight = gr)
  p_df = plot_methylation(md, highlight = df)
  p_nochrom = plot_methylation(md, highlight = hl_df)
  rects = function(p) p[[1L]]$layers[[1L]]$data
  # The chr2 range is dropped in both; without `chrom`, all rows are on chr1.
  expect_equal(rects(p_gr), rects(p_df))
  expect_equal(rects(p_gr), rects(p_nochrom))
  expect_equal(nrow(rects(p_gr)), 2L)
})

test_that("highlight ranges are clipped to the region and outside ones dropped", {
  region = GenomicRanges::GRanges("chr1", IRanges::IRanges(1000, 7000))
  r = ggmethylation:::.highlight_ranges(
    data.frame(chrom = c("chr1", "chr1", "chr1", "chrX", "chr1"),
               start = c(500, 6500, 100, 2000, 7000),
               end = c(1500, 9000, 999, 2100, 7000)),
    region
  )
  expect_equal(r, data.frame(start = c(1000, 6500, 7000), end = c(1500, 7000, 7000)))
  # Factor chrom and integer columns work as well.
  r2 = ggmethylation:::.highlight_ranges(
    data.frame(chrom = factor("chr1"), start = 2000L, end = 2010L), region
  )
  expect_equal(r2, data.frame(start = 2000L, end = 2010L))
})

test_that("a highlight that overlaps nothing warns and draws nothing", {
  skip_if_not(file.exists(fixture_bam()))
  md = hl_data()
  ref = plot_methylation(md)
  expect_warning(
    p <- plot_methylation(md, highlight = data.frame(chrom = "chr2", start = 2000, end = 3000)),
    "No `highlight` range overlaps the plotted region chr1:1000-7000"
  )
  expect_equal(n_layers(p), n_layers(ref))
  expect_warning(
    plot_methylation(md, highlight = data.frame(start = 8000, end = 9000)),
    "No `highlight` range overlaps"
  )
  expect_warning(
    plot_methylation(md, highlight = data.frame(start = numeric(0), end = numeric(0))),
    "No `highlight` range overlaps"
  )
  expect_warning(
    plot_methylation(md, highlight = GenomicRanges::GRanges()),
    "No `highlight` range overlaps"
  )
})

test_that("placeholder panels are not highlighted", {
  q = ggmethylation:::.message_plot("No reads", size = 4)
  out = ggmethylation:::.add_highlight(q, data.frame(start = 2000, end = 2400), "#FFD54F")
  expect_equal(length(out$layers), length(q$layers))
})

test_that("highlight and highlight_colour are checked", {
  skip_if_not(file.exists(fixture_bam()))
  md = hl_data()
  expect_error(plot_methylation(md, highlight = "chr1:2000-3000"), "`highlight`")
  expect_error(plot_methylation(md, highlight = list(start = 1, end = 2)), "`highlight`")
  expect_error(plot_methylation(md, highlight = data.frame(begin = 1, end = 2)),
               "`highlight` must have columns")
  expect_error(plot_methylation(md, highlight = data.frame(start = "1", end = 2)),
               "`highlight` columns `start` and `end` must be numeric")
  expect_error(plot_methylation(md, highlight = data.frame(start = NA_real_, end = 2)),
               "`highlight`.*NA")
  expect_error(plot_methylation(md, highlight = data.frame(start = 3000, end = 2000)),
               "`highlight` must have `start <= end`")
  expect_error(plot_methylation(md, highlight = data.frame(chrom = NA, start = 1, end = 2)),
               "`highlight` column `chrom`")
  expect_error(plot_methylation(md, highlight = hl_df, highlight_colour = "notacolour"),
               "`highlight_colour`")
  expect_error(plot_methylation(md, highlight = hl_df, highlight_colour = c("red", "blue")),
               "`highlight_colour`")
  expect_error(plot_methylation(md, highlight_colour = NA_character_), "`highlight_colour`")
})

test_that("a highlighted figure renders to a PDF device without warnings", {
  skip_if_not(file.exists(fixture_bam()))
  md = hl_data()
  p = plot_methylation(md, show_delta = TRUE, annotations = hl_genes(),
                       smooth_method = "bin", bin_width = 50L, highlight = hl_df)
  path = tempfile(fileext = ".pdf")
  on.exit(unlink(path), add = TRUE)
  grDevices::pdf(path, width = 10, height = 8)
  dev = grDevices::dev.cur()
  on.exit(if (dev %in% grDevices::dev.list()) grDevices::dev.off(dev), add = TRUE,
          after = FALSE)
  expect_silent(print(p))
  grDevices::dev.off(dev)
  expect_gt(file.size(path), 0)
})
