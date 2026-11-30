# Coding/non-coding boxes and strand arrows of build_gene_panel(), for views
# that show only part of a transcript.

# One transcript per call; `cds`/`utr3` default to none.
.gp_ann = function(tx_start, tx_end, exon_start, exon_end, strand = "+",
                   cds = NULL, utr5 = NULL, utr3 = NULL) {
  empty_cds = data.frame(tx_id = integer(0), cds_start = integer(0), cds_end = integer(0))
  empty_utr = data.frame(tx_id = integer(0), utr_start = integer(0), utr_end = integer(0))
  structure(
    list(
      transcripts = data.frame(
        tx_id = 1L, tx_name = "tx1", gene_name = "GENE1", strand = strand,
        tx_start = tx_start, tx_end = tx_end, stringsAsFactors = FALSE
      ),
      exons = data.frame(tx_id = 1L, exon_start = exon_start, exon_end = exon_end),
      cds   = if (is.null(cds)) empty_cds else cds,
      utr5  = if (is.null(utr5)) empty_utr else utr5,
      utr3  = if (is.null(utr3)) empty_utr else utr3,
      region = GenomicRanges::GRanges("chr1", IRanges::IRanges(tx_start, tx_end))
    ),
    class = "gene_annotations"
  )
}

# All rectangles drawn, with their half-height around the row.
.gp_rects = function(p) {
  pd = ggplot2::ggplot_build(p)
  do.call(rbind, lapply(
    Filter(function(d) all(c("xmin", "xmax", "ymin", "ymax") %in% names(d)), pd$data),
    function(d) data.frame(xmin = d$xmin, xmax = d$xmax,
                           half = round((d$ymax - d$ymin) / 2, 6))
  ))
}

# All segments drawn with an arrow head (the strand arrows), with their colour.
.gp_arrows = function(p) {
  layers = Filter(function(l) inherits(l$geom, "GeomSegment") &&
                    !is.null(l$geom_params$arrow), p$layers)
  if (length(layers) == 0L) {
    return(data.frame(x = numeric(0), xend = numeric(0), colour = character(0)))
  }
  do.call(rbind, lapply(layers, function(l) {
    data.frame(x = l$data$x, xend = l$data$xend,
               colour = l$aes_params$colour, stringsAsFactors = FALSE)
  }))
}

test_that("a coding transcript whose CDS lies outside the view keeps UTR-height boxes", {
  # Transcript 1000-5000, CDS 1200-4800, 3'UTR 4801-5000; the view 4850-6000
  # shows only the 3'UTR. It must be drawn as a UTR (+-0.15), not as a
  # non-coding exon (+-0.3).
  ann = .gp_ann(
    1000L, 5000L, exon_start = c(1000L, 3000L), exon_end = c(2000L, 5000L),
    cds  = data.frame(tx_id = 1L, cds_start = c(1200L, 3000L), cds_end = c(2000L, 4800L)),
    utr5 = data.frame(tx_id = 1L, utr_start = 1000L, utr_end = 1199L),
    utr3 = data.frame(tx_id = 1L, utr_start = 4801L, utr_end = 5000L)
  )
  rects = .gp_rects(build_gene_panel(ann, region_start = 4850L, region_end = 6000L))
  expect_equal(nrow(rects), 1L)
  expect_equal(rects$xmin, 4850)
  expect_equal(rects$xmax, 5000)
  expect_equal(rects$half, 0.15)
})
