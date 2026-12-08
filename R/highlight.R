# Highlighted regions of plot_methylation(): checking `highlight`, clipping it
# to the plotted region, and the shaded rectangles added to every panel.

# Ranges of `highlight` (a data frame with `start`, `end` and an optional
# `chrom` column, or a GRanges) on the contig of `region`, clipped to it.
# Returns a data frame with `start` and `end` (1-based, inclusive), possibly
# with zero rows; stops naming `highlight` on anything malformed. Rows on
# another contig are dropped; without a `chrom` column every row is taken to
# be on the region's contig.
.highlight_ranges = function(highlight, region) {
  bad = function(what) {
    stop(sprintf("`highlight` %s.", what), call. = FALSE)
  }
  if (inherits(highlight, "GRanges")) {
    chrom = as.character(GenomicRanges::seqnames(highlight))
    start = GenomicRanges::start(highlight)
    end = GenomicRanges::end(highlight)
  } else if (is.data.frame(highlight)) {
    if (!all(c("start", "end") %in% names(highlight))) {
      bad("must have columns `start` and `end`")
    }
    start = highlight[["start"]]
    end = highlight[["end"]]
    if (!is.numeric(start) || !is.numeric(end)) {
      bad("columns `start` and `end` must be numeric")
    }
    if (anyNA(start) || anyNA(end) || !all(is.finite(start)) || !all(is.finite(end))) {
      bad("columns `start` and `end` must not contain NA or infinite values")
    }
    if (any(start > end)) {
      bad("must have `start <= end` in every row")
    }
    chrom = NULL
    if ("chrom" %in% names(highlight)) {
      chrom = highlight[["chrom"]]
      if (!(is.character(chrom) || is.factor(chrom)) || anyNA(chrom)) {
        bad("column `chrom` must be character without NAs")
      }
      chrom = as.character(chrom)
    }
  } else {
    bad("must be NULL, a data frame with columns `start` and `end`, or a GRanges")
  }

  region_chrom = as.character(GenomicRanges::seqnames(region))
  region_start = GenomicRanges::start(region)
  region_end = GenomicRanges::end(region)
  keep = start <= region_end & end >= region_start
  if (!is.null(chrom)) keep = keep & chrom == region_chrom
  data.frame(start = pmax(start[keep], region_start),
             end = pmin(end[keep], region_end))
}

# Prepend one layer of shaded rectangles (full panel height, no border, no
# legend) to `p`, so the highlights are drawn behind the data. A range covers
# its bases as whole bases: start - 0.5 .. end + 0.5, the extent the smooth
# lines' deletion breaks use, so a 1 bp range is a 1 bp wide band centred on
# the base's sites. Placeholder panels (.message_plot(), whose coordinates are
# not genomic) have no x limits and are returned unchanged, as is everything
# when `ranges` has no rows.
.add_highlight = function(p, ranges, colour) {
  if (is.null(ranges) || nrow(ranges) == 0L) return(p)
  if (is.null(p$coordinates$limits$x)) return(p)
  rects = data.frame(xmin = ranges$start - 0.5, xmax = ranges$end + 0.5,
                     ymin = -Inf, ymax = Inf)
  layer = ggplot2::geom_rect(
    data = rects,
    mapping = ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax,
                           ymin = .data$ymin, ymax = .data$ymax),
    fill = colour, alpha = 0.35, colour = NA,
    inherit.aes = FALSE, show.legend = FALSE
  )
  p$layers = c(list(layer), p$layers)
  p
}
