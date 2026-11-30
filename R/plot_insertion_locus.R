# Per-locus insertion visualization for ggmethylation

# Read fill (read panel) and line colour (smooth panel) per carrier status.
.CARRIER_COLOURS = c("carrier" = "#0072B2", "non-carrier" = "#999999")

#' Plot modification probabilities at an insertion locus
#'
#' Produces a composite ggplot / patchwork figure for a single insertion locus,
#' showing carrier and non-carrier reads in a stitched coordinate system
#' (left reference flank | insertion bases in literal bp | right reference flank),
#' with an optional loess-smoothed comparison panel below.
#'
#' With anchor `A` (`locus$anchor_pos`, the first reference base after the
#' insertion) and `W = locus$median_length`, the stitched x axis has one
#' column per base: reference bases `A - flank` to `A - 1` keep their
#' coordinate, inserted bases 1 to `W` sit at `A` to `A + W - 1`, and reference
#' bases `A` to `A + flank - 1` are shifted right by `W`. The axis labels give
#' reference coordinates in the flanks and the inserted-base range in the
#' middle; dashed lines mark the two insertion boundaries. Inserted bases
#' beyond `W` (carriers with a longer insertion than the median) are not drawn;
#' such carriers are marked with `>` at the right boundary.
#'
#' The same mapping holds for every read. A carrier whose own insertion is
#' anchored at `a` != `A` (anchors of one locus can differ by up to
#' `anchor_max - anchor_min`) still has its inserted bases drawn in the
#' insertion block, and its reference bases keep their reference columns, so
#' that a column is the same reference base in every read. For such a carrier
#' the reference bases between `a` and `A` therefore appear on the other side
#' of its insertion from where they lie in the read.
#'
#' Use [list_insertion_loci()] to find loci; pass one row of its output.
#'
#' @param data A `methylation_data` object produced by [read_methylation()].
#' @param locus One row of the data.frame returned by [list_insertion_loci()]
#'   for `data`, e.g. `loci[1, ]` or `loci[loci$locus_id == id, ]`. It carries
#'   the locus' carrier and non-carrier reads and the clustering tolerances.
#' @param flank Positive integer. Number of reference base pairs to show on
#'   each side of the insertion (default 200). A flank that reaches past the
#'   region of `data` (which holds no calls outside it) is shortened to the
#'   region, with a message.
#' @param show_smoothed Logical. Whether to add a loess-smoothed modification
#'   probability panel below the read panel (default `TRUE`). It has one line
#'   per carrier status and region, and per modification code (as linetype)
#'   when `data` holds more than one.
#' @param include_noncarriers Logical. Whether to include reads that span the
#'   locus but do not carry the insertion (default `TRUE`). Non-carriers are
#'   shown below carriers, separated by a line, with an empty middle region.
#' @param colour_low Character. Colour for low modification probability, or
#'   for unmethylated calls when `call_threshold` is set (default `"#BDBDBD"`).
#' @param colour_high Character. Colour for high modification probability, or
#'   for methylated calls when `call_threshold` is set (default `"#C62828"`).
#' @param colour_ambiguous Character. Colour for ambiguous calls, used when
#'   `call_threshold` and `call_ambiguous` are set (default `"#78909C"`).
#' @param line_width Positive number. Line width of the modification call
#'   segments in the read panel (default `0.5`).
#' @param call_threshold `NULL` (default) or a number in `[0, 1]`. As in
#'   [plot_methylation()]: with `NULL` calls are coloured by a continuous
#'   probability gradient and the smoothed panel shows the mean modification
#'   probability; a number switches to **binary calls** (probability at or
#'   above the threshold is methylated), coloured with a discrete scale, and
#'   the smoothed panel then shows the fraction of methylated calls.
#' @param call_ambiguous `NULL` (default) or a single non-negative number `w`.
#'   As in [plot_methylation()]: calls with probability in the open band
#'   `(call_threshold - w, call_threshold + w)` (other than exactly
#'   `call_threshold`) are drawn as ambiguous and left out of the methylated
#'   fraction. Requires `call_threshold`.
#'
#' @details When `data` holds several modification codes, each read bar is
#'   split into one horizontal strip per code (in the order of
#'   `data$mod_code`, first code on top), as in [plot_methylation()], and the
#'   smoothed panel draws one linetype per code.
#'
#' @return A `patchwork` object (or a single ggplot when `show_smoothed = FALSE`
#'   or there are too few calls to smooth).
#'
#' @examples
#' bam = system.file("extdata", "synthetic.bam", package = "ggmethylation")
#' md = read_methylation(bam, "chr1:1000-7000", mod_code = c("m", "h"))
#' loci = list_insertion_loci(md, min_length = 50L)
#' locus = loci[1, ]
#'
#' plot_insertion_locus(md, locus)
#'
#' # Wider flanks and binary calls
#' plot_insertion_locus(md, locus, flank = 400L, call_threshold = 0.5)
#'
#' @export
plot_insertion_locus = function(data, locus,
                                  flank              = 200L,
                                  show_smoothed      = TRUE,
                                  include_noncarriers = TRUE,
                                  colour_low         = "#BDBDBD",
                                  colour_high        = "#C62828",
                                  colour_ambiguous   = "#78909C",
                                  line_width         = 0.5,
                                  call_threshold     = NULL,
                                  call_ambiguous     = NULL) {
  if (!inherits(data, "methylation_data")) {
    stop("`data` must be a `methylation_data` object.", call. = FALSE)
  }
  locus_cols = c("locus_id", "anchor_pos", "median_length", "carriers",
                 "noncarriers", "tol_pos")
  if (!is.data.frame(locus) || nrow(locus) != 1L || !all(locus_cols %in% names(locus))) {
    stop("`locus` must be one row of list_insertion_loci() output, e.g. loci[1, ].",
         call. = FALSE)
  }
  flank               = .check_number(flank, "flank", min = 1, whole = TRUE)
  show_smoothed       = .check_flag(show_smoothed, "show_smoothed")
  include_noncarriers = .check_flag(include_noncarriers, "include_noncarriers")
  .check_colours(colour_low, "colour_low", n = 1L)
  .check_colours(colour_high, "colour_high", n = 1L)
  .check_colours(colour_ambiguous, "colour_ambiguous", n = 1L)
  .check_number(line_width, "line_width", min = 0)
  if (line_width == 0) {
    stop("`line_width` must be a single positive number.", call. = FALSE)
  }
  if (!is.null(call_threshold)) {
    .check_number(call_threshold, "call_threshold", min = 0, max = 1)
  }
  if (!is.null(call_ambiguous)) {
    if (is.null(call_threshold)) {
      stop("`call_ambiguous` only applies to binary calls; set `call_threshold` too.",
           call. = FALSE)
    }
    .check_number(call_ambiguous, "call_ambiguous", min = 0)
  }

  # --- 1. Carrier / non-carrier reads of the locus ---
  locus_id    = locus$locus_id
  anchor      = locus$anchor_pos
  mid_width   = locus$median_length
  tol_pos     = locus$tol_pos

  carrier_ins_len  = locus$carriers[[1L]]   # insertion length, named by read
  carrier_names    = names(carrier_ins_len)
  noncarrier_names = if (include_noncarriers) locus$noncarriers[[1L]] else character(0L)

  reads_all = data$reads
  all_names = reads_all$read_name
  carrier_reads    = reads_all[all_names %in% carrier_names, , drop = FALSE]
  noncarrier_reads = reads_all[all_names %in% noncarrier_names, , drop = FALSE]

  if (nrow(carrier_reads) == 0L) {
    stop("No carrier reads found for locus '", locus_id, "'.", call. = FALSE)
  }

  # --- 2. Stitched coordinates ---
  # One x column per base:
  #   left flank   reference A - flank .. A - 1  ->  x = position
  #   insertion    inserted base 1 .. W          ->  x = A + ins_offset - 1
  #   right flank  reference A .. A + flank - 1  ->  x = position + W
  # where A = anchor (first reference base after the insertion) and
  # W = mid_width. Region boundaries lie half-way between columns.
  # `data` holds calls only inside its region, so the flanks stop there
  # (reference bases lo .. hi); bars beyond it would look like reads without
  # calls.
  region_start = GenomicRanges::start(data$region)
  region_end   = GenomicRanges::end(data$region)
  # (min/max keep the insertion in view for a hand-built row whose anchor lies
  # outside the region)
  lo = min(max(anchor - flank, region_start), anchor)
  hi = max(min(anchor + flank - 1L, region_end), anchor - 1L)
  if (lo > anchor - flank || hi < anchor + flank - 1L) {
    message(sprintf(paste0("The %d bp flanks were shortened to the region of `data`: ",
                           "showing reference %s:%d-%d, as `data` holds no calls ",
                           "outside it."),
                    as.integer(flank), as.character(GenomicRanges::seqnames(data$region)),
                    as.integer(lo), as.integer(hi)))
  }
  sep1  = anchor - 0.5               # left flank | insertion
  sep2  = anchor + mid_width - 0.5   # insertion | right flank
  x_lim = c(lo - 0.5, hi + mid_width + 0.5)

  # --- 3. Read segments in stitched coordinates ---
  carrier_reads$carrier_status    = rep("carrier",     nrow(carrier_reads))
  noncarrier_reads$carrier_status = rep("non-carrier", nrow(noncarrier_reads))
  reads_packed = rbind(carrier_reads, noncarrier_reads)
  reads_packed$lane = rep(NA_integer_, nrow(reads_packed))
  segs_all = do.call(rbind, lapply(seq_len(nrow(reads_packed)), function(i) {
    .stitched_segments(reads_packed[i, , drop = FALSE], carrier_ins_len,
                       anchor, mid_width, lo, hi)
  }))
  rownames(segs_all) = NULL

  half_height = 0.4
  arrow_w     = 0.03 * (hi - lo + 1 + mid_width)

  # --- 4. Lanes: carriers on top, then a blank lane, then non-carriers ---
  # Packed on the drawn (stitched) extent of each read, not its reference
  # span: every carrier's extent includes the insertion block, and the gap
  # leaves room for an arrowhead. A read with nothing drawn gets an empty
  # extent at the left boundary. Extents (half-integer) and the gap are
  # rounded outward to whole bases, as pack_reads() expects.
  ext_lo = tapply(segs_all$start, segs_all$read_name, min)
  ext_hi = tapply(segs_all$end, segs_all$read_name, max)
  extent = function(rd) {
    has = rd$read_name %in% names(ext_lo)
    data.frame(read_name = rd$read_name,
               start = floor(unname(ifelse(has, ext_lo[rd$read_name], sep1))),
               end   = ceiling(unname(ifelse(has, ext_hi[rd$read_name], sep1))))
  }
  # Two arrowheads can face each other in one gap (a "+" read and the "-"
  # read after it), as in .packing_gaps() for the main plot.
  lane_gap = ceiling(max(10, 2 * arrow_w))
  is_carrier = reads_packed$carrier_status == "carrier"
  reads_packed$lane[is_carrier] = pack_reads(extent(reads_packed[is_carrier, ]),
                                             gap = lane_gap)
  n_carrier_lanes = max(reads_packed$lane[is_carrier])
  separator_lane  = NULL
  if (any(!is_carrier)) {
    reads_packed$lane[!is_carrier] =
      pack_reads(extent(reads_packed[!is_carrier, ]), gap = lane_gap) +
      n_carrier_lanes + 1L
    separator_lane = n_carrier_lanes + 1L
  }
  n_lanes = max(reads_packed$lane)
  segs_all$lane = reads_packed$lane[match(segs_all$read_name, reads_packed$read_name)]

  poly_data = .make_read_polygons(segs_all, arrow_w, half_height)

  # --- 5. Modification calls in stitched coordinates ---
  lane_map = reads_packed[, c("read_name", "lane", "carrier_status"), drop = FALSE]
  sites = data$sites

  lf_sites = sites[sites$position >= lo & sites$position < anchor, ,
                   drop = FALSE]
  lf_sites = merge(lf_sites, lane_map, by = "read_name")
  lf_sites$stitch_x = lf_sites$position
  lf_sites$region   = rep("left", nrow(lf_sites))

  rf_sites = sites[sites$position >= anchor & sites$position <= hi, ,
                   drop = FALSE]
  rf_sites = merge(rf_sites, lane_map, by = "read_name")
  rf_sites$stitch_x = rf_sites$position + mid_width
  rf_sites$region   = rep("right", nrow(rf_sites))

  # The carriers' own inserted bases; those beyond the drawn width are clipped.
  # Each carrier's calls come from its own insertion (its recorded anchor);
  # a locus row without `carrier_anchors` (before 0.7.0) uses anchor +/- tol_pos.
  carrier_anchors = if ("carrier_anchors" %in% names(locus)) {
    locus$carrier_anchors[[1L]]
  }
  ins_locus = .carrier_insertion_sites(data$insertion_sites, carrier_ins_len,
                                       carrier_anchors, anchor, tol_pos)
  ins_locus = ins_locus[ins_locus$ins_offset <= mid_width, , drop = FALSE]
  ins_locus = merge(ins_locus, lane_map, by = "read_name")
  ins_locus$stitch_x = anchor + ins_locus$ins_offset - 1L
  ins_locus$region   = rep("middle", nrow(ins_locus))

  site_cols = c("stitch_x", "mod_prob", "mod_code", "lane", "carrier_status", "region")
  all_sites = rbind(lf_sites[site_cols], rf_sites[site_cols], ins_locus[site_cols])

  # --- 6. Shared x axis ---
  # Both panels get the same scale and xlim (with no expansion), so the
  # boundary lines line up when the panels are stacked.
  axis_breaks = .stitched_axis(anchor, mid_width, lo, hi)
  x_axis = list(
    ggplot2::scale_x_continuous(breaks = axis_breaks$breaks,
                                labels = axis_breaks$labels,
                                expand = c(0, 0)),
    ggplot2::geom_vline(xintercept = c(sep1, sep2),
                        linetype = "dashed", colour = "grey50", linewidth = 0.5)
  )

  # --- 7. Read panel ---
  p_reads = ggplot2::ggplot() +
    ggplot2::geom_polygon(
      data = poly_data,
      ggplot2::aes(x = .data$x, y = .data$y,
                   group = .data$polygon_id, fill = .data$carrier_status),
      colour = NA
    ) +
    ggplot2::scale_fill_manual(values = .CARRIER_COLOURS, guide = "none") +
    x_axis +
    ggplot2::scale_y_reverse(expand = c(0, 0)) +
    ggplot2::coord_cartesian(xlim = x_lim, ylim = c(0.5, n_lanes + 0.5)) +
    theme_ggmethylation() +
    ggplot2::theme(
      axis.title   = ggplot2::element_blank(),
      axis.text.y  = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      panel.grid   = ggplot2::element_blank()
    )

  # Calls are drawn as in plot_methylation(): one horizontal strip per code
  # (first code on top), continuous gradient or binary calls. The same code
  # order gives the smooth panel's linetypes.
  mod_codes = .present_codes(data$mod_code, all_sites)
  if (nrow(all_sites) > 0L) {
    sites_plot = data.frame(position = all_sites$stitch_x,
                            lane     = all_sites$lane,
                            mod_prob = all_sites$mod_prob,
                            mod_code = all_sites$mod_code,
                            stringsAsFactors = FALSE)
    p_reads = .add_mod_prob_segments(p_reads, sites_plot, half_height, line_width,
                                     colour_low, colour_high, colour_ambiguous,
                                     call_threshold, call_ambiguous,
                                     mod_codes = mod_codes)
  }
  if (length(mod_codes) > 1L) {
    # Name the per-code strips (top to bottom) on the otherwise blank y axis.
    p_reads = p_reads +
      ggplot2::labs(y = paste("Strips (top to bottom):", paste(mod_codes, collapse = ", "))) +
      ggplot2::theme(axis.title.y = ggplot2::element_text(size = ggplot2::rel(0.7),
                                                           angle = 90))
  }

  # Overflow markers for carriers with an insertion longer than the drawn
  # width, just inside the insertion's right boundary.
  overflow_lanes = segs_all$lane[segs_all$overflow]
  if (length(overflow_lanes) > 0L) {
    p_reads = p_reads +
      ggplot2::geom_text(
        data = data.frame(x = sep2, lane = overflow_lanes),
        ggplot2::aes(x = .data$x, y = .data$lane),
        label = ">", hjust = 1, size = 3, colour = "black"
      )
  }

  # Separator line, centred in the blank lane between carriers and non-carriers
  if (!is.null(separator_lane)) {
    p_reads = p_reads +
      ggplot2::geom_hline(yintercept = separator_lane,
                          linetype = "solid", colour = "grey70", linewidth = 0.5)
  }

  if (!show_smoothed) return(p_reads)

  # --- 8. Smoothed bottom panel ---
  # One loess line per carrier status x region x mod code; non-carriers have
  # no middle region. Lines never cross a region boundary. In binary mode the
  # lines average 0/1 calls (ambiguous calls dropped), as in plot_methylation().
  agg_sites = .sites_for_aggregation(all_sites, call_threshold, call_ambiguous)
  pieces = split(agg_sites, list(agg_sites$carrier_status, agg_sites$region,
                                 agg_sites$mod_code), drop = TRUE)
  smooth_list = lapply(pieces, function(df) {
    if (nrow(df) < 4L) return(NULL)
    out = .smooth_xy(df$stitch_x, df$mod_prob)
    out$carrier_status = df$carrier_status[1L]
    out$region         = df$region[1L]
    out$mod_code       = df$mod_code[1L]
    out
  })
  smooth_list = Filter(Negate(is.null), smooth_list)

  if (length(smooth_list) == 0L) return(p_reads)

  smooth_df = do.call(rbind, smooth_list)
  rownames(smooth_df) = NULL

  multi_code = length(mod_codes) > 1L
  y_label = .smooth_y_label(!is.null(call_threshold))
  p_smooth = ggplot2::ggplot(smooth_df, ggplot2::aes(
    x = .data$position, y = .data$mean_prob, colour = .data$carrier_status,
    group = interaction(.data$carrier_status, .data$region, .data$mod_code)
  )) +
    ggplot2::geom_line(
      mapping = if (multi_code) ggplot2::aes(linetype = .data$mod_code),
      linewidth = 0.8, na.rm = TRUE
    ) +
    ggplot2::scale_colour_manual(values = .CARRIER_COLOURS, name = NULL) +
    x_axis +
    ggplot2::scale_y_continuous(limits = c(0, 1), name = y_label) +
    ggplot2::coord_cartesian(xlim = x_lim) +
    theme_ggmethylation() +
    ggplot2::theme(
      axis.title.x  = ggplot2::element_blank(),
      panel.grid    = ggplot2::element_blank()
    )
  if (multi_code) {
    # Same linetype per code as plot_methylation(), in the read strips' order.
    p_smooth = p_smooth +
      ggplot2::scale_linetype_manual(
        values = .linetype_values(mod_codes, "modification codes"),
        limits = mod_codes, name = "Modification"
      ) +
      ggplot2::theme(legend.key.width = ggplot2::unit(1.2, "cm"))
  }

  p_reads = p_reads + ggplot2::theme(
    axis.text.x  = ggplot2::element_blank(),
    axis.ticks.x = ggplot2::element_blank()
  )

  patchwork::wrap_plots(p_reads, p_smooth, ncol = 1L,
                        heights = c(3L, 1L)) &
    ggplot2::theme(legend.position = "right")
}

# Sub-segments of one read in stitched coordinates (see plot_insertion_locus()
# for the coordinate convention). Columns as expected by .make_read_polygons(),
# plus `overflow` (TRUE on a carrier's insertion segment when its insertion is
# longer than the drawn width). `lo`/`hi` are the first and last reference
# base of the window.
.stitched_segments = function(r, carrier_ins_len, anchor, mid_width, lo, hi) {
  r_start = min(r$bam_pos, r$start)
  r_end   = if (is.null(r$bam_end)) r$end else max(r$bam_end, r$end)
  is_carrier = r$carrier_status == "carrier"
  ins_len    = if (is_carrier) carrier_ins_len[[r$read_name]] else 0L

  # Reference bases lo..hi drawn from lo - 0.5 to hi + 0.5, shifted by `shift`.
  ref_seg = function(lo, hi, shift) {
    if (lo > hi) return(NULL)
    c(lo - 0.5 + shift, hi + 0.5 + shift)
  }
  segs = list(
    ref_seg(max(r_start, lo), min(r_end, anchor - 1L), 0),
    if (is_carrier) c(anchor - 0.5, anchor - 0.5 + min(ins_len, mid_width)),
    ref_seg(max(r_start, anchor), min(r_end, hi), mid_width)
  )
  overflow = c(FALSE, is_carrier && ins_len > mid_width, FALSE)
  keep = !vapply(segs, is.null, logical(1L))
  segs = segs[keep]
  overflow = overflow[keep]
  n = length(segs)
  if (n == 0L) return(NULL)

  data.frame(
    read_name        = r$read_name,
    start            = vapply(segs, `[`, numeric(1L), 1L),
    end              = vapply(segs, `[`, numeric(1L), 2L),
    lane             = r$lane,
    strand           = r$strand,
    carrier_status   = r$carrier_status,
    # Arrowheads only where the read itself ends inside the window.
    is_first_segment = seq_len(n) == 1L & r_start >= lo,
    is_last_segment  = seq_len(n) == n & r_end <= hi,
    overflow         = overflow,
    stringsAsFactors = FALSE
  )
}

# Breaks and labels for the stitched x axis: reference coordinates in each
# flank and one "+1...+W bp" label in the middle of the insertion. Flank breaks
# too close to the insertion label, or to the window edges (where the panel has
# no expansion and the label would be cut off), are dropped. `lo`/`hi` are the
# first and last reference base of the window; a flank can be empty.
.stitched_axis = function(anchor, mid_width, lo, hi) {
  total    = (hi - lo + 1) + mid_width
  edge_gap = 0.03 * total
  flank_breaks = function(from, to) {
    if (from > to) return(numeric(0L))
    b = scales::extended_breaks(n = 4L)(c(from, to))
    b[b >= from & b <= to]
  }
  left  = flank_breaks(lo, anchor - 1L)
  right = flank_breaks(anchor, hi)
  left  = left[left - lo >= edge_gap]
  right = right[hi - right >= edge_gap]
  mid   = anchor + (mid_width - 1) / 2
  min_gap = 0.15 * total
  left  = left[abs(left - mid) >= min_gap]
  right = right[abs(right + mid_width - mid) >= min_gap]
  # A flank shortened to the region gets breaks as dense as a long one; keep
  # labels at least 6% of the window apart (from left to right). At the default
  # flank this drops labels only for insertions longer than ~630 bp.
  thin = function(b) {
    keep = logical(length(b))
    last = -Inf
    for (i in seq_along(b)) {
      if (b[i] - last >= 0.06 * total) {
        keep[i] = TRUE
        last = b[i]
      }
    }
    b[keep]
  }
  left  = thin(left)
  right = thin(right)
  list(
    breaks = c(left, mid, right + mid_width),
    labels = c(scales::comma(left),
               sprintf("+1...+%d bp", as.integer(mid_width)),
               scales::comma(right))
  )
}
