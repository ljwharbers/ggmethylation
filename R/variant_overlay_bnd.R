# Internal functions — not exported

#' Flag SA-tagged reads whose breakpoint matches a VCF BND call
#'
#' For each read carrying an SA (supplementary alignment) tag, checks whether
#' the supplementary chromosome and position match the mate side of any BND
#' record in `bnd_df` within a position tolerance. The SA coordinates lie on
#' the SA chromosome, so they are compared with the BND's `mate_pos`, not with
#' its local `position`. Both the chromosome and position conditions must be
#' satisfied simultaneously.
#'
#' A partner matches when **either end** of it lies within `tol` of
#' `mate_pos`: its POS (leftmost reference base, `sa_pos`) or its last
#' reference base (`sa_end`, from the SA entry's CIGAR). The mate piece of a
#' breakend starts at the mate position for the ALT forms `t[p[` and `[p[t`
#' but ends there for `t]p]` and `]p]t`, so a long partner of the latter kind
#' starts far to the left of `p` and is matched only by its end. Either end
#' is accepted whatever the bracket orientation. Objects without the `sa_end`
#' columns (built by hand, or by ggmethylation < 0.7.0) are matched by POS
#' only, silently.
#'
#' Only the mate side is checked: the read's local clip position is not
#' required to lie near the BND's local `position`.
#'
#' When `reads` also has the per-flank partner columns of
#' [read_methylation()] (`sa_chrom_left` / `sa_pos_left` and `sa_chrom_right`
#' / `sa_pos_right`, with `sa_end_left` / `sa_end_right` when present), each
#' flank's partner is matched on its own, so the marker on that flank can be
#' validated by its own partner.
#'
#' @param reads Data.frame — the `$reads` element of a `methylation_data`
#'   object. Relevant columns: `read_name` (chr), `sa_chrom` (chr, `NA` for
#'   non-SA reads), `sa_pos` (int, `NA` for non-SA reads), and optionally
#'   `sa_end` and the per-flank `sa_chrom_left`, `sa_pos_left`,
#'   `sa_end_left`, `sa_chrom_right`, `sa_pos_right`, `sa_end_right`.
#' @param bnd_df Data.frame — BND rows from `variant_data$variants`, with
#'   columns `position` (int), `mate_chrom` (chr), `mate_pos` (int). May be
#'   `NULL` or zero-row. Rows with an `NA` mate never match.
#' @param tol Integer, default `50L` — position tolerance in bp. A partner is
#'   considered matching when `abs(bnd_df$mate_pos - sa_pos) <= tol` or
#'   `abs(bnd_df$mate_pos - sa_end) <= tol`.
#'
#' @return `reads` with a new logical column `vcf_validated`:
#'   - `TRUE`  if `sa_chrom == bnd_df$mate_chrom` AND either end of the
#'             first partner (`sa_pos`, `sa_end`) lies within `tol` of
#'             `bnd_df$mate_pos` for ANY BND row, or if either flank's
#'             partner matches (see below).
#'   - `FALSE` otherwise (including reads with no SA tag, i.e., `is.na(sa_chrom)`).
#'
#'   With the per-flank columns present, also `vcf_validated_left` and
#'   `vcf_validated_right`: the same test on that flank's partner.
#'
#' @keywords internal
match_sa_to_vcf_bnd = function(reads, bnd_df, tol = 50L) {
  col = function(name) if (name %in% names(reads)) reads[[name]]
  reads$vcf_validated = if (all(c("sa_chrom", "sa_pos") %in% names(reads))) {
    .sa_matches_bnd(reads$sa_chrom, reads$sa_pos, bnd_df, tol, end = col("sa_end"))
  } else {
    rep(FALSE, nrow(reads))
  }
  flank_cols = c("sa_chrom_left", "sa_pos_left", "sa_chrom_right", "sa_pos_right")
  if (all(flank_cols %in% names(reads))) {
    reads$vcf_validated_left  = .sa_matches_bnd(reads$sa_chrom_left, reads$sa_pos_left,
                                                bnd_df, tol, end = col("sa_end_left"))
    reads$vcf_validated_right = .sa_matches_bnd(reads$sa_chrom_right, reads$sa_pos_right,
                                                bnd_df, tol, end = col("sa_end_right"))
    reads$vcf_validated = reads$vcf_validated | reads$vcf_validated_left |
      reads$vcf_validated_right
  }
  reads
}

# TRUE where the partner on `chrom`, starting at `pos` and (when `end` is
# given) ending at `end`, has either end within `tol` of the mate of any BND
# row. An NA partner or mate never matches; an NA end leaves `pos` alone to
# decide. The SA coordinates lie on the SA chromosome, i.e. on the BND's mate
# side. One pass per BND row, vectorised over the partners.
.sa_matches_bnd = function(chrom, pos, bnd_df, tol, end = NULL) {
  out = rep(FALSE, length(chrom))
  if (is.null(bnd_df) || nrow(bnd_df) == 0L) return(out)
  if (is.null(end)) end = rep(NA_integer_, length(chrom))
  near = function(x, mate) !is.na(x) & abs(mate - x) <= tol
  for (j in which(!is.na(bnd_df$mate_chrom) & !is.na(bnd_df$mate_pos))) {
    mate = bnd_df$mate_pos[j]
    out = out | (!is.na(chrom) & chrom == bnd_df$mate_chrom[j] &
                   (near(pos, mate) | near(end, mate)))
  }
  out
}


#' Build ggplot2 layers marking VCF BND positions on the read panel
#'
#' Returns a flat list of ggplot2 layer objects (one `geom_text` per BND)
#' showing the full mate location (chromosome:position with comma thousands
#' separator) after the text `BND`.
#'
#' The label is anchored at `y = -Inf` with `vjust = -0.3`, which (with the
#' read panel's `scale_y_reverse()`) puts it just inside the *bottom* edge of
#' the read panel, below the last lane, centred on the BND position. No
#' vertical line is drawn at the breakpoint.
#'
#' @param bnd_df Data.frame — BND rows from `variant_data$variants` (columns:
#'   `position` (int), `mate_chrom` (chr), `mate_pos` (int)). May be `NULL`
#'   or zero-row.
#'
#' @return A flat list with one ggplot2 `geom_text` layer per BND showing the
#'   full mate location (chromosome:position with comma thousands separator),
#'   or `NULL` when `bnd_df` is `NULL` or zero-row.
#'
#' @keywords internal
build_bnd_layer = function(bnd_df) {
  if (is.null(bnd_df) || nrow(bnd_df) == 0L) return(NULL)

  # Pre-format the full mate location label (done outside aes for clarity).
  # A breakend without a parseable mate (single breakend such as "A.", or a
  # symbolic <BND>) gets the bare "BND" rather than "NA:NA". The label is
  # plain ASCII so that every graphics device, including pdf(), can draw it.
  no_mate = is.na(bnd_df$mate_chrom) | is.na(bnd_df$mate_pos)
  bnd_df$mate_label = ifelse(
    no_mate,
    "BND",
    paste0(
      "BND ",
      bnd_df$mate_chrom,
      ":",
      format(bnd_df$mate_pos, big.mark = ",", scientific = FALSE, trim = TRUE)
    )
  )

  list(
    ggplot2::geom_text(
      data        = bnd_df,
      mapping     = ggplot2::aes(
        x     = .data$position,
        label = .data$mate_label
      ),
      y           = -Inf,
      vjust       = -0.3,
      hjust       = 0.5,
      size        = 1.8,
      colour      = "#880E4F",
      inherit.aes = FALSE
    )
  )
}
