# Insertion locus clustering and accessor for ggmethylation

#' Access inserted-base modification calls from a methylation_data object
#'
#' Convenience accessor for `methylation_data$insertion_sites`.
#'
#' @param data A `methylation_data` object produced by [read_methylation()].
#'
#' @return A data.frame with columns `read_name`, `ref_anchor`, `query_pos`,
#'   `ins_offset`, `ins_length`, `mod_prob`, `mod_code`, and optionally
#'   `group`. Zero rows when no inserted-base modifications were found.
#'
#' @examples
#' bam = system.file("extdata", "synthetic.bam", package = "ggmethylation")
#' md = read_methylation(bam, "chr1:1000-7000")
#' ins = insertion_sites(md)
#' head(ins)
#' # Calls per insertion anchor
#' table(ins$ref_anchor)
#'
#' @export
insertion_sites = function(data) {
  if (!inherits(data, "methylation_data")) {
    stop("`data` must be a `methylation_data` object.", call. = FALSE)
  }
  data$insertion_sites
}

#' List insertion loci from a methylation_data object
#'
#' Clusters insertion events (CIGAR `I` operations) across reads into loci.
#' Insertions are first grouped by position: sorted by reference anchor, a new
#' group starts wherever two consecutive anchors are more than `tol_pos` apart.
#' Within each position group, insertions are then sorted by length and split
#' wherever an insertion differs from the running median length of its
#' sub-group by more than `tol_len`; each length sub-group is finally split by
#' position again, so that two same-length insertions joined only by a chain
#' of other-length insertions are not merged. An insertion of a different
#' length at the same place therefore never splits a locus. Returns a summary
#' data.frame sorted by anchor position; pass one of its rows to
#' [plot_insertion_locus()] to visualise that locus.
#'
#' A read is a **carrier** when it has an insertion in the locus whose length is
#' within `tol_len` of the locus median length; its first such insertion (by
#' position) is the one recorded for it (`carriers`, `carrier_anchors`), and
#' only that insertion's calls count for the locus. Because anchors are
#' chained, the carriers' anchors can lie further than `tol_pos` from the
#' median anchor `anchor_pos`; the locus spans `anchor_min` to `anchor_max`.
#' A read is a **non-carrier** when its alignment spans the locus on both sides
#' (it starts at or before `anchor_min - tol_pos` and ends at or after
#' `anchor_max + tol_pos`) and it has no insertion of at least `min_length`
#' between those two positions. Reads with an insertion of a different length
#' at the locus (another allele) are neither carriers nor non-carriers, and
#' neither are reads that end or start inside that span (often soft-clipped at
#' the insertion breakpoint).
#'
#' @param data A `methylation_data` object produced by [read_methylation()].
#' @param tol_pos Non-negative integer. Maximum distance in base pairs between
#'   consecutive insertion anchor positions to be merged into the same locus,
#'   and the margin a non-carrier must extend past the anchor on each side
#'   (default 10).
#' @param tol_len Non-negative number. Maximum fractional difference in
#'   insertion length relative to the running cluster median to be merged into
#'   the same locus (default 0.20, i.e., 20 percent).
#' @param min_reads Positive integer. Minimum number of carrier reads required
#'   for a locus to be reported (default 2).
#' @param min_length Positive integer. Insertions shorter than this many bases
#'   are ignored entirely: they form no locus, and a read carrying only such
#'   insertions near a locus still counts as a non-carrier. The default, 1,
#'   keeps every insertion; raise it (e.g. to 50 for structural-variant-sized
#'   insertions) to ignore small sequencing-error insertions.
#'
#' @return A data.frame with one row per locus and columns:
#'   \describe{
#'     \item{locus_id}{Character. Deterministic identifier
#'       `"INS_<chrom>_<anchor_pos>_<median_length>bp"`.}
#'     \item{chrom}{Character. Chromosome name.}
#'     \item{anchor_pos}{Integer. Median reference anchor position across
#'       carrier reads in the locus. Like `ref_start` of an `I` operation in
#'       `data$cigar_features`, this is the first reference base after the
#'       insertion: the inserted bases lie between `anchor_pos - 1` and
#'       `anchor_pos`.}
#'     \item{anchor_min, anchor_max}{Integer. Smallest and largest anchor of
#'       the carriers' insertions (equal to `anchor_pos` when all carriers
#'       share one anchor).}
#'     \item{n_carriers}{Integer. Number of reads carrying an insertion at this
#'       locus.}
#'     \item{n_noncarriers}{Integer. Number of reads that span the locus
#'       (from `anchor_min - tol_pos` to `anchor_max + tol_pos`) and carry no
#'       insertion there.}
#'     \item{median_length}{Integer. Median insertion length across carriers.}
#'     \item{length_min}{Integer. Minimum insertion length in the locus.}
#'     \item{length_max}{Integer. Maximum insertion length in the locus.}
#'     \item{mean_ins_mod_prob}{Numeric or NA. Mean modification probability
#'       across the carriers' inserted-base calls at this locus (each
#'       carrier's calls from its recorded insertion; all
#'       modification codes pooled). NA when `data$insertion_sites` has no
#'       rows for this locus.}
#'     \item{carriers}{List-column. Per locus, a named integer vector of the
#'       carrier reads' insertion lengths, named by `read_name`.}
#'     \item{carrier_anchors}{List-column. Per locus, a named integer vector of
#'       the anchor of each carrier's insertion, named by `read_name` (same
#'       order as `carriers`).}
#'     \item{noncarriers}{List-column. Per locus, the `read_name`s of the
#'       non-carrier reads.}
#'     \item{tol_pos, tol_len}{The tolerances used, so [plot_insertion_locus()]
#'       selects insertion calls exactly as they were clustered.}
#'   }
#'   Sorted by `anchor_pos`. Returns a zero-row data.frame when no insertions
#'   pass the `min_reads` threshold.
#'
#' @examples
#' bam = system.file("extdata", "synthetic.bam", package = "ggmethylation")
#' md = read_methylation(bam, "chr1:1000-7000")
#'
#' # Insertions of at least 50 bp carried by at least two reads
#' loci = list_insertion_loci(md, tol_pos = 10L, tol_len = 0.20, min_reads = 2L,
#'                            min_length = 50L)
#' loci[, c("locus_id", "anchor_pos", "n_carriers", "n_noncarriers",
#'          "median_length")]
#' loci$carriers[[1]]
#'
#' plot_insertion_locus(md, loci[1, ])
#'
#' @export
list_insertion_loci = function(data, tol_pos = 10L, tol_len = 0.20,
                                min_reads = 2L, min_length = 1L) {
  if (!inherits(data, "methylation_data")) {
    stop("`data` must be a `methylation_data` object.", call. = FALSE)
  }
  tol_pos    = .check_number(tol_pos, "tol_pos", min = 0, whole = TRUE)
  tol_len    = .check_number(tol_len, "tol_len", min = 0)
  min_reads  = .check_number(min_reads, "min_reads", min = 1, whole = TRUE)
  min_length = .check_number(min_length, "min_length", min = 1, whole = TRUE)

  cf = data$cigar_features
  ins = cf[cf$type == "I" & !is.na(cf$ref_start) & cf$length >= min_length, ,
           drop = FALSE]

  empty_out = data.frame(
    locus_id         = character(0L),
    chrom            = character(0L),
    anchor_pos       = integer(0L),
    anchor_min       = integer(0L),
    anchor_max       = integer(0L),
    n_carriers       = integer(0L),
    n_noncarriers    = integer(0L),
    median_length    = integer(0L),
    length_min       = integer(0L),
    length_max       = integer(0L),
    mean_ins_mod_prob = numeric(0L),
    stringsAsFactors = FALSE
  )
  empty_out$carriers    = list()
  empty_out$carrier_anchors = list()
  empty_out$noncarriers = list()
  empty_out$tol_pos     = integer(0L)
  empty_out$tol_len     = numeric(0L)

  if (nrow(ins) == 0L) return(empty_out)

  chrom = as.character(GenomicRanges::seqnames(data$region))

  clusters = .cluster_insertions(ins$ref_start, ins$length, tol_pos, tol_len)
  result_list = vector("list", length(clusters))

  all_read_names = data$reads$read_name
  # `start`/`end` are clipped to the queried region; the unclipped span decides
  # whether a read spans a locus near the region edge (hand-built objects may
  # lack bam_pos/bam_end).
  read_start = if (is.null(data$reads$bam_pos)) {
    data$reads$start
  } else {
    pmin(data$reads$bam_pos, data$reads$start)
  }
  read_end   = if (is.null(data$reads$bam_end)) {
    data$reads$end
  } else {
    pmax(data$reads$bam_end, data$reads$end)
  }
  ins_sites  = data$insertion_sites

  for (cid in seq_along(clusters)) {
    rows = ins[clusters[[cid]], , drop = FALSE]
    if (length(unique(rows$read_name)) < min_reads) next

    med_len = as.integer(stats::median(rows$length))

    # Post-filter to match plot_insertion_locus() carrier definition: within
    # tol_len of the final cluster median, not the running merge median.
    carrier_rows  = rows[abs(rows$length - med_len) / pmax(med_len, 1L) <= tol_len,
                          , drop = FALSE]
    carrier_names = unique(carrier_rows$read_name)
    n_carriers    = length(carrier_names)
    if (n_carriers < min_reads) next

    anchor  = as.integer(stats::median(carrier_rows$ref_start))
    med_len = as.integer(stats::median(carrier_rows$length))

    # Insertion length and anchor per carrier read (its first insertion in
    # the locus, by position)
    first = !duplicated(carrier_rows$read_name)
    carrier_len = stats::setNames(carrier_rows$length[first],
                                  carrier_rows$read_name[first])
    carrier_anchors = stats::setNames(as.integer(carrier_rows$ref_start[first]),
                                      carrier_rows$read_name[first])

    # The locus spans its carriers' anchors: chained anchors can lie further
    # than tol_pos from the median anchor.
    anchor_min = min(carrier_anchors)
    anchor_max = max(carrier_anchors)

    # Non-carriers: reads spanning anchor_min - tol_pos .. anchor_max + tol_pos,
    # with no insertion (of at least min_length) in that span. Reads with an
    # other-length insertion there belong to neither set.
    near = ins$ref_start >= (anchor_min - tol_pos) & ins$ref_start <= (anchor_max + tol_pos)
    other_allele  = setdiff(unique(ins$read_name[near]), carrier_names)
    spans_locus   = read_start <= (anchor_min - tol_pos) & read_end >= (anchor_max + tol_pos)
    noncarrier_mask = spans_locus & !(all_read_names %in% c(carrier_names, other_allele))
    noncarriers   = all_read_names[noncarrier_mask]

    # Mean mod_prob over the carriers' own inserted bases at this locus
    mean_mod = NA_real_
    ins_sub = .carrier_insertion_sites(ins_sites, carrier_len, carrier_anchors)
    if (nrow(ins_sub) > 0L) {
      mean_mod = mean(ins_sub$mod_prob, na.rm = TRUE)
    }

    locus_id = sprintf("INS_%s_%d_%dbp", chrom, anchor, med_len)

    row = data.frame(
      locus_id          = locus_id,
      chrom             = chrom,
      anchor_pos        = anchor,
      anchor_min        = anchor_min,
      anchor_max        = anchor_max,
      n_carriers        = n_carriers,
      n_noncarriers     = length(noncarriers),
      median_length     = med_len,
      length_min        = min(carrier_rows$length),
      length_max        = max(carrier_rows$length),
      mean_ins_mod_prob = mean_mod,
      stringsAsFactors  = FALSE
    )
    row$carriers    = list(carrier_len)
    row$carrier_anchors = list(carrier_anchors)
    row$noncarriers = list(noncarriers)
    row$tol_pos     = tol_pos
    row$tol_len     = tol_len
    result_list[[cid]] = row
  }

  result_list = Filter(Negate(is.null), result_list)
  if (length(result_list) == 0L) return(empty_out)

  out = do.call(rbind, result_list)
  out = out[order(out$anchor_pos, out$median_length), , drop = FALSE]
  rownames(out) = NULL
  out
}

# Cluster insertions by position, then by length within each position group,
# then by position again within each length group. Returns a list of integer
# index vectors into `pos`/`len`.
.cluster_insertions = function(pos, len, tol_pos, tol_len) {
  out = list()
  for (p_idx in .split_by_gap(pos, seq_along(pos), tol_pos)) {
    for (l_idx in .split_by_length(len, p_idx, tol_len)) {
      out = c(out, .split_by_gap(pos, l_idx, tol_pos))
    }
  }
  out
}

# Split `idx` (indices into `pos`) wherever consecutive sorted positions are
# more than `tol` apart. Each group is ordered by position, ties by index.
.split_by_gap = function(pos, idx, tol) {
  idx = idx[order(pos[idx], idx)]
  new_group = c(TRUE, diff(pos[idx]) > tol)
  unname(split(idx, cumsum(new_group)))
}

# Split `idx` (indices into `len`) by length: sorted ascending, an insertion
# starts a new group when its fractional difference to the running median of
# the current group exceeds `tol`. The lengths are sorted, so the running
# median is the middle element (or the mean of the two middle elements) of the
# current group: linear time instead of one median() per insertion.
.split_by_length = function(len, idx, tol) {
  idx = idx[order(len[idx])]
  v = len[idx]
  n = length(idx)
  group = integer(n)
  g = 1L
  s = 1L                   # first element of the current group
  group[1L] = g
  for (i in seq_len(n)[-1L]) {
    k = i - s              # current group is v[s:(i - 1)], k elements
    med = if (k %% 2L == 1L) {
      v[s + (k - 1L) %/% 2L]
    } else {
      mean(v[s + k %/% 2L - 1L:0])
    }
    if (abs(v[i] - med) / med > tol) {
      g = g + 1L
      s = i
    }
    group[i] = g
  }
  unname(split(idx, group))
}

# Inserted-base calls belonging to a locus: each carrier read's calls from the
# insertion recorded for it, i.e. anchored at `carrier_anchors[read]` with
# length `carrier_len[read]` (both named by read), so a second insertion on
# the same read is not mixed in. Shared by list_insertion_loci() and
# plot_insertion_locus(). With `carrier_anchors = NULL` (a locus row from
# before 0.7.0) the anchor test is the older one: within `tol_pos` of `anchor`.
.carrier_insertion_sites = function(ins_sites, carrier_len, carrier_anchors = NULL,
                                    anchor = NULL, tol_pos = NULL) {
  if (is.null(ins_sites) || nrow(ins_sites) == 0L) {
    return(ins_sites[integer(0L), , drop = FALSE])
  }
  keep = ins_sites$read_name %in% names(carrier_len)
  rn = ins_sites$read_name[keep]
  at_anchor = if (is.null(carrier_anchors)) {
    abs(ins_sites$ref_anchor[keep] - anchor) <= tol_pos
  } else {
    ins_sites$ref_anchor[keep] == carrier_anchors[rn]
  }
  keep[keep] = ins_sites$ins_length[keep] == carrier_len[rn] & at_anchor
  ins_sites[keep, , drop = FALSE]
}
