#' Pack reads into horizontal lanes for compact visualization
#'
#' Assigns reads to horizontal lanes (rows) using greedy interval scheduling,
#' similar to how a genome browser packs aligned reads. Each lane contains
#' non-overlapping reads separated by at least `gap` base pairs.
#'
#' @param reads A data.frame with columns `read_name`, `start`, and `end`.
#'   Rows should already be sorted in the desired display order.
#' @param gap Minimum gap in base pairs between reads on the same lane
#'   (default 10).
#' @param clip_side Character vector (same length as `nrow(reads)`) naming
#'   the end(s) of each read that carry a supplementary-alignment marker:
#'   `"left"`, `"right"`, `"both"`, or `NA`. When non-NULL, a read whose left
#'   marker faces the previous read's end, or that follows a read with a right
#'   marker, gets the wider `clip_gap` so the markers do not overlap.
#'   [plot_methylation()] passes `$reads$sa_side`, not `$reads$clip_side`,
#'   which is `"both"` for most trimmed long reads and would widen every gap.
#'   Default `NULL` (no marker-aware packing).
#' @param clip_gap Minimum gap in base pairs next to a marker (default 100).
#'
#' @return An integer vector of lane assignments (same length as
#'   `nrow(reads)`), where lane 1 is the top.
#'
#' @keywords internal
pack_reads = function(reads, gap = 10, clip_side = NULL, clip_gap = 100L) {
  n = nrow(reads)
  if (n == 0L) {
    return(integer(0L))
  }

  start = reads$start
  end   = reads$end
  # Per read: does it carry a marker on its left (facing the lane's previous
  # read) or on its right (facing the lane's next read)?
  marker_aware = !is.null(clip_side)
  if (marker_aware) {
    sides = clip_side[seq_len(n)]
    left  = sides %in% c("left", "both")
    right = sides %in% c("right", "both")
  }

  # Per-lane state, preallocated (at most one lane per read): the end of the
  # lane's last read and whether that read has a right marker. Each read goes
  # to the first lane it fits in, found with one vectorised comparison.
  lane_end   = numeric(n)
  lane_right = logical(n)
  n_lanes    = 0L
  result     = integer(n)

  for (i in seq_len(n)) {
    j = NA_integer_
    if (n_lanes > 0L) {
      k = seq_len(n_lanes)
      effective_gap = if (!marker_aware) {
        gap
      } else if (left[i]) {
        clip_gap
      } else {
        ifelse(lane_right[k], clip_gap, gap)
      }
      j = which(start[i] > lane_end[k] + effective_gap)[1L]
    }
    if (is.na(j)) {
      n_lanes = n_lanes + 1L
      j = n_lanes
    }
    result[i] = j
    lane_end[j] = end[i]
    if (marker_aware) lane_right[j] = right[i]
  }

  result
}
