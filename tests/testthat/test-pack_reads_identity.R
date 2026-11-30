# pack_reads() keeps per-lane state in preallocated vectors and picks the
# first fitting lane with one vectorised comparison. Its lanes must be exactly
# those of the original list-based implementation, copied here verbatim as the
# reference (ggmethylation 0.6.0).
ref_pack_reads = function(reads, gap = 10, clip_side = NULL, clip_gap = 100L) {
  n = nrow(reads)
  if (n == 0L) {
    return(integer(0L))
  }

  lanes = list()
  result = integer(n)

  for (i in seq_len(n)) {
    placed = FALSE
    for (j in seq_along(lanes)) {
      # Determine the effective gap for this pair of reads
      if (!is.null(clip_side)) {
        prev_clip = lanes[[j]]$clip
        curr_clip = clip_side[i]
        if ((!is.na(prev_clip) && prev_clip %in% c("right", "both")) ||
            (!is.na(curr_clip) && curr_clip %in% c("left", "both"))) {
          effective_gap = clip_gap
        } else {
          effective_gap = gap
        }
      } else {
        effective_gap = gap
      }

      if (reads$start[i] > lanes[[j]]$end + effective_gap) {
        result[i] = j
        lanes[[j]] = list(
          end  = reads$end[i],
          clip = if (!is.null(clip_side)) clip_side[i] else NA
        )
        placed = TRUE
        break
      }
    }
    if (!placed) {
      lanes = c(lanes, list(list(
        end  = reads$end[i],
        clip = if (!is.null(clip_side)) clip_side[i] else NA
      )))
      result[i] = length(lanes)
    }
  }

  result
}

random_reads = function(n, region = c(1000, 50000), max_len = 8000, integer = TRUE,
                        sorted = TRUE) {
  start = stats::runif(n, region[1L] - max_len / 2, region[2L])
  len   = stats::rexp(n, 1 / (max_len / 3)) + 1
  end   = start + len
  if (integer) {
    start = as.integer(round(start))
    end   = as.integer(round(end))
  }
  reads = data.frame(read_name = paste0("r", seq_len(n)), start = start, end = end,
                     stringsAsFactors = FALSE)
  if (sorted) reads = reads[order(reads$start), , drop = FALSE]
  rownames(reads) = NULL
  reads
}

random_sides = function(n, p_na = 0.6) {
  s = sample(c("left", "right", "both"), n, replace = TRUE)
  s[stats::runif(n) < p_na] = NA_character_
  s
}

test_that("pack_reads() gives the same lanes as the reference implementation", {
  set.seed(42)
  for (k in 1:40) {
    n = sample(c(1L, 2L, 5L, 50L, 300L), 1L)
    integer = k %% 2L == 0L
    sorted = k %% 3L != 0L          # unsorted input, as sort_by = "mean_mod_prob" gives
    reads = random_reads(n, integer = integer, sorted = sorted)
    gap = sample(c(0, 10, 18, 2.5, 150), 1L)
    clip_gap = sample(c(100L, 0L, 45, 300L), 1L)
    sides = random_sides(n)

    expect_identical(pack_reads(reads), ref_pack_reads(reads))
    expect_identical(pack_reads(reads, gap = gap), ref_pack_reads(reads, gap = gap))
    expect_identical(
      pack_reads(reads, gap = gap, clip_side = sides, clip_gap = clip_gap),
      ref_pack_reads(reads, gap = gap, clip_side = sides, clip_gap = clip_gap)
    )
    all_na = rep(NA_character_, n)
    expect_identical(pack_reads(reads, clip_side = all_na),
                     ref_pack_reads(reads, clip_side = all_na))
    all_both = rep("both", n)
    expect_identical(pack_reads(reads, clip_side = all_both, clip_gap = clip_gap),
                     ref_pack_reads(reads, clip_side = all_both, clip_gap = clip_gap))
  }
})

test_that("pack_reads() matches the reference for the plot call patterns", {
  set.seed(7)
  # plot_methylation(): sorted by start, SA sides, per group.
  reads = random_reads(400)
  reads$sa_side = random_sides(400, p_na = 0.8)
  expect_identical(pack_reads(reads, clip_side = reads$sa_side),
                   ref_pack_reads(reads, clip_side = reads$sa_side))
  # Gene panel: double coordinates, a large integer gap, no clip_side.
  tx = random_reads(60, max_len = 20000)
  tx = data.frame(start = tx$start, end = tx$end)
  gap_bp = max(50L, as.integer((50000 - 1000) * 0.02))
  expect_identical(pack_reads(tx, gap = gap_bp), ref_pack_reads(tx, gap = gap_bp))
  # Insertion locus: stitched double coordinates, default gap.
  loc = random_reads(80, region = c(-500, 600), max_len = 900, integer = FALSE)
  expect_identical(pack_reads(loc), ref_pack_reads(loc))
  # Mutually overlapping reads: one lane each.
  ov = data.frame(read_name = paste0("r", 1:200), start = 1:200, end = 10000L + 1:200)
  expect_identical(pack_reads(ov), seq_len(200L))
  expect_identical(pack_reads(ov), ref_pack_reads(ov))
})

test_that("pack_reads() handles the fixture's reads like the reference", {
  md = suppressWarnings(
    read_methylation(fixture_bam(), "chr1:1000-7000", group_tag = "HP")
  )
  reads = .with_sa_sides(md$reads)
  reads = reads[order(reads$start), , drop = FALSE]
  expect_identical(pack_reads(reads, clip_side = reads$sa_side),
                   ref_pack_reads(reads, clip_side = reads$sa_side))
})
