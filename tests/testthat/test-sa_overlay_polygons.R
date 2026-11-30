# .make_sa_overlay_polygons() is vectorised over all markers. Its output must
# be identical to the original per-marker loop, copied here verbatim as the
# reference (ggmethylation 0.6.0).
ref_make_sa_overlay_polygons = function(reads, arrow_w, half_height) {
  reads = .with_sa_sides(reads)
  sa_reads = if ("sa_side" %in% names(reads)) {
    reads[!is.na(reads$sa_side), , drop = FALSE]
  }
  if (is.null(sa_reads) || nrow(sa_reads) == 0L) {
    return(data.frame(
      x = numeric(0), y = numeric(0), polygon_id = character(0),
      sa_chrom = character(0), lane = numeric(0),
      vcf_validated = logical(0),
      stringsAsFactors = FALSE
    ))
  }

  poly_list = vector("list", 2L * nrow(sa_reads))
  pid_counter = 0L

  for (i in seq_len(nrow(sa_reads))) {
    r  = sa_reads[i, , drop = FALSE]
    s  = r$start
    e  = r$end
    ln = r$lane
    hh = half_height
    st = r$strand

    read_len = e - s
    aw = min(arrow_w, read_len)

    sides = if (r$sa_side == "both") c("left", "right") else r$sa_side
    if ("is_first_segment" %in% names(r) && !isTRUE(r$is_first_segment)) {
      sides = setdiff(sides, "left")
    }
    if ("is_last_segment" %in% names(r) && !isTRUE(r$is_last_segment)) {
      sides = setdiff(sides, "right")
    }

    # Arrowhead side depends on strand
    arrow_side = if (st == "+") "right" else "left"

    for (side in sides) {
      pid_counter = pid_counter + 1L
      pid = paste0("sa_", pid_counter)

      if (side == arrow_side) {
        # Triangle matching the arrowhead shape
        if (side == "right") {
          xs = c(e, e + aw, e)
          ys = c(ln - hh, ln, ln + hh)
        } else {
          xs = c(s - aw, s, s)
          ys = c(ln, ln - hh, ln + hh)
        }
      } else {
        # Small rectangle tab on the non-arrowhead side, extending outward
        if (side == "left") {
          xs = c(s - aw, s, s, s - aw)
          ys = c(ln - hh, ln - hh, ln + hh, ln + hh)
        } else {
          xs = c(e, e + aw, e + aw, e)
          ys = c(ln - hh, ln - hh, ln + hh, ln + hh)
        }
      }

      flank_flag = paste0("vcf_validated_", side)
      validated = if (flank_flag %in% names(r)) {
        isTRUE(r[[flank_flag]])
      } else {
        "vcf_validated" %in% names(r) && isTRUE(r$vcf_validated)
      }
      partner = r[[paste0("sa_chrom_", side)]]
      if (is.na(partner) && "sa_chrom" %in% names(r)) partner = r$sa_chrom
      poly_list[[pid_counter]] = data.frame(
        x             = xs,
        y             = ys,
        polygon_id    = pid,
        sa_chrom      = partner,
        lane          = ln,
        vcf_validated = validated,
        stringsAsFactors = FALSE
      )
    }
  }

  out = do.call(rbind, poly_list[seq_len(pid_counter)])
  rownames(out) = NULL
  out
}

expect_same_sa_polygons = function(reads, arrow_w = 18, half_height = 0.35) {
  expect_identical(.make_sa_overlay_polygons(reads, arrow_w, half_height),
                   ref_make_sa_overlay_polygons(reads, arrow_w, half_height))
}

sa_edge_reads = function() {
  data.frame(
    read_name = paste0("r", 1:8),
    start  = c(1000L, 1100L, 1200L, 1300L, 1400L, 1500L, 1600L, 1700L),
    end    = c(2000L, 1900L, 1210L, 1800L, 1405L, 1950L, 1700L, 1990L),
    strand = c("+", "-", "+", "-", "-", "+", "*", "+"),
    lane   = 1:8,
    sa_side = c("right", "left", "both", "both", "left", NA, "right", "left"),
    sa_chrom = c("chr7", "chr3", "chr2", "chr5", "chr9", NA, "chrX", "chr4"),
    sa_pos = 5000L,
    # r3 has a partner only on the right flank: its left marker falls back to
    # sa_chrom; r4 has different partners per flank.
    sa_chrom_left  = c(NA, "chr3", NA, "chr5", "chr9", NA, NA, "chr4"),
    sa_chrom_right = c("chr7", NA, "chr2", "chr6", NA, NA, "chrX", NA),
    stringsAsFactors = FALSE
  )
}

test_that("vectorised SA markers match the per-marker loop on edge cases", {
  reads = sa_edge_reads()
  expect_same_sa_polygons(reads)
  # A read shorter than the arrowhead (r3 is 10 bp, r5 5 bp).
  expect_same_sa_polygons(reads, arrow_w = 30)
  # Integer arrow width and lane; double coordinates and lanes.
  expect_same_sa_polygons(reads, arrow_w = 10L)
  expect_same_sa_polygons(reads, arrow_w = 10L, half_height = 1L)
  dbl = reads
  dbl$start = as.numeric(dbl$start)
  dbl$lane = dbl$lane + 0.5
  expect_same_sa_polygons(dbl)

  # Split segments: left markers only on first, right only on last segments.
  seg = reads[c(1, 1, 3, 3, 4, 4, 8), ]
  seg$is_first_segment = c(TRUE, FALSE, TRUE, FALSE, TRUE, FALSE, TRUE)
  seg$is_last_segment  = c(FALSE, TRUE, FALSE, TRUE, FALSE, TRUE, NA)
  rownames(seg) = NULL
  expect_same_sa_polygons(seg)

  # The three vcf_validated layouts: none, overall only, per flank (+ overall).
  v = reads
  v$vcf_validated = c(TRUE, FALSE, TRUE, NA, TRUE, FALSE, FALSE, TRUE)
  expect_same_sa_polygons(v)
  v$vcf_validated_left  = c(FALSE, TRUE, TRUE, FALSE, NA, FALSE, FALSE, TRUE)
  v$vcf_validated_right = c(TRUE, FALSE, FALSE, TRUE, FALSE, FALSE, TRUE, FALSE)
  expect_same_sa_polygons(v)
  v$vcf_validated = NULL
  v$vcf_validated_right = NULL
  expect_same_sa_polygons(v)

  # An object without sa_side: back-filled from clip_side.
  old = reads[, c("read_name", "start", "end", "strand", "lane", "sa_chrom")]
  old$clip_side = c("right", "both", NA, "left", "both", NA, "right", "left")
  expect_same_sa_polygons(old)

  # Nothing to mark.
  none = reads
  none$sa_side = NA_character_
  expect_same_sa_polygons(none)
  expect_same_sa_polygons(reads[, c("read_name", "start", "end", "strand", "lane")])
})

test_that("vectorised SA markers match the per-marker loop on the fixture", {
  for (args in list(list(), list(group_tag = "HP"))) {
    md = suppressWarnings(do.call(read_methylation,
                                  c(list(fixture_bam(), "chr1:1000-7000"), args)))
    reads = .prepare_reads(md, md$sites)$data$reads
    expect_same_sa_polygons(reads)
    split = .split_reads_on_deletions(reads, .large_deletions(md$cigar_features, 1L))
    s = split$start
    split$is_first_segment = s == stats::ave(s, split$read_name, FUN = min)
    split$is_last_segment  = s == stats::ave(s, split$read_name, FUN = max)
    expect_same_sa_polygons(split, arrow_w = 27)
  }
})

test_that("random read sets give the same SA markers", {
  set.seed(11)
  n = 300L
  start = sample(1000:9000, n, replace = TRUE)
  reads = data.frame(
    read_name = paste0("r", seq_len(n)), start = start,
    end = start + sample(c(1:20, 100:3000), n, replace = TRUE),
    strand = sample(c("+", "-"), n, replace = TRUE), lane = seq_len(n),
    sa_side = sample(c(NA, "left", "right", "both"), n, replace = TRUE),
    stringsAsFactors = FALSE
  )
  reads$sa_chrom = ifelse(is.na(reads$sa_side), NA_character_,
                          sample(paste0("chr", 1:5), n, replace = TRUE))
  reads$sa_chrom_left = ifelse(reads$sa_side %in% c("left", "both"), reads$sa_chrom, NA)
  reads$sa_chrom_right = ifelse(reads$sa_side %in% c("right", "both"),
                                sample(paste0("chr", 6:9), n, replace = TRUE), NA)
  reads$vcf_validated_right = sample(c(TRUE, FALSE, NA), n, replace = TRUE)
  reads$vcf_validated = sample(c(TRUE, FALSE), n, replace = TRUE)
  expect_same_sa_polygons(reads, arrow_w = 25.5)
})
