# A consensus deletion is judged against the reads that span the whole
# deletion, not every read of the group in the window or every read that
# merely overlaps it.

test_that("carriers are compared with reads spanning the whole deletion", {
  # Deletion 2000-2100 carried by 3 reads. One more read spans it without the
  # deletion; four reads only reach into it or lie elsewhere in the window.
  reads = data.frame(
    read_name = paste0("r", 1:8),
    start = c(1000L, 1000L, 1000L, 1000L, 1000L, 2050L, 3000L, 3000L),
    end   = c(3000L, 3000L, 3000L, 3000L, 2050L, 3000L, 4000L, 4000L),
    group = "1",
    stringsAsFactors = FALSE
  )
  dels = data.frame(
    type = "D", ref_start = 2000L, ref_end = 2100L,
    read_name = c("r1", "r2", "r3"), stringsAsFactors = FALSE
  )
  # 3 carriers of 4 spanning reads = 0.75: a consensus deletion. Of all 8 reads
  # (3/8) or of the 6 overlapping reads (3/6) it would not be.
  out = .consensus_deletion_ranges(dels, reads, "group")
  expect_equal(nrow(out), 1L)
  expect_equal(out$del_start, 2000L)
  expect_equal(out$del_end, 2100L)

  # A second spanning read without the deletion: 3 of 5 = 0.6, below 0.75.
  reads$end[5L] = 3000L
  expect_equal(nrow(.consensus_deletion_ranges(dels, reads, "group")), 0L)
})

test_that("the fixture's shared deletion breaks the group 1 smooth line", {
  md = suppressWarnings(
    read_methylation(fixture_bam(), "chr1:1000-7000", group_tag = "HP")
  )
  out = .consensus_deletion_ranges(
    .large_deletions(md$cigar_features, 50L), md$reads, "group"
  )
  expect_equal(out$del_start, 3900L)
  expect_equal(out$del_end, 4049L)
  expect_equal(out$group, "1")
})

# A deletion crossing the region edge: `start`/`end` are clipped to the
# region, so no clipped span reaches past the edge. Coverage must use the full
# alignment (`bam_pos`/`bam_end`), or the lone carrier is the whole
# denominator and the line breaks from the deletion start to the region edge.
edge_deletion_data = function() {
  n = 10L
  reads = data.frame(
    read_name = paste0("r", seq_len(n)),
    start = 1000L, end = 2000L,          # clipped to the region 1000-2000
    bam_pos = 500L, bam_end = 3000L,     # full alignment
    strand = "+", clip_side = NA_character_, sa_chrom = NA_character_,
    stringsAsFactors = FALSE
  )
  positions = seq(1010L, 1990L, by = 20L)
  sites = data.frame(
    read_name = rep(reads$read_name, each = length(positions)),
    position = rep(positions, n),
    mod_prob = 0.6, mod_code = "m", stringsAsFactors = FALSE
  )
  # Read r1 has no sites inside its deletion.
  sites = sites[!(sites$read_name == "r1" & sites$position >= 1900L), ]
  rownames(sites) = NULL
  cf = data.frame(
    read_name = "r1", type = "D", ref_start = 1900L, ref_end = 2100L,
    query_start = NA_integer_, query_end = NA_integer_, length = 201L,
    stringsAsFactors = FALSE
  )
  make_test_data(reads, sites, cigar_features = cf)
}

test_that("a deletion crossing the region edge is judged on the full alignment", {
  md = edge_deletion_data()
  reads = md$reads
  reads$group = "all"
  # 1 carrier of 10 spanning reads: not a consensus deletion.
  out = .consensus_deletion_ranges(md$cigar_features, reads, "group")
  expect_equal(nrow(out), 0L)

  # Without bam_pos/bam_end the clipped span is all there is (as before): no
  # read spans 1900-2100, so the carrier alone decides.
  out_clipped = .consensus_deletion_ranges(
    md$cigar_features, reads[, c("read_name", "start", "end", "group")], "group"
  )
  expect_equal(nrow(out_clipped), 1L)

  # Most reads carrying it: still a consensus deletion with the full spans.
  cf9 = md$cigar_features[rep(1L, 9L), ]
  cf9$read_name = paste0("r", 1:9)
  out9 = .consensus_deletion_ranges(cf9, reads, "group")
  expect_equal(out9$del_start, 1900L)
  expect_equal(out9$del_end, 2100L)
})

test_that("plot_methylation() does not break the line at a lone edge deletion", {
  md = edge_deletion_data()
  p = plot_methylation(md, show_supplementary = FALSE)
  sm = p[[2]]$data
  expect_false(anyNA(sm$mean_prob))
  expect_false(any(sm$position %in% c(1899.5, 2100.5)))
})

test_that("the delta line ignores a lone carrier of an edge deletion", {
  md = edge_deletion_data()
  md$reads$group = rep(c("1", "2"), each = 5L)
  md$sites$group = md$reads$group[match(md$sites$read_name, md$reads$read_name)]
  md$sites$mod_prob[md$sites$group == "2"] = 0.9
  md$group_tag = "HP"

  delta = .compute_group_delta(md$sites, "group")
  broken = .break_delta_on_deletions(delta, md$cigar_features, md$reads, 50L)
  expect_false(anyNA(broken$delta[broken$position >= 1900]))
  expect_equal(nrow(broken), nrow(delta))

  p = plot_methylation(md, show_supplementary = FALSE, show_delta = TRUE)
  # One stretch of delta (no deletion break) and unbroken smooth lines.
  expect_equal(unique(p[[3]]$data$piece), 0L)
  expect_false(anyNA(p[[2]]$data$mean_prob))
})
