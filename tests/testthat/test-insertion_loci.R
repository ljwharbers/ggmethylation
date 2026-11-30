# Tests for insertion_loci.R

# Helper: build a minimal methylation_data-like list for unit testing
make_test_md = function(reads_df, cigar_features_df, ins_sites_df = NULL,
                         region = GenomicRanges::GRanges(
                           "chr1", IRanges::IRanges(1L, 1000L))) {
  if (is.null(ins_sites_df)) {
    ins_sites_df = data.frame(
      read_name  = character(0L),
      ref_anchor = integer(0L),
      query_pos  = integer(0L),
      ins_offset = integer(0L),
      ins_length = integer(0L),
      mod_prob   = numeric(0L),
      mod_code   = character(0L),
      stringsAsFactors = FALSE
    )
  }
  structure(
    list(
      reads           = reads_df,
      sites           = data.frame(position = integer(0), mod_prob = numeric(0),
                                   read_name = character(0), mod_code = character(0),
                                   stringsAsFactors = FALSE),
      insertion_sites = ins_sites_df,
      region          = region,
      mod_code        = "m",
      group_tag       = NULL,
      snv_position    = NULL,
      sequences       = setNames(character(0), character(0)),
      cigars          = setNames(character(0), character(0)),
      cigar_features  = cigar_features_df
    ),
    class = "methylation_data"
  )
}

make_reads = function(names, starts, ends) {
  data.frame(
    read_name        = names,
    start            = as.integer(starts),
    end              = as.integer(ends),
    bam_pos          = as.integer(starts),
    strand           = rep("+", length(names)),
    is_supplementary = rep(FALSE, length(names)),
    sa_chrom         = rep(NA_character_, length(names)),
    sa_pos           = rep(NA_integer_, length(names)),
    clip_side        = rep(NA_character_, length(names)),
    stringsAsFactors = FALSE
  )
}

make_cf = function(read_names, ref_starts, lengths) {
  data.frame(
    type        = "I",
    ref_start   = as.integer(ref_starts),
    ref_end     = NA_integer_,
    query_start = 1L,
    query_end   = as.integer(lengths),
    length      = as.integer(lengths),
    read_name   = read_names,
    stringsAsFactors = FALSE
  )
}

# --- insertion_sites accessor ---

test_that("insertion_sites() returns data$insertion_sites", {
  ins = data.frame(read_name = "r1", ref_anchor = 100L, query_pos = 5L,
                    ins_offset = 1L, ins_length = 10L, mod_prob = 0.8,
                    mod_code = "m", stringsAsFactors = FALSE)
  md = make_test_md(
    reads_df        = make_reads("r1", 1L, 200L),
    cigar_features_df = make_cf("r1", 100L, 10L),
    ins_sites_df    = ins
  )
  result = ggmethylation::insertion_sites(md)
  expect_equal(nrow(result), 1L)
  expect_equal(result$ref_anchor, 100L)
})

test_that("insertion_sites() errors on non-methylation_data input", {
  expect_error(ggmethylation::insertion_sites(list()), "methylation_data")
})

# --- list_insertion_loci ---

test_that("list_insertion_loci() returns empty df when no insertions", {
  md = make_test_md(
    reads_df          = make_reads(character(0), integer(0), integer(0)),
    cigar_features_df = data.frame(
      type = character(0), ref_start = integer(0), ref_end = integer(0),
      query_start = integer(0), query_end = integer(0), length = integer(0),
      read_name = character(0), stringsAsFactors = FALSE
    )
  )
  out = ggmethylation::list_insertion_loci(md)
  expect_equal(nrow(out), 0L)
  expect_true("locus_id" %in% names(out))
})

test_that("list_insertion_loci() clusters reads with close positions and similar lengths", {
  # Two reads with insertions at pos 100 and 105 (within tol_pos=10) of length 50
  # One read with insertion at pos 500, length 50 (separate locus)
  reads = make_reads(c("r1", "r2", "r3"), c(1, 1, 400), c(300, 300, 700))
  cf    = make_cf(c("r1", "r2", "r3"), c(100L, 105L, 500L), c(50L, 50L, 50L))
  md    = make_test_md(reads, cf)

  out = ggmethylation::list_insertion_loci(md, tol_pos = 10L, tol_len = 0.20,
                                              min_reads = 2L)
  # Only the first cluster (r1+r2) meets min_reads=2; r3 is singleton
  expect_equal(nrow(out), 1L)
  expect_equal(out$n_carriers, 2L)
})

test_that("list_insertion_loci() separates clusters by length tolerance", {
  # Three reads at ref_start 100, but lengths 50, 50, 200 (200 > 20% off median 50)
  reads = make_reads(c("r1", "r2", "r3"), c(1, 1, 1), c(500, 500, 500))
  cf    = make_cf(c("r1", "r2", "r3"), c(100L, 100L, 100L), c(50L, 50L, 200L))
  md    = make_test_md(reads, cf)

  out = ggmethylation::list_insertion_loci(md, tol_pos = 10L, tol_len = 0.20,
                                              min_reads = 2L)
  # r1+r2 form one locus; r3 is singleton -> only 1 locus passes min_reads=2
  expect_equal(nrow(out), 1L)
  expect_equal(out$median_length, 50L)
})

test_that("list_insertion_loci() locus_id is deterministic", {
  reads = make_reads(c("r1", "r2"), c(1, 1), c(300, 300))
  cf    = make_cf(c("r1", "r2"), c(100L, 104L), c(60L, 60L))
  md    = make_test_md(reads, cf)

  out1 = ggmethylation::list_insertion_loci(md)
  out2 = ggmethylation::list_insertion_loci(md)
  expect_equal(out1$locus_id, out2$locus_id)
  expect_match(out1$locus_id, "^INS_chr1_\\d+_\\d+bp$")
})

test_that("list_insertion_loci() counts non-carriers correctly", {
  # r1 and r2 carry the insertion; r3 spans the locus but does not
  reads = make_reads(c("r1", "r2", "r3"), c(1, 1, 1), c(300, 300, 300))
  cf = rbind(
    make_cf(c("r1", "r2"), c(100L, 102L), c(50L, 50L))
  )
  md = make_test_md(reads, cf)

  out = ggmethylation::list_insertion_loci(md, min_reads = 2L)
  expect_equal(out$n_carriers, 2L)
  expect_equal(out$n_noncarriers, 1L)
})

test_that("list_insertion_loci() populates mean_ins_mod_prob from insertion_sites", {
  reads = make_reads(c("r1", "r2"), c(1, 1), c(300, 300))
  cf    = make_cf(c("r1", "r2"), c(100L, 103L), c(50L, 50L))
  ins_sites = data.frame(
    read_name  = c("r1", "r2"),
    ref_anchor = c(100L, 103L),
    query_pos  = c(5L, 5L),
    ins_offset = c(1L, 1L),
    ins_length = c(50L, 50L),
    mod_prob   = c(0.8, 0.4),
    mod_code   = c("m", "m"),
    stringsAsFactors = FALSE
  )
  md  = make_test_md(reads, cf, ins_sites_df = ins_sites)
  out = ggmethylation::list_insertion_loci(md, min_reads = 2L)

  expect_equal(out$mean_ins_mod_prob, mean(c(0.8, 0.4)))
})

test_that("an off-length insertion does not split a locus (I1)", {
  # Anchors 1000-1003 with lengths 300/5/300/300: the 5 bp insertion is noise
  # between three 300 bp carriers, which must form one locus.
  reads = make_reads(paste0("r", 1:4), 1L, 2000L)
  cf    = make_cf(paste0("r", 1:4), 1000:1003, c(300L, 5L, 300L, 300L))
  md    = make_test_md(reads, cf)

  out = ggmethylation::list_insertion_loci(md, tol_pos = 10L, tol_len = 0.20,
                                           min_reads = 2L)
  expect_equal(nrow(out), 1L)
  expect_equal(out$n_carriers, 3L)
  expect_equal(out$carriers[[1L]], c(r1 = 300L, r3 = 300L, r4 = 300L))
  expect_equal(out$anchor_pos, 1002L)
  expect_equal(out$median_length, 300L)
  # r2 carries a different insertion at the same place: neither carrier nor
  # non-carrier of the 300 bp locus.
  expect_equal(out$noncarriers[[1L]], character(0L))
  expect_equal(out$n_noncarriers, 0L)
})

test_that("two same-length loci joined by short insertions stay apart (I1)", {
  # 300 bp carriers at 1000 and 1040; 2 bp insertions every 8 bp chain the
  # positions together, but the 300 bp insertions are > tol_pos apart.
  reads = make_reads(paste0("r", 1:9), 1L, 2000L)
  cf    = make_cf(paste0("r", 1:9),
                  c(1000L, 1001L, 1008L, 1016L, 1024L, 1032L, 1039L, 1040L, 1041L),
                  c(300L, 300L, 2L, 2L, 2L, 2L, 300L, 300L, 300L))
  md    = make_test_md(reads, cf)

  # Position-only clustering chains everything into one cluster; splitting by
  # length and then by position again keeps the two 300 bp loci (and the 2 bp
  # one) apart.
  out = ggmethylation::list_insertion_loci(md, min_reads = 2L)
  expect_equal(out$anchor_pos, c(1000L, 1020L, 1040L))
  expect_equal(out$median_length, c(300L, 2L, 300L))
  expect_equal(out$n_carriers, c(2L, 4L, 3L))
})

test_that("min_length drops short insertions (I1)", {
  reads = make_reads(paste0("r", 1:4), 1L, 2000L)
  cf    = make_cf(paste0("r", 1:4), c(500L, 501L, 1000L, 1001L),
                  c(3L, 3L, 300L, 300L))
  md    = make_test_md(reads, cf)

  # Default keeps every insertion (previous behaviour).
  expect_equal(ggmethylation::list_insertion_loci(md)$anchor_pos, c(500L, 1000L))
  out = ggmethylation::list_insertion_loci(md, min_length = 10L)
  expect_equal(out$anchor_pos, 1000L)
  # The 3 bp insertions at 500 are ignored, so r1/r2 count as non-carriers of
  # the 300 bp locus at 1000 (they span it).
  expect_equal(out$noncarriers[[1L]], c("r1", "r2"))
})

test_that("non-carriers must span the locus on both sides (I2)", {
  # anchor 1002, tol_pos 10: a non-carrier has to cover 992-1012.
  reads = make_reads(c("r1", "r2", "r3", "r4", "r5"),
                     c(1L, 1L, 1L, 1005L, 992L),
                     c(2000L, 2000L, 997L, 2000L, 1012L))
  cf    = make_cf(c("r1", "r2"), c(1002L, 1002L), c(300L, 300L))
  md    = make_test_md(reads, cf)

  out = ggmethylation::list_insertion_loci(md, tol_pos = 10L, min_reads = 2L)
  expect_equal(out$anchor_pos, 1002L)
  # r3 ends at 997 and r4 starts at 1005 (both would look like clipped reads
  # at the breakpoint); r5 covers exactly 992-1012.
  expect_equal(out$noncarriers[[1L]], "r5")
  expect_equal(out$n_noncarriers, 1L)
})

# --- plot_insertion_locus smoke tests ---

test_that("plot_insertion_locus() returns a ggplot object (show_smoothed = FALSE)", {
  reads = make_reads(c("r1", "r2", "r3"), c(1L, 1L, 1L), c(300L, 300L, 300L))
  cf    = make_cf(c("r1", "r2"), c(100L, 103L), c(50L, 50L))
  md    = make_test_md(reads, cf)

  loci = ggmethylation::list_insertion_loci(md, min_reads = 2L)
  expect_equal(nrow(loci), 1L)

  p = ggmethylation::plot_insertion_locus(md, loci[1L, ], flank = 90L, show_smoothed = FALSE)
  expect_true(inherits(p, c("gg", "patchwork")))
})

test_that("plot_insertion_locus() returns patchwork when show_smoothed = TRUE", {
  ins_sites = data.frame(
    read_name  = c("r1", "r2"),
    ref_anchor = c(100L, 103L),
    query_pos  = c(55L, 55L),
    ins_offset = c(1L, 1L),
    ins_length = c(50L, 50L),
    mod_prob   = c(0.8, 0.6),
    mod_code   = c("m", "m"),
    stringsAsFactors = FALSE
  )
  reads = make_reads(c("r1", "r2", "r3"), c(1L, 1L, 1L), c(300L, 300L, 300L))
  cf    = make_cf(c("r1", "r2"), c(100L, 103L), c(50L, 50L))
  md    = make_test_md(reads, cf, ins_sites_df = ins_sites)

  loci = ggmethylation::list_insertion_loci(md, min_reads = 2L)
  p = ggmethylation::plot_insertion_locus(md, loci[1L, ], flank = 90L, show_smoothed = TRUE)
  expect_true(inherits(p, c("gg", "patchwork")))
})

test_that("plot_insertion_locus() requires one row of list_insertion_loci()", {
  reads = make_reads(c("r1", "r2"), c(1L, 1L), c(300L, 300L))
  cf    = make_cf(c("r1", "r2"), c(100L, 103L), c(50L, 50L))
  md    = make_test_md(reads, cf)
  loci  = ggmethylation::list_insertion_loci(md, min_reads = 2L)

  expect_error(ggmethylation::plot_insertion_locus(md, "INS_chr1_99999_100bp"),
               "list_insertion_loci")
  expect_error(ggmethylation::plot_insertion_locus(md, loci[0L, ]),
               "list_insertion_loci")
})

test_that("list_insertion_loci() returns each locus' reads and tolerances", {
  reads = make_reads(c("r1", "r2", "r3", "r4"), 1L, 300L)
  cf    = make_cf(c("r1", "r2"), c(100L, 103L), c(50L, 52L))
  md    = make_test_md(reads, cf)

  loci = ggmethylation::list_insertion_loci(md, tol_pos = 12L, tol_len = 0.1,
                                             min_reads = 2L)
  expect_equal(loci$carriers[[1L]], c(r1 = 50L, r2 = 52L))
  expect_equal(loci$noncarriers[[1L]], c("r3", "r4"))
  expect_equal(loci$n_noncarriers, 2L)
  expect_equal(loci$tol_pos, 12L)
  expect_equal(loci$tol_len, 0.1)

  empty = ggmethylation::list_insertion_loci(make_test_md(reads, cf[0L, ]))
  expect_true(all(c("carriers", "noncarriers", "tol_pos", "tol_len") %in% names(empty)))
})

test_that("plot_insertion_locus() respects include_noncarriers = FALSE", {
  reads = make_reads(c("r1", "r2", "r3"), c(1L, 1L, 1L), c(300L, 300L, 300L))
  cf    = make_cf(c("r1", "r2"), c(100L, 103L), c(50L, 50L))
  md    = make_test_md(reads, cf)

  loci = ggmethylation::list_insertion_loci(md, min_reads = 2L)
  p = ggmethylation::plot_insertion_locus(md, loci[1L, ], flank = 90L,
                                            show_smoothed = FALSE,
                                            include_noncarriers = FALSE)
  expect_true(inherits(p, c("gg", "patchwork")))
})

test_that("plot_insertion_locus() uses the shared package colour palette", {
  # Defaults should match plot_methylation()'s shared grey -> red gradient.
  fun_args = formals(ggmethylation::plot_insertion_locus)
  expect_equal(eval(fun_args$colour_low), "#BDBDBD")
  expect_equal(eval(fun_args$colour_high), "#C62828")

  # Enough per-read sites (>= 4 per group/region) are needed for the smoothed
  # panel to actually build a patchwork (rather than falling back to the read
  # panel alone) -- see smooth_piece()'s `length(x_vals) < 4L` guard.
  ins_sites = data.frame(
    read_name  = c("r1", "r2"),
    ref_anchor = c(100L, 103L),
    query_pos  = c(55L, 55L),
    ins_offset = c(1L, 1L),
    ins_length = c(50L, 50L),
    mod_prob   = c(0.8, 0.6),
    mod_code   = c("m", "m"),
    stringsAsFactors = FALSE
  )
  sites = data.frame(
    read_name = rep(c("r1", "r2"), each = 4L),
    position  = c(60L, 65L, 70L, 75L, 62L, 67L, 72L, 77L),
    mod_prob  = c(0.1, 0.3, 0.5, 0.7, 0.2, 0.4, 0.6, 0.8),
    mod_code  = "m",
    stringsAsFactors = FALSE
  )
  reads = make_reads(c("r1", "r2", "r3"), c(1L, 1L, 1L), c(300L, 300L, 300L))
  cf    = make_cf(c("r1", "r2"), c(100L, 103L), c(50L, 50L))
  md    = make_test_md(reads, cf, ins_sites_df = ins_sites)
  md$sites = sites

  loci = ggmethylation::list_insertion_loci(md, min_reads = 2L)
  p = ggmethylation::plot_insertion_locus(md, loci[1L, ], flank = 90L, show_smoothed = TRUE)
  expect_true(inherits(p, "patchwork"))

  # Read-panel carrier fill should be the Okabe-Ito blue, non-carrier neutral grey.
  poly_layer_data = ggplot2::layer_data(p[[1]], 1L)
  expect_true("#0072B2" %in% poly_layer_data$fill)
  expect_true("#999999" %in% poly_layer_data$fill)

  # Smooth-panel line colours should match the same palette.
  smooth_layer_data = ggplot2::layer_data(p[[2]], 1L)
  expect_true(all(smooth_layer_data$colour %in% c("#0072B2", "#999999")))
})

test_that("a read clipped to the region edge can still be a non-carrier", {
  # Locus at 1002 with tol_pos 10 needs a read reaching 1012. The region ends
  # at 1005, so `end` is clipped there; bam_end holds the real end.
  reads = make_reads(c("c1", "c2", "n1", "n2"), rep(900L, 4), rep(1005L, 4))
  reads$bam_end = c(1100L, 1100L, 1100L, 1005L)
  cf = make_cf(c("c1", "c2"), c(1002L, 1002L), c(300L, 300L))
  md = make_test_md(reads_df = reads, cigar_features_df = cf)
  loci = list_insertion_loci(md, min_reads = 2L)
  expect_equal(nrow(loci), 1L)
  expect_equal(loci$noncarriers[[1L]], "n1")
})

test_that("a chained locus selects by its carriers, not by the median anchor (B1)", {
  # 300 bp carriers at 100, 109, 118, 127 chain into one locus (tol_pos 10)
  # with median anchor 113. o1 has a 50 bp insertion at 100 (another allele),
  # n1 spans the whole locus, n2 starts at 95 and n3 ends at 130.
  rn    = c("c1", "c2", "c3", "c4", "o1", "n1", "n2", "n3")
  reads = make_reads(rn, c(1L, 1L, 1L, 1L, 1L, 1L, 95L, 1L),
                     c(400L, 400L, 400L, 400L, 400L, 400L, 400L, 130L))
  cf    = make_cf(c("c1", "c2", "c3", "c4", "o1"),
                  c(100L, 109L, 118L, 127L, 100L), c(300L, 300L, 300L, 300L, 50L))
  ins_sites = data.frame(
    read_name  = c("c1", "c2", "c3", "c4", "o1"),
    ref_anchor = c(100L, 109L, 118L, 127L, 100L),
    query_pos  = 101L,
    ins_offset = 1L,
    ins_length = c(300L, 300L, 300L, 300L, 50L),
    mod_prob   = c(0.1, 0.3, 0.5, 0.9, 0),
    mod_code   = "m",
    stringsAsFactors = FALSE
  )
  md  = make_test_md(reads, cf, ins_sites_df = ins_sites)
  out = list_insertion_loci(md, tol_pos = 10L, min_reads = 2L)

  expect_equal(nrow(out), 1L)
  expect_equal(out$n_carriers, 4L)
  expect_equal(out$anchor_pos, 113L)
  expect_equal(out$anchor_min, 100L)
  expect_equal(out$anchor_max, 127L)
  expect_equal(out$carrier_anchors[[1L]],
               c(c1 = 100L, c2 = 109L, c3 = 118L, c4 = 127L))
  # All four carriers' calls (not only those within 10 bp of 113).
  expect_equal(out$mean_ins_mod_prob, mean(c(0.1, 0.3, 0.5, 0.9)))
  # o1's insertion lies inside the locus span (90..137): not a non-carrier.
  # n2 and n3 do not reach 10 bp past the outermost carrier anchors.
  expect_equal(out$noncarriers[[1L]], "n1")
  expect_equal(out$n_noncarriers, 1L)
})

test_that("a carrier's calls come from its own insertion only (B1)", {
  # c1 has two 300 bp insertions within tol_pos (at 100 and 104); its recorded
  # insertion is the first one, so the calls of the second are not used.
  reads = make_reads(c("c1", "c2"), 1L, 400L)
  cf    = make_cf(c("c1", "c1", "c2"), c(100L, 104L, 102L), c(300L, 300L, 300L))
  ins_sites = data.frame(
    read_name = c("c1", "c1", "c2"), ref_anchor = c(100L, 104L, 102L),
    query_pos = 1L, ins_offset = 1L, ins_length = 300L,
    mod_prob = c(0.2, 1, 0.4), mod_code = "m", stringsAsFactors = FALSE
  )
  out = list_insertion_loci(make_test_md(reads, cf, ins_sites_df = ins_sites),
                            min_reads = 2L)
  expect_equal(out$carrier_anchors[[1L]], c(c1 = 100L, c2 = 102L))
  expect_equal(out$mean_ins_mod_prob, mean(c(0.2, 0.4)))
})

test_that(".split_by_length() gives the same groups as the quadratic version (B4)", {
  # The implementation before 0.7.0, which recomputed the median every step.
  old_split = function(len, idx, tol) {
    idx = idx[order(len[idx])]
    groups = list()
    current = idx[1L]
    for (i in idx[-1L]) {
      med = stats::median(len[current])
      if (abs(len[i] - med) / med > tol) {
        groups = c(groups, list(current))
        current = i
      } else {
        current = c(current, i)
      }
    }
    c(groups, list(current))
  }
  set.seed(42)
  for (rep in 1:200) {
    n   = sample(1:60, 1L)
    len = sample(c(1:5, 20:30, 100:130, 300L), n, replace = TRUE)
    idx = sample(seq_len(n), sample(seq_len(n), 1L))
    tol = sample(c(0, 0.05, 0.2, 0.5, 2), 1L)
    expect_identical(.split_by_length(len, idx, tol), old_split(len, idx, tol))
  }
  # Non-integer lengths (even group sizes average two middle values).
  len = c(10, 10.5, 11, 12.5, 13, 20, 21.5)
  expect_identical(.split_by_length(len, 7:1, 0.1), old_split(len, 7:1, 0.1))
  expect_identical(.split_by_length(5L, 1L, 0.2), list(1L))
})

test_that("non-carriers are found when $reads has no bam_pos (B2)", {
  # Hand-built objects may lack bam_pos/bam_end; `start`/`end` are used then.
  reads = make_reads(c("c1", "c2", "n1"), 1L, 300L)
  reads$bam_pos = NULL
  cf = make_cf(c("c1", "c2"), c(100L, 102L), c(50L, 50L))
  loci = list_insertion_loci(make_test_md(reads, cf), min_reads = 2L)
  expect_equal(loci$noncarriers[[1L]], "n1")
  expect_equal(loci$n_noncarriers, 1L)
})
