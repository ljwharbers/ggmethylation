# Binned-mean profile: .bin_group(), smooth_methylation(method = "bin"), and
# plot_methylation(smooth_method = "bin") in the smooth and delta panels.

# Hand-written sites over range 1..47 with bin_width 10: bins 1-10, 11-20,
# 21-30, 31-40 and the short last bin 41-47 (centres 5.5, 15.5, 25.5, 35.5,
# 44). Group A covers bins 1, 2, 4 and 5; group B bins 3 and 5 only.
bin_sites = function() {
  data.frame(
    position = c(2, 3, 5, 4, 12, 33, 33, 45, 47, 25, 26, 41, 5),
    mod_prob = c(0.2, 0.4, 0.9, NA, 0.5, 1, 0, 0.3, 0.7, 0.1, 0.3, 1, 1),
    group = c(rep("A", 9), "B", "B", "B", NA),
    stringsAsFactors = FALSE
  )
}

se95 = function(x) 1.96 * sd(x) / sqrt(length(x))

test_that(".bin_group returns bin centres, pooled means and standard errors", {
  s = bin_sites()
  a = ggmethylation:::.bin_group(s[s$group %in% "A", ], range = c(1, 47), bin_width = 10L)
  expect_named(a, c("position", "mean_prob", "lower", "upper"))
  expect_equal(a$position, c(5.5, 15.5, 25.5, 35.5, 44))

  # Bin 1: 0.2, 0.4, 0.9 (the NA probability at 4 is ignored).
  x1 = c(0.2, 0.4, 0.9)
  expect_equal(a$mean_prob[1], 0.5)
  expect_equal(a$lower[1], 0.5 - se95(x1))
  expect_equal(a$upper[1], 0.5 + se95(x1))
  # Bin 2: one row -> mean, but no band.
  expect_equal(a$mean_prob[2], 0.5)
  expect_true(is.na(a$lower[2]) && is.na(a$upper[2]))
  # Bin 3: empty -> NA throughout, row kept.
  expect_true(all(is.na(unlist(a[3, c("mean_prob", "lower", "upper")]))))
  # Bin 4: two rows at one position (1 and 0), pooled: mean 0.5, sd 0.7071.
  expect_equal(a$mean_prob[4], 0.5)
  expect_equal(a$upper[4], min(1, 0.5 + se95(c(1, 0))))
  expect_equal(a$lower[4], max(0, 0.5 - se95(c(1, 0))))
  # Short last bin 41-47: 0.3 and 0.7.
  expect_equal(a$mean_prob[5], 0.5)
  expect_equal(a$upper[5], 0.5 + se95(c(0.3, 0.7)))
})

test_that("the bin band is clamped to [0, 1]", {
  s = data.frame(position = 1:3, mod_prob = c(0, 0, 0.3))
  b = ggmethylation:::.bin_group(s, range = c(1, 10), bin_width = 10L)
  expect_equal(b$mean_prob, 0.1)
  expect_equal(b$lower, 0)
  expect_equal(b$upper, 0.1 + se95(c(0, 0, 0.3)))
})

test_that("smooth_methylation(method = 'bin') gives every group the same bins", {
  s = bin_sites()
  out = ggmethylation:::smooth_methylation(s, method = "bin", bin_width = 10L,
                                           range = c(1, 47))
  expect_named(out, c("position", "mean_prob", "lower", "upper", "group"))
  # The NA group is never summarised.
  expect_setequal(unique(out$group), c("A", "B"))
  a = out[out$group == "A", ]
  b = out[out$group == "B", ]
  expect_equal(nrow(a), 5L)
  expect_equal(b$position, a$position)
  # Group B: bin 3 = mean(0.1, 0.3); bin 5 one row; the rest empty.
  expect_equal(b$mean_prob, c(NA, NA, 0.2, NA, 1))
  expect_equal(b$upper[3], 0.2 + se95(c(0.1, 0.3)))
  expect_true(is.na(b$lower[5]))
})

test_that("bins are anchored at the range start, shared by all groups", {
  s = data.frame(position = c(10, 11), mod_prob = c(0, 1), group = "A")
  one = ggmethylation:::smooth_methylation(s, method = "bin", bin_width = 10L,
                                           range = c(1, 30))
  expect_equal(one$position, c(5.5, 15.5, 25.5))
  expect_equal(one$mean_prob, c(0, 1, NA))
  # Shifting the range start by one shifts every bin by one.
  two = ggmethylation:::smooth_methylation(s, method = "bin", bin_width = 10L,
                                           range = c(2, 30))
  expect_equal(two$position, c(6.5, 16.5, 26))
  expect_equal(two$mean_prob, c(0.5, NA, NA))

  # Without a range, the bins start at the minimum position over all sites,
  # not per group: 2..47 over A and B together (bins 2-11, 12-21, 22-31,
  # 32-41, 42-47), so B's sites at 25/26 and 41 fall in bins 3 and 4.
  s = bin_sites()
  auto = ggmethylation:::smooth_methylation(s, method = "bin", bin_width = 10L)
  b = auto[auto$group == "B", ]
  expect_equal(b$position, c(6.5, 16.5, 26.5, 36.5, 44.5))
  expect_equal(b$mean_prob, c(NA, NA, 0.2, 1, NA))
  expect_equal(auto$position[auto$group == "A"], b$position)

  # Rows that are not summarised (NA group, NA probability) still set the
  # bins: here the anchor is 1, not group A's first site at 3.
  s = data.frame(position = c(1, 2, 3, 12), mod_prob = c(1, NA, 0.5, 0.7),
                 group = c(NA, "A", "A", "A"))
  out = ggmethylation:::smooth_methylation(s, method = "bin", bin_width = 10L)
  expect_equal(out$position, c(5.5, 11.5))
  expect_equal(out$mean_prob, c(0.5, 0.7))
})

test_that("bins are computed per group and modification code", {
  s = data.frame(
    position = c(1, 2, 12, 1, 15, 15),
    mod_prob = c(0.2, 0.4, 1, 0.9, 0.1, 0.3),
    group = "A",
    mod_code = c("m", "m", "m", "h", "h", "h"),
    stringsAsFactors = FALSE
  )
  out = ggmethylation:::smooth_methylation(s, mod_code_col = "mod_code",
                                           method = "bin", bin_width = 10L,
                                           range = c(1, 20))
  expect_named(out, c("position", "mean_prob", "lower", "upper", "group", "mod_code"))
  m = out[out$mod_code == "m", ]
  h = out[out$mod_code == "h", ]
  expect_equal(m$position, c(5.5, 15.5))
  expect_equal(h$position, c(5.5, 15.5))
  expect_equal(m$mean_prob, c(0.3, 1))
  expect_equal(h$mean_prob, c(0.9, 0.2))
})

test_that("bin edge cases: no usable sites, sites outside the range", {
  s = data.frame(position = c(NA, NA), mod_prob = c(NA, 0.5), group = "A")
  out = ggmethylation:::smooth_methylation(s, method = "bin", bin_width = 10L)
  expect_equal(nrow(out), 0L)
  expect_named(out, c("position", "mean_prob", "lower", "upper", "group"))
  # A position without a probability still sets the (single) bin.
  s = data.frame(position = c(5, NA), mod_prob = c(NA, 0.5), group = "A")
  out = ggmethylation:::smooth_methylation(s, method = "bin", bin_width = 10L)
  expect_equal(out$position, 5)
  expect_true(is.na(out$mean_prob))
  # With a range, a group without usable sites still has every bin (all NA).
  out = ggmethylation:::smooth_methylation(s, method = "bin", bin_width = 10L,
                                           range = c(1, 20))
  expect_equal(nrow(out), 2L)
  expect_true(all(is.na(out$mean_prob)))
  # Sites outside the range are ignored.
  s = data.frame(position = c(0, 5, 21), mod_prob = c(1, 0.5, 1), group = "A")
  out = ggmethylation:::smooth_methylation(s, method = "bin", bin_width = 10L,
                                           range = c(1, 20))
  expect_equal(out$mean_prob, c(0.5, NA))
})

test_that("method = 'loess' returns exactly what the default does", {
  set.seed(3)
  s = data.frame(position = rep(seq(100, 2000, by = 50), 2),
                 mod_prob = runif(78),
                 group = rep(c("1", "2"), each = 39))
  ref = ggmethylation:::smooth_methylation(s)
  expect_identical(ggmethylation:::smooth_methylation(s, method = "loess"), ref)
  # bin_width and range are ignored with loess.
  expect_identical(ggmethylation:::smooth_methylation(s, method = "loess", bin_width = 5L,
                                                      range = c(1, 3000)), ref)
  grid = seq(100, 2000, length.out = 50)
  expect_identical(ggmethylation:::smooth_methylation(s, grid = grid, method = "loess"),
                   ggmethylation:::smooth_methylation(s, grid = grid))
  expect_identical(ggmethylation:::.compute_group_delta(s, "group", method = "loess"),
                   ggmethylation:::.compute_group_delta(s, "group"))
})

test_that(".bin_group is fast on 450k rows and 10,000 bins", {
  set.seed(1)
  n = 450000L
  s = data.frame(position = sample.int(200000L, n, replace = TRUE), mod_prob = runif(n))
  t = system.time(b <- ggmethylation:::.bin_group(s, c(1, 200000), 20L))[["elapsed"]]
  expect_equal(nrow(b), 10000L)
  # Generous: it only has to catch a non-vectorised implementation, not flake
  # on a slow CI runner.
  expect_lt(t, 10)
  k = 4321L
  rows = s$mod_prob[s$position >= (k - 1L) * 20L + 1L & s$position <= k * 20L]
  expect_equal(b$mean_prob[k], mean(rows))
  expect_equal(b$upper[k] - b$mean_prob[k], se95(rows))
})

test_that(".compute_group_delta(method = 'bin') is the difference of bin means", {
  s = bin_sites()
  s$group[s$group %in% "A"] = "1"
  s$group[s$group %in% "B"] = "2"
  d = ggmethylation:::.compute_group_delta(s, "group", method = "bin",
                                           bin_width = 10L, range = c(1, 47))
  expect_equal(d$position, c(5.5, 15.5, 25.5, 35.5, 44))
  # Group 1 has bins 1, 2, 4, 5; group 2 bins 3, 5: only bin 5 has both.
  expect_equal(d$delta, c(NA, NA, NA, NA, 1 - 0.5))
  expect_equal(d$sign, c(NA, NA, NA, NA, "pos"))
  expect_equal(attr(d, "groups"), c("1", "2"))
})

# --- plot_methylation(smooth_method = "bin") ---

grouped_test_data = function() {
  reads = data.frame(
    read_name = c("r1", "r2", "r3", "r4"), start = 1000L, end = 2000L,
    strand = "+", group = c("1", "1", "2", "2"),
    clip_side = NA_character_, sa_chrom = NA_character_,
    stringsAsFactors = FALSE
  )
  pos = seq(1003, 1997, by = 7)
  sites = data.frame(
    read_name = rep(reads$read_name, each = length(pos)),
    position = rep(pos, 4),
    mod_prob = c(rep(c(0.1, 0.3), length.out = 2 * length(pos)),
                 rep(c(0.8, 0.9, 1), length.out = 2 * length(pos))),
    mod_code = "m",
    group = rep(reads$group, each = length(pos)),
    stringsAsFactors = FALSE
  )
  md = make_test_data(reads, sites)
  md$group_tag = "HP"
  md
}

smooth_line_data = function(p, panel) {
  sp = p[[panel]]
  geoms = vapply(sp$layers, function(l) class(l$geom)[1L], character(1L))
  sp$layers[[which(geoms == "GeomLine")]]$data
}

test_that("plot_methylation(smooth_method = 'bin') draws the bin table", {
  md = grouped_test_data()
  expect_silent(p <- plot_methylation(md, smooth_method = "bin", bin_width = 50L,
                                      show_supplementary = FALSE))
  sp = p[[2L]]
  expected = ggmethylation:::smooth_methylation(
    md$sites, method = "bin", bin_width = 50L, range = c(1000, 2000)
  )
  got = sp$data
  expect_equal(got$position, expected$position)
  expect_equal(got$mean_prob, expected$mean_prob)
  expect_equal(got$lower, expected$lower)
  expect_equal(got$group, expected$group)
  # 1000..2000 in 50 bp bins: 20 full bins and a 1 bp last bin at 2000.
  expect_equal(sum(got$group == "1"), 21L)
  expect_equal(got$position[1:2], c(1024.5, 1074.5))
  expect_equal(utils::tail(got$position, 1L), 2000)
  # Ribbon (layer 1) and line (layer 2), as with loess.
  geoms = vapply(sp$layers, function(l) class(l$geom)[1L], character(1L))
  expect_equal(unname(geoms), c("GeomRibbon", "GeomLine"))
  # The y label is unchanged.
  expect_equal(ggplot2::get_labs(sp)$y, "Mean modification\nprobability")
  expect_silent(ggplot2::ggplot_build(sp))
})

test_that("binned profile with call_threshold averages 0/1 calls", {
  md = grouped_test_data()
  p = plot_methylation(md, smooth_method = "bin", bin_width = 100L,
                       call_threshold = 0.5, show_supplementary = FALSE)
  got = p[[2L]]$data
  expect_equal(got$mean_prob[got$group == "1"][1:10], rep(0, 10))
  expect_equal(got$mean_prob[got$group == "2"][1:10], rep(1, 10))
  expect_equal(ggplot2::get_labs(p[[2L]])$y, "Fraction\nmethylated")
})

test_that("binned profile with show_delta: the delta is the difference of bin means", {
  md = grouped_test_data()
  p = plot_methylation(md, smooth_method = "bin", bin_width = 100L, show_delta = TRUE,
                       show_supplementary = FALSE)
  expect_equal(length(p), 3L)
  sm = p[[2L]]$data
  g1 = sm[sm$group == "1", ]
  g2 = sm[sm$group == "2", ]
  expected = g2$mean_prob - g1$mean_prob
  # The 1 bp last bin (2000) has no sites: an NA delta, left out of the area.
  expect_true(is.na(utils::tail(expected, 1L)))
  bands = p[[3L]]$data
  pos_band = bands[bands$sign == "pos", ]
  expect_equal(pos_band$position, g1$position[!is.na(expected)])
  expect_equal(pos_band$delta, expected[!is.na(expected)])
})

# Group 1: r1-r3 carry the deletion del_start..del_end, r4 does not and has
# calls inside it (3 of 4 covering reads: a consensus deletion, at exactly
# the 75% threshold). Group 2 (r5, r6): no deletion. Region 1000-2000.
deletion_bin_data = function(del_start, del_end) {
  reads = data.frame(
    read_name = paste0("r", 1:6), start = 1000L, end = 2000L, strand = "+",
    group = c("1", "1", "1", "1", "2", "2"), clip_side = NA_character_,
    sa_chrom = NA_character_, stringsAsFactors = FALSE
  )
  pos = seq(1000, 2000, by = 5)
  outside = pos[pos < del_start | pos > del_end]
  per_read = list(outside, outside, outside, pos, pos, pos)
  sites = do.call(rbind, Map(function(rn, p, grp) {
    prob = if (grp == "1") rep(c(0.2, 0.4), length.out = length(p)) else rep(0.8, length(p))
    data.frame(read_name = rep(rn, length(p)), position = p, mod_prob = prob,
               mod_code = "m", group = grp, stringsAsFactors = FALSE)
  }, reads$read_name, per_read, reads$group))
  rownames(sites) = NULL
  cf = data.frame(read_name = c("r1", "r2", "r3"), type = "D",
                  ref_start = as.integer(del_start), ref_end = as.integer(del_end),
                  length = as.integer(del_end - del_start + 1),
                  stringsAsFactors = FALSE)
  md = make_test_data(reads, sites, cigar_features = cf)
  md$group_tag = "HP"
  md
}

# The bin table plot_methylation() draws, before any deletion masking.
deletion_bin_table = function(md, bin_width) {
  ggmethylation:::smooth_methylation(md$sites, method = "bin", bin_width = bin_width,
                                     range = c(1000, 2000))
}

layer_geoms = function(q) {
  unname(vapply(q$layers, function(l) class(l$geom)[1L], character(1L)))
}

test_that("binned profile: only bins wholly inside a consensus deletion are masked", {
  md = deletion_bin_data(1400, 1599)
  tab = deletion_bin_table(md, 50L)
  p = plot_methylation(md, smooth_method = "bin", bin_width = 50L,
                       show_supplementary = FALSE)
  got = p[[2L]]$data
  # Exactly the bin table: no sentinel rows, same order.
  expect_equal(got$position, tab$position)
  expect_equal(got$group, tab$group)
  # Bins 1400-1449 .. 1550-1599 lie wholly inside group 1's deletion: masked,
  # although r4 gives them values in the bin table.
  inside = tab$group == "1" & tab$position %in% c(1424.5, 1474.5, 1524.5, 1574.5)
  expect_equal(sum(inside), 4L)
  expect_false(anyNA(tab$mean_prob[inside]))
  expect_true(all(is.na(got$mean_prob[inside])))
  expect_true(all(is.na(got$lower[inside]) & is.na(got$upper[inside])))
  # Everything else, group 2 over the same bins included, is the bin table.
  expect_equal(got$mean_prob[!inside], tab$mean_prob[!inside])
  expect_equal(got$lower[!inside], tab$lower[!inside])
  expect_equal(got$upper[!inside], tab$upper[!inside])
  expect_equal(layer_geoms(p[[2L]]), c("GeomRibbon", "GeomLine"))

  # Loess keeps its break sentinels at the deletion edges.
  pl = plot_methylation(md, show_supplementary = FALSE)
  expect_true(all(c(1399.5, 1599.5) %in% pl[[2L]]$data$position))
})

test_that("binned profile: a bin partly overlapping a consensus deletion keeps its value", {
  md = deletion_bin_data(1420, 1599)
  tab = deletion_bin_table(md, 50L)
  p = plot_methylation(md, smooth_method = "bin", bin_width = 50L,
                       show_supplementary = FALSE)
  got = p[[2L]]$data
  expect_equal(got$position, tab$position)
  g1 = got$group == "1"
  # Bin 1400-1449 starts before the deletion: drawn with its bin-table value.
  at = g1 & got$position == 1424.5
  expect_false(is.na(got$mean_prob[at]))
  expect_equal(got$mean_prob[at], tab$mean_prob[at])
  expect_equal(got$upper[at], tab$upper[at])
  # Bins 1450-1499 .. 1550-1599 are wholly inside.
  expect_true(all(is.na(got$mean_prob[g1 & got$position %in% c(1474.5, 1524.5, 1574.5)])))
})

test_that("binned profile: a deletion ending on a bin centre draws no lone point", {
  # The deletion ends at 1524, so a break at its edge (1524.5) would fall on
  # the centre of bin 1500-1549, which holds calls outside the deletion.
  md = deletion_bin_data(1400, 1524)
  tab = deletion_bin_table(md, 50L)
  p = plot_methylation(md, smooth_method = "bin", bin_width = 50L, show_delta = TRUE,
                       show_supplementary = FALSE)
  got = p[[2L]]$data
  expect_equal(got$position, tab$position)
  g1 = got$group == "1"
  expect_true(all(is.na(got$mean_prob[g1 & got$position %in% c(1424.5, 1474.5)])))
  expect_equal(got$mean_prob[g1 & got$position == 1524.5],
               tab$mean_prob[g1 & tab$position == 1524.5])
  # A connected line on both sides of the deletion: no point layer.
  expect_equal(layer_geoms(p[[2L]]), c("GeomRibbon", "GeomLine"))
  expect_equal(layer_geoms(p[[3L]]), c("GeomRibbon", "GeomHline"))
})

test_that("binned delta panel masks the bins wholly inside a consensus deletion", {
  md = deletion_bin_data(1400, 1599)
  tab = deletion_bin_table(md, 50L)
  p = plot_methylation(md, smooth_method = "bin", bin_width = 50L, show_delta = TRUE,
                       show_supplementary = FALSE)
  t1 = tab[tab$group == "1", ]
  t2 = tab[tab$group == "2", ]
  expected = t2$mean_prob - t1$mean_prob
  masked = t1$position %in% c(1424.5, 1474.5, 1524.5, 1574.5)
  # Both groups have values in the masked bins, so the bin table has a delta
  # there; it is not drawn.
  expect_false(anyNA(expected[masked]))
  bands = p[[3L]]$data
  drawn = bands[bands$position %in% t1$position & bands$sign == "pos", ]
  keep = !masked & !is.na(expected)
  expect_equal(drawn$position, t1$position[keep])
  expect_equal(drawn$delta, expected[keep])
  expect_equal(layer_geoms(p[[3L]]), c("GeomRibbon", "GeomHline"))

  # The tie case: the deletion ends on a bin centre.
  md = deletion_bin_data(1400, 1524)
  p = plot_methylation(md, smooth_method = "bin", bin_width = 50L, show_delta = TRUE,
                       show_supplementary = FALSE)
  bands = p[[3L]]$data
  expect_true(1524.5 %in% bands$position)
  expect_false(any(c(1424.5, 1474.5) %in% bands$position))
  expect_equal(layer_geoms(p[[3L]]), c("GeomRibbon", "GeomHline"))
})

test_that("binned profile: a deletion shorter than a bin does not break the line", {
  for (del in list(c(1420, 1430), c(1405, 1415))) {
    md = deletion_bin_data(del[1L], del[2L])
    tab = deletion_bin_table(md, 50L)
    # A consensus deletion at min_indel_size = 5 ...
    ranges = ggmethylation:::.consensus_deletion_ranges(
      ggmethylation:::.large_deletions(md$cigar_features, 5L), md$reads, "group"
    )
    expect_equal(nrow(ranges), 1L)
    # ... that contains no whole bin: the panel is the bin table unchanged.
    p = plot_methylation(md, smooth_method = "bin", bin_width = 50L, show_delta = TRUE,
                         min_indel_size = 5L, show_supplementary = FALSE)
    got = p[[2L]]$data
    expect_equal(got$position, tab$position)
    expect_equal(got$mean_prob, tab$mean_prob)
    expect_false(anyNA(got$mean_prob))
    expect_equal(layer_geoms(p[[2L]]), c("GeomRibbon", "GeomLine"))
    bands = p[[3L]]$data
    expect_true(all(tab$position[tab$group == "1"] %in% bands$position))
  }
})

test_that("bin edges do not overflow at the largest bin width", {
  w = .Machine$integer.max
  expect_silent(e <- ggmethylation:::.bin_edges(c(1000L, 2000L), w))
  expect_equal(e$first, 1000)
  expect_equal(e$last, 2000)
  expect_equal(e$centre, 1500)
  md = grouped_test_data()
  expect_silent(p <- plot_methylation(md, smooth_method = "bin", bin_width = w,
                                      show_delta = TRUE, show_supplementary = FALSE))
  got = p[[2L]]$data
  expect_equal(got$position, c(1500, 1500))
  expect_false(anyNA(got$mean_prob))
})

test_that("binned profile on the fixture: grouped, two codes and multi-sample", {
  skip_if_not(file.exists(fixture_bam()))
  region = "chr1:1000-7000"
  md = read_methylation(fixture_bam(), region, group_tag = "HP", max_reads = 30, seed = 1)
  expect_silent(p <- plot_methylation(md, smooth_method = "bin"))
  got = p[[2L]]$data
  expect_equal(sort(unique(got$position[!is.na(got$position)]))[1:2], c(1009.5, 1029.5))
  # 6001 bases in 20 bp bins: 300 full bins and a 1 bp last bin, per group.
  expect_equal(sum(got$group == "1"), 301L)
  expect_silent(ggplot2::ggplot_build(p[[2L]]))

  md2 = read_methylation(fixture_bam(), region, mod_code = c("m", "h"),
                         group_tag = "HP", max_reads = 30, seed = 1)
  expect_silent(p2 <- plot_methylation(md2, smooth_method = "bin", bin_width = 50L))
  got2 = p2[[2L]]$data
  expect_setequal(unique(got2$mod_code), c("m", "h"))
  expect_equal(sum(got2$group == "1" & got2$mod_code == "h"), 121L)

  a = read_methylation(fixture_bam(), region, max_reads = 15, seed = 1)
  b = read_methylation(fixture_bam(), region, max_reads = 15, seed = 2)
  mm = merge_methylation(A = a, B = b)
  expect_silent(pm <- plot_methylation(mm, smooth_method = "bin", bin_width = 50L))
  got_m = pm[[3L]]$data
  expect_setequal(as.character(unique(got_m$sample)), c("A", "B"))
  # Both samples share the region-anchored bins.
  expect_equal(got_m$position[got_m$sample == "A"], got_m$position[got_m$sample == "B"])
  expected_a = ggmethylation:::smooth_methylation(
    transform(a$sites, group = "A"), method = "bin", bin_width = 50L,
    range = c(1000, 7000)
  )
  expect_equal(got_m$mean_prob[got_m$sample == "A"], expected_a$mean_prob)
  expect_silent(ggplot2::ggplot_build(pm[[3L]]))

  pd = plot_methylation(md, smooth_method = "bin", bin_width = 100L, show_delta = TRUE)
  sm = pd[[2L]]$data
  g1 = sm[sm$group == "1", ]
  g2 = sm[sm$group == "2", ]
  expect_equal(g1$position, g2$position)
  expected = g2$mean_prob - g1$mean_prob
  # The drawn area: every non-NA bin delta, in the band of its sign (bands
  # also get interpolated zero crossings, which are not bins).
  bands = pd[[3L]]$data
  for (sgn in c("pos", "neg")) {
    bd = bands[bands$sign == sgn & bands$position %in% g1$position, ]
    want = g1$position %in% bd$position
    expect_equal(bd$delta, expected[want])
  }
  drawn = unique(bands$position[bands$position %in% g1$position])
  expect_setequal(drawn, g1$position[!is.na(expected) & expected != 0])
})

test_that("a bin between two empty bins is drawn as a point", {
  m = ggmethylation:::.isolated_values(
    position = c(1, 2, 3, 4, 5, 1, 2),
    value = c(0.5, NA, 0.4, 0.6, NA, 0.2, NA),
    line = c(rep("a", 5), "b", "b")
  )
  expect_equal(m, c(TRUE, FALSE, FALSE, FALSE, FALSE, TRUE, FALSE))

  # Sparse sites (one position per ~100 bp) in 20 bp bins: most bins are
  # isolated, and a line alone would draw none of them.
  reads = data.frame(read_name = c("r1", "r2"), start = 1000L, end = 2000L,
                     strand = "+", group = c("1", "2"), clip_side = NA_character_,
                     sa_chrom = NA_character_, stringsAsFactors = FALSE)
  pos = c(1010, 1120, 1230, 1300, 1325, 1500, 1720, 1890)
  sites = data.frame(read_name = rep(c("r1", "r2"), each = length(pos)),
                     position = rep(pos, 2),
                     mod_prob = rep(c(0.2, 0.9), each = length(pos)),
                     mod_code = "m", group = rep(c("1", "2"), each = length(pos)),
                     stringsAsFactors = FALSE)
  md = make_test_data(reads, sites)
  md$group_tag = "HP"
  expect_silent(p <- plot_methylation(md, smooth_method = "bin", show_delta = TRUE,
                                      show_supplementary = FALSE))
  sp = p[[2L]]
  geoms = unname(vapply(sp$layers, function(l) class(l$geom)[1L], character(1L)))
  # No ribbon (one call per bin), the line, then the points.
  expect_equal(geoms, c("GeomLine", "GeomPoint"))
  pts = sp$layers[[2L]]$data
  # 1300 and 1325 sit in adjacent bins (1300-1319, 1320-1339), which the line
  # joins; the other six bins are isolated.
  expect_equal(sort(unique(pts$position)), c(1009.5, 1129.5, 1229.5, 1509.5, 1729.5, 1889.5))
  expect_equal(nrow(pts), 2L * 6L)
  expect_silent(ggplot2::ggplot_build(sp))

  # The delta panel marks its isolated bins too, in the sign's colour.
  dp = p[[3L]]
  dgeoms = unname(vapply(dp$layers, function(l) class(l$geom)[1L], character(1L)))
  expect_equal(dgeoms, c("GeomRibbon", "GeomHline", "GeomPoint"))
  expect_equal(nrow(dp$layers[[3L]]$data), 6L)
  expect_true(all(dp$layers[[3L]]$data$sign == "pos"))
  # Drawn, not only built: geom_point() drops rows with an NA colour at draw
  # time. (A null device, so no Rplots.pdf is left behind.)
  grDevices::pdf(NULL)
  dev = grDevices::dev.cur()
  on.exit(if (dev %in% grDevices::dev.list()) grDevices::dev.off(dev), add = TRUE)
  expect_silent(ggplot2::ggplotGrob(sp))
  expect_silent(ggplot2::ggplotGrob(dp))
  grDevices::dev.off(dev)
  path = tempfile(fileext = ".png")
  on.exit(unlink(path), add = TRUE)
  expect_silent(ggplot2::ggsave(path, p, width = 8, height = 6, dpi = 50))

  # Loess never adds the point layer.
  pl = plot_methylation(md, show_supplementary = FALSE)
  expect_false("GeomPoint" %in% vapply(pl[[2L]]$layers, function(l) class(l$geom)[1L],
                                       character(1L)))
})

test_that("smooth_method and bin_width are checked", {
  md = grouped_test_data()
  expect_error(plot_methylation(md, smooth_method = "spline"), "`smooth_method`")
  expect_error(plot_methylation(md, smooth_method = c("bin", "loess")), "`smooth_method`")
  expect_error(plot_methylation(md, smooth_method = NA_character_), "`smooth_method`")
  expect_error(plot_methylation(md, smooth_method = "bin", bin_width = 0), "`bin_width`")
  expect_error(plot_methylation(md, smooth_method = "bin", bin_width = 2.5), "`bin_width`")
  expect_error(plot_methylation(md, smooth_method = "bin", bin_width = "20"), "`bin_width`")
  expect_error(plot_methylation(md, smooth_method = "bin", bin_width = c(10, 20)), "`bin_width`")
})
