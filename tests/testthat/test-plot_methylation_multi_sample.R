# Multi-sample figures: every read panel has the same code-strip layout and the
# same "Call" legend, so stacked panels read alike and patchwork merges their
# legends.

ms_reads = function(names, group = NULL) {
  df = data.frame(read_name = names, start = 1000L, end = 2000L, strand = "+",
                  clip_side = NA_character_, sa_chrom = NA_character_,
                  stringsAsFactors = FALSE)
  if (!is.null(group)) df$group = group
  df
}

ms_sites = function(read_name, mod_prob, mod_code = "m",
                    position = seq(1100, 1900, by = 100)) {
  grid = expand.grid(position = position, read_name = read_name,
                     mod_code = mod_code, stringsAsFactors = FALSE)
  grid$mod_prob = rep_len(mod_prob, nrow(grid))
  grid[, c("read_name", "position", "mod_prob", "mod_code")]
}

ms_md = function(reads, sites, mod_code = "m") {
  md = make_test_data(reads, sites)
  md$mod_code = mod_code
  md
}

# The modification-site segments of a read panel.
site_layer = function(rp) {
  k = which(vapply(rp$layers, function(l) {
    inherits(l$geom, "GeomSegment") && ".y0" %in% names(l$data)
  }, logical(1L)))
  rp$layers[[k]]
}

# Draw every panel on a throwaway PNG device.
ms_render = function(p) {
  f = tempfile(fileext = ".png")
  grDevices::png(f)
  on.exit({ grDevices::dev.off(); unlink(f) })
  patchwork::patchworkGrob(p)
}

# Titles of the legends in the collected guide box(es) of a patchwork.
ms_legend_titles = function(p) {
  g = ms_render(p)
  boxes = g$grobs[grepl("^guide-box", g$layout$name)]
  titles = unlist(lapply(boxes, function(b) {
    unlist(lapply(b$grobs, function(leg) {
      if (!inherits(leg, "gtable")) return(NULL)
      ttl = leg$grobs[grepl("^title", leg$layout$name)]
      vapply(ttl, function(t) {
        txt = unlist(lapply(t$children, function(ch) ch$label))
        if (length(txt) == 0L) NA_character_ else paste(txt, collapse = "")
      }, character(1L))
    }))
  }))
  titles[!is.na(titles)]
}

# --- D7: one strip layout for every sample ----------------------------------

test_that("code strips are laid out alike in every sample", {
  # Sample A has m and h calls, sample B only m.
  a = ms_md(ms_reads("a1"), ms_sites("a1", 0.8, c("m", "h")), c("m", "h"))
  b = ms_md(ms_reads("b1"), ms_sites("b1", 0.8, "m"), c("m", "h"))
  p = plot_methylation(merge_methylation(A = a, B = b), show_supplementary = FALSE)

  strip = function(rp, code) {
    d = site_layer(rp)$data
    d = d[d$mod_code == code, , drop = FALSE]
    unique(data.frame(y0 = d$.y0 - d$lane, y1 = d$.y1 - d$lane))
  }
  # m is the top half of the bar in both samples, not the whole bar in B.
  expect_equal(strip(p[[1]], "m"), data.frame(y0 = -0.35, y1 = 0))
  expect_equal(strip(p[[2]], "m"), strip(p[[1]], "m"))
  expect_equal(p[[2]]$labels$y, p[[1]]$labels$y)
  expect_equal(p[[1]]$labels$y, "Strips (top to bottom): m, h")
})

test_that("the shared strips follow the declared code order", {
  # Sample A has only h calls: the union must still be m, h (data$mod_code
  # order), not h, m (order of first appearance).
  a = ms_md(ms_reads("a1"), ms_sites("a1", 0.8, "h"), c("m", "h"))
  b = ms_md(ms_reads("b1"), ms_sites("b1", 0.8, c("m", "h")), c("m", "h"))
  p = plot_methylation(merge_methylation(A = a, B = b), show_supplementary = FALSE)
  expect_equal(p[[1]]$labels$y, "Strips (top to bottom): m, h")
  expect_equal(p[[2]]$labels$y, "Strips (top to bottom): m, h")
  d = site_layer(p[[2]])$data
  expect_equal(unique(d$.y0[d$mod_code == "m"] - d$lane[d$mod_code == "m"]), -0.35)
  # The smooth panel's line types list the codes in the same order.
  lt = p[[3]]$scales$get_scales("linetype")
  expect_equal(lt$get_limits(), c("m", "h"))
})

test_that("a single sample keeps the strips of its own codes", {
  # Codes declared but absent from the sites get no strip (as before).
  md = ms_md(ms_reads("r1"), ms_sites("r1", 0.8, "m"), c("m", "h"))
  p = plot_methylation(md, show_supplementary = FALSE)
  d = site_layer(p[[1]])$data
  expect_equal(unique(d$.y1 - d$.y0), 0.7)
  expect_null(p[[1]]$labels$y)
})

# --- D3: one "Call" legend in binary mode ------------------------------------

binary_samples = function() {
  # A: every call methylated. B: methylated, unmethylated and ambiguous.
  a = ms_md(ms_reads(c("a1", "a2")), ms_sites(c("a1", "a2"), 0.95))
  b = ms_md(ms_reads(c("b1", "b2")), ms_sites(c("b1", "b2"), c(0.95, 0.05, 0.52)))
  list(a = a, b = b)
}

# Keys drawn by a read panel's colour legend (ggplot2 >= 3.5 draws keys only
# for values present in a layer's data).
call_keys = function(rp) {
  b = ggplot2::ggplot_build(rp)
  sc = b$plot$scales$get_scales("colour")
  list(name = sc$name, breaks = sc$get_breaks(), limits = sc$get_limits(),
       drawn = sort(unique(as.character(
         b$data[[which(vapply(rp$layers, function(l) identical(l, site_layer(rp)),
                              logical(1L)))]]$colour))))
}

test_that("binary samples share one Call legend", {
  s = binary_samples()
  p = plot_methylation(merge_methylation(A = s$a, B = s$b),
                       call_threshold = 0.5, call_ambiguous = 0.1,
                       show_supplementary = FALSE)
  titles = ms_legend_titles(p)
  expect_equal(sum(titles == "Call"), 1L)
  ka = call_keys(p[[1]])
  kb = call_keys(p[[2]])
  expect_equal(ka$limits, c("unmethylated", "methylated", "ambiguous"))
  expect_equal(ka$breaks, kb$breaks)
  expect_equal(ka$limits, kb$limits)
  # Every class has data (a zero-length placeholder in A), so every key is
  # drawn in both panels; the placeholders draw nothing.
  all_cols = sort(c("#BDBDBD", "#C62828", "#78909C"))
  expect_equal(ka$drawn, all_cols)
  expect_equal(kb$drawn, all_cols)
  da = site_layer(p[[1]])$data
  expect_true(all(da$.y0[da$.call != "methylated"] == da$.y1[da$.call != "methylated"]))
  expect_equal(sum(da$.call == "methylated"), 18L)
})

test_that("without call_ambiguous there is no ambiguous key", {
  s = binary_samples()
  for (amb in list(NULL, 0)) {
    p = plot_methylation(merge_methylation(A = s$a, B = s$b),
                         call_threshold = 0.5, call_ambiguous = amb,
                         show_supplementary = FALSE)
    expect_equal(call_keys(p[[1]])$limits, c("unmethylated", "methylated"))
    expect_equal(call_keys(p[[2]])$limits, c("unmethylated", "methylated"))
    expect_equal(sum(ms_legend_titles(p) == "Call"), 1L)
  }
})

test_that("a binary sample without sites keeps the Call scale", {
  s = binary_samples()
  empty = ms_md(ms_reads("e1"), ms_sites("e1", 0.5)[0L, ])
  p = plot_methylation(merge_methylation(A = s$a, E = empty),
                       call_threshold = 0.5, call_ambiguous = 0.1,
                       show_supplementary = FALSE)
  titles = ms_legend_titles(p)
  expect_equal(sum(titles == "Call"), 1L)
  expect_false(any(grepl("probability", titles)))
  ke = call_keys(p[[2]])
  expect_equal(ke$name, "Call")
  expect_equal(ke$limits, c("unmethylated", "methylated", "ambiguous"))
  # Nothing visible is added and the panel's ranges are those of the read.
  rp = ggplot2::ggplot_build(p[[2]])
  expect_equal(rp$layout$panel_params[[1]]$x$continuous_range,
               ggplot2::ggplot_build(plot_methylation(empty, show_supplementary = FALSE)[[1]])$layout$panel_params[[1]]$x$continuous_range)
  expect_no_warning(ms_render(p))
})

test_that("single-sample binary legends list every class too", {
  s = binary_samples()
  p = plot_methylation(s$a, call_threshold = 0.5, call_ambiguous = 0.1,
                       show_supplementary = FALSE)
  expect_equal(call_keys(p[[1]])$limits, c("unmethylated", "methylated", "ambiguous"))
})
