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

test_that("a single sample keeps the strips of its own codes", {
  # Codes declared but absent from the sites get no strip (as before).
  md = ms_md(ms_reads("r1"), ms_sites("r1", 0.8, "m"), c("m", "h"))
  p = plot_methylation(md, show_supplementary = FALSE)
  d = site_layer(p[[1]])$data
  expect_equal(unique(d$.y1 - d$.y0), 0.7)
  expect_null(p[[1]]$labels$y)
})
