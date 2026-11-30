# Several modification codes are told apart by line type in every smooth
# panel, including the ungrouped single-sample one, which used to colour them
# with ggplot2's default hue palette.

codes_md = function(group = NULL) {
  reads = data.frame(read_name = c("r1", "r2"), start = 1000L, end = 2000L,
                     strand = "+", clip_side = NA_character_,
                     sa_chrom = NA_character_, stringsAsFactors = FALSE)
  sites = expand.grid(position = seq(1100, 1900, by = 50),
                      read_name = c("r1", "r2"), mod_code = c("m", "h"),
                      stringsAsFactors = FALSE)
  sites$mod_prob = ifelse(sites$mod_code == "m", 0.8, 0.2)
  if (!is.null(group)) {
    reads$group = group
    sites$group = group[match(sites$read_name, reads$read_name)]
  }
  md = make_test_data(reads, sites)
  md$mod_code = c("m", "h")
  if (!is.null(group)) md$group_tag = "HP"
  md
}

line_layer = function(sp) {
  sp$layers[[which(vapply(sp$layers, function(l) inherits(l$geom, "GeomLine"),
                          logical(1L)))]]
}

test_that("ungrouped codes are told apart by line type, in one neutral colour", {
  p = plot_methylation(codes_md(), show_supplementary = FALSE)
  sp = p[[2]]
  ln = line_layer(sp)
  expect_null(sp$mapping$colour)
  expect_equal(rlang::as_label(sp$mapping$linetype), "mod_code")
  # The same fixed colour as the single-code line.
  single = plot_methylation(make_test_data(
    codes_md()$reads, codes_md()$sites[codes_md()$sites$mod_code == "m", ]
  ), show_supplementary = FALSE)[[2]]
  expect_equal(ln$aes_params$colour, line_layer(single)$aes_params$colour)

  lt = sp$scales$get_scales("linetype")
  expect_equal(lt$name, "Modification")
  expect_equal(lt$get_limits(), c("m", "h"))
  expect_equal(lt$palette(2L), .linetype_values(c("m", "h"), "codes"))
  expect_null(sp$scales$get_scales("colour"))

  built = ggplot2::ggplot_build(sp)$data[[which(vapply(sp$layers, function(l)
    inherits(l$geom, "GeomLine"), logical(1L)))]]
  expect_setequal(unique(built$linetype), c("solid", "dashed"))
  expect_equal(unique(built$colour), .PROB_GRADIENT$high)
})

test_that("grouped codes keep colour by group and line type by code", {
  p = plot_methylation(codes_md(group = c("1", "2")), show_supplementary = FALSE)
  sp = p[[2]]
  expect_equal(rlang::as_label(sp$mapping$colour), "group")
  expect_equal(rlang::as_label(sp$mapping$linetype), "mod_code")
  expect_equal(sp$scales$get_scales("linetype")$name, "Modification")
})
