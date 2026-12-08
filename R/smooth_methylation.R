# Convert continuous mod_prob values to 0/1 calls for binary-mode aggregation.
#
# Reuses .classify_calls() so the threshold semantics are defined in exactly one
# place (notably: a probability exactly equal to `threshold` is "methylated").
# Ambiguous sites and NA probabilities are dropped, so a downstream per-position
# mean() becomes "fraction methylated among confident calls".
#
# With `ambiguous = NULL` (the default, matching `call_ambiguous`) no site is
# ever labelled ambiguous, so nothing is dropped and the denominator equals
# full coverage — a pure hard threshold.
.binarize_sites = function(sites, threshold = 0.5, ambiguous = NULL) {
  if (is.null(sites) || nrow(sites) == 0L) return(sites)
  cls = .classify_calls(sites$mod_prob, threshold, ambiguous)
  keep = !is.na(cls) & cls != "ambiguous"
  sites = sites[keep, , drop = FALSE]
  sites$mod_prob = as.numeric(cls[keep] == "methylated")
  rownames(sites) = NULL
  sites
}

# Adaptive loess span targeting ~15 data points per local fit.
.adaptive_span = function(n_positions) max(0.15, min(0.75, 15 / n_positions))

# Loess fit of `mean_prob ~ position`, predicted at `grid` with a 95% band
# (+/- 1.96 se). The fit and the band are clamped to [0, 1]: a loess fit to
# probabilities (or 0/1 calls in binary mode) can overshoot near steep steps,
# and values outside [0, 1] would otherwise be dropped by the panel's y scale.
# With `mask_outside`, grid points outside the data's own range are set to NA
# instead of being extrapolated.
.loess_predict = function(agg, grid, span, mask_outside = FALSE) {
  fit = stats::loess(mean_prob ~ position, data = agg, span = span)
  pr  = stats::predict(fit, newdata = data.frame(position = grid), se = TRUE)
  clamp01 = function(v) pmin(pmax(v, 0), 1)
  out = data.frame(
    position  = grid,
    mean_prob = clamp01(pr$fit),
    lower     = clamp01(pr$fit - 1.96 * pr$se.fit),
    upper     = clamp01(pr$fit + 1.96 * pr$se.fit)
  )
  if (mask_outside) {
    outside = grid < min(agg$position) | grid > max(agg$position)
    out[outside, c("mean_prob", "lower", "upper")] = NA_real_
  }
  out
}

# Smooth one group's sites: per-position means, then loess on `grid` (or on a
# 200-point grid over the group's own range when `grid` is NULL). Groups with
# fewer than 4 unique positions return raw means (own grid) or a linear
# interpolation (shared grid), without a confidence band. Sites with an NA
# position or probability are ignored; a group left with no sites (or, on a
# shared grid, a single position, which cannot be interpolated) contributes NA.
.smooth_group = function(sites, span = NULL, grid = NULL) {
  own_grid = is.null(grid)
  sites = sites[!is.na(sites$position) & !is.na(sites$mod_prob), , drop = FALSE]
  na_on_grid = function() {
    data.frame(position = grid, mean_prob = NA_real_, lower = NA_real_, upper = NA_real_)
  }
  if (nrow(sites) == 0L) {
    if (own_grid) {
      return(data.frame(position = numeric(0L), mean_prob = numeric(0L),
                        lower = numeric(0L), upper = numeric(0L)))
    }
    return(na_on_grid())
  }

  agg = stats::aggregate(mod_prob ~ position, data = sites, FUN = mean)
  names(agg) = c("position", "mean_prob")
  if (is.null(span)) span = .adaptive_span(nrow(agg))

  if (nrow(agg) < 4L) {
    if (own_grid) return(cbind(agg, lower = NA_real_, upper = NA_real_))
    if (nrow(agg) < 2L) return(na_on_grid())
    interp = stats::approx(agg$position, agg$mean_prob, xout = grid, rule = 1)$y
    return(data.frame(position = grid, mean_prob = interp,
                      lower = NA_real_, upper = NA_real_))
  }
  if (own_grid) grid = seq(min(agg$position), max(agg$position), length.out = 200L)

  tryCatch(
    suppressWarnings(.loess_predict(agg, grid, span, mask_outside = !own_grid)),
    error = function(e) {
      if (own_grid) cbind(agg, lower = NA_real_, upper = NA_real_) else
        data.frame(position = grid, mean_prob = NA_real_, lower = NA_real_, upper = NA_real_)
    }
  )
}

# Fixed-width bins over `range` (first and last base, inclusive): bin k
# (0-based) covers range[1] + k * width .. range[1] + (k + 1) * width - 1, the
# last bin ending at range[2]. Returns the bins' first and last bases and
# centres (the mean of the two). The arithmetic is in doubles: with integer
# inputs, `first + width` overflows for a width near .Machine$integer.max.
.bin_edges = function(range, width) {
  range = as.numeric(range)
  width = as.numeric(width)
  n_bins = max(1L, as.integer(ceiling((range[2L] - range[1L] + 1) / width)))
  first = range[1L] + (seq_len(n_bins) - 1L) * width
  last = pmin(first + width - 1, range[2L])
  list(first = first, last = last, centre = (first + last) / 2)
}

# Binned mean of one group's sites over the fixed bins of `range` (see
# .bin_edges()). Returns one row per bin, in order, with the same columns as
# .smooth_group(): `position` is the bin centre, `mean_prob` the mean of
# `mod_prob` over every site row in the bin (reads and positions pooled), and
# `lower`/`upper` the mean -/+ 1.96 standard errors (sd / sqrt(n)), clamped to
# [0, 1]. A bin without rows is NA throughout; a bin with one row has NA
# `lower`/`upper`. Rows with an NA position or probability, or a position
# outside `range`, are ignored. Vectorised over the bins with tabulate() and
# rowsum(), so the cost is linear in the number of rows plus bins.
.bin_group = function(sites, range, bin_width = 20L) {
  edges = .bin_edges(range, bin_width)
  n_bins = length(edges$centre)
  pos = sites$position
  prob = sites$mod_prob
  keep = !is.na(pos) & !is.na(prob) & pos >= range[1L] & pos <= range[2L]
  pos = pos[keep]
  prob = prob[keep]

  idx = as.integer(floor((pos - range[1L]) / bin_width)) + 1L
  n = tabulate(idx, nbins = n_bins)
  sums = numeric(n_bins)
  ss = numeric(n_bins)
  if (length(idx) > 0L) {
    s = rowsum(prob, idx, reorder = TRUE)
    present = as.integer(rownames(s))
    sums[present] = s[, 1L]
  }
  mean_prob = ifelse(n > 0L, sums / pmax(n, 1L), NA_real_)
  if (length(idx) > 0L) {
    # Squared deviations from each bin's own mean: exact, unlike sum(x^2) -
    # n * mean^2, and still one pass over the rows.
    d = rowsum((prob - mean_prob[idx])^2, idx, reorder = TRUE)
    ss[as.integer(rownames(d))] = d[, 1L]
  }
  se = ifelse(n >= 2L, sqrt(ss / pmax(n - 1L, 1L)) / sqrt(n), NA_real_)
  clamp01 = function(v) pmin(pmax(v, 0), 1)
  data.frame(
    position  = edges$centre,
    mean_prob = mean_prob,
    lower     = clamp01(mean_prob - 1.96 * se),
    upper     = clamp01(mean_prob + 1.96 * se)
  )
}

#' Fit a loess curve to x/y data and predict on a 200-point grid
#'
#' Single-group shortcut for [smooth_methylation()], used by
#' [plot_insertion_locus()].
#'
#' @param x Numeric vector of positions.
#' @param y Numeric vector of values (same length as `x`).
#' @param span Numeric or NULL. Loess span. When NULL, uses adaptive rule
#'   `max(0.15, min(0.75, 15 / n_unique_x))`.
#'
#' @return A data.frame with columns `position` and `mean_prob` (the loess
#'   fit, clamped to `[0, 1]`). Returns raw per-x means when fewer than 4
#'   unique x values are present, and zero rows when every `y` is `NA`
#'   (pairs with an `NA` x or y are ignored).
#'
#' @keywords internal
.smooth_xy = function(x, y, span = NULL) {
  .smooth_group(data.frame(position = x, mod_prob = y), span)[c("position", "mean_prob")]
}

#' Smooth methylation probabilities per group using loess or fixed bins
#'
#' Computes the mean modification probability per group across genomic
#' positions. With `method = "loess"` (the default), per-site means are
#' calculated first, then a loess curve is fit and predicted on a regular grid
#' of 200 points spanning the range of input positions. With `method = "bin"`,
#' the positions are cut into fixed bins of `bin_width` bases and every bin
#' reports the mean over its site rows (see `method`).
#'
#' @param sites A data.frame with columns `position`, `mod_prob`, and a
#'   grouping column (specified by `group_col`). Rows with an `NA` position
#'   or `mod_prob` are ignored.
#' @param group_col Name of the grouping column (default `"group"`). Sites
#'   whose group is `NA` are dropped.
#' @param mod_code_col Optional name of a modification-code column; when set,
#'   one line is fitted per group and code.
#' @param span Loess smoothing span. When `NULL` (default), an adaptive span is
#'   computed per group as `max(0.15, min(0.75, 15 / n_unique_sites))`, targeting
#'   approximately 15 data points per local fit regardless of region size or CpG
#'   density. Pass an explicit numeric value (e.g. `0.3`) to use a fixed span.
#' @param grid Optional numeric vector of shared evaluation positions. When
#'   `NULL` (default), each group is evaluated on its own 200-point grid
#'   spanning that group's own position range (the original behavior). When
#'   supplied, every group is instead evaluated at exactly these positions
#'   (in this order), which is required to compare/subtract groups index-wise
#'   (e.g. for a delta track). Predicted `mean_prob`/`lower`/`upper` values
#'   are set to `NA_real_` wherever a grid position falls outside that
#'   group's own position range, since loess `predict()` would otherwise
#'   extrapolate. Groups with 2 or 3 unique positions are interpolated via
#'   `stats::approx(..., rule = 1)` instead (also `NA` outside range), with
#'   `lower`/`upper` set to `NA_real_`; groups with a single position (or no
#'   non-`NA` sites) are `NA` at every grid position. Ignored with
#'   `method = "bin"`.
#' @param method `"loess"` (default) or `"bin"`. `"bin"` replaces the loess
#'   fit by a binned mean: bin `k` (0-based) covers positions
#'   `range[1] + k * bin_width` .. `range[1] + (k + 1) * bin_width - 1`, the
#'   last bin ending at `range[2]` (shorter when the width of `range` is not a
#'   multiple of `bin_width`). Every group and code shares these bins.
#'   `mean_prob` is the mean of `mod_prob` over all site rows of the group
#'   (and code) in the bin, pooled over reads and positions: with
#'   implicit-zero sites (from an MM `.` flag or `implicit_unmodified` in
#'   [read_methylation()], e.g. Fiber-seq m6A) the rate per canonical base,
#'   and with 0/1 calls the fraction of modified calls. It is not the mean of
#'   per-position means that loess is fitted to. `lower` /
#'   `upper` are `mean_prob -/+ 1.96 * sd(mod_prob) / sqrt(n)` over the same
#'   rows, clamped to `[0, 1]`, and `NA` when the bin has fewer than 2 rows.
#'   This standard error treats calls as independent, which calls on one read
#'   are not, so the band is a lower bound on the uncertainty.
#' @param bin_width Bin width in bases for `method = "bin"` (default 20).
#'   Ignored with `"loess"`.
#' @param range For `method = "bin"`: the first and last base the bins cover,
#'   usually the plotted region. Sites outside it are ignored. When `NULL`
#'   (default), the minimum and maximum non-`NA` position over all sites passed
#'   in (not per group, and including sites with an `NA` group or
#'   `mod_prob`). Ignored with `"loess"`.
#'
#' @return A data.frame with columns `position`, `mean_prob`, `lower`,
#'   `upper`, and the grouping column. With `method = "bin"`, one row per bin
#'   per group (and code), bins in order, `position` the bin centre (the mean
#'   of its first and last base); a bin without sites has `NA` `mean_prob`,
#'   `lower` and `upper` (rows are kept, so a line breaks there). With
#'   `"loess"`: when `grid` is `NULL`, positions are a
#'   regular grid of 200 points per group, spanning that group's own position
#'   range, with loess-predicted values. `mean_prob` is the loess fit and
#'   `lower`/`upper` the fit `± 1.96 * se.fit`, all clamped to `[0, 1]`.
#'   Groups with fewer than 4 unique positions return raw per-site means
#'   instead, with `lower`/`upper` set to `NA_real_`; groups with no non-`NA`
#'   sites contribute no rows. When `grid` is supplied, positions are the
#'   shared `grid` values for every group instead (see `grid` above).
#'
#' @keywords internal
smooth_methylation = function(sites, group_col = "group",
                               mod_code_col = NULL, span = NULL, grid = NULL,
                               method = c("loess", "bin"), bin_width = 20L,
                               range = NULL) {
  method = match.arg(method)
  # One line per group, or per (group, mod_code) pair when mod_code_col is set.
  # Sites without a group are not smoothed.
  id_cols = group_col
  if (!is.null(mod_code_col) && mod_code_col %in% names(sites)) {
    id_cols = c(group_col, mod_code_col)
  }
  out_cols = c("position", "mean_prob", "lower", "upper", id_cols)
  # Without a `range`, bins span every position passed in (whatever its group
  # or probability), so they do not depend on which rows are summarised.
  if (method == "bin" && is.null(range) && !is.null(sites)) {
    all_pos = sites$position[!is.na(sites$position)]
    if (length(all_pos) > 0L) range = c(min(all_pos), max(all_pos))
  }
  if (!is.null(sites)) sites = sites[!is.na(sites[[group_col]]), , drop = FALSE]

  if (is.null(sites) || nrow(sites) == 0L) {
    out = data.frame(position = numeric(0L), mean_prob = numeric(0L),
                     lower = numeric(0L), upper = numeric(0L))
    for (col in id_cols) out[[col]] = character(0L)
    return(out)
  }

  summarise = function(df) .smooth_group(df, span, grid)
  if (method == "bin") {
    # One set of bins for every group and code (see above); no position at
    # all leaves nothing to bin.
    if (is.null(range)) {
      out = data.frame(position = numeric(0L), mean_prob = numeric(0L),
                       lower = numeric(0L), upper = numeric(0L))
      for (col in id_cols) out[[col]] = sites[[col]][0L]
      return(out)
    }
    summarise = function(df) .bin_group(df, range, bin_width)
  }

  keys = unique(sites[id_cols])
  pieces = lapply(seq_len(nrow(keys)), function(k) {
    in_key = Reduce(`&`, lapply(id_cols, function(col) sites[[col]] == keys[[col]][k]))
    df = summarise(sites[in_key, , drop = FALSE])
    for (col in id_cols) df[[col]] = rep(keys[[col]][k], nrow(df))
    df
  })
  out = do.call(rbind, pieces)
  rownames(out) = NULL
  out[, out_cols, drop = FALSE]
}
