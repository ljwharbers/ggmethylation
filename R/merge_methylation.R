#' Merge multiple methylation data objects into a multi-sample object
#'
#' Combines two or more [`methylation_data`][read_methylation()] objects
#' into a single `multi_methylation_data` object suitable for multi-sample
#' plotting with [plot_methylation()].
#'
#' All samples must cover the same genomic region and use the same
#' modification code(s), in any order: the merged object and every sample
#' in it take the first sample's order. Samples read with different
#' `implicit_unmodified` codes (see [read_methylation()]; a sample without
#' them counts as none) are merged with a warning naming the samples and
#' codes: a mean over a code whose unlisted bases count as unmodified is a
#' rate per base, otherwise a mean call probability, so the two do not
#' compare. At least one sample is required. Every sample must
#' be supplied with a unique, non-missing name,
#' either via R's named-argument syntax (`merge_methylation(A = md1, B = md2)`)
#' or via the `.list` parameter (`merge_methylation(.list = list(A = md1, B = md2))`).
#'
#' @param ... Named `methylation_data` objects. Every argument **must** be
#'   named; an error is raised if any name is missing, empty or duplicated.
#' @param .list A named list of `methylation_data` objects. When provided,
#'   `...` is ignored. This is useful for programmatic construction of the
#'   sample list.
#'
#' @return A `multi_methylation_data` object (S3 list) with elements:
#'   \describe{
#'     \item{samples}{A named list of `methylation_data` objects, one per
#'       sample.}
#'     \item{region}{A [GenomicRanges::GRanges] object for the shared
#'       genomic region.}
#'     \item{mod_code}{Character vector of modification code(s) shared by
#'       all samples.}
#'   }
#'
#' @examples
#' bam = system.file("extdata", "synthetic.bam", package = "ggmethylation")
#'
#' # Two random subsets of the example BAM stand in for two samples; in
#' # practice each would come from its own BAM file
#' md_a = read_methylation(bam, "chr1:1000-7000", group_tag = "HP",
#'                         max_reads = 25, seed = 1)
#' md_b = read_methylation(bam, "chr1:1000-7000", group_tag = "HP",
#'                         max_reads = 25, seed = 2)
#' merged = merge_methylation(tumour = md_a, normal = md_b)
#' merged
#'
#' # One read panel per sample, one smooth line per sample and haplotype
#' plot_methylation(merged)
#'
#' # The same, built from a list
#' merged = merge_methylation(.list = list(tumour = md_a, normal = md_b))
#'
#' @export
merge_methylation = function(..., .list = NULL) {
  # --- 1. Collect samples ---
  if (!is.null(.list)) {
    if (inherits(.list, "methylation_data") || !is.list(.list) ||
        is.data.frame(.list)) {
      stop(
        "`.list` must be a named list of `methylation_data` objects, ",
        "e.g. `.list = list(A = md1, B = md2)`.",
        call. = FALSE
      )
    }
    samples_list = .list
  } else {
    samples_list = list(...)
  }
  if (length(samples_list) == 0L) {
    stop(
      "`merge_methylation()` needs at least one named `methylation_data` ",
      "object, e.g. `merge_methylation(A = md1, B = md2)`.",
      call. = FALSE
    )
  }

  # --- 2. Validate names ---
  nms = names(samples_list)
  if (is.null(nms) || any(is.na(nms) | !nzchar(nms))) {
    stop(
      "All samples passed to `merge_methylation()` must be named ",
      "(no missing or empty names).",
      call. = FALSE
    )
  }
  dup = unique(nms[duplicated(nms)])
  if (length(dup) > 0L) {
    stop(
      sprintf("Sample names must be unique; duplicated: %s.",
              paste(sprintf("'%s'", dup), collapse = ", ")),
      call. = FALSE
    )
  }

  # --- 3. Validate all are methylation_data ---
  for (nm in nms) {
    if (!inherits(samples_list[[nm]], "methylation_data")) {
      stop(
        sprintf(
          "Sample '%s' is not a `methylation_data` object. ",
          nm
        ),
        "Use `read_methylation()` to create samples.",
        call. = FALSE
      )
    }
  }

  # --- 4. Validate shared region ---
  chroms = vapply(
    samples_list,
    function(x) as.character(GenomicRanges::seqnames(x$region)),
    character(1L)
  )
  starts = vapply(
    samples_list,
    function(x) GenomicRanges::start(x$region),
    integer(1L)
  )
  ends = vapply(
    samples_list,
    function(x) GenomicRanges::end(x$region),
    integer(1L)
  )

  if (length(unique(chroms)) > 1L || length(unique(starts)) > 1L ||
      length(unique(ends)) > 1L) {
    region_strs = sprintf(
      "%s:%d-%d", chroms, starts, ends
    )
    stop(
      "All samples must cover the same genomic region. Found:\n",
      paste(sprintf("  %s: %s", nms, region_strs), collapse = "\n"),
      call. = FALSE
    )
  }

  # --- 5. Validate shared mod_code ---
  # The same codes in another order are fine: every sample takes the first
  # sample's order, which sets the strip and line order of every panel.
  first_code = samples_list[[1L]]$mod_code
  for (nm in nms[-1L]) {
    if (setequal(samples_list[[nm]]$mod_code, first_code)) {
      samples_list[[nm]]$mod_code = first_code
    } else {
      stop(
        sprintf(
          "Sample '%s' has mod_code '%s' but sample '%s' has mod_code '%s'. ",
          nm,
          paste(samples_list[[nm]]$mod_code, collapse = ", "),
          nms[1L],
          paste(first_code, collapse = ", ")
        ),
        "All samples must use the same modification code(s).",
        call. = FALSE
      )
    }
  }

  # --- 6. Warn when samples differ in implicit_unmodified ---
  # A mean over a zero-filled code is a rate per base; over the same code
  # without zero rows it is a mean call probability. The two do not compare.
  implicit = .implicit_by_sample(samples_list, first_code)
  if (!.same_implicit(implicit)) {
    all_codes = unique(unlist(implicit))
    shared = Reduce(intersect, implicit)
    differ = first_code[first_code %in% setdiff(all_codes, shared)]
    warning(sprintf(paste0(
      "Samples were read with different `implicit_unmodified` codes (%s): ",
      "for code(s) %s some samples count unlisted bases as unmodified and ",
      "others do not, so their means are a rate per base in one sample and a ",
      "mean call probability in another."
    ), .format_implicit(implicit), paste(differ, collapse = ", ")), call. = FALSE)
  }

  # --- 7. Return multi_methylation_data ---
  structure(
    list(
      samples  = samples_list,
      region   = samples_list[[1L]]$region,
      mod_code = samples_list[[1L]]$mod_code
    ),
    class = "multi_methylation_data"
  )
}

# Each sample's `implicit_unmodified` codes in the order of `mod_code`
# (character(0) for a sample without them, or without the slot).
.implicit_by_sample = function(samples, mod_code) {
  lapply(samples, function(s) {
    codes = as.character(s$implicit_unmodified)
    c(mod_code[mod_code %in% codes], setdiff(codes, mod_code))
  })
}

# Do all samples use the same `implicit_unmodified` codes?
.same_implicit = function(implicit) {
  all(vapply(implicit, setequal, logical(1L), implicit[[1L]]))
}

# "A: a; B: none" for the warning and print().
.format_implicit = function(implicit) {
  paste(sprintf("%s: %s", names(implicit), vapply(implicit, function(codes) {
    if (length(codes) == 0L) "none" else paste(codes, collapse = ", ")
  }, character(1L))), collapse = "; ")
}

#' Print a multi_methylation_data object
#'
#' Prints the region, the modification codes and the number of reads (per
#' group, when grouped) of each sample. When the samples were read with
#' `implicit_unmodified` (see [read_methylation()]), it names the codes whose
#' unlisted bases count as unmodified, or says that the samples differ.
#'
#' @param x A `multi_methylation_data` object.
#' @param ... Additional arguments (ignored).
#'
#' @return `x`, invisibly.
#'
#' @export
print.multi_methylation_data = function(x, ...) {
  chrom = as.character(GenomicRanges::seqnames(x$region))
  start = GenomicRanges::start(x$region)
  end   = GenomicRanges::end(x$region)

  cat("multi_methylation_data object\n")
  cat(sprintf("Region:   %s:%d-%d\n", chrom, start, end))
  cat(sprintf("Samples:  %d\n", length(x$samples)))
  cat(sprintf("Mod code: %s\n", paste(x$mod_code, collapse = ", ")))
  implicit = .implicit_by_sample(x$samples, x$mod_code)
  if (length(implicit) > 0L && !.same_implicit(implicit)) {
    cat(sprintf("Unlisted bases counted as unmodified: differs between samples (%s)\n",
                .format_implicit(implicit)))
  } else if (length(implicit) > 0L && length(implicit[[1L]]) > 0L) {
    cat(sprintf("Unlisted bases counted as unmodified for: %s\n",
                paste(implicit[[1L]], collapse = ", ")))
  }
  cat("\nPer-sample summary:\n")

  for (nm in names(x$samples)) {
    s = x$samples[[nm]]
    n_reads = nrow(s$reads)

    if (!is.null(s$group_tag) && "group" %in% names(s$reads)) {
      grps = sort(unique(s$reads$group[!is.na(s$reads$group)]))
      grp_counts = vapply(grps, function(g) {
        sum(s$reads$group == g, na.rm = TRUE)
      }, integer(1L))
      grp_str = paste(
        sprintf("%s=%d", grps, grp_counts),
        collapse = ", "
      )
      cat(sprintf("  %s: %d reads [%s]\n", nm, n_reads, grp_str))
    } else {
      cat(sprintf("  %s: %d reads\n", nm, n_reads))
    }
  }

  invisible(x)
}

#' Summary of a multi_methylation_data object
#'
#' @param object A `multi_methylation_data` object.
#' @param ... Unused.
#'
#' @return An object of class `summary.multi_methylation_data`: a list named
#'   by sample whose elements are the `summary.methylation_data` objects
#'   returned by [summary.methylation_data()]. Nothing is printed until the
#'   result is printed.
#'
#' @export
summary.multi_methylation_data = function(object, ...) {
  out = lapply(object$samples, summary)
  names(out) = names(object$samples)
  structure(out, class = "summary.multi_methylation_data")
}

#' Print a summary of a multi_methylation_data object
#'
#' @param x A `summary.multi_methylation_data` object, from
#'   [summary.multi_methylation_data()].
#' @param ... Unused.
#' @return `x`, invisibly.
#' @method print summary.multi_methylation_data
#' @export
print.summary.multi_methylation_data = function(x, ...) {
  for (nm in names(x)) {
    cat(sprintf("\n=== Sample: %s ===\n", nm))
    print(x[[nm]])
  }
  invisible(x)
}
