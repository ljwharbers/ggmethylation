#' Write methylation data to disk
#'
#' Saves the `$reads` and/or `$sites` data frames from a `methylation_data`
#' object to tab-separated (TSV) or BED files. Files can optionally be
#' gzip-compressed. A `multi_methylation_data` object gets one set of files
#' per sample.
#'
#' @param data A `methylation_data` object as returned by [read_methylation()],
#'   or a `multi_methylation_data` object as returned by
#'   [merge_methylation()]. For the latter, each sample is written with the
#'   prefix `{prefix}_{sample}`; sample names must not contain a path
#'   separator (`/` or a backslash).
#' @param prefix Character. Path prefix for output files. The appropriate
#'   suffix (`_reads.tsv`, `_sites.tsv`, or `_sites.bed`) is appended
#'   automatically. Intermediate directories are created if they do not exist.
#' @param format Character. Output format for the sites file: `"tsv"` (default)
#'   or `"bed"` (6-column BED, 0-based coordinates, no header).
#' @param reads Logical. Write the `$reads` data frame? Default `TRUE`.
#' @param sites Logical. Write the `$sites` data frame? Default `TRUE`.
#' @param gzip Logical. Compress output files with gzip? Default `FALSE`.
#'   When `TRUE`, `.gz` is appended to each file name.
#'
#' @return `data`, invisibly. Allows use in a pipeline.
#'
#' @details
#' The file names below are for a `methylation_data` object. For a
#' `multi_methylation_data` object, `{prefix}` becomes `{prefix}_{sample}`
#' for each sample, e.g. `out/run_A_reads.tsv` and `out/run_B_reads.tsv` for
#' `prefix = "out/run"` and samples `A` and `B`. Each sample's reads file and TSV
#' sites file then end with a `sample` column holding the sample name. When
#' any sample is grouped, every sample's reads and TSV sites files have the
#' `group` column, `NA` for an ungrouped sample. So the per-sample files have
#' the same columns and can be concatenated (e.g.
#' `do.call(rbind, lapply(files, read.delim))`). A `methylation_data` object
#' gets no `sample` column.
#'
#' **Reads file** (`{prefix}_reads.tsv[.gz]`)
#'
#' Always written as TSV with a header line. Columns: `read_name`, `start`,
#' `end`, `strand`, `group` (only when the object, or for a multi-sample
#' object any sample, carries a group tag),
#' `mean_mod_prob`, `bam_pos`, `bam_end`, `sample` (multi-sample objects
#' only). `start` and `end` are clipped to the region; `bam_pos` and
#' `bam_end` are the full alignment span (BAM POS and the last reference base
#' of the CIGAR), written as `NA` for an object without them (e.g. one made by
#' an older version of the package). `mean_mod_prob` is the per-read mean
#' of `mod_prob` over all of the read's rows in `$sites`, pooling every
#' modification code in the
#' object: with `mod_code = c("m", "h")` it averages 5mC and 5hmC
#' probabilities together. For a per-code mean, keep one code in
#' `data$sites` before writing (e.g.
#' `data$sites = data$sites[data$sites$mod_code == "m", ]`). Reads with no
#' called sites receive `NA`.
#'
#' **Sites file — TSV** (`{prefix}_sites.tsv[.gz]`)
#'
#' Columns: `position`, `mod_prob`, `read_name`, `mod_code`, `group`
#' (if present; for a multi-sample object, if present in any sample),
#' `sample` (multi-sample objects only). Coordinates are
#' 1-based (as stored in the object).
#'
#' **Sites file — BED** (`{prefix}_sites.bed[.gz]`)
#'
#' 6-column BED (no header), sorted by chromosome and start. Coordinates are
#' converted to 0-based half-open intervals (`chromStart = position - 1`,
#' `chromEnd = position`). `name` is `<read_name>:<mod_code>` (split on the
#' last colon to recover both). `score` is the integer
#' `round(mod_prob * 1000)`, in `0`--`1000` as BED requires. `strand` is the
#' strand of the read's alignment (`.` if unknown).
#'
#' @examples
#' bam = system.file("extdata", "synthetic.bam", package = "ggmethylation")
#' md = read_methylation(bam, "chr1:1000-7000", group_tag = "HP")
#' out = file.path(tempdir(), "ggmethylation-example")
#'
#' # Reads and sites as TSV: out/sample_reads.tsv, out/sample_sites.tsv
#' write_methylation(md, prefix = file.path(out, "sample"))
#' head(read.delim(file.path(out, "sample_reads.tsv")))
#'
#' # Sites only, as gzip-compressed BED: out/sample_sites.bed.gz
#' write_methylation(md, prefix = file.path(out, "sample"), format = "bed",
#'                   reads = FALSE, gzip = TRUE)
#'
#' # Several samples: out/cohort_A_reads.tsv, out/cohort_B_reads.tsv, ...
#' md2 = read_methylation(bam, "chr1:1000-7000", group_tag = "HP",
#'                        max_reads = 30, seed = 1)
#' write_methylation(merge_methylation(A = md, B = md2),
#'                   prefix = file.path(out, "cohort"))
#' list.files(out)
#'
#' unlink(out, recursive = TRUE)
#'
#' @seealso [read_methylation()]
#' @export
write_methylation = function(data,
                              prefix,
                              format = c("tsv", "bed"),
                              reads  = TRUE,
                              sites  = TRUE,
                              gzip   = FALSE) {

  # --- Input validation ---
  multi = inherits(data, "multi_methylation_data")
  if (!multi && !inherits(data, "methylation_data")) {
    stop("`data` must be a `methylation_data` or `multi_methylation_data` object.",
         call. = FALSE)
  }
  .check_string(prefix, "prefix")
  format = match.arg(format)
  .check_flag(reads, "reads")
  .check_flag(sites, "sites")
  .check_flag(gzip, "gzip")
  if (multi) {
    samples = names(data$samples)
    bad = samples[grepl("[/\\\\]", samples)]
    if (length(bad) > 0L) {
      stop(sprintf(
        "Sample names are used in file names and must not contain a path separator: %s.",
        paste(sprintf("'%s'", bad), collapse = ", ")
      ), call. = FALSE)
    }
  }
  if (!reads && !sites) {
    warning("Nothing to write: both `reads` and `sites` are FALSE.", call. = FALSE)
    return(invisible(data))
  }

  if (multi) {
    # When any sample is grouped, every sample's TSV files get a `group`
    # column (NA for an ungrouped sample), so the files can be stacked.
    any_group = c(
      reads = any(vapply(data$samples, .has_read_groups, logical(1L))),
      sites = any(vapply(data$samples, function(x) "group" %in% names(x$sites),
                         logical(1L)))
    )
    for (s in samples) {
      .write_methylation_one(data$samples[[s]], paste0(prefix, "_", s),
                             format, reads, sites, gzip, sample = s,
                             group_column = any_group)
    }
  } else {
    .write_methylation_one(data, prefix, format, reads, sites, gzip)
  }
  invisible(data)
}

# Internal helpers --------------------------------------------------------

# Does the reads table carry groups to write (a group tag and a `group` column)?
.has_read_groups = function(data) {
  !is.null(data$group_tag) && "group" %in% names(data$reads)
}

# Write the files of one methylation_data object (arguments already checked).
# `sample` is the sample name of one sample of a multi_methylation_data
# object, written as a `sample` column; NULL for a single object (no column).
# `group_column` (c(reads = , sites = )) asks for a `group` column in the
# reads / TSV sites file even when this object has none (written as NA), so
# that the files of a grouped and an ungrouped sample have the same columns.
.write_methylation_one = function(data, prefix, format, reads, sites, gzip,
                                  sample = NULL,
                                  group_column = c(reads = FALSE, sites = FALSE)) {
  # --- Create output directory if needed ---
  out_dir = dirname(prefix)
  if (!is.na(out_dir) && out_dir != "." && !dir.exists(out_dir))
    dir.create(out_dir, recursive = TRUE)

  # --- Compute mean_mod_prob per read ---
  data$reads$mean_mod_prob = .read_mean_mod_prob(data$sites, data$reads$read_name)

  # --- Write reads ---
  if (reads) {
    out = data$reads[, c("read_name", "start", "end", "strand"), drop = FALSE]
    if (.has_read_groups(data)) {
      out$group = data$reads$group
    } else if (group_column[["reads"]]) {
      out$group = rep(NA_character_, nrow(out))
    }
    out$mean_mod_prob = data$reads$mean_mod_prob
    # Full alignment span; NA for an object made before these columns existed.
    for (col in c("bam_pos", "bam_end")) {
      out[[col]] = if (col %in% names(data$reads)) data$reads[[col]]
                   else rep(NA_integer_, nrow(out))
    }
    if (!is.null(sample)) out$sample = rep(sample, nrow(out))
    .write_table_maybe_gz(out, paste0(prefix, "_reads.tsv"), gzip)
  }

  # --- Write sites ---
  if (sites) {
    if (format == "tsv") {
      out = data$sites[, c("position", "mod_prob", "read_name", "mod_code"), drop = FALSE]
      if ("group" %in% names(data$sites)) {
        out$group = data$sites$group
      } else if (group_column[["sites"]]) {
        out$group = rep(NA_character_, nrow(out))
      }
      if (!is.null(sample)) out$sample = rep(sample, nrow(out))
      .write_table_maybe_gz(out, paste0(prefix, "_sites.tsv"), gzip)
    } else {
      # BED format
      chrom = as.character(GenomicRanges::seqnames(data$region))
      strand = data$reads$strand[match(data$sites$read_name, data$reads$read_name)]
      strand[is.na(strand) | !strand %in% c("+", "-")] = "."
      bed = data.frame(
        chrom      = rep(chrom, nrow(data$sites)),
        chromStart = as.integer(data$sites$position - 1L),
        chromEnd   = as.integer(data$sites$position),
        name       = sprintf("%s:%s", data$sites$read_name, data$sites$mod_code),
        score      = as.integer(round(pmin(pmax(data$sites$mod_prob, 0), 1) * 1000)),
        strand     = strand,
        stringsAsFactors = FALSE
      )
      bed = bed[order(bed$chrom, bed$chromStart, bed$name), , drop = FALSE]
      .write_table_maybe_gz(bed, paste0(prefix, "_sites.bed"), gzip,
                            header = FALSE)
    }
  }

  invisible(NULL)
}

#' Write a tab-separated table, optionally gzip-compressed
#'
#' @param df Data frame to write.
#' @param path Output file path (without `.gz`; `.gz` appended when `gzip = TRUE`).
#' @param gzip Logical. Compress the file?
#' @param header Logical. Write a header line? `FALSE` for BED output.
#'
#' @return `path` (with `.gz` suffix if applicable), invisibly.
#'
#' @keywords internal
.write_table_maybe_gz = function(df, path, gzip, header = TRUE) {
  if (gzip) path = paste0(path, ".gz")
  con = if (gzip) gzfile(path, "w") else file(path, "w")
  on.exit(close(con))
  utils::write.table(df, con, sep = "\t", quote = FALSE,
              row.names = FALSE, col.names = header)
  invisible(path)
}
