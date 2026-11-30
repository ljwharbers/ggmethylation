# Internal utility functions for ggmethylation

#' Parse a genomic region string
#'
#' Parses a region string of the form `"chr1:1000-2000"` into its components.
#' Commas in the coordinates (e.g., `"chr1:1,000-2,000"`) are stripped. The
#' string is split on its **last** colon, so contig names that contain colons
#' (e.g. `"HLA-A*01:01:01:01:1-500"`) work. Coordinates are 1-based and
#' inclusive; a bare contig name without coordinates is an error.
#'
#' @param region Character string specifying a genomic region, e.g.
#'   `"chr1:1000-2000"`.
#'
#' @return A named list with elements:
#'   \describe{
#'     \item{chrom}{Character. The chromosome name.}
#'     \item{start}{Integer. The start coordinate.}
#'     \item{end}{Integer. The end coordinate.}
#'   }
#'
#' @keywords internal
parse_region = function(region) {
  if (!is.character(region) || length(region) != 1L || is.na(region)) {
    stop("`region` must be a single character string such as \"chr1:1000-2000\".",
         call. = FALSE)
  }

  # Greedy `(\S+)` makes the split happen at the last colon.
  m = regmatches(region, regexec("^(\\S+):([0-9,]+)-([0-9,]+)$", region))[[1L]]
  start = if (length(m)) suppressWarnings(as.numeric(gsub(",", "", m[3L]))) else NA
  end   = if (length(m)) suppressWarnings(as.numeric(gsub(",", "", m[4L]))) else NA
  if (is.na(start) || is.na(end)) {
    if (nzchar(region) && !grepl(":", region, fixed = TRUE) &&
          !grepl("[0-9]-[0-9]", region)) {
      stop("Invalid region format: '", region, "' has no coordinates. ",
           "Give the region as '", region, ":start-end' (e.g., 'chr1:1000-2000').",
           call. = FALSE)
    }
    stop(
      "Invalid region format: '", region, "'. ",
      "Expected format: 'chr:start-end' (e.g., 'chr1:1000-2000').",
      call. = FALSE
    )
  }
  if (start < 1) {
    stop("Invalid region '", region, "': coordinates are 1-based, so start must be >= 1.",
         call. = FALSE)
  }
  if (end > .Machine$integer.max) {
    stop("Invalid region '", region, "': coordinates are too large (maximum ",
         .Machine$integer.max, ").", call. = FALSE)
  }
  if (start > end) {
    stop("Invalid region '", region, "': start (", format(start, scientific = FALSE),
         ") is greater than end (", format(end, scientific = FALSE), ").", call. = FALSE)
  }

  list(
    chrom = m[2L],
    start = as.integer(start),
    end   = as.integer(end)
  )
}

#' Validate that a BAM file and its index exist
#'
#' Checks that the BAM file exists and that a `.bai` or `.csi` index can be
#' found, at `{bam}.bai`, `{bam}.csi`, or (for a `.bam` file) the path with
#' the `.bam` extension replaced by `.bai` / `.csi`.
#'
#' @param bam Character. Path to a BAM file.
#'
#' @return The path to the index file (invisibly).
#'
#' @keywords internal
validate_bam_index = function(bam) {
  if (!file.exists(bam)) {
    stop("BAM file does not exist: '", bam, "'.", call. = FALSE)
  }

  candidates = paste0(bam, c(".bai", ".csi"))
  if (grepl("\\.bam$", bam)) {
    candidates = c(candidates, sub("\\.bam$", ".bai", bam), sub("\\.bam$", ".csi", bam))
  }

  for (idx in candidates) {
    if (file.exists(idx)) {
      return(invisible(idx))
    }
  }

  stop(
    "BAM index not found for '", bam, "' (looked for .bai and .csi). ",
    "Please create one with: samtools index ", bam,
    call. = FALSE
  )
}

# Evaluate `code` with the RNG seeded by `seed`, then put the caller's RNG
# state back (removing .Random.seed if there was none). With `seed = NULL`,
# `code` runs on the global RNG stream as usual.
.with_seed = function(seed, code) {
  if (is.null(seed)) return(code)
  env = globalenv()
  had_seed = exists(".Random.seed", envir = env, inherits = FALSE)
  old_seed = if (had_seed) get(".Random.seed", envir = env, inherits = FALSE)
  on.exit({
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = env)
    } else if (exists(".Random.seed", envir = env, inherits = FALSE)) {
      rm(".Random.seed", envir = env)
    }
  })
  set.seed(seed)
  code
}

#' Parse a CIGAR string into operation codes and lengths
#'
#' @param cigar Character. A single CIGAR string.
#'
#' @return A named list with elements `ops` (character vector of operation
#'   codes) and `lens` (integer vector of lengths).
#'
#' @keywords internal
split_cigar = function(cigar) {
  list(
    ops  = regmatches(cigar, gregexpr("[A-Z=]", cigar))[[1]],
    lens = as.integer(regmatches(cigar, gregexpr("\\d+", cigar))[[1]])
  )
}

#' Map a reference position to a query (read) position via CIGAR
#'
#' Walks the CIGAR string to find the 1-based query position that corresponds
#' to a given 1-based reference position. Returns `NA` if the position falls
#' in a deletion, is not covered by the read, or is in a soft/hard clip.
#'
#' @param cigar Character. A CIGAR string (e.g., `"5S10M2D3M"`).
#' @param ref_start Integer. The 1-based reference position of the first
#'   aligned base (the BAM POS field).
#' @param target_ref_pos Integer. The 1-based reference position to look up.
#'
#' @return Integer. The 1-based query position, or `NA_integer_`.
#'
#' @keywords internal
ref_to_seq = function(cigar, ref_start, target_ref_pos) {
  parsed_cigar = split_cigar(cigar)
  ops  = parsed_cigar$ops
  lens = parsed_cigar$lens

  q_pos = 1L
  r_pos = ref_start

  for (i in seq_along(ops)) {
    op  = ops[i]
    len = lens[i]

    if (op %in% c("M", "=", "X")) {
      if (target_ref_pos >= r_pos && target_ref_pos < r_pos + len) {
        return(q_pos + (target_ref_pos - r_pos))
      }
      q_pos = q_pos + len
      r_pos = r_pos + len
    } else if (op %in% c("D", "N")) {
      if (target_ref_pos >= r_pos && target_ref_pos < r_pos + len) {
        return(NA_integer_)
      }
      r_pos = r_pos + len
    } else if (op %in% c("I", "S")) {
      q_pos = q_pos + len
    }
    # H: hard clip — consumes neither
  }

  NA_integer_
}

#' Parse an SA (Supplementary Alignment) BAM auxiliary tag
#'
#' Splits a semicolon-delimited SA tag string into a data.frame, one row per
#' supplementary alignment entry.  The SA tag format is:
#' `"rname,pos,strand,CIGAR,mapQ,NM;"` (trailing semicolon). Entries with
#' fewer than six fields or a non-numeric position are skipped.
#'
#' @param sa_string Character. The SA tag value (e.g.
#'   `"chr5,45000,+,50M,60,0;"`), or `NULL`/`NA`.
#'
#' @return A data.frame with columns `rname` (character), `pos` (integer),
#'   `strand` (character), `cigar` (character), `mapq` (integer), `nm`
#'   (integer).  Returns a zero-row data.frame for NULL/NA/empty input.
#'
#' @keywords internal
parse_sa_tag = function(sa_string) {
  empty = data.frame(
    rname  = character(0L),
    pos    = integer(0L),
    strand = character(0L),
    cigar  = character(0L),
    mapq   = integer(0L),
    nm     = integer(0L),
    stringsAsFactors = FALSE
  )
  if (is.null(sa_string) || length(sa_string) == 0L ||
        is.na(sa_string) || !nzchar(sa_string)) {
    return(empty)
  }
  entries = strsplit(sa_string, ";", fixed = TRUE)[[1L]]
  entries = entries[nzchar(entries)]
  if (length(entries) == 0L) return(empty)

  rows = lapply(entries, function(e) {
    fields = strsplit(e, ",", fixed = TRUE)[[1L]]
    if (length(fields) < 6L || !grepl("^[0-9]+$", fields[2L])) return(NULL)
    data.frame(
      rname  = fields[1L],
      pos    = as.integer(fields[2L]),
      strand = fields[3L],
      cigar  = fields[4L],
      mapq   = as.integer(fields[5L]),
      nm     = as.integer(fields[6L]),
      stringsAsFactors = FALSE
    )
  })
  rows = Filter(Negate(is.null), rows)
  if (length(rows) == 0L) return(empty)
  do.call(rbind, rows)
}

#' Decompose a CIGAR string into individual operations
#'
#' Walks the CIGAR string and returns a data.frame describing each operation
#' with reference and query coordinate ranges.
#'
#' @param cigar Character. A CIGAR string (e.g., `"5S10M2I3D5M"`).
#' @param pos Integer. The 1-based reference position of the first aligned
#'   base (the BAM POS field).
#'
#' @return A data.frame with columns:
#'   \describe{
#'     \item{type}{Character. CIGAR operation: `"M"`, `"I"`, `"D"`, `"S"`,
#'       `"H"`, `"N"`, `"="`, or `"X"`.}
#'     \item{ref_start}{Integer. Reference start position (`NA` for I/S/H).}
#'     \item{ref_end}{Integer. Reference end position (`NA` for I/S/H).}
#'     \item{query_start}{Integer. Query start position (`NA` for D/N/H).}
#'     \item{query_end}{Integer. Query end position (`NA` for D/N/H).}
#'     \item{length}{Integer. Operation length.}
#'   }
#'
#' @keywords internal
decompose_cigar = function(cigar, pos) {
  parsed_cigar = split_cigar(cigar)
  ops  = parsed_cigar$ops
  lens = parsed_cigar$lens

  n = length(ops)
  type        = character(n)
  ref_start   = rep(NA_integer_, n)
  ref_end     = rep(NA_integer_, n)
  query_start = rep(NA_integer_, n)
  query_end   = rep(NA_integer_, n)
  op_length   = integer(n)

  ref_offset   = as.integer(pos)
  query_offset = 1L

  for (i in seq_len(n)) {
    op  = ops[i]
    len = lens[i]
    type[i]      = op
    op_length[i] = len

    if (op %in% c("M", "=", "X")) {
      ref_start[i]   = ref_offset
      ref_end[i]     = ref_offset + len - 1L
      query_start[i] = query_offset
      query_end[i]   = query_offset + len - 1L
      ref_offset     = ref_offset + len
      query_offset   = query_offset + len
    } else if (op == "I") {
      ref_start[i]   = ref_offset  # insertion point
      query_start[i] = query_offset
      query_end[i]   = query_offset + len - 1L
      query_offset   = query_offset + len
    } else if (op %in% c("D", "N")) {
      ref_start[i] = ref_offset
      ref_end[i]   = ref_offset + len - 1L
      ref_offset   = ref_offset + len
    } else if (op == "S") {
      query_start[i] = query_offset
      query_end[i]   = query_offset + len - 1L
      query_offset   = query_offset + len
    } else if (op == "H") {
      # Hard clip: consumes neither reference nor query
    }
  }

  data.frame(
    type        = type,
    ref_start   = ref_start,
    ref_end     = ref_end,
    query_start = query_start,
    query_end   = query_end,
    length      = op_length,
    stringsAsFactors = FALSE
  )
}

#' Compute reference-space width from a CIGAR string
#'
#' Vectorised over a character vector of CIGAR strings.  For each CIGAR,
#' sums the lengths of operations that consume reference bases
#' (M, =, X, D, N).
#'
#' @param cigar Character vector of CIGAR strings.
#'
#' @return Integer vector of reference-space widths.
#'
#' @keywords internal
cigar_ref_width = function(cigar) {
  vapply(cigar, function(cig) {
    if (is.na(cig) || cig == "*") return(0L)
    parsed_cigar = split_cigar(cig)
    sum(parsed_cigar$lens[parsed_cigar$ops %in% c("M", "=", "X", "D", "N")])
  }, integer(1L), USE.NAMES = FALSE)
}

#' Detect which side(s) of a read are soft/hard clipped
#'
#' Vectorised over a character vector of CIGAR strings.  Checks whether
#' the first and/or last CIGAR operation is S or H.
#'
#' @param cigar Character vector of CIGAR strings.
#'
#' @return Character vector with values `"left"`, `"right"`, `"both"`,
#'   or `NA_character_`.
#'
#' @keywords internal
detect_clip_side = function(cigar) {
  vapply(cigar, function(cig) {
    if (is.na(cig) || cig == "*") return(NA_character_)
    ops   = split_cigar(cig)$ops
    left  = ops[1] %in% c("S", "H")
    right = ops[length(ops)] %in% c("S", "H")
    if (left && right) "both"
    else if (left)      "left"
    else if (right)     "right"
    else                NA_character_
  }, character(1L), USE.NAMES = FALSE)
}

# --- Supplementary-alignment partners ----------------------------------------
#
# A chimeric read is split over several alignments: the record being read and
# the entries of its SA tag. Each partner joins this alignment at one end of
# its aligned part of the read, and that end lies on one reference flank.
# `clip_side` cannot tell which: adapter and quality trimming soft-clip both
# ends of most long reads, so it is "both" even for a read with one partner.

# Where an alignment sits on the read as sequenced: 0-based first (`start`)
# and last (`end`) aligned query base and the read length (`qlen`). Hard clips
# count, so a primary's soft-clipped CIGAR and its supplementary's hard-clipped
# one describe the same read. A reverse-strand record is stored
# reverse-complemented, so its trailing clip is the read-5' offset. NULL for a
# missing or malformed CIGAR, or one without aligned query bases.
.query_extent = function(cigar, strand) {
  if (length(cigar) != 1L || is.na(cigar) ||
      !grepl("^([0-9]+[MIDNSHP=X])+$", cigar)) {
    return(NULL)
  }
  parsed = split_cigar(cigar)
  ops  = parsed$ops
  lens = parsed$lens
  clip = ops %in% c("S", "H")
  # Leading and trailing clips (an H may sit outside an S on the same end).
  n_lead  = match(FALSE, clip, nomatch = length(ops) + 1L) - 1L
  n_trail = match(FALSE, rev(clip), nomatch = length(ops) + 1L) - 1L
  lead  = sum(lens[seq_len(n_lead)])
  trail = sum(rev(lens)[seq_len(n_trail)])
  qlen  = sum(lens[ops %in% c("M", "I", "S", "=", "X", "H")])
  aln   = qlen - lead - trail
  if (aln <= 0L) return(NULL)

  start = if (identical(strand, "-")) trail else lead
  list(start = start, end = start + aln - 1L, qlen = qlen)
}

# Last reference base of alignments starting at `pos` with CIGAR `cigar`
# (vectorised): `pos + cigar_ref_width(cigar) - 1`, NA for a malformed CIGAR or
# one that covers no reference base.
.cigar_ref_end = function(pos, cigar) {
  valid = !is.na(cigar) & grepl("^([0-9]+[MIDNSHP=X])+$", cigar)
  width = integer(length(cigar))
  width[valid] = cigar_ref_width(cigar[valid])
  ok = valid & width > 0L & !is.na(pos)
  end = rep(NA_integer_, length(cigar))
  end[ok] = as.integer(pos[ok]) + width[ok] - 1L
  end
}

# The reference flank ("left" / "right") of this alignment where each SA entry
# joins it. Returns one row per parseable SA entry: `rname`, `pos`, `end` (the
# entry's last reference base, NA for an unparseable SA CIGAR), `side` (NA
# when it cannot be told) and `gap`, the distance in read space between this
# alignment's end and the partner (Inf when unknown); per flank the entry with
# the smallest gap is the one adjacent to the junction.
#
# A partner can only join at a clipped end. With exactly one clipped end that
# end is the side of every entry. With both ends clipped the entry is placed
# on the read-as-sequenced axis (.query_extent()): downstream of this
# alignment in read space means at its read-3' end, which is the reference
# right flank on the plus strand and the left flank on the minus strand. An
# entry that is neither clearly downstream nor upstream (it contains, or is
# contained in, this alignment), describes a read of another length, or has
# an unparseable CIGAR, gets NA. An alignment without clipped ends gets NA
# for every entry.
.sa_partner_sides = function(cigar, strand, sa_string) {
  entries = parse_sa_tag(sa_string)
  n = nrow(entries)
  out = data.frame(
    rname = entries$rname,
    pos   = entries$pos,
    end   = .cigar_ref_end(entries$pos, entries$cigar),
    side  = rep(NA_character_, n),
    gap   = rep(Inf, n),
    stringsAsFactors = FALSE
  )
  clipped = detect_clip_side(cigar)
  if (n == 0L || is.na(clipped)) return(out)

  three_prime = if (identical(strand, "-")) "left" else "right"
  five_prime  = if (three_prime == "right") "left" else "right"
  this = .query_extent(cigar, strand)
  if (!is.null(this)) {
    for (i in seq_len(n)) {
      ext = .query_extent(entries$cigar[i], entries$strand[i])
      # A different read length (e.g. an SA CIGAR without its clips) is not
      # on the same axis.
      if (is.null(ext) || ext$qlen != this$qlen) next
      if (ext$start > this$start && ext$end > this$end) {
        out$side[i] = three_prime
        out$gap[i]  = ext$start - this$end
      } else if (ext$start < this$start && ext$end < this$end) {
        out$side[i] = five_prime
        out$gap[i]  = this$start - ext$end
      }
    }
  }

  if (clipped != "both") {
    # SA CIGARs are sometimes abbreviated (no clips), which puts them on a
    # different axis; the one clipped end decides. A read-space distance is
    # kept only where it agrees.
    out$gap[!(out$side %in% clipped)] = Inf
    out$side = rep(clipped, n)
  }
  out
}

# The supplementary-alignment columns of `$reads`, one row per alignment:
# `sa_chrom` / `sa_pos` / `sa_end` (the first SA entry, whatever its side:
# chromosome, POS and last reference base), `sa_side` ("left", "right",
# "both" or NA: the flanks where a partner joins) and the partner on each
# flank, `sa_chrom_left` / `sa_pos_left` / `sa_end_left` and `sa_chrom_right` /
# `sa_pos_right` / `sa_end_right` (the entry nearest in read space, else the
# first one on that flank). An `sa_end*` is NA when the SA entry's CIGAR cannot
# be parsed. `sa_tags` is the SA tag per alignment (NA when absent), or NULL.
.sa_columns = function(cigar, strand, sa_tags) {
  n = length(cigar)
  out = data.frame(
    sa_chrom       = rep(NA_character_, n),
    sa_pos         = rep(NA_integer_, n),
    sa_end         = rep(NA_integer_, n),
    sa_side        = rep(NA_character_, n),
    sa_chrom_left  = rep(NA_character_, n),
    sa_pos_left    = rep(NA_integer_, n),
    sa_end_left    = rep(NA_integer_, n),
    sa_chrom_right = rep(NA_character_, n),
    sa_pos_right   = rep(NA_integer_, n),
    sa_end_right   = rep(NA_integer_, n),
    stringsAsFactors = FALSE
  )
  if (is.null(sa_tags) || n == 0L) return(out)

  for (i in which(!is.na(sa_tags))) {
    sided = .sa_partner_sides(cigar[i], strand[i], sa_tags[[i]])
    if (nrow(sided) == 0L) next
    out$sa_chrom[i] = sided$rname[1L]
    out$sa_pos[i]   = sided$pos[1L]
    out$sa_end[i]   = sided$end[1L]
    for (side in c("left", "right")) {
      rows = which(sided$side %in% side)
      if (length(rows) == 0L) next
      b = rows[which.min(sided$gap[rows])]  # ties (all Inf): the first
      out[[paste0("sa_chrom_", side)]][i] = sided$rname[b]
      out[[paste0("sa_pos_", side)]][i]   = sided$pos[b]
      out[[paste0("sa_end_", side)]][i]   = sided$end[b]
    }
  }

  has_left  = !is.na(out$sa_chrom_left)
  has_right = !is.na(out$sa_chrom_right)
  out$sa_side[has_left]  = "left"
  out$sa_side[has_right] = "right"
  out$sa_side[has_left & has_right] = "both"
  out
}

# `reads` with the marker columns `sa_side` and `sa_chrom_left` /
# `sa_pos_left` / `sa_chrom_right` / `sa_pos_right` present. Objects from
# read_methylation() already have them; for hand-built objects and ones saved
# by ggmethylation < 0.6.0 they are back-filled silently with the old sides:
# the clipped end(s) (`clip_side`), or the arrowhead end when `clip_side` is NA
# or absent, each with partner `sa_chrom` / `sa_pos` (and `sa_end` into
# `sa_end_left` / `sa_end_right`, only when `sa_end` is there: objects without
# it keep matching BNDs by POS alone). Idempotent; `reads` without `sa_chrom`
# or `sa_side` is returned unchanged (no markers).
.with_sa_sides = function(reads) {
  if (!("sa_side" %in% names(reads))) {
    if (!("sa_chrom" %in% names(reads))) return(reads)
    n = nrow(reads)
    clip = if ("clip_side" %in% names(reads)) reads$clip_side else rep(NA_character_, n)
    minus = if ("strand" %in% names(reads)) reads$strand %in% "-" else rep(FALSE, n)
    arrow = ifelse(minus, "left", "right")
    reads$sa_side = ifelse(is.na(reads$sa_chrom), NA_character_,
                           ifelse(is.na(clip), arrow, clip))
  }
  chrom = if ("sa_chrom" %in% names(reads)) reads$sa_chrom else rep(NA_character_, nrow(reads))
  pos   = if ("sa_pos" %in% names(reads)) reads$sa_pos else rep(NA_integer_, nrow(reads))
  for (side in c("left", "right")) {
    on_side = reads$sa_side %in% c(side, "both")
    chrom_col = paste0("sa_chrom_", side)
    pos_col   = paste0("sa_pos_", side)
    if (!(chrom_col %in% names(reads))) {
      reads[[chrom_col]] = ifelse(on_side, chrom, NA_character_)
    }
    if (!(pos_col %in% names(reads))) {
      reads[[pos_col]] = ifelse(on_side, as.integer(pos), NA_integer_)
    }
    end_col = paste0("sa_end_", side)
    if ("sa_end" %in% names(reads) && !(end_col %in% names(reads))) {
      reads[[end_col]] = ifelse(on_side, as.integer(reads$sa_end), NA_integer_)
    }
  }
  reads
}

# The SA partner chromosomes that get a marker (legend levels).
.sa_marker_levels = function(reads) {
  reads = .with_sa_sides(reads)
  .group_levels(c(reads$sa_chrom_left, reads$sa_chrom_right))
}

#' Convert a region string to a GRanges object
#'
#' Wraps [parse_region()] and constructs a [GenomicRanges::GRanges] from the
#' result.
#'
#' @param region Character. A genomic region string, e.g. `"chr1:1000-2000"`.
#'
#' @return A [GenomicRanges::GRanges] object with one range.
#'
#' @keywords internal
region_to_granges = function(region) {
  parsed = parse_region(region)
  GenomicRanges::GRanges(
    seqnames = parsed$chrom,
    ranges   = IRanges::IRanges(start = parsed$start, end = parsed$end)
  )
}

# Per-read mean modification probability, aligned to `read_names` (NA for reads
# without sites). NB: tapply() output is indexed by read name.
.read_mean_mod_prob = function(sites, read_names) {
  if (is.null(sites) || nrow(sites) == 0L) return(rep(NA_real_, length(read_names)))
  means = tapply(sites$mod_prob, sites$read_name, mean, na.rm = TRUE)
  as.numeric(means[read_names])
}

# `.data$<col>` as an expression, exactly as a literal aes(.data$group) would
# be written, for building aes() mappings from a column name.
.data_col = function(col) rlang::call2("$", quote(.data), rlang::sym(col))
