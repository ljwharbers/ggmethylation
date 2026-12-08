#' Read methylation data from a modBAM file
#'
#' Parses a BAM file with MM/ML tags and extracts base modification data for
#' a given genomic region. This is the main entry point for data extraction
#' (Layer 1 of the package).
#'
#' Secondary alignments (FLAG 0x100) are never read. QC-fail (0x200) and
#' duplicate (0x400) alignments are skipped unless `include_qc_fail` or
#' `include_duplicates` is `TRUE`. Supplementary alignments (0x800) are kept.
#'
#' MM/ML tags are parsed as described in the SAM specification (see the
#' Details of the internal `parse_mm_ml()`), with one deliberate deviation:
#' an MM entry without a `?` or `.` flag is treated like `?` (unlisted bases
#' are not reported), because older basecallers that write no flag list only
#' CpG sites. `implicit_unmodified` is the opt-in exception, per code: for
#' m6A from callers that list only the bases they call modified (e.g. PacBio
#' Fiber-seq from fibertools, which writes `A+a` and `T-a` without a flag).
#' A read whose MM/ML tags are malformed or inconsistent with its
#' sequence (wrong number of ML values, unparseable skip counts, an `MN` tag
#' that differs from the SEQ length, a hard-clipped alignment without an `MN`
#' tag, ...) is kept in `$reads` without any calls; a single warning reports
#' how many reads were affected. Hard-clipped alignments (often supplementary
#' alignments, which minimap2 hard-clips by default) keep their calls only
#' when they carry an `MN` tag equal to the length of their clipped SEQ,
#' because without it the calls may be placed on the wrong bases.
#'
#' @param bam Character. Path to one BAM file containing MM/ML modification
#'   tags, indexed with a `.bai` or `.csi` index.
#' @param region Character. Genomic region string, e.g. `"chr1:1000-2000"`.
#'   The string is split at its last colon, so contig names containing colons
#'   are allowed. A contig that is not in the BAM header is an error (check
#'   the naming, e.g. `chr1` vs `1`); a region without reads gives a warning
#'   and an empty object.
#' @param mod_code Character vector. Modification code(s) from the MM tag
#'   (default `"m"` for 5-methylcytosine), without `NA` or empty strings; a
#'   numeric ChEBI code is given as a string (e.g. `"76792"`). A factor is
#'   taken as its labels; repeated codes are dropped.
#' @param group_tag Character or NULL. Two-character BAM tag used to group
#'   reads (e.g. `"HP"` for haplotype, `"RG"` for read group). NULL disables
#'   grouping.
#'   If no read in the region carries the tag, a warning is given and the
#'   data are returned ungrouped (`group_tag` is `NULL` and there is no
#'   `group` column).
#' @param snv `NULL`, or a list `list(position =, ref =, alt =)` to group reads
#'   by the base they carry at an SNV instead of by a BAM tag: reads with the
#'   `ref` base form group `"REF"`, reads with `alt` form `"ALT"`, and all
#'   other reads are dropped. `ref` and `alt` must be different bases from
#'   A, C, G, T and `position` must be a whole number inside `region`.
#'   Cannot be combined with `group_tag`.
#' @param max_reads Integer. Maximum number of reads to return (default 200):
#'   a whole number >= 1, or `Inf` for no cap. If more reads overlap the
#'   region, a random subset is kept (see `seed`).
#' @param per_group_downsample Logical. When `TRUE` and grouping is active
#'   (via `group_tag` or `snv`), the `max_reads` cap is applied
#'   independently per group, and reads without a group (`NA`, e.g.
#'   unphased reads) are **dropped** (with a warning and an empty object when
#'   no read with a group is left). When `FALSE` (default), one global cap
#'   is applied to all reads.
#' @param min_mapq Integer. Minimum mapping quality (MAPQ) threshold, a
#'   whole number >= 0 (default \code{0L}, no filtering). Reads with MAPQ below this value,
#'   or with missing MAPQ, are excluded before MM/ML parsing.
#' @param strand_filter Character vector or `NULL`. Which strands to include.
#'   One or both of \code{"+"} and \code{"-"} (default \code{c("+", "-")},
#'   both strands); `NULL` also means both strands. Use \code{"+"} or
#'   \code{"-"} alone to restrict to a single strand. Anything else (another
#'   value, `NA`, an empty vector) is an error.
#' @param min_read_length Integer. Minimum read length in reference-space
#'   base pairs, a whole number >= 0 (default \code{0L}, no filtering). Reads shorter than this
#'   value are excluded before MM/ML parsing.
#' @param drop_na_group Logical. When `TRUE` and `group_tag` is set, reads
#'   where the tag is absent (i.e. group is `NA`) are removed before
#'   downsampling. Default `FALSE` preserves the existing behaviour of keeping
#'   unphased reads in the data.
#' @param include_duplicates Logical. When `TRUE`, alignments flagged as PCR
#'   or optical duplicates (FLAG 0x400) are read too. Default `FALSE` skips
#'   them.
#' @param include_qc_fail Logical. When `TRUE`, alignments flagged as not
#'   passing quality controls (FLAG 0x200) are read too. Default `FALSE`
#'   skips them.
#' @param seed `NULL` (default) or a single whole number in the integer
#'   range (`abs(seed) <= .Machine$integer.max`). When given, downsampling
#'   uses `set.seed(seed)` so the same reads are picked on every call, and the
#'   caller's random number stream is restored afterwards. With `NULL`,
#'   downsampling draws from the current random number stream.
#' @param implicit_unmodified `NULL` (default) or a character vector of
#'   modification codes, each one of `mod_code`. For these codes every
#'   canonical base a read's MM entry does not list is reported as
#'   unmodified (`mod_prob = 0`), as the MM `.` flag does, whatever the
#'   entry's flag: it overrides `?` and a missing flag too. Use it for
#'   callers that list only the bases they call modified, such as
#'   fibertools `ft predict-m6a` (`mod_code = "a", implicit_unmodified =
#'   "a"`): without it `$sites` holds only those calls, so a per-read mean
#'   or smooth line is close to 1 everywhere. It is per code because the
#'   right choice differs between codes: the same switch on 5mC (`"m"`)
#'   would report every non-CpG C as unmodified. Only bases with a
#'   reference position in the region are added (none inside insertions or
#'   clips), and a read without an MM entry for the code gets none. As with
#'   the `.` flag, bases inside insertions get no zero rows, so in
#'   [plot_insertion_locus()] the inserted block shows only the listed calls
#'   while the flanks show the rate. Both
#'   entries of a two-strand code (`A+a` and `T-a`) are filled, each on its
#'   own base. The cost is one row in `$sites` per canonical base: for a
#'   two-strand m6A code one row per A and T, about 570 rows per read per
#'   kb of region on human reads (A and T are about 59% of the genome),
#'   against about 50 calls per kb without it on PacBio Fiber-seq. A per-read mean or a smooth line
#'   over such a code is then a rate per A/T base (close to the fraction of
#'   A/T bases called modified), not the mean probability of the calls.
#'   Stored as `$implicit_unmodified` and reported by `print()` and
#'   `summary()`.
#'
#' @return A `methylation_data` object (S3 list) with elements:
#'   \describe{
#'     \item{reads}{Data.frame with one row per read and columns `read_name`,
#'       `start`, `end`, `bam_pos` (alignment start, equal to the BAM POS
#'       field), `bam_end` (alignment end: last reference base covered by the
#'       CIGAR), `strand`, `is_supplementary` (logical), `sa_chrom`, `sa_pos`
#'       and `sa_end` (the first entry of the SA tag: chr, its POS and its
#'       last reference base from the entry's CIGAR; NA without an SA tag,
#'       `sa_end` also NA when the SA CIGAR cannot be parsed), `clip_side`
#'       (chr: `"left"`, `"right"`, `"both"`, or NA: which ends of the CIGAR
#'       are soft or hard clipped), `sa_side` (chr: `"left"`, `"right"`,
#'       `"both"`, or NA: the reference flank(s) where a supplementary
#'       partner joins this alignment), `sa_chrom_left` / `sa_pos_left` /
#'       `sa_end_left` and `sa_chrom_right` / `sa_pos_right` /
#'       `sa_end_right` (the partner on each flank, NA when that flank has
#'       none), and optionally `group`. Both ends of a partner are kept
#'       because a VCF breakend's mate piece may start or end at the mate
#'       position (see the BND overlay of [plot_methylation()]).
#'       `start` and `end` are clipped to the queried region; `bam_pos` and
#'       `bam_end` keep the full alignment span, which may extend beyond it.
#'       `clip_side` is not where a partner is: adapter and quality trimming
#'       clip both ends of most long reads. `sa_side` places the alignment
#'       and each SA entry on the read as sequenced (hard clips included):
#'       a partner downstream in the read joins at the read's 3' end, the
#'       right flank on the plus strand and the left flank on the minus
#'       strand. When only one end is clipped, that end is the side. A
#'       partner that cannot be placed (on an unclipped alignment, or, with
#'       both ends clipped, an SA entry that contains or is contained in
#'       this alignment in the read, or whose CIGAR gives another read
#'       length) has no side; a partner that only partly overlaps this
#'       alignment at the junction, as chimeric alignments often do, is
#'       placed as usual. A partner without a side still
#'       counts for `sa_chrom` / `sa_pos` when it is the first entry. With
#'       several partners on one flank, the one nearest in the read is
#'       recorded.}
#'     \item{sites}{Data.frame with one row per read per modification call
#'       and columns `position`, `mod_prob`, `read_name`, `mod_code`, and
#'       optionally `group`.}
#'     \item{region}{A [GenomicRanges::GRanges] object for the queried region.}
#'     \item{mod_code}{The modification code(s) used.}
#'     \item{group_tag}{The grouping tag used, or `NULL`.}
#'     \item{snv_position}{The SNV position used for grouping, or `NULL`.}
#'     \item{implicit_unmodified}{The codes whose unlisted bases were counted
#'       as unmodified (see `implicit_unmodified`); only present when that
#'       argument was given, so `$implicit_unmodified` is `NULL` otherwise.}
#'     \item{sequences}{Named character vector of read sequences, keyed by
#'       `read_name`. Used internally by [plot_methylation()] for variant
#'       overlay.}
#'     \item{cigars}{Named character vector of CIGAR strings, keyed by
#'       `read_name`. Used internally for CIGAR feature decomposition.}
#'     \item{cigar_features}{Data.frame of structural CIGAR features (type,
#'       ref_start, ref_end, query_start, query_end, length, read_name) for
#'       insertions (`"I"`), deletions (`"D"`), and skipped regions (`"N"`).}
#'     \item{insertion_sites}{Data.frame of modification calls that fall on
#'       inserted bases (no reference coordinate). Columns: `read_name`,
#'       `ref_anchor` (reference position the insertion sits before),
#'       `query_pos` (1-based position in the read sequence), `ins_offset`
#'       (1-based position within the insertion), `ins_length`, `mod_prob`,
#'       `mod_code`, and optionally `group`. Zero rows when no insertions
#'       carry modification calls.}
#'   }
#'   A warning is given when no read in the region carries MM/ML tags
#'   (mentioning legacy `Mm`/`Ml` tags if those are present instead), and
#'   when a requested `mod_code` appears in no MM tag.
#'
#' @examples
#' # A small synthetic modBAM shipped with the package
#' bam = system.file("extdata", "synthetic.bam", package = "ggmethylation")
#'
#' # 5mC calls of every read in the region
#' md = read_methylation(bam, "chr1:1000-7000")
#' md
#' head(md$sites)
#'
#' # 5mC and 5hmC, reads grouped by haplotype (HP tag), downsampled to 40
#' # reads; `seed` picks the same reads on every run
#' md_hp = read_methylation(bam, "chr1:1000-7000", mod_code = c("m", "h"),
#'                          group_tag = "HP", max_reads = 40, seed = 1)
#' md_hp
#'
#' # Group reads by the base they carry at an A>G SNV instead
#' md_snv = read_methylation(bam, "chr1:1000-7000",
#'                           snv = list(position = 3000, ref = "A", alt = "G"))
#' table(md_snv$reads$group)
#'
#' @export
read_methylation = function(bam, region, mod_code = "m", group_tag = NULL,
                             snv = NULL, max_reads = 200L,
                             per_group_downsample = FALSE,
                             min_mapq = 0L,
                             strand_filter = c("+", "-"),
                             min_read_length = 0L,
                             drop_na_group = FALSE,
                             include_duplicates = FALSE,
                             include_qc_fail = FALSE,
                             seed = NULL,
                             implicit_unmodified = NULL) {
  # --- 1. Validate inputs ---
  if (is.factor(mod_code)) mod_code = as.character(mod_code)
  mod_code = unique(.check_character(mod_code, "mod_code"))  # drop accidental duplicates
  if (is.factor(implicit_unmodified)) implicit_unmodified = as.character(implicit_unmodified)
  implicit_unmodified = .check_character(implicit_unmodified, "implicit_unmodified",
                                         choices = mod_code, allow_null = TRUE)
  # In `mod_code` order, without duplicates.
  if (!is.null(implicit_unmodified)) {
    implicit_unmodified = mod_code[mod_code %in% implicit_unmodified]
  }

  .check_string(bam, "bam")
  if (!is.null(group_tag)) {
    .check_string(group_tag, "group_tag")
    if (!grepl("^[A-Za-z][A-Za-z0-9]$", group_tag)) {
      stop("`group_tag` must be a two-character SAM tag name such as \"HP\" or ",
           "\"RG\" (a letter followed by a letter or digit), not \"", group_tag, "\".",
           call. = FALSE)
    }
  }
  if (!is.null(group_tag) && !is.null(snv)) {
    stop("`group_tag` and `snv` are mutually exclusive.", call. = FALSE)
  }
  strand_filter = .check_character(strand_filter, "strand_filter", choices = c("+", "-"),
                                   allow_null = TRUE)
  strand_filter = if (is.null(strand_filter)) c("+", "-") else unique(strand_filter)
  max_reads = .check_number(max_reads, "max_reads", min = 1, whole = TRUE,
                            allow_inf = TRUE)
  int_max = .Machine$integer.max
  min_mapq = .check_number(min_mapq, "min_mapq", min = 0, max = int_max, whole = TRUE)
  min_read_length = .check_number(min_read_length, "min_read_length", min = 0,
                                  max = int_max, whole = TRUE)
  .check_flag(per_group_downsample, "per_group_downsample")
  .check_flag(drop_na_group, "drop_na_group")
  .check_flag(include_duplicates, "include_duplicates")
  .check_flag(include_qc_fail, "include_qc_fail")
  if (!is.null(seed)) {
    seed = .check_number(seed, "seed", min = -int_max, max = int_max, whole = TRUE)
  }
  gr = region_to_granges(region)
  snv = .check_snv(snv, gr)
  validate_bam_index(bam)
  .check_bam_contig(bam, as.character(GenomicRanges::seqnames(gr)))
  # An `snv` request is reported as group tag "SNV", even when no read is left.
  result_tag = if (is.null(snv)) group_tag else "SNV"

  # --- 2. Query the BAM ---
  # Secondary alignments are always skipped, QC-fail and duplicate ones unless
  # asked for (NA = no filter on that flag); supplementary alignments are kept
  # (the package draws them and their SA partners).
  param = Rsamtools::ScanBamParam(
    which = gr,
    what  = c("qname", "flag", "pos", "cigar", "strand", "seq", "mapq"),
    tag   = unique(c("MM", "ML", "MN", "Mm", "Ml", "SA", group_tag)),
    flag  = Rsamtools::scanBamFlag(
      isSecondaryAlignment        = FALSE,
      isNotPassingQualityControls = if (include_qc_fail) NA else FALSE,
      isDuplicate                 = if (include_duplicates) NA else FALSE
    )
  )
  bam_data = Rsamtools::scanBam(bam, param = param)[[1]]
  if (length(bam_data$qname) == 0L) {
    # e.g. "secondary, QC-fail and duplicate" or just "secondary"
    kinds = c("secondary", if (!include_qc_fail) "QC-fail",
              if (!include_duplicates) "duplicate")
    n_kinds = length(kinds)
    if (n_kinds > 1L) {
      kinds = paste(paste(kinds[-n_kinds], collapse = ", "), "and", kinds[n_kinds])
    }
    warning("No reads found in region '", region, "' (", kinds,
            " alignments are not counted).", call. = FALSE)
    return(empty_methylation_data(gr, mod_code, result_tag, snv$position,
                                  implicit_unmodified))
  }
  .check_mm_tags(bam_data, mod_code)

  # `reads$.idx` maps each row back to its record in `bam_data`, so reads can
  # be filtered freely; it is dropped before returning.
  reads = .bam_reads(bam_data)

  # --- 3. Grouping by BAM tag ---
  if (!is.null(group_tag)) {
    group_values = bam_data$tag[[group_tag]]
    if (is.null(group_values) || all(is.na(group_values))) {
      warning(
        "Group tag '", group_tag, "' not found in any read. ",
        "Ignoring grouping.", call. = FALSE
      )
      group_tag = result_tag = NULL
    } else {
      reads$group = as.character(group_values)
      if (isTRUE(drop_na_group)) reads = reads[!is.na(reads$group), , drop = FALSE]
    }
  }

  # --- 4. Read-level filters ---
  reads = .filter_reads(reads, bam_data, min_mapq, strand_filter, min_read_length)
  if (nrow(reads) == 0L) {
    warning("No reads remain after applying filters.", call. = FALSE)
    return(empty_methylation_data(gr, mod_code, result_tag, snv$position,
                                  implicit_unmodified))
  }

  # --- 5. Grouping by SNV genotype ---
  if (!is.null(snv)) {
    reads$group = .snv_genotype(bam_data, reads$.idx, snv$position, snv$ref, snv$alt)
    reads = reads[!is.na(reads$group), , drop = FALSE]
    if (nrow(reads) == 0L) {
      warning("No reads carry REF or ALT at SNV position ", snv$position, ".",
              call. = FALSE)
      return(empty_methylation_data(gr, mod_code, "SNV", snv$position,
                                    implicit_unmodified))
    }
    group_tag = "SNV"
  }

  # --- 6. Downsample ---
  per_group = per_group_downsample && !is.null(group_tag)
  reads = .with_seed(seed, .downsample_reads(reads, max_reads, per_group = per_group))
  rownames(reads) = NULL
  if (nrow(reads) == 0L) {
    # Only per-group downsampling can empty the table: it drops reads
    # without a group.
    warning("No reads with a group remain for `per_group_downsample = TRUE`, ",
            "which drops reads without a group.", call. = FALSE)
    return(empty_methylation_data(gr, mod_code, result_tag, snv$position,
                                  implicit_unmodified))
  }

  # --- 7. Parse MM/ML tags and CIGARs ---
  parsed = .parse_read_mods(bam_data, reads, mod_code, implicit_unmodified)
  sites = parsed$sites
  insertion_sites = parsed$insertion_sites
  cigar_features = parsed$cigar_features
  if (!is.null(group_tag)) {
    sites$group = reads$group[match(sites$read_name, reads$read_name)]
    insertion_sites$group = reads$group[match(insertion_sites$read_name, reads$read_name)]
  }

  # --- 8. Restrict everything to the region ---
  region_start = GenomicRanges::start(gr)
  region_end   = GenomicRanges::end(gr)
  reads$start = pmax(reads$start, region_start)
  reads$end   = pmin(reads$end, region_end)

  in_region = function(df, keep) {
    df = df[keep, , drop = FALSE]
    rownames(df) = NULL
    df
  }
  sites = in_region(sites, sites$position >= region_start & sites$position <= region_end)
  insertion_sites = in_region(
    insertion_sites,
    insertion_sites$ref_anchor >= region_start & insertion_sites$ref_anchor <= region_end
  )
  # Features overlapping the region; insertions (no ref_end) are a point at
  # ref_start.
  feature_end = ifelse(is.na(cigar_features$ref_end), cigar_features$ref_start,
                       cigar_features$ref_end)
  cigar_features = in_region(
    cigar_features,
    is.na(cigar_features$ref_start) |
      (cigar_features$ref_start <= region_end & feature_end >= region_start)
  )

  # --- 9. Return methylation_data object ---
  # Sequences and CIGARs are kept for the variant overlay.
  sequences = stats::setNames(as.character(bam_data$seq[reads$.idx]), reads$read_name)
  cigars    = stats::setNames(bam_data$cigar[reads$.idx], reads$read_name)
  reads$.idx = NULL

  .new_methylation_data(
    reads = reads, sites = sites, insertion_sites = insertion_sites, region = gr,
    mod_code = mod_code, group_tag = group_tag, snv_position = snv$position,
    sequences = sequences, cigars = cigars, cigar_features = cigar_features,
    implicit_unmodified = implicit_unmodified
  )
}

# Validate the `snv` argument: NULL, or list(position =, ref =, alt =) with a
# single position and single-base alleles. With `gr`, the position must lie
# inside that region. Returns it with an integer position.
.check_snv = function(snv, gr = NULL) {
  if (is.null(snv)) return(NULL)
  snv = as.list(snv)
  ok = all(c("position", "ref", "alt") %in% names(snv)) &&
    all(lengths(snv[c("position", "ref", "alt")]) == 1L) &&
    is.character(snv$ref) && is.character(snv$alt) &&
    !anyNA(c(snv$ref, snv$alt)) &&
    all(nchar(c(snv$ref, snv$alt)) == 1L)
  if (!ok) {
    stop("`snv` must be list(position = <integer>, ref = <base>, alt = <base>), ",
         "e.g. list(position = 1500, ref = \"C\", alt = \"T\").", call. = FALSE)
  }
  ref = toupper(snv$ref)
  alt = toupper(snv$alt)
  if (!all(c(ref, alt) %in% c("A", "C", "G", "T"))) {
    stop("`snv$ref` and `snv$alt` must each be one of A, C, G or T.", call. = FALSE)
  }
  if (ref == alt) {
    stop("`snv$ref` and `snv$alt` must differ.", call. = FALSE)
  }
  position = .check_number(snv$position, "snv$position", min = 1,
                           max = .Machine$integer.max, whole = TRUE)
  if (!is.null(gr) &&
        (position < GenomicRanges::start(gr) || position > GenomicRanges::end(gr))) {
    stop("`snv$position` (", position, ") is outside the region ",
         as.character(GenomicRanges::seqnames(gr)), ":", GenomicRanges::start(gr), "-",
         GenomicRanges::end(gr), ".", call. = FALSE)
  }
  list(position = position, ref = snv$ref, alt = snv$alt)
}

# Stop when the region's contig is not among the BAM header's @SQ lines,
# naming it, listing the header's contigs and pointing at chr-prefix mixups.
.check_bam_contig = function(bam, chrom) {
  header = tryCatch(
    Rsamtools::scanBamHeader(bam, what = "targets")[[1L]],
    error = function(e) {
      stop("Failed to read the header of BAM file '", bam, "': ", conditionMessage(e),
           call. = FALSE)
    }
  )
  contigs = names(header$targets)
  if (chrom %in% contigs) return(invisible(NULL))
  alt = if (startsWith(chrom, "chr")) sub("^chr", "", chrom) else paste0("chr", chrom)
  stop(
    "Contig '", chrom, "' of `region` is not in the BAM header (contigs: ",
    .format_contigs(contigs), "). ",
    if (alt %in% contigs) {
      paste0("Did you mean '", alt, "'? ")
    },
    "Check the chromosome naming (e.g. 'chr1' vs '1').",
    call. = FALSE
  )
}

# Modification codes named in a character vector of MM tags (single-letter
# codes split apart; a numeric ChEBI code kept whole).
.mm_codes = function(mm) {
  mm = unique(mm[!is.na(mm)])
  specs = unique(sub(",.*$", "", trimws(unlist(strsplit(mm, ";", fixed = TRUE)))))
  codes = sub(.mm_entry_regex, "\\3", specs)
  codes = codes[codes != specs]
  unique(unlist(lapply(codes, function(cd) {
    if (grepl("^[0-9]+$", cd)) cd else strsplit(cd, "")[[1L]]
  })))
}

# Warn when no read carries MM/ML (pointing at legacy Mm/Ml tags when those
# are present instead) or when a requested code appears in no MM tag.
.check_mm_tags = function(bam_data, mod_code) {
  mm = bam_data$tag$MM
  if (is.null(mm) || all(is.na(mm))) {
    legacy = bam_data$tag$Mm
    has_legacy = !is.null(legacy) && any(!is.na(legacy))
    warning(
      "None of the ", length(bam_data$qname), " reads in the region carry MM/ML ",
      "base-modification tags",
      if (has_legacy) paste0(" (they carry legacy Mm/Ml tags instead, which are ",
                             "not read; rename them to MM/ML)"),
      ".", call. = FALSE
    )
    return(invisible(NULL))
  }
  present = .mm_codes(mm)
  missing = setdiff(mod_code, present)
  if (length(missing) > 0L) {
    warning(
      "Modification code(s) ", paste0("'", missing, "'", collapse = ", "),
      " not found in any MM tag in the region (codes present: ",
      if (length(present)) paste(present, collapse = ", ") else "none", ").",
      call. = FALSE
    )
  }
  invisible(NULL)
}

# Build the per-read table from a scanBam() result: coordinates, strand,
# supplementary flag, first SA partner, clip side and the SA partner per
# flank (.sa_columns()), plus `.idx` (row index into `bam_data`).
.bam_reads = function(bam_data) {
  bam_end = bam_data$pos + cigar_ref_width(bam_data$cigar) - 1L
  reads = data.frame(
    read_name = bam_data$qname,
    start     = bam_data$pos,
    end       = bam_end,
    bam_pos   = bam_data$pos,
    bam_end   = bam_end,
    strand    = as.character(bam_data$strand),
    stringsAsFactors = FALSE
  )
  reads$is_supplementary = bitwAnd(bam_data$flag, 0x800L) > 0L

  # SA partners: the first one (`sa_chrom`, `sa_pos`), then `clip_side` (raw
  # clipping, kept as is) and the flank(s) where a partner actually joins.
  sa = .sa_columns(bam_data$cigar, reads$strand, bam_data$tag[["SA"]])
  reads$sa_chrom  = sa$sa_chrom
  reads$sa_pos    = sa$sa_pos
  reads$sa_end    = sa$sa_end
  reads$clip_side = detect_clip_side(bam_data$cigar)
  sa_flanks = c("sa_side", "sa_chrom_left", "sa_pos_left", "sa_end_left",
                "sa_chrom_right", "sa_pos_right", "sa_end_right")
  reads[sa_flanks] = sa[sa_flanks]

  # When a primary and its supplementary alignment(s) both fall in the region
  # the qname repeats: the primary keeps its name, supplementary copies become
  # "<qname>_supp1", "<qname>_supp2", ...
  renamed = reads$is_supplementary &
    reads$read_name %in% reads$read_name[duplicated(reads$read_name)]
  if (any(renamed)) {
    nth = stats::ave(seq_along(reads$read_name)[renamed], reads$read_name[renamed],
                     FUN = seq_along)
    reads$read_name[renamed] = paste0(reads$read_name[renamed], "_supp", nth)
  }

  reads$.idx = seq_len(nrow(reads))
  reads
}

# Apply the MAPQ, strand and reference-length filters, warning when they
# remove more than half of the reads.
.filter_reads = function(reads, bam_data, min_mapq, strand_filter, min_read_length) {
  keep = rep(TRUE, nrow(reads))
  if (min_mapq > 0L) {
    mapq = bam_data$mapq[reads$.idx]
    keep = keep & !is.na(mapq) & mapq >= min_mapq
  }
  if (!setequal(strand_filter, c("+", "-"))) {
    keep = keep & reads$strand %in% strand_filter
  }
  if (min_read_length > 0L) {
    keep = keep & reads$bam_end - reads$bam_pos + 1L >= min_read_length
  }
  if (all(keep)) return(reads)

  n_removed = sum(!keep)
  if (n_removed / length(keep) > 0.5) {
    warning(sprintf(
      "%.0f%% of reads (%d/%d) were removed by filters (min_mapq=%d, strand_filter=c(%s), min_read_length=%d).",
      100 * n_removed / length(keep), n_removed, length(keep), min_mapq,
      paste(sprintf('"%s"', strand_filter), collapse = ", "),
      min_read_length
    ), call. = FALSE)
  }
  reads[keep, , drop = FALSE]
}

# "REF" / "ALT" / NA per read, from the base each read carries at `position`
# (rows `idx` of `bam_data`). The sequences are converted in one call; each
# read's CIGAR is walked by .ref_to_query().
.snv_genotype = function(bam_data, idx, position, ref_base, alt_base) {
  seqs = as.character(bam_data$seq[idx])
  q_pos = vapply(seq_along(idx), function(j) {
    .ref_to_query(bam_data$cigar[idx[j]], bam_data$pos[idx[j]], position)
  }, integer(1L))
  ok = !is.na(q_pos) & q_pos >= 1L & q_pos <= nchar(seqs)
  bases = rep(NA_character_, length(idx))
  bases[ok] = substring(seqs[ok], q_pos[ok], q_pos[ok])
  # "other" and a base that cannot be read are no group.
  unname(c(ref = "REF", alt = "ALT")[.classify_allele(bases, ref_base, alt_base)])
}

# Keep at most `max_reads` reads, sampled at random (in original order). With
# `per_group`, the cap applies to each non-NA group separately and reads
# without a group are dropped.
.downsample_reads = function(reads, max_reads, per_group = FALSE) {
  if (per_group) {
    groups = unique(reads$group[!is.na(reads$group)])
    keep = unlist(lapply(groups, function(g) {
      idx = which(reads$group == g)
      if (length(idx) > max_reads) idx = sort(sample(idx, max_reads))
      idx
    }), use.names = FALSE)
    return(reads[sort(keep), , drop = FALSE])
  }
  if (nrow(reads) > max_reads) {
    return(reads[sort(sample(nrow(reads), max_reads)), , drop = FALSE])
  }
  reads
}

# Parse every read's MM/ML tags and CIGAR. Each read's sequence, CIGAR and MM
# tag are parsed once and all requested codes extracted together. Reads whose
# tags are malformed keep no calls; one warning reports how many there were.
# Returns list(sites, insertion_sites, cigar_features), not yet restricted to
# the region. `implicit_unmodified` (codes, or NULL) is passed to .parse_mods().
.parse_read_mods = function(bam_data, reads, mod_code, implicit_unmodified = NULL) {
  implicit_unmodified = as.character(implicit_unmodified)
  n = nrow(reads)
  sites_list = ins_list = cigar_list = vector("list", n)
  skipped = character(0)   # reason, named by read
  mm_all = bam_data$tag$MM
  ml_all = bam_data$tag$ML
  mn_all = bam_data$tag$MN

  for (j in seq_len(n)) {
    i         = reads$.idx[j]
    read_name = reads$read_name[j]
    dc        = decompose_cigar(bam_data$cigar[i], bam_data$pos[i])

    parsed = tryCatch(
      .parse_mods(
        seq       = as.character(bam_data$seq[[i]]),
        mm_tag    = if (is.null(mm_all)) NA_character_ else mm_all[i],
        ml_tag    = ml_all[[i]],
        mod_codes = mod_code,
        strand    = reads$strand[j],
        cigar     = bam_data$cigar[i],
        pos       = bam_data$pos[i],
        mn        = if (is.null(mn_all)) NULL else mn_all[i],
        dc        = dc,
        implicit_unmodified = implicit_unmodified
      ),
      ggmethylation_malformed_mm = function(e) e
    )
    if (inherits(parsed, "ggmethylation_malformed_mm")) {
      skipped[read_name] = conditionMessage(parsed)
    } else {
      s = parsed$sites
      sites_list[[j]] = data.frame(
        position  = s$position,
        mod_prob  = s$mod_prob,
        read_name = rep(read_name, nrow(s)),
        mod_code  = s$mod_code,
        stringsAsFactors = FALSE
      )
      ins_list[[j]] = .anchor_insertion_sites(parsed$insertion_sites, dc, read_name)
    }

    dc = dc[dc$type %in% c("I", "D", "N"), , drop = FALSE]
    dc$read_name = rep(read_name, nrow(dc))
    cigar_list[[j]] = dc
  }

  if (length(skipped) > 0L) {
    n_hard = sum(grepl("is hard-clipped and has no MN tag", skipped, fixed = TRUE))
    warning(sprintf(
      "Skipped the modification calls of %d read(s) with malformed or inconsistent MM/ML tags%s (e.g. %s: %s).",
      length(skipped),
      if (n_hard > 0L) sprintf(", %d of them hard-clipped without an MN tag", n_hard) else "",
      names(skipped)[1L], skipped[[1L]]
    ), call. = FALSE)
  }

  bind = function(pieces, empty) {
    out = do.call(rbind, c(list(empty), pieces))
    rownames(out) = NULL
    out
  }
  list(
    sites           = bind(sites_list, .empty_sites()),
    insertion_sites = bind(ins_list, .empty_insertion_sites()),
    cigar_features  = bind(cigar_list, .empty_cigar_features())
  )
}

# Attach each inserted-base call (query_pos, mod_prob, mod_code, ins_op from
# .parse_mods()) to the CIGAR `I` operation it sits in (row `ins_op` of `dc`):
# the reference anchor, insertion length and 1-based offset within it.
.anchor_insertion_sites = function(ins, dc, read_name) {
  if (nrow(ins) == 0L) return(.empty_insertion_sites())
  op = ins$ins_op
  data.frame(
    read_name  = read_name,
    ref_anchor = dc$ref_start[op],
    query_pos  = ins$query_pos,
    ins_offset = ins$query_pos - dc$query_start[op] + 1L,
    ins_length = dc$length[op],
    mod_prob   = ins$mod_prob,
    mod_code   = ins$mod_code,
    stringsAsFactors = FALSE
  )
}

# Zero-row templates for the methylation_data tables.
.empty_reads = function() {
  data.frame(
    read_name        = character(0L),
    start            = integer(0L),
    end              = integer(0L),
    bam_pos          = integer(0L),
    bam_end          = integer(0L),
    strand           = character(0L),
    is_supplementary = logical(0L),
    sa_chrom         = character(0L),
    sa_pos           = integer(0L),
    sa_end           = integer(0L),
    clip_side        = character(0L),
    sa_side          = character(0L),
    sa_chrom_left    = character(0L),
    sa_pos_left      = integer(0L),
    sa_end_left      = integer(0L),
    sa_chrom_right   = character(0L),
    sa_pos_right     = integer(0L),
    sa_end_right     = integer(0L),
    stringsAsFactors = FALSE
  )
}

.empty_sites = function() {
  data.frame(
    position  = integer(0L),
    mod_prob  = numeric(0L),
    read_name = character(0L),
    mod_code  = character(0L),
    stringsAsFactors = FALSE
  )
}

.empty_insertion_sites = function() {
  data.frame(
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

.empty_cigar_features = function() {
  data.frame(
    type        = character(0L),
    ref_start   = integer(0L),
    ref_end     = integer(0L),
    query_start = integer(0L),
    query_end   = integer(0L),
    length      = integer(0L),
    read_name   = character(0L),
    stringsAsFactors = FALSE
  )
}

# `implicit_unmodified` becomes an element only when set, so an object read
# without it is the same as one made before the option existed (and
# `x$implicit_unmodified` is NULL for both).
.new_methylation_data = function(reads, sites, insertion_sites, region, mod_code,
                                 group_tag, snv_position, sequences, cigars,
                                 cigar_features, implicit_unmodified = NULL) {
  x = list(
    reads           = reads,
    sites           = sites,
    insertion_sites = insertion_sites,
    region          = region,
    mod_code        = mod_code,
    group_tag       = group_tag,
    snv_position    = snv_position,
    sequences       = sequences,
    cigars          = cigars,
    cigar_features  = cigar_features
  )
  if (length(implicit_unmodified) > 0L) x$implicit_unmodified = implicit_unmodified
  structure(x, class = "methylation_data")
}

#' Create an empty methylation_data object
#'
#' @param gr A [GenomicRanges::GRanges] object.
#' @param mod_code Character. Modification code.
#' @param group_tag Character or NULL. Grouping tag.
#' @param snv_position Integer or NULL. SNV position used for grouping.
#' @param implicit_unmodified Character or NULL. Codes whose unlisted bases
#'   count as unmodified (see [read_methylation()]).
#'
#' @return An empty `methylation_data` object.
#'
#' @keywords internal
empty_methylation_data = function(gr, mod_code, group_tag, snv_position = NULL,
                                  implicit_unmodified = NULL) {
  reads = .empty_reads()
  sites = .empty_sites()
  insertion_sites = .empty_insertion_sites()
  if (!is.null(group_tag)) {
    reads$group           = character(0L)
    sites$group           = character(0L)
    insertion_sites$group = character(0L)
  }
  no_reads = stats::setNames(character(0), character(0))
  .new_methylation_data(
    reads = reads, sites = sites, insertion_sites = insertion_sites, region = gr,
    mod_code = mod_code, group_tag = group_tag, snv_position = snv_position,
    sequences = no_reads, cigars = no_reads, cigar_features = .empty_cigar_features(),
    implicit_unmodified = implicit_unmodified
  )
}

# Per-group read counts and mean/median modification probability, one row per
# non-NA group in sorted order (NULL when there are no groups). With more than
# one code in `x$mod_code` the probabilities of different modifications are
# not pooled: one row per group and code (column `mod_code`, codes in
# `x$mod_code` order; NA means for a code without sites in that group).
.group_stats = function(x) {
  groups = sort(unique(x$reads$group[!is.na(x$reads$group)]))
  by_code = length(x$mod_code) > 1L
  stat = function(f, mods) if (length(mods) > 0L) f(mods, na.rm = TRUE) else NA_real_
  do.call(rbind, lapply(groups, function(g) {
    in_g = !is.na(x$sites$group) & x$sites$group == g
    codes = if (by_code) x$mod_code else NA_character_
    rows = lapply(codes, function(cd) {
      keep = if (by_code) in_g & x$sites$mod_code %in% cd else in_g
      mods = x$sites$mod_prob[keep]
      data.frame(
        group           = g,
        mod_code        = cd,
        n_reads         = sum(x$reads$group == g, na.rm = TRUE),
        mean_mod_prob   = stat(mean, mods),
        median_mod_prob = stat(stats::median, mods),
        stringsAsFactors = FALSE
      )
    })
    out = do.call(rbind, rows)
    if (!by_code) out$mod_code = NULL
    out
  }))
}

# Mean modification probability over all sites (4 decimals; NA without
# sites). With more than one code in `x$mod_code`, one mean per code, named by
# code, instead of a mean pooled over different modifications.
.overall_mean_mod_prob = function(x) {
  code_mean = function(keep) {
    p = x$sites$mod_prob[keep]
    if (length(p) > 0L) round(mean(p, na.rm = TRUE), 4L) else NA_real_
  }
  if (length(x$mod_code) <= 1L) return(code_mean(rep(TRUE, nrow(x$sites))))
  vapply(x$mod_code, function(cd) code_mean(x$sites$mod_code %in% cd), numeric(1L))
}

# "0.52", or "m 0.52, h 0.10" for a named per-code vector; NA as `na`.
.format_mod_means = function(means, na = "NA") {
  txt = ifelse(is.na(means), na, sprintf("%.2f", means))
  if (is.null(names(means))) txt else paste(names(means), txt, collapse = ", ")
}

# Reference span of each read's full alignment (`bam_end - bam_pos + 1`), not
# the span clipped to the region. Hand-built objects without those columns
# fall back to `end - start + 1`.
.aligned_lengths = function(reads) {
  if (all(c("bam_pos", "bam_end") %in% names(reads))) {
    reads$bam_end - reads$bam_pos + 1L
  } else {
    reads$end - reads$start + 1L
  }
}

#' Print a methylation_data object
#'
#' The median aligned length is the reference span of each read's full
#' alignment, not of the part inside the queried region. For grouped data
#' the mean modification probability of each group is shown, one per code
#' when the object holds several modification codes. Codes read with
#' `implicit_unmodified` (see [read_methylation()]) are named on their own
#' line.
#'
#' @param x A `methylation_data` object.
#' @param ... Additional arguments (ignored).
#'
#' @return `x`, invisibly.
#'
#' @export
print.methylation_data = function(x, ...) {
  chrom = as.character(GenomicRanges::seqnames(x$region))
  start = GenomicRanges::start(x$region)
  end = GenomicRanges::end(x$region)

  n_plus  = sum(x$reads$strand == "+", na.rm = TRUE)
  n_minus = sum(x$reads$strand == "-", na.rm = TRUE)

  read_lengths = .aligned_lengths(x$reads)
  med_len = if (length(read_lengths) > 0L) as.integer(stats::median(read_lengths)) else NA_integer_

  cat("methylation_data object\n")
  cat(sprintf("Region: %s:%d-%d\n", chrom, start, end))
  cat(sprintf("Reads: %d  (+ strand: %d,  - strand: %d)\n",
              nrow(x$reads), n_plus, n_minus))
  if (!is.na(med_len))
    cat(sprintf("Median aligned length: %d bp\n", med_len))
  cat(sprintf("Modification sites: %d\n", nrow(x$sites)))
  cat(sprintf("Modification code(s): %s\n", paste(x$mod_code, collapse = ", ")))
  if (length(x$implicit_unmodified) > 0L) {
    cat(sprintf("Unlisted bases counted as unmodified for: %s\n",
                paste(x$implicit_unmodified, collapse = ", ")))
  }

  if (!is.null(x$group_tag)) {
    stats_df = .group_stats(x)
    groups = if (is.null(stats_df)) character(0) else unique(stats_df$group)
    cat(sprintf("Group tag: %s (%d groups)\n", x$group_tag, length(groups)))
    for (g in groups) {
      rows = stats_df[stats_df$group == g, , drop = FALSE]
      means = round(rows$mean_mod_prob, 2L)
      if ("mod_code" %in% names(rows)) names(means) = rows$mod_code
      cat(sprintf("  %s: %d reads, mean methylation %s\n", g, rows$n_reads[1L],
                  .format_mod_means(means)))
    }
  }

  invisible(x)
}

#' Summary of a methylation_data object
#'
#' Computes summary statistics without printing them; printing the result
#' (as the console does automatically) shows them.
#'
#' @param object A \code{methylation_data} object.
#' @param ... Unused.
#' @return An object of class `summary.methylation_data`: a named list with
#'   elements `region` (string), `n_reads`, `n_sites`, `mod_code`,
#'   `group_tag`, `strand` (data frame of reads per strand), `read_length`
#'   (list of `min`, `median` and `max` aligned length in bp: the reference
#'   span of each read's full alignment, `NA` without reads), `groups`
#'   (per-group data frame with `group`, `n_reads`, `mean_mod_prob` and
#'   `median_mod_prob`, or `NULL`) and `overall_mean_mod_prob` (mean
#'   modification probability over all sites, `NA` without sites). When the
#'   object was read with `implicit_unmodified`, an element
#'   `implicit_unmodified` holds those codes; their means include the
#'   unlisted bases as zeros.
#'
#'   With more than one modification code (e.g. `mod_code = c("m", "h")`)
#'   the probabilities of different modifications are not pooled:
#'   `overall_mean_mod_prob` is a numeric vector with one mean per code,
#'   named by code, and `groups` has one row per group and code, with an
#'   extra `mod_code` column after `group`. A code without sites gets `NA`.
#' @examples
#' bam = system.file("extdata", "synthetic.bam", package = "ggmethylation")
#' md = read_methylation(bam, "chr1:1000-7000", group_tag = "HP")
#' s = summary(md)
#' s
#' s$groups
#' @export
summary.methylation_data = function(object, ...) {
  chrom = as.character(GenomicRanges::seqnames(object$region))
  reg_str = sprintf("%s:%d-%d", chrom,
                     GenomicRanges::start(object$region),
                     GenomicRanges::end(object$region))

  strand_tab = table(object$reads$strand)
  strand_df = data.frame(strand = as.character(names(strand_tab)),
                         n_reads = as.integer(strand_tab),
                         stringsAsFactors = FALSE)

  lens = .aligned_lengths(object$reads)
  rl = if (length(lens) > 0L)
    list(median = as.integer(stats::median(lens)), min = min(lens), max = max(lens))
  else
    list(median = NA_integer_, min = NA_integer_, max = NA_integer_)

  overall_mean = .overall_mean_mod_prob(object)

  groups_df = NULL
  if (!is.null(object$group_tag)) {
    # NULL when every read's group is NA (or there are no reads).
    groups_df = .group_stats(object)
    if (!is.null(groups_df)) {
      groups_df$mean_mod_prob   = round(groups_df$mean_mod_prob, 4L)
      groups_df$median_mod_prob = round(groups_df$median_mod_prob, 4L)
    }
  }

  out = list(
    region                = reg_str,
    n_reads               = nrow(object$reads),
    n_sites               = nrow(object$sites),
    mod_code              = object$mod_code,
    group_tag             = object$group_tag,
    strand                = strand_df,
    read_length           = rl,
    groups                = groups_df,
    overall_mean_mod_prob = overall_mean
  )
  # Only when set, as in the methylation_data object itself.
  if (length(object$implicit_unmodified) > 0L) {
    out$implicit_unmodified = object$implicit_unmodified
  }
  structure(out, class = "summary.methylation_data")
}

#' Print a summary of a methylation_data object
#'
#' @param x A `summary.methylation_data` object, from
#'   [summary.methylation_data()].
#' @param ... Unused.
#' @return `x`, invisibly.
#' @method print summary.methylation_data
#' @export
print.summary.methylation_data = function(x, ...) {
  cat("methylation_data summary\n========================\n")
  cat(sprintf("Region:            %s\n", x$region))
  cat(sprintf("Reads:             %d\n", x$n_reads))
  for (i in seq_len(nrow(x$strand)))
    cat(sprintf("  %s strand:        %d\n", x$strand$strand[i], x$strand$n_reads[i]))
  rl = x$read_length
  if (x$n_reads > 0L && !is.na(rl$median)) {
    cat(sprintf("  Aligned length:  min=%d, median=%d, max=%d bp\n",
                rl$min, rl$median, rl$max))
  } else {
    cat("  Aligned length:  none (no reads)\n")
  }
  cat(sprintf("Sites:             %d\n", x$n_sites))
  cat(sprintf("Modification:      %s\n", paste(x$mod_code, collapse = ", ")))
  if (length(x$implicit_unmodified) > 0L) {
    cat(sprintf("Implicit zeros:    %s (unlisted bases counted as unmodified)\n",
                paste(x$implicit_unmodified, collapse = ", ")))
  }
  cat(sprintf("Overall mean mod:  %s\n",
              .format_mod_means(x$overall_mean_mod_prob, na = "NA (no sites)")))
  if (!is.null(x$groups)) {
    cat(sprintf("\nGroup breakdown (%s):\n", x$group_tag))
    print(x$groups, row.names = FALSE, digits = 4)
  }
  invisible(x)
}
