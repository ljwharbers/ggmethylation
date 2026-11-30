# Package-level cache for TxDb objects built from GTF/GFF files.
# Keyed by normalised file path; avoids re-parsing large files within a session.
.annotation_cache = new.env(parent = emptyenv())

# Map of supported genome shorthands to UCSC ncbiRefSeq GTF URLs.
.genome_gtf_urls = list(
  hg38  = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/genes/hg38.ncbiRefSeq.gtf.gz",
  chm13 = "https://hgdownload.soe.ucsc.edu/goldenPath/hs1/bigZips/genes/hs1.ncbiRefSeq.gtf.gz"
)

# Internal helper: download `url` to `destfile`; returns download.file()'s
# status (0 on success). A function so that tests can mock it.
.download_file = function(url, destfile) {
  utils::download.file(url, destfile = destfile, mode = "wb", quiet = FALSE)
}

# Internal helper: resolve local path for a genome GTF, downloading and caching if needed.
# Returns the path to the (possibly gzipped) GTF file.
.fetch_genome_gtf = function(genome) {
  url = .genome_gtf_urls[[genome]]
  if (is.null(url)) {
    stop(
      "Unsupported genome '", genome, "'. ",
      "Supported values: ", paste(names(.genome_gtf_urls), collapse = ", "), ".",
      call. = FALSE
    )
  }

  # Determine cache directory: respect user option, fall back to R user dir
  cache_dir = getOption(
    "ggmethylation.cache_dir",
    default = tools::R_user_dir("ggmethylation", "cache")
  )
  if (!dir.exists(cache_dir)) {
    dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  }

  dest = file.path(cache_dir, basename(url))

  if (!file.exists(dest)) {
    message(
      "Downloading ncbiRefSeq GTF for '", genome, "' from UCSC ...\n",
      "  -> ", dest, "\n",
      "  (Set options(ggmethylation.cache_dir = '/your/path') to change location.)"
    )
    # Download to a partial file and move it into place only when complete,
    # so an interrupted or timed-out download is never taken for the cache.
    # The default 60 s timeout is too short for a 50-150 MB file.
    part = paste0(dest, ".part")
    old_opts = options(timeout = max(3600, getOption("timeout", 60)))
    on.exit({
      options(old_opts)
      if (file.exists(part)) unlink(part)
    }, add = TRUE)
    status = tryCatch(
      .download_file(url, part),
      error = function(e) {
        stop(
          "Failed to download GTF for genome '", genome, "':\n  ", conditionMessage(e),
          "\nCheck your internet connection or supply a local `gtf` path instead.",
          call. = FALSE
        )
      }
    )
    if (!identical(as.integer(status), 0L) || !file.exists(part) ||
        !file.rename(part, dest)) {
      stop(
        "Failed to download GTF for genome '", genome, "' to '", dest, "'.",
        "\nCheck your internet connection or supply a local `gtf` path instead.",
        call. = FALSE
      )
    }
  } else {
    message("Using cached GTF for '", genome, "': ", dest)
  }

  dest
}

# Internal helper: makeTxDbFromGRanges() has moved from GenomicFeatures to
# txdbmaker and is gone from current GenomicFeatures. Prefer txdbmaker; older
# GenomicFeatures releases that still export it are looked up at run time, so
# the package does not reference an object that newer releases lack.
.make_txdb_from_granges = function(gr) {
  if (requireNamespace("txdbmaker", quietly = TRUE)) {
    return(txdbmaker::makeTxDbFromGRanges(gr))
  }
  if ("makeTxDbFromGRanges" %in% getNamespaceExports("GenomicFeatures")) {
    return(getExportedValue("GenomicFeatures", "makeTxDbFromGRanges")(gr))
  }
  stop("Package 'txdbmaker' is required to build annotations from a GTF. ",
       "Install it with BiocManager::install(\"txdbmaker\").", call. = FALSE)
}

# Internal helper: an empty gene_annotations object for `region_gr`.
.empty_gene_annotations = function(region_gr) {
  empty_utr = data.frame(tx_id = integer(0L), utr_start = integer(0L),
                         utr_end = integer(0L), stringsAsFactors = FALSE)
  structure(
    list(
      transcripts = data.frame(
        tx_id     = integer(0L),
        tx_name   = character(0L),
        gene_name = character(0L),
        strand    = character(0L),
        tx_start  = integer(0L),
        tx_end    = integer(0L),
        stringsAsFactors = FALSE
      ),
      exons = data.frame(
        tx_id      = integer(0L),
        exon_start = integer(0L),
        exon_end   = integer(0L),
        stringsAsFactors = FALSE
      ),
      cds    = data.frame(tx_id = integer(0L), cds_start = integer(0L),
                          cds_end = integer(0L), stringsAsFactors = FALSE),
      utr5   = empty_utr,
      utr3   = empty_utr,
      region = region_gr
    ),
    class = "gene_annotations"
  )
}

# Internal helper: return list(txdb, granges) for `gtf`, building and caching on first use.
.get_or_build_txdb = function(gtf, from_cache = FALSE) {
  if (!requireNamespace("GenomicFeatures", quietly = TRUE)) {
    stop(
      "The 'GenomicFeatures' package is required but not installed. ",
      "Install it with: BiocManager::install('GenomicFeatures')",
      call. = FALSE
    )
  }
  if (!requireNamespace("rtracklayer", quietly = TRUE)) {
    stop(
      "The 'rtracklayer' package is required to import GTF/GFF files. ",
      "Install it with: BiocManager::install('rtracklayer')",
      call. = FALSE
    )
  }

  key = if (.is_url(gtf)) gtf else normalizePath(gtf, mustWork = TRUE)

  if (exists(key, envir = .annotation_cache, inherits = FALSE)) {
    message("Using cached TxDb for: ", key)
    return(.annotation_cache[[key]])
  }

  message("Importing GTF/GFF file - this may take a moment for large files ...")
  gr_gtf = if (from_cache) {
    # A genome cache file that cannot be imported (e.g. a download interrupted
    # under an older version) is removed, so that the next call downloads it
    # again instead of failing forever. Only the import itself counts: a
    # missing package must not cost a valid cache file.
    tryCatch(.import_gtf(gtf), error = function(e) {
      unlink(gtf)
      stop("The cached GTF for `genome` could not be read and was removed (",
           gtf, "): ", conditionMessage(e),
           "\nRun the call again to download it.", call. = FALSE)
    })
  } else {
    .import_gtf(gtf)
  }
  txdb   = .make_txdb_from_granges(gr_gtf)
  result = list(txdb = txdb, granges = gr_gtf)
  assign(key, result, envir = .annotation_cache)
  result
}

# Internal helper: import a GTF/GFF file. A function so that tests can mock it.
.import_gtf = function(gtf) rtracklayer::import(gtf)

# Internal helper: is AnnotationDbi (Suggests) available? A function so that
# tests can mock it.
.has_annotationdbi = function() requireNamespace("AnnotationDbi", quietly = TRUE)

# Internal helper: gene names for the transcripts `tx_name` of a GFF3 import.
# A transcript is a feature (mRNA, transcript, lnc_RNA, ...) that exons point
# to with `Parent`. makeTxDbFromGRanges() names it by its `transcript_id`,
# `Name` or `ID` attribute, depending on which the file has; all three are
# tried. Its gene is its own (first) `Parent`, named by that feature's `Name`
# (Ensembl, RefSeq), `gene` (RefSeq) or `gene_name` (GENCODE) attribute, then
# by the transcript's own `gene`/`gene_name`, then by the gene's `ID`; a
# transcript that cannot be placed keeps its own name.
.gff3_gene_names = function(tx_name, gr) {
  meta = GenomicRanges::mcols(gr)
  attr_col = function(col) {
    if (is.null(meta[[col]])) rep(NA_character_, length(gr)) else as.character(meta[[col]])
  }
  ids       = attr_col("ID")
  nm        = attr_col("Name")
  gene      = attr_col("gene")
  gene_nm   = attr_col("gene_name")
  tx_id_att = attr_col("transcript_id")
  # First Parent of each row (vectorised: GFF3 files have millions of rows)
  parents = meta$Parent
  n_par   = lengths(parents)
  flat    = as.character(unlist(parents, use.names = FALSE))
  parent1 = rep(NA_character_, length(gr))
  parent1[n_par > 0L] = flat[(cumsum(n_par) - n_par + 1L)[n_par > 0L]]

  # Transcript rows: features that are a parent of an exon (any of its parents)
  exon_parents = flat[rep(meta$type == "exon", n_par)]
  tx_rows = which(!is.na(ids) & ids %in% exon_parents)
  idx = rep(NA_integer_, length(tx_name))
  for (key in list(tx_id_att, nm, ids)) {
    hit = tx_rows[match(tx_name, key[tx_rows])]
    idx[is.na(idx)] = hit[is.na(idx)]
  }

  # A transcript without a Parent has no gene row: NA must not match a row
  # that happens to have no ID.
  gene_row  = match(parent1[idx], ids, incomparables = NA)
  gene_name = rep(NA_character_, length(tx_name))
  for (cand in list(nm[gene_row], gene[gene_row], gene_nm[gene_row],
                    gene[idx], gene_nm[idx], ids[gene_row], tx_name)) {
    gene_name[is.na(gene_name)] = cand[is.na(gene_name)]
  }
  gene_name
}

# Internal helper: resolve gene names for transcripts.
# A GTF gives its gene_name attribute (falling back to gene_id), a GFF3 the
# name of the parent gene feature (.gff3_gene_names()), and a TxDb its gene
# IDs (through AnnotationDbi, when installed); otherwise the transcript name.
.resolve_gene_names = function(txs, txdb, gtf_granges = NULL) {
  if (!is.null(gtf_granges)) {
    tx_name = as.character(txs$tx_name)
    # GFF3 (ID/Parent attributes, which a GTF import never has): genes are
    # the parents of the transcripts, whatever other attributes the file has
    if (!is.null(gtf_granges$ID) && !is.null(gtf_granges$Parent)) {
      return(.gff3_gene_names(tx_name, gtf_granges))
    }
    if (is.null(gtf_granges$transcript_id)) return(tx_name)
    # Match on transcript_id: in the transcript rows, or, for GTFs without
    # them (e.g. UCSC Table Browser exports: exon/CDS rows only), in any row
    # carrying a transcript_id (the first one per transcript).
    has_id = !is.na(gtf_granges$transcript_id)
    is_tx  = has_id & gtf_granges$type == "transcript"
    tx_rows = gtf_granges[if (any(is_tx)) is_tx else has_id]
    idx = match(tx_name, tx_rows$transcript_id)
    # Extract gene_name, fall back to gene_id
    if (!is.null(tx_rows$gene_name)) {
      gene_names = tx_rows$gene_name[idx]
      gene_fallback = if (!is.null(tx_rows$gene_id)) tx_rows$gene_id[idx] else tx_name
      gene_name_vec = ifelse(is.na(gene_names) | gene_names == "", gene_fallback, gene_names)
    } else if (!is.null(tx_rows$gene_id)) {
      gene_name_vec = tx_rows$gene_id[idx]
    } else {
      gene_name_vec = tx_name
    }
    # Never NA: an unnamed transcript would otherwise be dropped when
    # collapsing to one transcript per gene
    gene_name_vec = as.character(gene_name_vec)
    gene_name_vec[is.na(gene_name_vec)] = tx_name[is.na(gene_name_vec)]
    return(gene_name_vec)
  }

  # No GTF — try AnnotationDbi lookup (skipped when it is not installed)
  gene_name_vec = as.character(txs$tx_name)  # fallback
  if (!.has_annotationdbi()) return(gene_name_vec)

  gene_map = tryCatch(
    AnnotationDbi::select(
      txdb,
      keys    = as.character(txs$tx_name),
      keytype = "TXNAME",
      columns = "GENEID"
    ),
    error = function(e) NULL
  )

  if (!is.null(gene_map) && "GENEID" %in% names(gene_map) &&
      any(!is.na(gene_map$GENEID))) {
    # A TxDb has no SYMBOL column, so these are gene IDs (e.g. Entrez IDs
    # for the UCSC knownGene TxDb packages)
    idx = match(as.character(txs$tx_name), gene_map$TXNAME)
    mapped_gene = gene_map$GENEID[idx]
    gene_name_vec = ifelse(is.na(mapped_gene), as.character(txs$tx_name), mapped_gene)
  }

  gene_name_vec
}

# Internal helper: collapse to one canonical transcript per gene.
# Prefers transcript with longest total CDS; ties broken by longest transcript span.
.select_canonical_transcripts = function(transcripts_df, exons_df, cds_df = NULL) {
  if (nrow(transcripts_df) == 0L) {
    return(list(transcripts = transcripts_df, exons = exons_df))
  }

  # Grouping key: a transcript without a gene name is its own gene (by()
  # would otherwise drop it)
  gene_key = ifelse(is.na(transcripts_df$gene_name),
                    paste0("\001tx", transcripts_df$tx_id),
                    transcripts_df$gene_name)

  if (!is.null(cds_df) && nrow(cds_df) > 0L) {
    # Compute total CDS length per tx_id
    cds_lengths = tapply(
      cds_df$cds_end - cds_df$cds_start + 1L,
      cds_df$tx_id,
      sum
    )
    transcripts_df$cds_length = cds_lengths[as.character(transcripts_df$tx_id)]
    transcripts_df$cds_length[is.na(transcripts_df$cds_length)] = 0L
    transcripts_df$tx_span = transcripts_df$tx_end - transcripts_df$tx_start

    # Per gene: pick tx with max cds_length; tie-break by tx_span
    selected_ids = by(transcripts_df, gene_key, function(grp) {
      grp = grp[order(-grp$cds_length, -grp$tx_span), ]
      grp$tx_id[1L]
    })
  } else {
    # No CDS: pick tx with longest span per gene
    transcripts_df$tx_span = transcripts_df$tx_end - transcripts_df$tx_start
    selected_ids = by(transcripts_df, gene_key, function(grp) {
      grp = grp[order(-grp$tx_span), ]
      grp$tx_id[1L]
    })
  }

  selected_ids = as.integer(unlist(selected_ids))

  # Clean up helper columns
  transcripts_df$tx_span    = NULL
  if (!is.null(transcripts_df$cds_length)) transcripts_df$cds_length = NULL

  transcripts_df = transcripts_df[transcripts_df$tx_id %in% selected_ids, , drop = FALSE]
  exons_df       = exons_df[exons_df$tx_id %in% selected_ids, , drop = FALSE]

  list(transcripts = transcripts_df, exons = exons_df)
}

#' Clear the internal TxDb annotation cache
#'
#' Removes all `TxDb` objects cached from GTF/GFF imports. Call this to free
#' memory or to force re-parsing of a GTF file that has changed on disk.
#'
#' @return `NULL`, invisibly.
#'
#' @examples
#' clear_annotation_cache()
#'
#' @export
clear_annotation_cache = function() {
  rm(list = ls(.annotation_cache), envir = .annotation_cache)
  invisible(NULL)
}

#' Load gene annotations for a genomic region
#'
#' Extracts transcript and exon models overlapping a given genomic region from
#' a UCSC genome shorthand, a local GTF/GFF file, or a pre-built `TxDb` object.
#' The result is used as the `annotations` argument to [plot_methylation()] to
#' add a gene track.
#'
#' Genes are labelled by the names the source carries: a GTF (and so the
#' `genome` shorthand) gives its `gene_name` attribute (falling back to
#' `gene_id`); a GFF3 gives the `Name` (Ensembl, RefSeq), `gene` (RefSeq) or
#' `gene_name` (GENCODE) attribute of each transcript's parent gene (falling
#' back to the gene's `ID`); a
#' `TxDb` gives its gene IDs (e.g. Entrez IDs for the UCSC `knownGene`
#' packages), because a `TxDb` holds no gene symbols. Use a GTF or GFF3 when
#' the track should show gene symbols.
#'
#' The recommended approach is to use the `genome` shorthand (`"hg38"` or
#' `"chm13"`), which automatically downloads the UCSC ncbiRefSeq GTF on first
#' use and caches it locally for subsequent calls. GTF files can be large
#' (~50–150 MB compressed); the cache location defaults to
#' `tools::R_user_dir("ggmethylation", "cache")` and can be overridden by
#' setting `options(ggmethylation.cache_dir = "/your/scratch/path")`.
#'
#' When a GTF/GFF path is supplied via `gtf`, the file is parsed once and the
#' resulting `TxDb` is cached internally for the R session. Subsequent calls
#' with the same file path reuse the cache. Use [clear_annotation_cache()] to
#' free cached objects or force re-parsing.
#'
#' @param genome Character. Genome assembly shorthand. Currently supported:
#'   `"hg38"` (GRCh38/hg38) and `"chm13"` (CHM13v2/hs1). Downloads the
#'   corresponding UCSC ncbiRefSeq GTF automatically, caching it locally.
#'   Exactly one of `genome`, `gtf`, or `txdb` must be provided.
#' @param txdb A `TxDb` object (from the `GenomicFeatures` package), or `NULL`.
#'   Exactly one of `genome`, `gtf`, or `txdb` must be provided.
#' @param gtf Character. Path to an existing local GTF or GFF annotation file,
#'   or its URL, or `NULL`. Exactly one of `genome`, `gtf`, or `txdb` must be
#'   provided.
#' @param region Character. Genomic region string in the format
#'   `"chr:start-end"` (e.g., `"chr1:1000000-2000000"`). The same format
#'   accepted by [read_methylation()]. It is checked before any annotation
#'   is downloaded or imported.
#'   If the region's chromosome is not among the annotation's sequences
#'   (e.g. `"chr1"` vs `"1"`), a warning is issued and an empty
#'   `gene_annotations` object is returned.
#' @param collapse_transcripts Logical. When `TRUE` (default), only one
#'   canonical transcript per gene is retained (longest CDS, or longest span
#'   if no CDS data are available). For a `txdb`, genes are identified by
#'   their gene ID through `AnnotationDbi` (Suggests); without it every
#'   transcript is named, and kept, as its own gene.
#'
#' @return A `gene_annotations` S3 object (a list) with elements:
#'   \describe{
#'     \item{transcripts}{Data frame with one row per transcript overlapping
#'       the region. Columns: `tx_id`, `tx_name`, `gene_name`, `strand`,
#'       `tx_start`, `tx_end`.}
#'     \item{exons}{Data frame with one row per exon. Columns: `tx_id`,
#'       `exon_start`, `exon_end`.}
#'     \item{cds}{Data frame with CDS intervals. Columns: `tx_id`,
#'       `cds_start`, `cds_end`.}
#'     \item{utr5}{Data frame with 5' UTR intervals. Columns: `tx_id`,
#'       `utr_start`, `utr_end`.}
#'     \item{utr3}{Data frame with 3' UTR intervals. Columns: `tx_id`,
#'       `utr_start`, `utr_end`.}
#'     \item{region}{A [GenomicRanges::GRanges] object for the queried region.}
#'   }
#'
#' @examplesIf requireNamespace("GenomicFeatures", quietly = TRUE) && requireNamespace("rtracklayer", quietly = TRUE) && requireNamespace("txdbmaker", quietly = TRUE)
#' # A tiny GTF with one two-exon gene inside the example BAM's region
#' gtf = file.path(tempdir(), "example.gtf")
#' attrs = 'gene_id "G1"; transcript_id "T1"; gene_name "GENEA";'
#' gtf_line = function(type, start, end) {
#'   paste("chr1", "example", type, start, end, ".", "+", ".", attrs, sep = "\t")
#' }
#' writeLines(c(gtf_line("transcript", 1500, 5000),
#'              gtf_line("exon", 1500, 2000),
#'              gtf_line("exon", 3000, 5000)), gtf)
#'
#' # The GTF is parsed once and cached for later calls in the session
#' ann = read_annotations(gtf = gtf, region = "chr1:1000-7000")
#' ann
#'
#' # Add a gene track above the reads
#' bam = system.file("extdata", "synthetic.bam", package = "ggmethylation")
#' md = read_methylation(bam, "chr1:1000-7000", group_tag = "HP",
#'                       max_reads = 40, seed = 1)
#' plot_methylation(md, annotations = ann)
#'
#' clear_annotation_cache()
#' unlink(gtf)
#' @examples
#' \dontrun{
#' # Recommended for real data: download the UCSC ncbiRefSeq GTF on first use
#' # (canonical gene symbols) and cache it locally
#' ann = read_annotations(genome = "hg38", region = "chr8:127730000-127760000")
#' ann = read_annotations(genome = "chm13", region = "chr8:127730000-127760000")
#'
#' # Change the cache directory (e.g. to scratch on HPC)
#' options(ggmethylation.cache_dir = "/scratch/myproject/gtf_cache")
#'
#' # From a pre-built TxDb package (genes are labelled with Entrez IDs)
#' library(TxDb.Hsapiens.UCSC.hg38.knownGene)
#' ann = read_annotations(txdb = TxDb.Hsapiens.UCSC.hg38.knownGene,
#'                        region = "chr1:1000000-2000000")
#' }
#'
#' @export
read_annotations = function(genome = NULL, txdb = NULL, gtf = NULL, region,
                             collapse_transcripts = TRUE) {
  .check_flag(collapse_transcripts, "collapse_transcripts")

  # --- 1. Validate exactly one source ---
  has_genome = !is.null(genome)
  has_txdb   = !is.null(txdb)
  has_gtf    = !is.null(gtf)

  n_sources = has_genome + has_txdb + has_gtf
  if (n_sources > 1L) {
    stop("Provide exactly one of `genome`, `txdb`, or `gtf`.", call. = FALSE)
  }
  if (n_sources == 0L) {
    stop("One of `genome`, `txdb`, or `gtf` must be provided.", call. = FALSE)
  }
  if (has_genome) {
    .check_choice(genome, "genome", names(.genome_gtf_urls))
  }
  if (has_gtf) {
    .check_string(gtf, "gtf")
    if (!.is_url(gtf) && !file.exists(gtf)) {
      stop("`gtf` file not found: '", gtf, "'.", call. = FALSE)
    }
  }
  if (has_txdb && !inherits(txdb, "TxDb")) {
    stop("`txdb` must be a TxDb object (from GenomicFeatures or a TxDb package).",
         call. = FALSE)
  }

  # Parse the region before any download or import, so a typo fails fast
  region_gr = region_to_granges(region)

  # Resolve genome shorthand to a local (cached) GTF path
  from_cache = FALSE
  if (has_genome) {
    gtf     = .fetch_genome_gtf(genome)
    has_gtf = TRUE
    from_cache = TRUE
  }

  # --- 2. Check GenomicFeatures availability ---
  if (!requireNamespace("GenomicFeatures", quietly = TRUE)) {
    stop(
      "The 'GenomicFeatures' package is required but not installed. ",
      "Install it with: BiocManager::install('GenomicFeatures')",
      call. = FALSE
    )
  }

  # --- 3. Build TxDb from GTF if needed (cached) ---
  gtf_granges = NULL
  if (has_gtf) {
    result      = .get_or_build_txdb(gtf, from_cache = from_cache)
    txdb        = result$txdb
    gtf_granges = result$granges
  }

  # --- 4. Check the region's chromosome against the annotation ---
  chrom     = as.character(GenomicRanges::seqnames(region_gr))
  txdb_seqs = as.character(GenomicRanges::seqnames(GenomicRanges::seqinfo(txdb)))
  if (!chrom %in% txdb_seqs) {
    warning(
      "Chromosome '", chrom, "' of `region` is not among the annotation's ",
      "sequences (", .format_contigs(txdb_seqs), "); returning no genes. ",
      "Check the chromosome naming (e.g. 'chr1' vs '1').",
      call. = FALSE
    )
    return(.empty_gene_annotations(region_gr))
  }

  # --- 5. Extract overlapping transcripts ---
  txs = GenomicFeatures::transcriptsByOverlaps(txdb, region_gr)

  # Empty data frames for CDS/UTR (used as fallback)
  empty  = .empty_gene_annotations(region_gr)
  empty_cds  = empty$cds
  empty_utr  = empty$utr5

  # --- 6. Handle empty result ---
  if (length(txs) == 0L) {
    return(empty)
  }

  # --- 7. Extract exons for those transcripts ---
  tx_ids       = txs$tx_id   # integer IDs
  exons_by_tx  = GenomicFeatures::exonsBy(txdb, by = "tx")
  exons_by_tx  = exons_by_tx[names(exons_by_tx) %in% as.character(tx_ids)]
  exons_unlisted = unlist(exons_by_tx)
  exons_raw    = as.data.frame(exons_unlisted)
  # The tx_id is carried in names(exons_unlisted), not a column (column
  # 'group_name' was removed in newer Bioconductor versions)
  exons_df = data.frame(
    tx_id      = as.integer(names(exons_unlisted)),
    exon_start = exons_raw$start,
    exon_end   = exons_raw$end,
    stringsAsFactors = FALSE
  )

  # --- 8. Extract CDS and UTR regions ---
  cds_df = tryCatch({
    cds_by_tx = GenomicFeatures::cdsBy(txdb, by = "tx")
    cds_by_tx = cds_by_tx[names(cds_by_tx) %in% as.character(tx_ids)]
    if (length(cds_by_tx) == 0L) {
      empty_cds
    } else {
      cds_unlisted = unlist(cds_by_tx)
      data.frame(
        tx_id     = as.integer(names(cds_unlisted)),
        cds_start = GenomicRanges::start(cds_unlisted),
        cds_end   = GenomicRanges::end(cds_unlisted),
        stringsAsFactors = FALSE
      )
    }
  }, error = function(e) empty_cds)

  utr5_df = tryCatch({
    utr5_by_tx = GenomicFeatures::fiveUTRsByTranscript(txdb)
    utr5_by_tx = utr5_by_tx[names(utr5_by_tx) %in% as.character(tx_ids)]
    if (length(utr5_by_tx) == 0L) {
      empty_utr
    } else {
      utr5_unlisted = unlist(utr5_by_tx)
      data.frame(
        tx_id     = as.integer(names(utr5_unlisted)),
        utr_start = GenomicRanges::start(utr5_unlisted),
        utr_end   = GenomicRanges::end(utr5_unlisted),
        stringsAsFactors = FALSE
      )
    }
  }, error = function(e) empty_utr)

  utr3_df = tryCatch({
    utr3_by_tx = GenomicFeatures::threeUTRsByTranscript(txdb)
    utr3_by_tx = utr3_by_tx[names(utr3_by_tx) %in% as.character(tx_ids)]
    if (length(utr3_by_tx) == 0L) {
      empty_utr
    } else {
      utr3_unlisted = unlist(utr3_by_tx)
      data.frame(
        tx_id     = as.integer(names(utr3_unlisted)),
        utr_start = GenomicRanges::start(utr3_unlisted),
        utr_end   = GenomicRanges::end(utr3_unlisted),
        stringsAsFactors = FALSE
      )
    }
  }, error = function(e) empty_utr)

  # --- 9. Resolve gene names ---
  gene_name_vec = .resolve_gene_names(txs, txdb, if (has_gtf) gtf_granges else NULL)

  # --- 10. Build transcripts data.frame ---
  transcripts_df = data.frame(
    tx_id     = as.integer(txs$tx_id),
    tx_name   = as.character(txs$tx_name),
    gene_name = gene_name_vec,
    strand    = as.character(GenomicRanges::strand(txs)),
    tx_start  = GenomicRanges::start(txs),
    tx_end    = GenomicRanges::end(txs),
    stringsAsFactors = FALSE
  )

  # --- 11. Optionally collapse to canonical transcripts ---
  if (collapse_transcripts) {
    canonical      = .select_canonical_transcripts(transcripts_df, exons_df, cds_df)
    transcripts_df = canonical$transcripts
    exons_df       = canonical$exons
    # Filter CDS/UTR to retained tx_ids
    kept_ids = transcripts_df$tx_id
    cds_df   = cds_df[cds_df$tx_id   %in% kept_ids, , drop = FALSE]
    utr5_df  = utr5_df[utr5_df$tx_id %in% kept_ids, , drop = FALSE]
    utr3_df  = utr3_df[utr3_df$tx_id %in% kept_ids, , drop = FALSE]
  }

  # --- 12. Return S3 object ---
  structure(
    list(
      transcripts = transcripts_df,
      exons       = exons_df,
      cds         = cds_df,
      utr5        = utr5_df,
      utr3        = utr3_df,
      region      = region_gr
    ),
    class = "gene_annotations"
  )
}

#' Print a gene_annotations object
#'
#' @param x A `gene_annotations` object.
#' @param ... Additional arguments (ignored).
#'
#' @return `x`, invisibly.
#'
#' @export
print.gene_annotations = function(x, ...) {
  chrom = as.character(GenomicRanges::seqnames(x$region))
  start = GenomicRanges::start(x$region)
  end   = GenomicRanges::end(x$region)

  n_tx    = nrow(x$transcripts)
  genes   = if (n_tx > 0L) unique(x$transcripts$gene_name) else character(0L)
  n_genes = length(genes)

  cat("gene_annotations object\n")
  cat(sprintf("Region: %s:%d-%d\n", chrom, start, end))
  cat(sprintf("Transcripts: %d\n", n_tx))
  cat(sprintf("Unique gene names: %d\n", n_genes))
  if (n_genes > 0L) {
    shown = if (n_genes <= 10L) genes else c(genes[seq_len(10L)], "...")
    cat(sprintf("  %s\n", paste(shown, collapse = ", ")))
  }
  invisible(x)
}
