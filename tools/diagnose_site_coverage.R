#!/usr/bin/env Rscript
# Diagnose per-read methylation site coverage.
#
# Investigates why different reads have different sets of called sites at
# the same reference positions. Classifies each (read, position) pair into
# one of five categories and prints a summary table.
#
# Usage (from the repository root):
#   Rscript tools/diagnose_site_coverage.R [bam] [region] [out_tsv]
#
# Defaults to the shipped synthetic fixture (inst/extdata/synthetic.bam, so
# run it from the repository root) and its region chr1:1000-7000. The
# per-category table is written to `out_tsv` (default:
# site_coverage_classification.tsv in tempdir()). Calls on inserted bases
# (CIGAR I) have no reference position; they are counted separately, from
# $insertion_sites.

library(ggmethylation)
library(Rsamtools)

# ---- Configuration -----------------------------------------------------------

BAM_PATH = "inst/extdata/synthetic.bam"   # the shipped fixture (run from the repo root)
REGION   = "chr1:1000-7000"
MOD_CODES = c("m")  # extend with "a" etc. if present
OUT_TSV  = file.path(tempdir(), "site_coverage_classification.tsv")

args = commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) BAM_PATH = args[1]
if (length(args) >= 2) REGION   = args[2]
if (length(args) >= 3) OUT_TSV  = args[3]

if (!file.exists(BAM_PATH)) {
  stop("BAM not found: ", BAM_PATH, "\n",
       "Run from the repo root or pass a path as the first argument.")
}

# ---- 1. Detect MM tag flags --------------------------------------------------

cat("=== MM tag flag distribution ===\n")

gr = ggmethylation:::region_to_granges(REGION)
param_raw = ScanBamParam(
  which = gr,
  what  = c("qname", "strand"),
  tag   = c("MM")
)
raw = scanBam(BAM_PATH, param = param_raw)[[1]]
mm_tags = raw$tag$MM
mm_tags  = mm_tags[!is.na(mm_tags) & nzchar(mm_tags)]

# Parse all MM entries across all reads, extract per-(mod_code, flag) counts
parse_mm_flags = function(mm_tag) {
  mm_clean = sub(";$", "", mm_tag)
  entries  = strsplit(mm_clean, ";")[[1]]
  lapply(entries, function(e) {
    parts = strsplit(e, ",")[[1]]
    spec  = parts[1]
    last  = substr(spec, nchar(spec), nchar(spec))
    flag  = if (last %in% c("?", ".")) last else "(none)"
    if (flag != "(none)") spec = substr(spec, 1, nchar(spec) - 1)
    code  = substring(spec, 3)
    list(code = code, flag = flag)
  })
}

flag_rows = do.call(rbind, lapply(mm_tags, function(mm) {
  entries = parse_mm_flags(mm)
  data.frame(
    mod_code = vapply(entries, `[[`, character(1), "code"),
    flag     = vapply(entries, `[[`, character(1), "flag"),
    stringsAsFactors = FALSE
  )
}))

flag_summary = aggregate(n ~ mod_code + flag,
                          data = cbind(flag_rows, n = 1L),
                          FUN  = sum)
flag_summary = flag_summary[order(flag_summary$mod_code, flag_summary$flag), ]
print(flag_summary, row.names = FALSE)
cat("\n")

# ---- 2. Load methylation data ------------------------------------------------

cat("=== Loading methylation data ===\n")
md_list = lapply(MOD_CODES, function(mc) {
  tryCatch(
    read_methylation(BAM_PATH, REGION, mod_code = mc, max_reads = 50L),
    error = function(e) { message("Skipping mod_code '", mc, "': ", e$message); NULL }
  )
})
names(md_list) = MOD_CODES
md_list = Filter(Negate(is.null), md_list)

if (length(md_list) == 0L) {
  stop("No methylation data could be loaded. Check BAM and region.")
}

# ---- 3. Classify (read, ref_position) pairs ----------------------------------
# For each position covered by >=2 reads, classify every overlapping read.
# Categories:
#   call              — position present in $sites for this read
#   canonical-no-call — read has canonical base at this ref pos but no $sites entry
#   non-canonical     — read has a non-canonical (SNV/error) base at this ref pos
#   deletion-outside  — position inside D/N or outside the read's alignment span
# A reference position is never inside an insertion: the base at an insertion
# anchor is an ordinary aligned base. Calls on inserted bases are in
# $insertion_sites and are reported after the table.

classify_read_pos = function(md) {
  reads     = md$reads
  sites     = md$sites
  seqs      = md$sequences
  cigars    = md$cigars
  cf        = md$cigar_features
  ins_sites = md$insertion_sites

  # Collect all ref positions that appear in $sites
  all_pos  = sort(unique(sites$position))

  # Only keep positions covered by >= 2 reads
  pos_by_read = lapply(seq_len(nrow(reads)), function(i) {
    rname  = reads$read_name[i]
    rstart = reads$start[i]
    rend   = reads$end[i]
    all_pos[all_pos >= rstart & all_pos <= rend]
  })
  pos_counts  = table(unlist(pos_by_read))
  multi_pos   = as.integer(names(pos_counts[pos_counts >= 2L]))

  if (length(multi_pos) == 0L) {
    message("No reference positions covered by >=2 reads in this region/dataset.")
    return(data.frame(category = character(0), n = integer(0),
                      stringsAsFactors = FALSE))
  }

  # Determine canonical base per mod_code  (simple: C for m/h, A for a)
  canonical_for_code = function(mc) {
    switch(mc, m = "C", h = "C", a = "A", f = "A", "C")
  }
  canon_base = canonical_for_code(md$mod_code[1])

  rows = lapply(seq_len(nrow(reads)), function(i) {
    rname  = reads$read_name[i]
    rstart = reads$start[i]
    rend   = reads$end[i]
    cigar  = cigars[rname]
    bam_pos = reads$bam_pos[i]
    seq_str = seqs[rname]
    # SEQ is reverse-complemented for reverse-strand alignments, so the
    # canonical base of the original read shows as its complement there.
    want_base = if (reads$strand[i] == "-") chartr("ACGT", "TGCA", canon_base) else canon_base

    # Positions to classify for this read
    pos_here = multi_pos[multi_pos >= rstart & multi_pos <= rend]
    if (length(pos_here) == 0L) return(NULL)

    # Sites present in $sites for this read
    called_pos = sites$position[sites$read_name == rname]

    # Deletions / skipped regions for this read
    del_rows = if (nrow(cf) > 0L) {
      cf[cf$read_name == rname & cf$type %in% c("D", "N"), , drop = FALSE]
    } else cf[integer(0), , drop = FALSE]

    vapply(pos_here, function(p) {
      if (p %in% called_pos) return("call")

      # Check if inside a deletion or skipped region
      if (nrow(del_rows) > 0L &&
          any(p >= del_rows$ref_start & p <= del_rows$ref_end, na.rm = TRUE))
        return("deletion-outside")

      # Map ref position to query position to inspect the base
      q_pos = ggmethylation:::.ref_to_query(cigar, bam_pos, p)
      if (is.na(q_pos) || q_pos < 1L || q_pos > nchar(seq_str))
        return("deletion-outside")

      read_base = toupper(substr(seq_str, q_pos, q_pos))
      if (read_base == want_base) "canonical-no-call" else "non-canonical"
    }, character(1L))
  })

  all_cats = unlist(rows)
  if (length(all_cats) == 0L) return(data.frame(category = character(0),
                                                  n = integer(0),
                                                  stringsAsFactors = FALSE))
  tab = as.data.frame(table(category = all_cats), stringsAsFactors = FALSE)
  names(tab)[2] = "n"
  tab$pct = round(100 * tab$n / sum(tab$n), 1)
  tab[order(-tab$n), ]
}

# ---- 4. Print results --------------------------------------------------------

all_results = lapply(names(md_list), function(mc) {
  cat(sprintf("=== mod_code '%s': site-coverage classification ===\n", mc))
  tab = classify_read_pos(md_list[[mc]])
  print(tab, row.names = FALSE)
  cat(sprintf("Total (read x position) pairs assessed: %d\n",
              sum(tab$n)))
  ins = md_list[[mc]]$insertion_sites
  cat(sprintf("Calls on inserted bases ($insertion_sites, not classified): %d in %d read(s)\n\n",
              nrow(ins), length(unique(ins$read_name))))
  cbind(mod_code = mc, tab)
})

combined = do.call(rbind, all_results)

# ---- 5. Save TSV -------------------------------------------------------------

out_tsv = OUT_TSV
write.table(combined, out_tsv, sep = "\t", row.names = FALSE, quote = FALSE)
cat("Per-category table saved to:", out_tsv, "\n")

# ---- 6. Interpretation guide -------------------------------------------------

cat("\nInterpretation:\n")
cat("  call              — position present in $sites (basecaller listed it)\n")
cat("  canonical-no-call — read has the canonical base but basecaller did not list it\n")
cat("                      (basecaller omission; fix: basecaller should use '.' flag)\n")
cat("  non-canonical     — read has a different base at this position (SNV/error)\n")
cat("  deletion-outside  — position inside D/N or outside the read's alignment span\n")
cat("                      (read genuinely has no base here — not a bug)\n")
cat("Calls on inserted bases (CIGAR I) have no reference position: they are in\n")
cat("$insertion_sites, not $sites, by design, and are counted separately above.\n")
