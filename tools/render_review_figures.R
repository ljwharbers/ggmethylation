#!/usr/bin/env Rscript
# Render the standard review figures from the shipped synthetic fixture.
#
# Usage (from the repository root, or anywhere with ggmethylation installed):
#   Rscript tools/render_review_figures.R [out_dir]
#
# `out_dir` defaults to a "review-figures" folder in tempdir(). Run from the
# source tree (a DESCRIPTION for ggmethylation in the working directory) with
# pkgload installed, the package is loaded with pkgload::load_all(); otherwise
# the installed package is used. CI (.github/workflows/pr-checks.yaml) uploads
# the folder as a workflow artifact for the reviewer.
#
# Figures:
#   01 grouped by HP, 5mC + 5hmC, VCF overlay
#   02 grouped by HP, 5mC, delta panel and VCF overlay (the delta panel
#      needs a single modification code)
#   03 ungrouped, 5mC + 5hmC
#   04 grouped, binary calls (call_threshold = 0.5, call_ambiguous = 0.1)
#   05 two samples (merge_methylation(), two downsamples), binary calls
#   06 plot_insertion_locus() for the first locus of list_insertion_loci()
#   07, 08 figures 01 and 02 on the default pdf() device (fails on text
#      pdf() cannot draw)
#   09 gene track from a small hand-written GTF (only with the Suggests
#      packages read_annotations() needs; listed as skipped otherwise)
#   10 grouped, binned profile (smooth_method = "bin", bin_width = 100) with
#      a highlighted region and the delta panel
#   11 two samples, binned profile (bin_width = 50), binary calls, a
#      highlighted region given as a GRanges
# The script stops with an error when any figure fails. Warnings are printed
# per figure; on the pdf() device a font or encoding warning is an error.

args = commandArgs(trailingOnly = TRUE)
out_dir = if (length(args) >= 1L) args[1L] else file.path(tempdir(), "review-figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

in_source_tree = file.exists("DESCRIPTION") &&
  identical(unname(read.dcf("DESCRIPTION", fields = "Package")[1L, 1L]), "ggmethylation")
if (in_source_tree && requireNamespace("pkgload", quietly = TRUE)) {
  pkgload::load_all(".", quiet = TRUE)
  cat("Using ggmethylation from the source tree (pkgload::load_all()).\n")
} else {
  suppressPackageStartupMessages(library(ggmethylation))
  cat("Using the installed ggmethylation", format(utils::packageVersion("ggmethylation")), "\n")
}

bam = system.file("extdata", "synthetic.bam", package = "ggmethylation")
vcf = system.file("extdata", "synthetic.vcf.gz", package = "ggmethylation")
region = "chr1:1000-7000"
if (!nzchar(bam) || !nzchar(vcf)) stop("Fixture files not found in inst/extdata.", call. = FALSE)

results = data.frame(file = character(0), status = character(0), note = character(0),
                     stringsAsFactors = FALSE)

# Run `expr` (which draws on an open device or returns a plot to save),
# record its status and print its warnings. `fatal_warning` is a regex of
# warning messages that count as a failure.
render = function(file, expr, width = 10, height = 8, device = c("png", "pdf"),
                  fatal_warning = NULL) {
  device = match.arg(device)
  path = file.path(out_dir, file)
  warns = character(0)
  status = tryCatch(
    withCallingHandlers({
      p = expr
      if (device == "png") {
        grDevices::png(path, width = width, height = height, units = "in", res = 150)
      } else {
        grDevices::pdf(path, width = width, height = height)
      }
      tryCatch(print(p), finally = grDevices::dev.off())
      if (!file.exists(path) || file.size(path) == 0L) stop("no output written")
      "ok"
    }, warning = function(w) {
      msg = conditionMessage(w)
      warns <<- c(warns, msg)
      if (!is.null(fatal_warning) && grepl(fatal_warning, msg)) {
        stop("warning on the ", device, " device: ", msg, call. = FALSE)
      }
      invokeRestart("muffleWarning")
    }),
    error = function(e) paste("FAILED:", conditionMessage(e))
  )
  note = if (length(warns)) paste(unique(warns), collapse = "; ") else ""
  # one line per figure in figures.tsv and the Markdown job summary
  status = gsub("[\t\r\n|]+", " ", status)
  note = gsub("[\t\r\n|]+", " ", note)
  cat(sprintf("%-40s %s%s\n", file, status, if (nzchar(note)) paste0("  [warnings: ", note, "]") else ""))
  results[nrow(results) + 1L, ] <<- list(file, status, note)
  invisible(status)
}

# --- Data ---------------------------------------------------------------------
md_hp2 = read_methylation(bam, region, mod_code = c("m", "h"), group_tag = "HP", seed = 1)
md_all2 = read_methylation(bam, region, mod_code = c("m", "h"), seed = 1)
md_hp = read_methylation(bam, region, group_tag = "HP", seed = 1)
vars = read_variants(vcf, region)

# --- Figures ------------------------------------------------------------------
fig1 = function() plot_methylation(md_hp2, variants = vars)
render("01_grouped_two_codes_vcf.png", fig1())

fig2 = function() plot_methylation(md_hp, show_delta = TRUE, variants = vars)
render("02_grouped_delta_vcf.png", fig2())

render("03_ungrouped_two_codes.png", plot_methylation(md_all2))

render("04_grouped_binary.png",
       plot_methylation(md_hp, call_threshold = 0.5, call_ambiguous = 0.1))

render("05_two_samples_binary.png", {
  a = read_methylation(bam, region, group_tag = "HP", max_reads = 40, seed = 1)
  b = read_methylation(bam, region, group_tag = "HP", max_reads = 40, seed = 2)
  plot_methylation(merge_methylation(sample_A = a, sample_B = b),
                   call_threshold = 0.5, call_ambiguous = 0.1)
}, height = 10)

render("06_insertion_locus.png", {
  loci = list_insertion_loci(md_hp, min_length = 50)
  if (nrow(loci) == 0L) stop("list_insertion_loci() found no locus in the fixture")
  plot_insertion_locus(md_hp, loci[1L, ], flank = 300)
}, height = 7)

pdf_warning = "conversion failure|mbcsToSbcs|font|metric information|encoding"
render("07_grouped_two_codes_vcf.pdf", fig1(), device = "pdf", fatal_warning = pdf_warning)
render("08_grouped_delta_vcf.pdf", fig2(), device = "pdf", fatal_warning = pdf_warning)

annotation_pkgs = c("GenomicFeatures", "txdbmaker", "rtracklayer", "AnnotationDbi")
missing_pkgs = annotation_pkgs[!vapply(annotation_pkgs, requireNamespace, logical(1L),
                                       quietly = TRUE)]
if (length(missing_pkgs) == 0L) {
  render("09_gene_track.png", {
    gtf = file.path(tempdir(), "review_genes.gtf")
    attr = function(gene, tx, exon) sprintf(
      'gene_id "%s"; transcript_id "%s"; gene_name "%s"; exon_number "%d";',
      gene, tx, gene, exon)
    gtf_lines = c(
      paste("chr1", "review", "gene", 1500, 4500, ".", "+", ".",
            'gene_id "GENEA"; gene_name "GENEA";', sep = "\t"),
      paste("chr1", "review", "transcript", 1500, 4500, ".", "+", ".",
            'gene_id "GENEA"; transcript_id "GENEA.1"; gene_name "GENEA";', sep = "\t"),
      paste("chr1", "review", "exon", c(1500, 2600, 4000), c(1900, 3100, 4500),
            ".", "+", ".", attr("GENEA", "GENEA.1", 1:3), sep = "\t"),
      paste("chr1", "review", "gene", 5200, 6800, ".", "-", ".",
            'gene_id "GENEB"; gene_name "GENEB";', sep = "\t"),
      paste("chr1", "review", "transcript", 5200, 6800, ".", "-", ".",
            'gene_id "GENEB"; transcript_id "GENEB.1"; gene_name "GENEB";', sep = "\t"),
      paste("chr1", "review", "exon", c(5200, 6300), c(5600, 6800),
            ".", "-", ".", attr("GENEB", "GENEB.1", 1:2), sep = "\t")
    )
    writeLines(gtf_lines, gtf)
    genes = suppressMessages(read_annotations(gtf = gtf, region = region))
    plot_methylation(md_hp, annotations = genes)
  })
} else {
  cat(sprintf("%-40s skipped (not installed: %s)\n", "09_gene_track.png",
              paste(missing_pkgs, collapse = ", ")))
  results[nrow(results) + 1L, ] = list("09_gene_track.png", "skipped",
                                       paste("not installed:", paste(missing_pkgs, collapse = ", ")))
}

render("10_grouped_bin_highlight_delta.png",
       plot_methylation(md_hp, smooth_method = "bin", bin_width = 100, show_delta = TRUE,
                        highlight = data.frame(chrom = "chr1", start = 4501, end = 5499)))

render("11_two_samples_bin_highlight.png", {
  a = read_methylation(bam, region, group_tag = "HP", max_reads = 40, seed = 1)
  b = read_methylation(bam, region, group_tag = "HP", max_reads = 40, seed = 2)
  plot_methylation(merge_methylation(sample_A = a, sample_B = b),
                   smooth_method = "bin", bin_width = 50, call_threshold = 0.5,
                   highlight = GenomicRanges::GRanges("chr1", IRanges::IRanges(4501, 5499)))
}, height = 10)

# --- Report -------------------------------------------------------------------
utils::write.table(results, file.path(out_dir, "figures.tsv"), sep = "\t",
                   quote = FALSE, row.names = FALSE)
failed = results$file[startsWith(results$status, "FAILED")]
cat("\nFigures written to", normalizePath(out_dir), "\n")
if (length(failed) > 0L) {
  stop(length(failed), " figure(s) failed: ", paste(failed, collapse = ", "), call. = FALSE)
}
