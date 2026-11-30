# Gene names from read_annotations() for each kind of input: a GFF3 file
# (Ensembl and RefSeq attribute styles) and a TxDb (gene IDs).

skip_if_not_installed("GenomicFeatures")

# makeTxDb() has moved from GenomicFeatures to txdbmaker
.make_txdb = if (requireNamespace("txdbmaker", quietly = TRUE)) {
  txdbmaker::makeTxDb
} else {
  getExportedValue("GenomicFeatures", "makeTxDb")
}

.gff3_line = function(type, start, end, strand, attrs, phase = ".") {
  paste("chr1", "test", type, start, end, ".", strand, phase, attrs, sep = "\t")
}

# Ensembl style (gene Name, transcripts named GENEA-201/-202) and RefSeq
# style (gene= attribute on every row, transcript without Name).
.write_gff3 = function() {
  gff = tempfile(fileext = ".gff3")
  writeLines(c(
    "##gff-version 3",
    .gff3_line("gene", 1000, 2000, "+", "ID=gene:ENSG1;Name=GENEA;biotype=protein_coding"),
    .gff3_line("mRNA", 1000, 2000, "+", "ID=transcript:ENST1;Parent=gene:ENSG1;Name=GENEA-201"),
    .gff3_line("exon", 1000, 1200, "+", "Parent=transcript:ENST1"),
    .gff3_line("exon", 1800, 2000, "+", "Parent=transcript:ENST1"),
    .gff3_line("CDS", 1100, 1200, "+", "ID=CDS:P1;Parent=transcript:ENST1", "0"),
    .gff3_line("CDS", 1800, 1900, "+", "ID=CDS:P1;Parent=transcript:ENST1", "2"),
    .gff3_line("mRNA", 1000, 1700, "+", "ID=transcript:ENST2;Parent=gene:ENSG1;Name=GENEA-202"),
    .gff3_line("exon", 1000, 1200, "+", "Parent=transcript:ENST2"),
    .gff3_line("exon", 1500, 1700, "+", "Parent=transcript:ENST2"),
    .gff3_line("gene", 3000, 4000, "-", "ID=gene-LINC1;gene=LINC1"),
    .gff3_line("lnc_RNA", 3000, 4000, "-", "ID=rna-NR_1;Parent=gene-LINC1;gene=LINC1"),
    .gff3_line("exon", 3000, 3200, "-", "ID=exon-NR_1-1;Parent=rna-NR_1;gene=LINC1"),
    .gff3_line("exon", 3800, 4000, "-", "ID=exon-NR_1-2;Parent=rna-NR_1;gene=LINC1"),
    .gff3_line("gene", 5000, 5500, "+", "ID=gene-X"),
    .gff3_line("transcript", 5000, 5500, "+", "ID=rna-X;Parent=gene-X"),
    .gff3_line("exon", 5000, 5500, "+", "Parent=rna-X")
  ), gff)
  gff
}

test_that("a GFF3 gives gene names from the parent gene, and collapses per gene", {
  skip_if_not_installed("rtracklayer")
  skip_if_not_installed("txdbmaker")
  gff = .write_gff3()
  on.exit(clear_annotation_cache(), add = TRUE)

  ann_all = suppressMessages(read_annotations(gtf = gff, region = "chr1:900-6000",
                                              collapse_transcripts = FALSE))
  names_by_tx = setNames(ann_all$transcripts$gene_name, ann_all$transcripts$tx_name)
  expect_setequal(names(names_by_tx), c("GENEA-201", "GENEA-202", "rna-NR_1", "rna-X"))
  expect_identical(unname(names_by_tx[c("GENEA-201", "GENEA-202", "rna-NR_1", "rna-X")]),
                   c("GENEA", "GENEA", "LINC1", "gene-X"))  # Name, Name, gene=, ID

  ann = suppressMessages(read_annotations(gtf = gff, region = "chr1:900-6000"))
  txs = ann$transcripts[order(ann$transcripts$tx_start), ]
  expect_identical(txs$gene_name, c("GENEA", "LINC1", "gene-X"))
  expect_identical(txs$tx_name, c("GENEA-201", "rna-NR_1", "rna-X"))  # longest CDS
})

test_that("a TxDb labels genes with its gene IDs", {
  skip_if_not_installed("AnnotationDbi")
  txdb = suppressWarnings(.make_txdb(
    transcripts = data.frame(tx_id = 1:2, tx_name = c("NM_1", "NM_2"),
                             tx_chrom = "chr1", tx_strand = "-",
                             tx_start = c(1000L, 1000L), tx_end = c(2000L, 1500L)),
    splicings = data.frame(tx_id = 1:2, exon_rank = 1L, exon_start = 1000L,
                           exon_end = c(2000L, 1500L)),
    genes = data.frame(tx_id = 1:2, gene_id = "7157")
  ))
  ann = read_annotations(txdb = txdb, region = "chr1:900-2100")
  expect_identical(ann$transcripts$gene_name, "7157")
  expect_identical(ann$transcripts$tx_name, "NM_1")
  expect_identical(ann$transcripts$strand, "-")
})

test_that("an unknown chromosome warns with the annotation's sequences", {
  txdb = suppressWarnings(.make_txdb(
    transcripts = data.frame(tx_id = 1:12, tx_name = paste0("T", 1:12),
                             tx_chrom = paste0("chr", 1:12), tx_strand = "+",
                             tx_start = 1000L, tx_end = 2000L),
    splicings = data.frame(tx_id = 1:12, exon_rank = 1L, exon_start = 1000L,
                           exon_end = 2000L)
  ))
  expect_warning(
    read_annotations(txdb = txdb, region = "1:1000-2000"),
    "sequences \\(chr1, chr2, .*, chr10, \\.\\.\\. \\(12 total\\)\\)"
  )
})
