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

# Attribute styles as the main providers write them:
# * Ensembl: gene Name, transcripts named GENEA-201/-202, gene_id and
#   transcript_id attributes that hold IDs, not names;
# * RefSeq (NCBI): gene= on every row, transcript Name and transcript_id the
#   accession;
# * GENCODE: no Name, gene_name on every row.
.write_gff3 = function() {
  gff = tempfile(fileext = ".gff3")
  writeLines(c(
    "##gff-version 3",
    .gff3_line("gene", 1000, 2000, "+",
               "ID=gene:ENSG1;Name=GENEA;biotype=protein_coding;gene_id=ENSG1"),
    .gff3_line("mRNA", 1000, 2000, "+",
               "ID=transcript:ENST1;Parent=gene:ENSG1;Name=GENEA-201;transcript_id=ENST1"),
    # an exon shared by both transcripts
    .gff3_line("exon", 1000, 1200, "+", "Parent=transcript:ENST1,transcript:ENST2"),
    .gff3_line("exon", 1800, 2000, "+", "Parent=transcript:ENST1"),
    .gff3_line("CDS", 1100, 1200, "+", "ID=CDS:P1;Parent=transcript:ENST1", "0"),
    .gff3_line("CDS", 1800, 1900, "+", "ID=CDS:P1;Parent=transcript:ENST1", "2"),
    .gff3_line("mRNA", 1000, 1700, "+",
               "ID=transcript:ENST2;Parent=gene:ENSG1;Name=GENEA-202;transcript_id=ENST2"),
    .gff3_line("exon", 1500, 1700, "+", "Parent=transcript:ENST2"),
    .gff3_line("gene", 3000, 4000, "-", "ID=gene-LINC1;Name=LINC1;gene=LINC1"),
    .gff3_line("lnc_RNA", 3000, 4000, "-",
               "ID=rna-NR_1;Parent=gene-LINC1;Name=NR_1;gene=LINC1;transcript_id=NR_1"),
    .gff3_line("exon", 3000, 3200, "-",
               "ID=exon-NR_1-1;Parent=rna-NR_1;gene=LINC1;transcript_id=NR_1"),
    .gff3_line("exon", 3800, 4000, "-",
               "ID=exon-NR_1-2;Parent=rna-NR_1;gene=LINC1;transcript_id=NR_1"),
    .gff3_line("gene", 6000, 6500, "+",
               "ID=ENSG3.1;gene_id=ENSG3.1;gene_name=GENEC"),
    .gff3_line("transcript", 6000, 6500, "+",
               "ID=ENST3.1;Parent=ENSG3.1;gene_id=ENSG3.1;transcript_id=ENST3.1;gene_name=GENEC"),
    .gff3_line("exon", 6000, 6500, "+",
               "ID=exon:ENST3.1:1;Parent=ENST3.1;transcript_id=ENST3.1;gene_name=GENEC")
  ), gff)
  gff
}

test_that("a GFF3 gives gene names from the parent gene, and collapses per gene", {
  skip_if_not_installed("rtracklayer")
  skip_if_not_installed("txdbmaker")
  gff = .write_gff3()
  on.exit(clear_annotation_cache(), add = TRUE)

  # makeTxDbFromGRanges() names the transcripts by their transcript_id
  ann_all = suppressMessages(read_annotations(gtf = gff, region = "chr1:900-7000",
                                              collapse_transcripts = FALSE))
  names_by_tx = setNames(ann_all$transcripts$gene_name, ann_all$transcripts$tx_name)
  tx = c("ENST1", "ENST2", "NR_1", "ENST3.1")
  expect_setequal(names(names_by_tx), tx)
  # gene Name (Ensembl, RefSeq), gene_name (GENCODE)
  expect_identical(unname(names_by_tx[tx]), c("GENEA", "GENEA", "LINC1", "GENEC"))
  # The shared exon belongs to both transcripts (2 + 2 + 2 + 1 exons)
  expect_identical(sum(ann_all$exons$exon_start == 1000L), 2L)
  expect_identical(nrow(ann_all$exons), 7L)

  ann = suppressMessages(read_annotations(gtf = gff, region = "chr1:900-7000"))
  txs = ann$transcripts[order(ann$transcripts$tx_start), ]
  expect_identical(txs$gene_name, c("GENEA", "LINC1", "GENEC"))
  expect_identical(txs$tx_name, c("ENST1", "NR_1", "ENST3.1"))  # longest CDS
})

test_that("a GFF3 without transcript_id attributes matches transcripts by Name or ID", {
  skip_if_not_installed("rtracklayer")
  skip_if_not_installed("txdbmaker")
  gff = tempfile(fileext = ".gff3")
  writeLines(c(
    "##gff-version 3",
    .gff3_line("gene", 1000, 2000, "+", "ID=gene:ENSG1;Name=GENEA"),
    .gff3_line("mRNA", 1000, 2000, "+", "ID=transcript:ENST1;Parent=gene:ENSG1;Name=GENEA-201"),
    .gff3_line("exon", 1000, 2000, "+", "Parent=transcript:ENST1"),
    .gff3_line("gene", 3000, 4000, "-", "ID=gene-LINC1;gene=LINC1"),
    .gff3_line("lnc_RNA", 3000, 4000, "-", "ID=rna-NR_1;Parent=gene-LINC1;gene=LINC1"),
    .gff3_line("exon", 3000, 4000, "-", "Parent=rna-NR_1"),
    .gff3_line("gene", 5000, 5500, "+", "ID=gene-X"),
    .gff3_line("transcript", 5000, 5500, "+", "ID=rna-X;Parent=gene-X"),
    .gff3_line("exon", 5000, 5500, "+", "Parent=rna-X")
  ), gff)
  on.exit(clear_annotation_cache(), add = TRUE)

  ann = suppressMessages(read_annotations(gtf = gff, region = "chr1:900-6000"))
  txs = ann$transcripts[order(ann$transcripts$tx_start), ]
  expect_identical(txs$tx_name, c("GENEA-201", "rna-NR_1", "rna-X"))
  # gene Name, gene=, gene ID
  expect_identical(txs$gene_name, c("GENEA", "LINC1", "gene-X"))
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

test_that("a GFF3 transcript without a Parent keeps its own name", {
  # The exon row has no ID but a Name: an NA parent must not match it.
  gr = GenomicRanges::GRanges(
    "chr1", IRanges::IRanges(c(100, 100, 100, 100), c(900, 900, 400, 400)),
    type = c("gene", "mRNA", "mRNA", "exon")
  )
  gr$ID = c("gene1", "tx1", "orphan", NA)
  gr$Name = c("GENE1", "tx1", "orphan", "exon-name")
  gr$Parent = IRanges::CharacterList("gene1" = character(0), "gene1", character(0),
                                     c("tx1", "orphan"))
  names(gr$Parent) = NULL
  expect_equal(.gff3_gene_names(c("tx1", "orphan"), gr), c("GENE1", "orphan"))
})
