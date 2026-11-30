# SV records in the forms long-read callers write: symbolic ALTs with a
# subtype (<DUP:TANDEM>, Manta/SVIM) and sequence-resolved records (long REF,
# 1-base ALT, with SVTYPE and END; pbsv/Sniffles2).

test_that("a symbolic ALT with a subtype is typed by its base type", {
  r = ggmethylation:::classify_variant_row("<DUP:TANDEM>", "N", 500L, end = 1500L)
  expect_identical(r$type, "DUP")
  expect_identical(r$end, 1500L)
  r = ggmethylation:::classify_variant_row("<DEL:ME:ALU>", "N", 500L, svlen = -300)
  expect_identical(r$type, "DEL")
  expect_identical(r$end, 800L)
  # Other symbolic types keep their own name
  expect_identical(ggmethylation:::classify_variant_row("<CNV>", "N", 500L)$type, "CNV")
  expect_identical(ggmethylation:::classify_variant_row("<INS:ME>", "N", 500L)$type, "INS:ME")
  expect_identical(ggmethylation:::classify_variant_row("<DELETION>", "N", 500L)$type,
                   "DELETION")
})

test_that("a sequence-resolved record with SVTYPE and END is that SV", {
  ref = paste(rep("A", 301), collapse = "")
  r = ggmethylation:::classify_variant_row("A", ref, 1000L, svtype = "DEL", end = 1300L)
  expect_identical(r$type, "DEL")
  expect_identical(r$end, 1300L)
  # SVLEN instead of END
  r = ggmethylation:::classify_variant_row("A", ref, 1000L, svtype = "DEL", svlen = -300)
  expect_identical(r$type, "DEL")
  expect_identical(r$end, 1300L)
  # Number=. INFO fields arrive as lists
  r = ggmethylation:::classify_variant_row("A", ref, 1000L, svtype = "DEL",
                                           svlen = list(-300))
  expect_identical(r$end, 1300L)
  # An inversion written with sequences of equal length
  inv = paste(rep("C", 200), collapse = "")
  r = ggmethylation:::classify_variant_row(inv, inv, 2000L, svtype = "INV", end = 2199L)
  expect_identical(r$type, "INV")
})

test_that("a sequence-resolved record shorter than 50 bp stays a short indel", {
  ref = paste(rep("A", 31), collapse = "")
  r = ggmethylation:::classify_variant_row("A", ref, 1000L, svtype = "DEL", end = 1030L)
  expect_identical(r$type, "deletion")
  expect_identical(r$end, 1000L)
  # 49 bp: short; 50 bp: an SV
  expect_identical(ggmethylation:::classify_variant_row(
    "A", "AC", 1000L, svtype = "DEL", end = 1049L)$type, "deletion")
  expect_identical(ggmethylation:::classify_variant_row(
    "A", "AC", 1000L, svtype = "DEL", end = 1050L)$type, "DEL")
  # Without END or SVLEN there is no span to draw
  expect_identical(ggmethylation:::classify_variant_row(
    "A", ref, 1000L, svtype = "DEL")$type, "deletion")
})

.write_sv_forms_vcf = function() {
  skip_if_not_installed("VariantAnnotation")
  path = tempfile(fileext = ".vcf")
  del_ref = paste(rep("A", 301), collapse = "")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "##contig=<ID=chr1,length=100000>",
    "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"t\">",
    "##INFO=<ID=END,Number=1,Type=Integer,Description=\"e\">",
    "##INFO=<ID=SVLEN,Number=.,Type=Integer,Description=\"l\">",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    "chr1\t1000\ttandem\tA\t<DUP:TANDEM>\t50\tPASS\tSVTYPE=DUP;END=1500;SVLEN=500",
    paste0("chr1\t2000\tresolved\t", del_ref, "\tA\t50\tPASS\tSVTYPE=DEL;END=2300;SVLEN=-300"),
    "chr1\t3000\tshort\tACGT\tA\t50\tPASS\tSVTYPE=DEL;END=3003;SVLEN=-3",
    "chr1\t4000\tcnv\tA\t<CNV>\t50\tPASS\tSVTYPE=CNV;END=5000",
    "chr1\t6000\tsnv\tA\tG\t50\tPASS\t."
  ), path)
  gz = Rsamtools::bgzip(path, overwrite = TRUE)
  Rsamtools::indexTabix(gz, format = "vcf")
  gz
}

test_that("read_variants types <DUP:TANDEM> and sequence-resolved SVs", {
  vd = read_variants(.write_sv_forms_vcf(), "chr1:1-10000")
  v  = vd$variants
  expect_identical(v$position, c(1000L, 2000L, 3000L, 4000L, 6000L))
  expect_identical(v$type, c("DUP", "DEL", "deletion", "CNV", "SNV"))
  expect_identical(v$end, c(1500L, 2300L, 3000L, 5000L, 6000L))
})

test_that("print.variant_data accounts for every record", {
  vd = read_variants(.write_sv_forms_vcf(), "chr1:1-10000")
  out = capture.output(print(vd))
  expect_true("Variants: 5 total" %in% out)
  counts = as.integer(sub(".*: ", "", grep("^  ", out, value = TRUE)))
  expect_identical(sum(counts), 5L)
  expect_true("  DUP: 1" %in% out)
  expect_true("  DEL: 1" %in% out)
  expect_true("  deletion: 1" %in% out)
  expect_true("  other: 1" %in% out)
})

test_that("a written-out duplication with END = POS takes its span from SVLEN", {
  res = classify_variant_row(strrep("A", 300), "A", 100L, "DUP", end = 100L,
                             svlen = 299)
  expect_equal(res$type, "DUP")
  expect_equal(res$end, 399L)
  # The same record without END
  res = classify_variant_row(strrep("A", 300), "A", 100L, "DUP", svlen = 299)
  expect_equal(res$end, 399L)
})
