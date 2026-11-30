# read_variants() against the synthetic fixture VCF.

test_that("read_variants stores bnd_match_tol for the SA overlay", {
  skip_if_not_installed("VariantAnnotation")
  vcf = testthat::test_path("fixtures", "synthetic.vcf.gz")
  vd = read_variants(vcf, "chr1:1000-7000")
  expect_identical(vd$bnd_match_tol, 50L)
  expect_setequal(vd$variants$type, c("SNV", "DEL", "BND"))
  expect_identical(
    read_variants(vcf, "chr1:1000-7000", bnd_match_tol = 5)$bnd_match_tol, 5L
  )
})

test_that("read_variants returns the fixture variants exactly", {
  skip_if_not_installed("VariantAnnotation")
  vcf = testthat::test_path("fixtures", "synthetic.vcf.gz")
  v = read_variants(vcf, "chr1:1000-7000")$variants
  expect_identical(v, data.frame(
    position   = c(3000L, 3899L, 6000L),
    ref        = c("A", "A", "A"),
    alt        = c("G", "<DEL>", "A[chr7:5000["),
    type       = c("SNV", "DEL", "BND"),
    end        = c(3000L, 4049L, 6000L),  # <DEL> of 3900-4049 after padding base 3899
    mate_chrom = c(NA, NA, "chr7"),
    mate_pos   = c(NA, NA, 5000L),
    stringsAsFactors = FALSE
  ))
})

test_that("the fixture <DEL> bar covers exactly the bases the reads delete", {
  skip_if_not_installed("VariantAnnotation")
  md = read_methylation(fixture_bam(), "chr1:1000-7000")
  dels = md$cigar_features[md$cigar_features$type == "D" &
                             md$cigar_features$length >= 100L, ]
  expect_identical(unique(dels$ref_start), 3900L)
  expect_identical(unique(dels$ref_end), 4049L)

  v  = read_variants(fixture_vcf(), "chr1:1000-7000")$variants
  sv = v[v$type == "DEL", ]
  reads = md$reads[md$reads$read_name %in% dels$read_name, ]
  reads$lane = seq_len(nrow(reads))
  layers = ggmethylation:::build_sv_layer(reads, sv, 1000L, 7000L)
  seg = layers[[1L]]$data
  expect_identical(unique(seg$seg_left), 3900L)
  expect_identical(unique(seg$seg_right), 4049L)
})

test_that("read_variants validates bnd_match_tol", {
  skip_if_not_installed("VariantAnnotation")
  vcf = testthat::test_path("fixtures", "synthetic.vcf.gz")
  for (bad in list(-1, c(10, 20), NA_real_, Inf, "50", NULL)) {
    expect_error(read_variants(vcf, "chr1:1000-7000", bnd_match_tol = bad),
                 "bnd_match_tol")
  }
  expect_identical(read_variants(vcf, "chr1:1000-7000", bnd_match_tol = 0)$bnd_match_tol, 0L)
  # Non-whole values are still accepted (stored truncated, as before)
  expect_identical(read_variants(vcf, "chr1:1000-7000", bnd_match_tol = 12.5)$bnd_match_tol, 12L)
  expect_error(read_variants(vcf, "chr1:1000-7000", bnd_match_tol = 3e9), "bnd_match_tol")
})

test_that("read_variants validates vcf", {
  skip_if_not_installed("VariantAnnotation")
  vcf = testthat::test_path("fixtures", "synthetic.vcf.gz")
  for (bad in list(NULL, NA_character_, "", c(vcf, vcf), 1)) {
    expect_error(read_variants(bad, "chr1:1000-7000"),
                 "`vcf` must be a single non-empty character string")
  }
  expect_error(read_variants(file.path(tempdir(), "absent.vcf.gz"), "chr1:1000-7000"),
               "`vcf` file not found")
})

test_that("the vcf check accepts remote URLs without touching the network", {
  # No VariantAnnotation needed: only the argument check is exercised.
  check = ggmethylation:::.check_vcf_path
  for (url in c("http://example.org/calls.vcf.gz",
                "https://example.org/calls.vcf.gz",
                "ftp://ftp.example.org/calls.vcf.gz",
                "s3://bucket/calls.vcf.gz",
                "gs://bucket/calls.vcf.gz")) {
    expect_identical(check(url), url)
  }
  expect_identical(check(test_path("fixtures", "synthetic.vcf.gz")),
                   test_path("fixtures", "synthetic.vcf.gz"))
  # Local paths, including ones that merely contain "http", must exist
  for (bad in c(file.path(tempdir(), "absent.vcf.gz"), "http_calls.vcf.gz",
                "file://calls.vcf.gz")) {
    expect_error(check(bad), "`vcf` file not found")
  }
  for (bad in list(NULL, NA_character_, "", c("a", "b"), 1)) {
    expect_error(check(bad), "`vcf` must be a single non-empty character string")
  }
})

test_that("read_variants warns when the region's chromosome is not in the VCF", {
  skip_if_not_installed("VariantAnnotation")
  vcf = testthat::test_path("fixtures", "synthetic.vcf.gz")
  # The fixture uses "chr1"; "1" is the Ensembl-style name of the same contig.
  expect_warning(vd <- read_variants(vcf, "1:1000-7000"), "chr1' vs '1")
  expect_s3_class(vd, "variant_data")
  expect_equal(nrow(vd$variants), 0L)
  # A declared contig without records in the region is silently empty
  expect_silent(vd7 <- read_variants(vcf, "chr7:1-1000"))
  expect_equal(nrow(vd7$variants), 0L)
})

test_that("read_variants reads a VCF without INFO header lines", {
  skip_if_not_installed("VariantAnnotation")
  path = tempfile(fileext = ".vcf")
  writeLines(c(
    "##fileformat=VCFv4.2",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    "chr1\t100\t.\tA\tG\t50\tPASS\t.",
    "chr1\t200\t.\tAC\tGT\t50\tPASS\t."
  ), path)
  gz = Rsamtools::bgzip(path, overwrite = TRUE)
  Rsamtools::indexTabix(gz, format = "vcf")
  expect_silent(vd <- read_variants(gz, "chr1:1-1000"))
  expect_identical(vd$variants$type, c("SNV", "MNV"))
  # No ##contig lines: the tabix index still knows "chr1", but not "1"
  expect_warning(read_variants(gz, "1:1-1000"), "not among the VCF's contigs")
})
