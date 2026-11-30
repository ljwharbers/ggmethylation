# Tests for extract_variant_bases() in R/variant_overlay.R
# Internal function — call via ggmethylation:::extract_variant_bases()
#
# Signature:
#   extract_variant_bases(reads, sequences, cigars, variants)
#
# reads    : data.frame with columns read_name, start, end, strand, lane
# sequences: named character vector keyed by read_name
# cigars   : named character vector keyed by read_name
# variants : data.frame with columns position, ref, alt, type
#
# Returns: data.frame with columns read_name, position, base,
#          variant_class, lane

# Helper: build reads data.frame
make_reads = function(read_name, start, end, lane = 1L, bam_pos = start) {
  data.frame(
    read_name = read_name,
    start     = start,
    end       = end,
    bam_pos   = bam_pos,
    strand    = "+",
    lane      = lane,
    stringsAsFactors = FALSE
  )
}

# Helper: build variants data.frame
make_variants = function(position, ref, alt, type = "SNV") {
  data.frame(
    position = as.integer(position),
    ref      = ref,
    alt      = alt,
    type     = type,
    stringsAsFactors = FALSE
  )
}

# --- Test 1: basic 16M CIGAR, variant at position 103, base matches ref ---

test_that("extract_variant_bases extracts correct base — ref classification", {
  # Read: starts at 100, 16M CIGAR -> covers 100..115
  # Sequence: 16 chars; position 103 is 0-indexed offset 3 -> query pos 4 (1-indexed)
  seq_str = "ACGTACGTACGTACGT"  # 16 bp; query pos 4 = 'T'
  reads    = make_reads("r1", 100L, 115L, lane = 1L)
  seqs     = c(r1 = seq_str)
  cigs     = c(r1 = "16M")
  variants = make_variants(position = 103L, ref = "T", alt = "A")

  result = ggmethylation:::extract_variant_bases(reads, seqs, cigs, variants)

  expect_equal(nrow(result), 1L)
  expect_equal(result$read_name, "r1")
  expect_equal(result$position, 103L)
  expect_equal(result$base, "T")
  expect_equal(result$variant_class, "ref")
  expect_equal(result$lane, 1L)
})

test_that("extract_variant_bases classifies alt correctly", {
  seq_str  = "ACGAACGTACGTACGT"  # position 103 = query pos 4 = 'A' (0-based offset 3)
  reads    = make_reads("r1", 100L, 115L, lane = 2L)
  seqs     = c(r1 = seq_str)
  cigs     = c(r1 = "16M")
  variants = make_variants(position = 103L, ref = "T", alt = "A")

  result = ggmethylation:::extract_variant_bases(reads, seqs, cigs, variants)

  expect_equal(nrow(result), 1L)
  expect_equal(result$variant_class, "alt")
  expect_equal(result$lane, 2L)
})

# --- Test 2: deletion in CIGAR, variant at deleted position -> "del" ---

test_that("extract_variant_bases classifies deleted position as del", {
  # 3M1D12M from ref 100:
  #   ref 100-102 -> query 1-3 (3M)
  #   ref 103     -> DELETED
  #   ref 104-115 -> query 4-15 (12M)
  seq_str  = "ACGACGTACGTABC"   # 15 bp (only 15 query bases because 1 deleted)
  reads    = make_reads("r1", 100L, 115L, lane = 1L)
  seqs     = c(r1 = seq_str)
  cigs     = c(r1 = "3M1D12M")
  variants = make_variants(position = 103L, ref = "T", alt = "A")

  result = ggmethylation:::extract_variant_bases(reads, seqs, cigs, variants)

  expect_equal(nrow(result), 1L)
  expect_equal(result$variant_class, "del")
  expect_equal(result$base, "-")
})

# --- Test 3: variant outside read span -> 0-row result ---

test_that("extract_variant_bases returns 0 rows when variant is outside read span", {
  reads    = make_reads("r1", 100L, 115L)
  seqs     = c(r1 = "ACGTACGTACGTACGT")
  cigs     = c(r1 = "16M")
  variants = make_variants(position = 200L, ref = "A", alt = "T")

  result = ggmethylation:::extract_variant_bases(reads, seqs, cigs, variants)

  expect_equal(nrow(result), 0L)
  expect_true(all(c("read_name", "position", "base", "variant_class", "lane")
                  %in% names(result)))
})

# --- Test 4: empty variants data.frame -> 0-row result ---

test_that("extract_variant_bases returns 0 rows for empty variants", {
  reads = make_reads("r1", 100L, 115L)
  seqs  = c(r1 = "ACGTACGTACGTACGT")
  cigs  = c(r1 = "16M")
  # Build a 0-row variants data.frame directly to avoid data.frame() recycling
  variants = data.frame(
    position = integer(0L),
    ref      = character(0L),
    alt      = character(0L),
    type     = character(0L),
    stringsAsFactors = FALSE
  )

  result = ggmethylation:::extract_variant_bases(reads, seqs, cigs, variants)

  expect_equal(nrow(result), 0L)
  expect_true(all(c("read_name", "position", "base", "variant_class", "lane")
                  %in% names(result)))
})

# --- Test 5: multiple reads, multiple variants -> correct row count ---

test_that("extract_variant_bases handles multiple reads and variants", {
  # Two reads, each spanning 100..119 (20 bp, 20M)
  # Two variants: at positions 105 and 110
  # Each read spans both variants -> 2 reads * 2 variants = 4 rows
  seq1 = "ACGTACGTACGTACGTACGT"  # 20 bp
  seq2 = "TTTTTTTTTTTTTTTTTTTT"  # 20 bp

  reads = rbind(
    make_reads("r1", 100L, 119L, lane = 1L),
    make_reads("r2", 100L, 119L, lane = 2L)
  )
  seqs = c(r1 = seq1, r2 = seq2)
  cigs = c(r1 = "20M", r2 = "20M")

  variants = rbind(
    make_variants(position = 105L, ref = "A", alt = "T"),
    make_variants(position = 110L, ref = "G", alt = "C")
  )

  result = ggmethylation:::extract_variant_bases(reads, seqs, cigs, variants)

  expect_equal(nrow(result), 4L)
  expect_equal(sort(unique(result$read_name)), c("r1", "r2"))
  expect_equal(sort(unique(result$position)), c(105L, 110L))
})

# --- Test 6: clipped start regression (issue #19) ---
# Read's true BAM POS is before the queried region, so reads$start is clipped.
# The CIGAR must be walked from bam_pos, not the clipped start.
#
# Layout: bam_pos=100, clipped start=140, variant at ref pos 143, 50M CIGAR.
#   correct q_pos = 1 + (143-100) = 44  -> seq_str[44] = 'G'
#   wrong   q_pos = 1 + (143-140) =  4  -> seq_str[4]  = 'A'
# ref='G' alt='A': correct gives "ref", wrong gives "alt" -- discriminating.
test_that("extract_variant_bases uses bam_pos for CIGAR walk when start is clipped", {
  seq_str  = "AAAACCCCGGGGTTTTAAAACCCCGGGGTTTTAAAACCCCGGGGTTTTAA"  # 50 bp
  bam_pos  = 100L
  clipped  = 140L

  # seq_str[44] = 'G' (within GGGG block 41-44), seq_str[4] = 'A' (AAAA block 1-4)
  correct_base = substr(seq_str, 44L, 44L)  # 'G' — base at correct q_pos 44
  wrong_base   = substr(seq_str, 4L,  4L)   # 'A' — base at wrong q_pos 4
  expect_false(correct_base == wrong_base)    # confirm they differ

  reads    = make_reads("r1", start = clipped, end = 149L, lane = 1L,
                         bam_pos = bam_pos)
  seqs     = c(r1 = seq_str)
  cigs     = c(r1 = "50M")
  variants = make_variants(position = 143L, ref = correct_base, alt = wrong_base)

  result = ggmethylation:::extract_variant_bases(reads, seqs, cigs, variants)

  expect_equal(nrow(result), 1L)
  expect_equal(result$base, correct_base)
  expect_equal(result$variant_class, "ref")
})

# --- Pinned output on a mixed input (guards the vectorised implementation) ---
# r1: soft clip, insertion, deletion (ref 110-113), hard clip; listed twice.
# r2: reverse strand, starts before the region (bam_pos 90 < start 100), an N
#     skip over ref 100-104 and lowercase bases at ref 105-114.
# r3: sequence shorter than its CIGAR (positions past SEQ are skipped).
# r4: no CIGAR (skipped).
# r5: hard clip; `end` past the alignment end (uncovered positions -> "del").
# Variants are unsorted; 95 and 200 lie outside every clipped span.
test_that("extract_variant_bases output is pinned on a mixed input", {
  reads = data.frame(
    read_name = c("r1", "r2", "r3", "r4", "r5", "r1"),
    start     = c(100L, 100L, 100L, 100L, 100L, 100L),
    end       = c(123L, 124L, 129L, 129L, 127L, 123L),
    bam_pos   = c(100L, 90L, 100L, 100L, 100L, 100L),
    strand    = c("+", "-", "+", "+", "-", "+"),
    lane      = 1:6,
    stringsAsFactors = FALSE
  )
  seqs = c(
    r1 = "NNNACGTAGGTTGCAACGTACGTAC",
    r2 = "ACGTACGTACgtacgtacgtACGTACGTAC",
    r3 = "ACGTACGTACGTACGTACGT",
    r4 = "ACGTACGTACGTACGTACGTACGTACGTAC",
    r5 = "TTTTTCCCCCGGGGGAAAAA"
  )
  cigs = c(r1 = "3S5M2I5M4D10M1H", r2 = "10M5N20M", r3 = "30M", r5 = "5H20M")
  variants = data.frame(
    position = c(120L, 102L, 111L, 95L, 200L, 105L, 125L),
    ref      = c("a", "G", "C", "A", "A", "t", "C"),
    alt      = c("C", "t", "T", "G", "T", "G", "A"),
    type     = "SNV",
    stringsAsFactors = FALSE
  )

  result = ggmethylation:::extract_variant_bases(reads, seqs, cigs, variants)

  r1 = list(pos = c(120L, 102L, 111L, 105L), base = c("G", "G", "-", "T"),
            cls = c("other", "ref", "del", "ref"))
  expected = data.frame(
    read_name = rep(c("r1", "r2", "r3", "r5", "r1"), c(4L, 4L, 3L, 5L, 4L)),
    position  = c(r1$pos, 120L, 102L, 111L, 105L, 102L, 111L, 105L,
                  120L, 102L, 111L, 105L, 125L, r1$pos),
    base      = c(r1$base, "C", "-", "a", "g", "G", "T", "C",
                  "-", "T", "G", "C", "-", r1$base),
    variant_class = c(r1$cls, "alt", "del", "other", "alt", "ref", "alt",
                      "other", "del", "alt", "other", "other", "del", r1$cls),
    lane      = rep(c(1L, 2L, 3L, 5L, 6L), c(4L, 4L, 3L, 5L, 4L)),
    stringsAsFactors = FALSE
  )
  expect_identical(result, expected)
})

test_that("extract_variant_bases skips reads whose sequence or CIGAR is NA", {
  reads = rbind(make_reads("r1", 100L, 115L, lane = 1L),
                make_reads("r2", 100L, 115L, lane = 2L),
                make_reads("r3", 100L, 115L, lane = 3L))
  seqs = c(r1 = NA_character_, r2 = "ACGTACGTACGTACGT", r3 = "ACGTACGTACGTACGT")
  cigs = c(r1 = "16M", r2 = "16M", r3 = NA_character_)
  variants = make_variants(position = 103L, ref = "T", alt = "A")

  result = ggmethylation:::extract_variant_bases(reads, seqs, cigs, variants)

  expect_identical(result$read_name, "r2")
  expect_identical(result$variant_class, "ref")
})

test_that(".classify_allele is shared, case-insensitive and always character", {
  expect_identical(.classify_allele(c("a", "G", "t", "-"), "A", "g"),
                   c("ref", "alt", "other", "other"))
  # A missing allele never matches; a missing base gives NA, still character
  expect_identical(.classify_allele(c("A", "G"), c("A", NA), c(NA, "G")), c("ref", "alt"))
  expect_identical(.classify_allele(NA_character_, "A", "G"), NA_character_)
  expect_identical(.classify_allele(character(0), "A", "G"), character(0))
})

test_that(".snv_genotype gives REF / ALT / NA per read", {
  bam_data = list(
    seq   = c("ACGTA", "ACCTA", "AAGTA", "ACG", "acgta"),
    cigar = c("5M", "5M", "5M", "3M", "2M1D3M"),
    pos   = c(100L, 100L, 100L, 100L, 100L)
  )
  # At 101 reads 1, 2, 4 and 5 carry C, read 3 carries A (lower case counts)
  expect_identical(.snv_genotype(bam_data, 1:5, 101L, "C", "A"),
                   c("REF", "REF", "ALT", "REF", "REF"))
  # 103: past read 4's end; read 5 has G there (after its deletion at 102)
  expect_identical(.snv_genotype(bam_data, c(4L, 5L), 103L, "T", "G"), c(NA, "ALT"))
  # A single read without a base there (inside the deletion) gives one NA
  expect_identical(.snv_genotype(bam_data, 5L, 102L, "G", "T"), NA_character_)
  # Another base than REF or ALT is no group; rows follow `idx`
  expect_identical(.snv_genotype(bam_data, c(2L, 1L, 3L), 102L, "G", "C"),
                   c("ALT", "REF", "REF"))
  expect_identical(.snv_genotype(bam_data, 3L, 101L, "C", "T"), NA_character_)
})
