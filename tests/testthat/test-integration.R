# Integration tests on a modBAM file, checked against what Rsamtools reads
# from the same file. They hold for any valid modBAM with reads in the
# region, and adapt to the data: the modification codes and the HP tag are
# looked up in the BAM first.
#
# Point them at a BAM/region with the GGMETHYLATION_TEST_BAM and
# GGMETHYLATION_TEST_REGION environment variables (the BAM path must be
# absolute or relative to tests/testthat). All tests skip when the BAM is not
# present. CI (.github/workflows/pr-checks.yaml) runs them on the shipped
# fixture with tools/run_integration_tests.R, which fails on any skip:
#   GGMETHYLATION_TEST_BAM=$PWD/inst/extdata/synthetic.bam \
#   GGMETHYLATION_TEST_REGION=chr1:1000-7000 Rscript tools/run_integration_tests.R

bam_path = Sys.getenv(
  "GGMETHYLATION_TEST_BAM",
  "/staging/leuven/stg_00096/home/lharbers/repositories/ggmethylation/data/PTCL8_PB_tumor_chr21_22_subset.bam"
)
region = Sys.getenv("GGMETHYLATION_TEST_REGION", "chr21:10000000-10010000")

# The alignments read_methylation() keeps (it skips secondary, QC-fail and
# duplicate ones), read directly with Rsamtools.
.int_scan = function(tags = character(0)) {
  gr = GenomicRanges::GRanges(region)
  param = Rsamtools::ScanBamParam(
    which = gr,
    what  = c("qname", "flag", "pos", "cigar", "strand", "seq"),
    tag   = unique(c("MM", tags)),
    flag  = Rsamtools::scanBamFlag(
      isSecondaryAlignment        = FALSE,
      isNotPassingQualityControls = FALSE,
      isDuplicate                 = FALSE
    )
  )
  Rsamtools::scanBam(bam_path, param = param)[[1]]
}

# Canonical base(s) of each modification code in the MM tags, e.g.
# list(m = "C", h = "C", a = "A"); a code can be listed on several bases
# (C+m and G-m). A combined entry (C+mh) gives each letter; a numeric ChEBI
# code is one code.
.int_mod_bases = function(mm) {
  entries = unlist(strsplit(mm[!is.na(mm)], ";", fixed = TRUE))
  heads = unique(sub("[.?]$", "", sub(",.*$", "", entries)))
  heads = heads[grepl("^[ACGTUN][+-]([a-z]+|[0-9]+)$", heads)]
  base = substr(heads, 1L, 1L)
  codes = substring(heads, 3L)
  per_head = lapply(codes, function(cd) {
    if (grepl("^[0-9]+$", cd)) cd else strsplit(cd, "")[[1]]
  })
  code = unlist(per_head)
  base = rep(base, lengths(per_head))
  lapply(split(base, factor(code, levels = unique(code))), unique)
}

# Query position (1-based, in SEQ) of a reference position, from the CIGAR
# and BAM POS; NA when the position is deleted or not covered.
.int_ref_to_query = function(cigar, pos, ref) {
  len = as.integer(regmatches(cigar, gregexpr("[0-9]+", cigar))[[1]])
  op = regmatches(cigar, gregexpr("[MIDNSHP=X]", cigar))[[1]]
  r = pos
  q = 1L
  out = rep(NA_integer_, length(ref))
  for (k in seq_along(op)) {
    if (op[k] %in% c("M", "=", "X")) {
      hit = ref >= r & ref < r + len[k]
      out[hit] = q + (ref[hit] - r)
      r = r + len[k]
      q = q + len[k]
    } else if (op[k] %in% c("I", "S")) {
      q = q + len[k]
    } else if (op[k] %in% c("D", "N")) {
      r = r + len[k]
    }
  }
  out
}

.int_complement = c(A = "T", C = "G", G = "C", T = "A", U = "A", N = "N")

test_that("read_methylation keeps every alignment in the region, with valid coordinates", {
  skip_if_not(file.exists(bam_path), "Test BAM not available")
  raw = .int_scan()
  expect_gt(length(raw$qname), 0L)  # the test region must contain reads
  bases = .int_mod_bases(raw$tag$MM)
  expect_gt(length(bases), 0L)      # and MM tags
  code = if ("m" %in% names(bases)) "m" else names(bases)[1L]

  md = read_methylation(bam_path, region, mod_code = code, max_reads = Inf)
  expect_s3_class(md, "methylation_data")
  expect_identical(md$mod_code, code)
  reads = md$reads
  expect_true(all(c("read_name", "start", "end", "bam_pos", "bam_end", "strand",
                    "is_supplementary") %in% names(reads)))

  # One row per kept alignment; supplementary copies get unique names
  expect_identical(nrow(reads), length(raw$qname))
  expect_false(anyDuplicated(reads$read_name) > 0L)
  is_supp = bitwAnd(raw$flag, 0x800L) > 0L
  expect_identical(sum(reads$is_supplementary), sum(is_supp))
  expect_setequal(unique(sub("_supp[0-9]+$", "", reads$read_name)), unique(raw$qname))
  expect_setequal(reads$bam_pos, raw$pos)

  # Clipped span inside the region and inside the full alignment span
  region_start = GenomicRanges::start(md$region)
  region_end = GenomicRanges::end(md$region)
  expect_true(all(reads$start <= reads$end))
  expect_true(all(reads$start >= region_start & reads$end <= region_end))
  expect_true(all(reads$bam_pos <= reads$start & reads$bam_end >= reads$end))
  expect_true(all(reads$strand %in% c("+", "-")))
})

test_that("read_methylation calls sit on the canonical base of the read, inside its span", {
  skip_if_not(file.exists(bam_path), "Test BAM not available")
  raw = .int_scan()
  bases = .int_mod_bases(raw$tag$MM)
  code = if ("m" %in% names(bases)) "m" else names(bases)[1L]
  md = read_methylation(bam_path, region, mod_code = code, max_reads = Inf)
  sites = md$sites
  reads = md$reads

  expect_true(all(c("read_name", "position", "mod_prob", "mod_code") %in% names(sites)))
  expect_gt(nrow(sites), 0L)
  expect_true(all(sites$mod_code == code))
  expect_false(anyNA(sites$mod_prob))
  expect_true(all(sites$mod_prob >= 0 & sites$mod_prob <= 1))
  expect_false(anyDuplicated(sites[, c("read_name", "position", "mod_code")]) > 0L)

  # Every call belongs to a read and lies in that read's (clipped) span
  idx = match(sites$read_name, reads$read_name)
  expect_false(anyNA(idx))
  expect_true(all(sites$position >= reads$start[idx] & sites$position <= reads$end[idx]))

  # Every call is on the canonical base of its MM entry in the read (SEQ is
  # reverse-complemented for reverse-strand alignments). Independent CIGAR
  # walk; canonical N matches any base.
  canonical = bases[[code]]
  if (!"N" %in% canonical) {
    read_ids = unique(sites$read_name)
    on_base = vapply(read_ids, function(rn) {
      i = match(rn, reads$read_name)
      p = sites$position[sites$read_name == rn]
      q = .int_ref_to_query(md$cigars[[rn]], reads$bam_pos[i], p)
      if (anyNA(q)) return(FALSE)
      want = if (reads$strand[i] == "-") .int_complement[canonical] else canonical
      all(toupper(substring(md$sequences[[rn]], q, q)) %in% want)
    }, logical(1L))
    expect_true(all(on_base), info = paste(read_ids[!on_base], collapse = ", "))
  }

  # Calls on inserted bases: inside the region, offset within the insertion
  ins = md$insertion_sites
  expect_true(all(c("read_name", "ref_anchor", "ins_offset", "ins_length",
                    "mod_prob", "mod_code") %in% names(ins)))
  if (nrow(ins) > 0L) {
    expect_true(all(ins$read_name %in% reads$read_name))
    expect_true(all(ins$ref_anchor >= GenomicRanges::start(md$region) &
                      ins$ref_anchor <= GenomicRanges::end(md$region)))
    expect_true(all(ins$ins_offset >= 1L & ins$ins_offset <= ins$ins_length))
    expect_true(all(ins$mod_prob >= 0 & ins$mod_prob <= 1))
  }
  cf = md$cigar_features
  expect_true(all(cf$type %in% c("I", "D", "N")))
  expect_true(all(cf$read_name %in% reads$read_name))
})

test_that("read_methylation reads several codes as it reads each code alone", {
  skip_if_not(file.exists(bam_path), "Test BAM not available")
  codes = names(.int_mod_bases(.int_scan()$tag$MM))
  md_all = read_methylation(bam_path, region, mod_code = codes, max_reads = Inf)
  expect_identical(md_all$mod_code, codes)
  expect_setequal(unique(md_all$sites$mod_code), codes)
  key = function(s) s[order(s$read_name, s$position), c("read_name", "position", "mod_prob")]
  for (code in codes) {
    md_one = read_methylation(bam_path, region, mod_code = code, max_reads = Inf)
    expect_identical(md_one$reads, md_all$reads)
    got = md_all$sites[md_all$sites$mod_code == code, , drop = FALSE]
    expect_equal(key(got), key(md_one$sites), ignore_attr = TRUE)
  }

  # A code that is in no MM tag warns and gives no calls
  absent = setdiff(c("a", "m", "h", "f", "c", "g", "e", "b", "o"), codes)[1L]
  expect_warning(
    md_none <- read_methylation(bam_path, region, mod_code = absent, max_reads = Inf),
    "not found in any MM tag"
  )
  expect_identical(nrow(md_none$sites), 0L)
})

test_that("read_methylation groups reads by their HP tag", {
  skip_if_not(file.exists(bam_path), "Test BAM not available")
  raw = .int_scan(tags = "HP")
  hp = raw$tag$HP
  if (is.null(hp) || all(is.na(hp))) {
    # No HP tag in the region: a warning and an ungrouped object
    expect_warning(
      md <- read_methylation(bam_path, region, group_tag = "HP", max_reads = Inf),
      "not found in any read"
    )
    expect_false("group" %in% names(md$reads))
    expect_null(md$group_tag)
  } else {
    md = read_methylation(bam_path, region, group_tag = "HP", max_reads = Inf)
    expect_identical(md$group_tag, "HP")
    reads = md$reads
    # Each read carries the HP value of its own alignment (matched on
    # name and position, as supplementary copies are renamed)
    key_raw = paste(raw$qname, raw$pos)
    key_md = paste(sub("_supp[0-9]+$", "", reads$read_name), reads$bam_pos)
    expect_identical(reads$group, as.character(hp)[match(key_md, key_raw)])
    expect_setequal(stats::na.omit(unique(reads$group)), unique(as.character(stats::na.omit(hp))))
    # Calls inherit their read's group
    expect_identical(md$sites$group, reads$group[match(md$sites$read_name, reads$read_name)])
  }
})

test_that("plot_methylation draws every read and one smooth line per group", {
  skip_if_not(file.exists(bam_path), "Test BAM not available")
  has_hp = !all(is.na(.int_scan(tags = "HP")$tag$HP))
  md = read_methylation(bam_path, region, max_reads = 50L, seed = 1L,
                        group_tag = if (has_hp) "HP")
  p = plot_methylation(md)
  expect_s3_class(p, "patchwork")
  expect_length(p, 2L)  # read panel and smooth panel

  # Read panel: a bar for every read and a mark for every call
  layer_data = lapply(p[[1]]$layers, function(l) l$data)
  is_df = vapply(layer_data, is.data.frame, logical(1L))
  bars = Filter(function(d) all(c("read_name", "start", "end") %in% names(d)),
                layer_data[is_df])
  marks = Filter(function(d) all(c("read_name", "position", "mod_prob") %in% names(d)),
                 layer_data[is_df])
  expect_setequal(unique(unlist(lapply(bars, function(d) d$read_name))),
                  md$reads$read_name)
  expect_identical(sum(vapply(marks, nrow, integer(1L))), nrow(md$sites))

  # Smooth panel: one line per group with calls (NA-group calls are not
  # smoothed), probabilities inside the region
  built = ggplot2::ggplot_build(p[[2]])$data
  lines = Filter(function(d) all(c("x", "y", "group") %in% names(d)) &&
                   !any(c("ymin", "ymax") %in% names(d)), built)
  expect_length(lines, 1L)
  line = lines[[1]][!is.na(lines[[1]]$y), , drop = FALSE]
  n_groups = if (has_hp) length(unique(stats::na.omit(md$sites$group))) else 1L
  expect_identical(length(unique(line$group)), n_groups)
  expect_true(all(line$y >= 0 & line$y <= 1))
  expect_true(all(line$x >= GenomicRanges::start(md$region) &
                    line$x <= GenomicRanges::end(md$region)))
})
