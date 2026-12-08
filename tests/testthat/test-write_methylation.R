# write_methylation(): TSV and BED export.

# Two reads (r1 on +, r2 on -) with sites given out of coordinate order and
# with two modification codes.
make_write_data = function() {
  md = empty_methylation_data(region_to_granges("chr1:99990-100010"), c("m", "h"), NULL)
  md$reads = data.frame(
    read_name = c("r1", "r2"), start = c(99990L, 99990L), end = c(100010L, 100010L),
    bam_pos = c(99990L, 99990L), strand = c("+", "-"), is_supplementary = FALSE,
    sa_chrom = NA_character_, sa_pos = NA_integer_, clip_side = NA_character_,
    stringsAsFactors = FALSE
  )
  md$sites = data.frame(
    position  = c(100000L, 100005L, 99995L, 99995L),
    mod_prob  = c(0.8567, 0.5, 1, 0.0004),
    read_name = c("r1", "r2", "r2", "r1"),
    mod_code  = c("m", "m", "h", "m"),
    stringsAsFactors = FALSE
  )
  md
}

test_that("BED export has integer scores, mod_code in the name and sorted rows", {
  prefix = file.path(tempfile("bedout"), "x")
  write_methylation(make_write_data(), prefix, format = "bed", reads = FALSE)
  lines = readLines(paste0(prefix, "_sites.bed"))
  expect_identical(lines, c(
    "chr1\t99994\t99995\tr1:m\t0\t+",
    "chr1\t99994\t99995\tr2:h\t1000\t-",
    "chr1\t99999\t100000\tr1:m\t857\t+",
    "chr1\t100004\t100005\tr2:m\t500\t-"
  ))
})

test_that("BED export works gzip-compressed", {
  prefix = file.path(tempfile("bedgz"), "x")
  write_methylation(make_write_data(), prefix, format = "bed", reads = FALSE, gzip = TRUE)
  lines = readLines(gzfile(paste0(prefix, "_sites.bed.gz")))
  expect_length(lines, 4L)
  expect_identical(lines[3], "chr1\t99999\t100000\tr1:m\t857\t+")
})

test_that("an object without sites writes an empty BED and a TSV", {
  md = empty_methylation_data(region_to_granges("chr1:1-100"), "m", NULL)
  prefix = file.path(tempfile("empty"), "x")
  write_methylation(md, prefix, format = "bed")
  expect_length(readLines(paste0(prefix, "_sites.bed")), 0L)
  write_methylation(md, prefix, format = "tsv")
  expect_length(readLines(paste0(prefix, "_sites.tsv")), 1L)  # header only
})

test_that("reads TSV mean_mod_prob pools every modification code of a read", {
  prefix = file.path(tempfile("tsvout"), "x")
  write_methylation(make_write_data(), prefix, sites = FALSE)
  reads = utils::read.delim(paste0(prefix, "_reads.tsv"))
  # r1: m 0.8567 and m 0.0004; r2: m 0.5 and h 1.
  expect_equal(reads$mean_mod_prob, c((0.8567 + 0.0004) / 2, (0.5 + 1) / 2))
})

test_that("write_methylation validates its arguments, naming them", {
  md = make_write_data()
  prefix = file.path(tempfile("bad"), "x")
  expect_error(write_methylation(md, prefix, reads = NA), "`reads` must be TRUE or FALSE")
  expect_error(write_methylation(md, prefix, sites = "yes"), "`sites` must be TRUE or FALSE")
  expect_error(write_methylation(md, prefix, gzip = c(TRUE, FALSE)), "`gzip` must be TRUE or FALSE")
  expect_error(write_methylation(md, NA_character_), "`prefix` must be")
  expect_error(write_methylation(md, ""), "`prefix` must be")
  expect_error(write_methylation(md$sites, prefix), "`data` must be")
  expect_false(dir.exists(dirname(prefix)))

  expect_warning(write_methylation(md, prefix, reads = FALSE, sites = FALSE),
                 "Nothing to write")
  expect_false(dir.exists(dirname(prefix)))
})

# Second sample: only r1 and its sites.
make_multi_write_data = function() {
  md_a = make_write_data()
  md_b = make_write_data()
  md_b$reads = md_b$reads[md_b$reads$read_name == "r1", , drop = FALSE]
  md_b$sites = md_b$sites[md_b$sites$read_name == "r1", , drop = FALSE]
  merge_methylation(A = md_a, B = md_b)
}

test_that("write_methylation writes one file set per sample of a multi_methylation_data", {
  multi = make_multi_write_data()
  dir = tempfile("multi")
  prefix = file.path(dir, "run")

  expect_invisible(out <- write_methylation(multi, prefix))
  expect_identical(out, multi)
  expect_setequal(list.files(dir), c("run_A_reads.tsv", "run_A_sites.tsv",
                                     "run_B_reads.tsv", "run_B_sites.tsv"))
  expect_equal(nrow(utils::read.delim(file.path(dir, "run_A_reads.tsv"))), 2L)
  expect_equal(nrow(utils::read.delim(file.path(dir, "run_B_reads.tsv"))), 1L)
  expect_equal(nrow(utils::read.delim(file.path(dir, "run_A_sites.tsv"))), 4L)
  expect_equal(nrow(utils::read.delim(file.path(dir, "run_B_sites.tsv"))), 2L)

  write_methylation(multi, prefix, format = "bed", reads = FALSE)
  expect_length(readLines(file.path(dir, "run_A_sites.bed")), 4L)
  expect_length(readLines(file.path(dir, "run_B_sites.bed")), 2L)
})

test_that("write_methylation writes gzipped per-sample files", {
  multi = make_multi_write_data()
  dir = tempfile("multigz")
  prefix = file.path(dir, "run")

  write_methylation(multi, prefix, gzip = TRUE)
  write_methylation(multi, prefix, format = "bed", reads = FALSE, gzip = TRUE)
  expect_setequal(list.files(dir), c(
    "run_A_reads.tsv.gz", "run_A_sites.tsv.gz", "run_A_sites.bed.gz",
    "run_B_reads.tsv.gz", "run_B_sites.tsv.gz", "run_B_sites.bed.gz"
  ))
  expect_equal(nrow(utils::read.delim(gzfile(file.path(dir, "run_B_reads.tsv.gz")))), 1L)
  expect_equal(nrow(utils::read.delim(gzfile(file.path(dir, "run_A_sites.tsv.gz")))), 4L)
  expect_length(readLines(gzfile(file.path(dir, "run_A_sites.bed.gz"))), 4L)
  expect_length(readLines(gzfile(file.path(dir, "run_B_sites.bed.gz"))), 2L)
})

test_that("write_methylation rejects sample names containing a path separator", {
  md = make_write_data()
  multi = merge_methylation(.list = list(`a/b` = md, ok = md))
  dir = tempfile("sep")
  expect_error(write_methylation(multi, file.path(dir, "run")),
               "must not contain a path separator: 'a/b'")
  expect_false(dir.exists(dir))
})

# bam_pos / bam_end and the per-sample `sample` column ---------------------

test_that("reads TSV ends with bam_pos and bam_end, equal to data$reads", {
  md = read_methylation(fixture_bam(), "chr1:2000-4000", group_tag = "HP")
  prefix = file.path(tempfile("span"), "x")
  write_methylation(md, prefix)
  reads = utils::read.delim(paste0(prefix, "_reads.tsv"), stringsAsFactors = FALSE)
  expect_identical(names(reads), c("read_name", "start", "end", "strand", "group",
                                   "mean_mod_prob", "bam_pos", "bam_end"))
  expect_identical(reads$read_name, md$reads$read_name)
  expect_equal(reads$bam_pos, md$reads$bam_pos)
  expect_equal(reads$bam_end, md$reads$bam_end)
  # The full span reaches past the clipped one for reads overhanging the region.
  expect_true(any(reads$bam_pos < reads$start | reads$bam_end > reads$end))

  sites = utils::read.delim(paste0(prefix, "_sites.tsv"))
  expect_identical(names(sites),
                   c("position", "mod_prob", "read_name", "mod_code", "group"))
})

test_that("a single object gets no sample column", {
  prefix = file.path(tempfile("nosample"), "x")
  write_methylation(make_write_data(), prefix)
  reads = utils::read.delim(paste0(prefix, "_reads.tsv"))
  sites = utils::read.delim(paste0(prefix, "_sites.tsv"))
  expect_false("sample" %in% names(reads))
  expect_identical(names(sites), c("position", "mod_prob", "read_name", "mod_code"))
})

test_that("an object without bam_pos / bam_end writes them as NA", {
  md = make_write_data()  # has bam_pos, no bam_end
  prefix = file.path(tempfile("nospan"), "x")
  write_methylation(md, prefix)
  reads = utils::read.delim(paste0(prefix, "_reads.tsv"))
  expect_identical(names(reads), c("read_name", "start", "end", "strand",
                                   "mean_mod_prob", "bam_pos", "bam_end"))
  expect_equal(reads$bam_pos, md$reads$bam_pos)
  expect_true(all(is.na(reads$bam_end)))

  md$reads$bam_pos = NULL
  write_methylation(md, prefix, sites = FALSE)
  reads = utils::read.delim(paste0(prefix, "_reads.tsv"))
  expect_true(all(is.na(reads$bam_pos)))
  expect_true(all(is.na(reads$bam_end)))
})

test_that("multi-sample files carry a sample column and concatenate", {
  bam = fixture_bam()
  md_a = read_methylation(bam, "chr1:2000-4000", group_tag = "HP")
  md_b = read_methylation(bam, "chr1:2000-4000", group_tag = "HP",
                          max_reads = 10, seed = 1)
  multi = merge_methylation(A = md_a, B = md_b)
  dir = tempfile("multisample")
  prefix = file.path(dir, "run")
  write_methylation(multi, prefix)

  read_cols = c("read_name", "start", "end", "strand", "group",
                "mean_mod_prob", "bam_pos", "bam_end", "sample")
  site_cols = c("position", "mod_prob", "read_name", "mod_code", "group", "sample")
  for (s in c("A", "B")) {
    reads = utils::read.delim(file.path(dir, sprintf("run_%s_reads.tsv", s)),
                              stringsAsFactors = FALSE)
    sites = utils::read.delim(file.path(dir, sprintf("run_%s_sites.tsv", s)),
                              stringsAsFactors = FALSE)
    expect_identical(names(reads), read_cols)
    expect_identical(names(sites), site_cols)
    expect_true(all(reads$sample == s))
    expect_true(all(sites$sample == s))
    expect_equal(reads$bam_pos, multi$samples[[s]]$reads$bam_pos)
    expect_equal(reads$bam_end, multi$samples[[s]]$reads$bam_end)
  }

  files = file.path(dir, c("run_A_reads.tsv", "run_B_reads.tsv"))
  all_reads = do.call(rbind, lapply(files, utils::read.delim,
                                    stringsAsFactors = FALSE))
  expect_identical(names(all_reads), read_cols)
  expect_equal(nrow(all_reads), nrow(md_a$reads) + nrow(md_b$reads))
  expect_equal(as.vector(table(all_reads$sample)[c("A", "B")]),
               c(nrow(md_a$reads), nrow(md_b$reads)))

  # BED stays a plain 6-column BED, without a sample column.
  write_methylation(multi, prefix, format = "bed", reads = FALSE)
  bed = utils::read.delim(file.path(dir, "run_A_sites.bed"), header = FALSE)
  expect_equal(ncol(bed), 6L)
  expect_equal(nrow(bed), nrow(md_a$sites))
})

test_that("the new columns survive gzip compression", {
  multi = make_multi_write_data()
  dir = tempfile("multigzcols")
  prefix = file.path(dir, "run")
  write_methylation(multi, prefix, gzip = TRUE)
  reads = utils::read.delim(gzfile(file.path(dir, "run_B_reads.tsv.gz")),
                            stringsAsFactors = FALSE)
  sites = utils::read.delim(gzfile(file.path(dir, "run_B_sites.tsv.gz")),
                            stringsAsFactors = FALSE)
  expect_identical(names(reads), c("read_name", "start", "end", "strand",
                                   "mean_mod_prob", "bam_pos", "bam_end", "sample"))
  expect_equal(reads$bam_pos, 99990L)
  expect_identical(reads$sample, "B")
  expect_identical(sites$sample, c("B", "B"))
})

test_that("single-sample BED output is unchanged by the new columns", {
  md = read_methylation(fixture_bam(), "chr1:2000-4000", group_tag = "HP")
  prefix = file.path(tempfile("bedsingle"), "x")
  write_methylation(md, prefix, format = "bed", reads = FALSE, gzip = TRUE)
  bed = utils::read.delim(gzfile(paste0(prefix, "_sites.bed.gz")), header = FALSE)
  expect_equal(ncol(bed), 6L)
  expect_equal(nrow(bed), nrow(md$sites))
})

test_that("a grouped and an ungrouped sample write files that concatenate", {
  bam = fixture_bam()
  md_g = read_methylation(bam, "chr1:2000-4000", group_tag = "HP",
                          max_reads = 10, seed = 1)
  md_u = read_methylation(bam, "chr1:2000-4000", max_reads = 8, seed = 2)
  expect_false("group" %in% names(md_u$reads))
  expect_false("group" %in% names(md_u$sites))
  multi = merge_methylation(G = md_g, U = md_u)
  dir = tempfile("mixedgroups")
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  prefix = file.path(dir, "run")
  write_methylation(multi, prefix)

  read_cols = c("read_name", "start", "end", "strand", "group",
                "mean_mod_prob", "bam_pos", "bam_end", "sample")
  site_cols = c("position", "mod_prob", "read_name", "mod_code", "group", "sample")
  for (type in c("reads", "sites")) {
    files = file.path(dir, sprintf("run_%s_%s.tsv", c("G", "U"), type))
    tabs = lapply(files, utils::read.delim, stringsAsFactors = FALSE)
    want = if (type == "reads") read_cols else site_cols
    expect_identical(names(tabs[[1L]]), want)
    expect_identical(names(tabs[[2L]]), want)
    # The ungrouped sample's group is NA; the grouped one's is its own.
    expect_true(all(is.na(tabs[[2L]]$group)))
    expect_equal(as.character(tabs[[1L]]$group),
                 as.character(multi$samples$G[[type]]$group))
    # The documented way to stack the per-sample files.
    all_rows = do.call(rbind, lapply(files, utils::read.delim))
    expect_identical(names(all_rows), want)
    expect_equal(nrow(all_rows), nrow(multi$samples$G[[type]]) +
                   nrow(multi$samples$U[[type]]))
  }

  # A single ungrouped object still has no group column.
  write_methylation(md_u, file.path(dir, "single"))
  single = utils::read.delim(file.path(dir, "single_reads.tsv"))
  expect_false("group" %in% names(single))
  single = utils::read.delim(file.path(dir, "single_sites.tsv"))
  expect_false("group" %in% names(single))
})
