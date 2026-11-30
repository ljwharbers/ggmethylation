# The vectorised CIGAR walks (decompose_cigar(), .query_ref_map(),
# .ref_to_query()) against the per-operation loops they replaced
# (ggmethylation 0.6.0), on random CIGARs with a fixed seed and on every read
# of the fixture BAM. The reference implementations below are copies of the
# old code and must not be "fixed".

ref_decompose_cigar = function(cigar, pos) {
  parsed_cigar = split_cigar(cigar)
  ops  = parsed_cigar$ops
  lens = parsed_cigar$lens
  n = length(ops)
  type        = character(n)
  ref_start   = rep(NA_integer_, n)
  ref_end     = rep(NA_integer_, n)
  query_start = rep(NA_integer_, n)
  query_end   = rep(NA_integer_, n)
  op_length   = integer(n)
  ref_offset   = as.integer(pos)
  query_offset = 1L
  for (i in seq_len(n)) {
    op  = ops[i]
    len = lens[i]
    type[i]      = op
    op_length[i] = len
    if (op %in% c("M", "=", "X")) {
      ref_start[i]   = ref_offset
      ref_end[i]     = ref_offset + len - 1L
      query_start[i] = query_offset
      query_end[i]   = query_offset + len - 1L
      ref_offset     = ref_offset + len
      query_offset   = query_offset + len
    } else if (op == "I") {
      ref_start[i]   = ref_offset
      query_start[i] = query_offset
      query_end[i]   = query_offset + len - 1L
      query_offset   = query_offset + len
    } else if (op %in% c("D", "N")) {
      ref_start[i] = ref_offset
      ref_end[i]   = ref_offset + len - 1L
      ref_offset   = ref_offset + len
    } else if (op == "S") {
      query_start[i] = query_offset
      query_end[i]   = query_offset + len - 1L
      query_offset   = query_offset + len
    }
  }
  data.frame(type = type, ref_start = ref_start, ref_end = ref_end,
             query_start = query_start, query_end = query_end, length = op_length,
             stringsAsFactors = FALSE)
}

ref_query_ref_map = function(dc, seq_len) {
  qlen = max(c(seq_len, dc$query_end), na.rm = TRUE)
  ref = ins_op = rep(NA_integer_, qlen)
  for (k in which(dc$type %in% c("M", "=", "X"))) {
    ref[dc$query_start[k]:dc$query_end[k]] = dc$ref_start[k]:dc$ref_end[k]
  }
  for (k in which(dc$type == "I")) {
    ins_op[dc$query_start[k]:dc$query_end[k]] = k
  }
  list(ref = ref, ins_op = ins_op)
}

ref_ref_to_seq = function(cigar, ref_start, target_ref_pos) {
  parsed_cigar = split_cigar(cigar)
  ops  = parsed_cigar$ops
  lens = parsed_cigar$lens
  q_pos = 1L
  r_pos = ref_start
  for (i in seq_along(ops)) {
    op  = ops[i]
    len = lens[i]
    if (op %in% c("M", "=", "X")) {
      if (target_ref_pos >= r_pos && target_ref_pos < r_pos + len) {
        return(q_pos + (target_ref_pos - r_pos))
      }
      q_pos = q_pos + len
      r_pos = r_pos + len
    } else if (op %in% c("D", "N")) {
      if (target_ref_pos >= r_pos && target_ref_pos < r_pos + len) {
        return(NA_integer_)
      }
      r_pos = r_pos + len
    } else if (op %in% c("I", "S")) {
      q_pos = q_pos + len
    }
  }
  NA_integer_
}

# A random CIGAR in a valid arrangement: optional hard clip outside an
# optional soft clip at each end, around a core of M/=/X/I/D/N/P operations
# that starts and ends with an aligned block (so I/D can be adjacent inside).
random_cigar = function(n_core) {
  clip = function() {
    c(if (stats::runif(1) < 0.3) "H", if (stats::runif(1) < 0.5) "S")
  }
  core = sample(c("M", "=", "X", "I", "D", "N", "P"), n_core, replace = TRUE,
                prob = c(5, 1, 1, 2, 2, 0.3, 0.2))
  aligned = c("M", "=", "X")
  lead = clip()
  trail = rev(clip())
  ops = c(lead, sample(aligned, 1L), core, sample(aligned, 1L), trail)
  lens = sample(1:40, length(ops), replace = TRUE)
  lens[ops == "N"] = lens[ops == "N"] * 50L
  paste0(lens, ops, collapse = "")
}

# `n` random CIGARs (fixed seed) plus hand-picked edge cases. The suite uses
# 300; set GGMETHYLATION_N_RANDOM_CIGARS for a larger run.
random_cigars = function(n = as.integer(Sys.getenv("GGMETHYLATION_N_RANDOM_CIGARS", "300"))) {
  .with_seed(20261130L, {
    c(vapply(seq_len(n), function(i) random_cigar(sample(0:30, 1L)), ""),
      "7M", "3S7M", "7M3S", "2H3S7M3S2H", "5M2I3D5M", "5M3D2I5M", "4M1P2I4M",
      "5S", "3H", "*")
  })
}

cigar_qlen = function(cigar) {
  p = split_cigar(cigar)
  sum(p$lens[p$ops %in% c("M", "I", "S", "=", "X")])
}

test_that("decompose_cigar matches the per-operation walk on random CIGARs", {
  cigars = random_cigars()
  pos = rep_len(c(1L, 1000L, 123456789L), length(cigars))
  expect_identical(Map(decompose_cigar, cigars, pos),
                   Map(ref_decompose_cigar, cigars, pos))
  # A double POS gives the same integer columns
  expect_identical(decompose_cigar("3S10M2I4D5M", 100), ref_decompose_cigar("3S10M2I4D5M", 100))
  expect_type(decompose_cigar("3S10M2I4D5M", 100)$ref_start, "integer")
})

test_that(".query_ref_map matches the per-operation walk on random CIGARs", {
  cigars = random_cigars()
  dcs = lapply(cigars, ref_decompose_cigar, pos = 500L)
  # SEQ length below, equal to and above the CIGAR's query length, and 0
  args = do.call(rbind, lapply(seq_along(cigars), function(k) {
    ql = cigar_qlen(cigars[k])
    data.frame(k = k, sl = unique(c(0L, max(ql - 3L, 0L), ql, ql + 5L)))
  }))
  expect_identical(Map(function(k, sl) .query_ref_map(dcs[[k]], sl), args$k, args$sl),
                   Map(function(k, sl) ref_query_ref_map(dcs[[k]], sl), args$k, args$sl))
})

test_that(".ref_to_query matches the old ref_to_seq on random CIGARs", {
  cigars = random_cigars()
  targets = lapply(cigars, function(cg) 995L:(1000L + cigar_ref_width(cg) + 5L))
  old = Map(function(cg, tg) {
    vapply(tg, function(t) as.integer(ref_ref_to_seq(cg, 1000L, t)), integer(1L))
  }, cigars, targets)
  expect_identical(Map(.ref_to_query, cigars, 1000L, targets), old)
})

test_that("detect_clip_side matches the per-CIGAR version", {
  ref_detect_clip_side = function(cigar) {
    vapply(cigar, function(cig) {
      if (is.na(cig) || cig == "*") return(NA_character_)
      ops   = split_cigar(cig)$ops
      left  = ops[1] %in% c("S", "H")
      right = ops[length(ops)] %in% c("S", "H")
      if (left && right) "both"
      else if (left)      "left"
      else if (right)     "right"
      else                NA_character_
    }, character(1L), USE.NAMES = FALSE)
  }
  cigars = c(random_cigars(), NA, "5H", "3S4H")
  expect_identical(detect_clip_side(cigars), ref_detect_clip_side(cigars))
  expect_identical(detect_clip_side(character(0)), character(0))
})

test_that("the vectorised walks match the old ones on every fixture read", {
  bam = Rsamtools::scanBam(fixture_bam(), param = Rsamtools::ScanBamParam(
    what = c("pos", "cigar", "seq")))[[1]]
  seq_lens = nchar(as.character(bam$seq))
  dcs = Map(decompose_cigar, bam$cigar, bam$pos)
  expect_identical(dcs, Map(ref_decompose_cigar, bam$cigar, bam$pos))
  expect_identical(Map(.query_ref_map, dcs, seq_lens),
                   Map(ref_query_ref_map, dcs, seq_lens))
})
