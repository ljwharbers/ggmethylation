# Review guide for ggmethylation

Guidance for automated (Claude) and human PR reviews. Every check below comes from a
problem that reached this repository before; `CLAUDE.md` has the full design notes. The
automated reviewer only sees the diff and cannot run R, so it must never claim that
tests, `R CMD check` or a figure pass or fail.

## Tests and checks

- CI runs `R CMD check` (`.github/workflows/R-CMD-check.yaml`, warnings as errors; unit
  tests, help-page examples and the vignette on the shipped fixture) and the jobs in
  `.github/workflows/pr-checks.yaml`: the integration tests
  (`tests/testthat/test-integration.R`) on the shipped synthetic BAM, failing on any skip;
  `man/` and `NAMESPACE` current; the `=`-assignment and ASCII-string house rules
  (`tools/check_assignment.R`, `tools/check_ascii_strings.R`); identical fixture copies;
  rendered review figures; and coverage (informational). The fixture run does not replace
  real data: ask in the summary for a run with `GGMETHYLATION_TEST_BAM` set to a real
  modBAM when a PR changes MM/ML parsing, read filtering or CIGAR handling.
- A change to what a plot looks like cannot be judged by the suite: most plot tests
  assert on layers, scales and data, not on pixels. The `Review figures` job renders the
  standard figure set from the fixture (`tools/render_review_figures.R`; also on the
  default `pdf()` device) and uploads it as the `review-figures` artifact of the PR checks
  run. Ask in the summary for a human to look at the named figure, and for a figure
  outside that set, name the call to render.
- Flag new behaviour without a test, and tests that only assert "no error" where a value,
  a layer or a message could be checked.
- New parser cases are unit tests on `.parse_mods()` / `parse_mm_ml()`, not edits to the
  fixture. If the fixture does change, both copies (`tests/testthat/fixtures/` and
  `inst/extdata/`) and `data-raw/make_test_fixture.R` must change together.

## Silent wrong answers (the failure mode to look for)

Most past bugs produced a plausible figure or table with wrong values, not an error:

- **Coordinates.** `$reads$start`/`end` are clipped to the queried region; `bam_pos`/
  `bam_end` are the full alignment. A CIGAR walk must start from `bam_pos`, and anything
  about whether a read *spans* a position (insertion non-carriers, read lengths) must use
  the unclipped span. Check 1-based inclusive arithmetic and the BED export's 0-based
  start.
- **MM/ML placement.** Bases are counted on the original read; only the alignment strand
  (FLAG 0x10) decides the searched base and scan direction, not the MM `+`/`-` field. A
  tag that cannot be placed reliably (wrong ML count, skips past SEQ, `MN` != SEQ length,
  a hard-clipped CIGAR without `MN`) rejects the whole read with one aggregated warning.
  Flag a change that would emit calls from such a read, or drop them without the warning.
  An MM entry without a `?`/`.` flag is deliberately treated like `?`; do not "fix" that.
- **Row bookkeeping.** `reads$.idx` maps rows of `$reads` back to the `scanBam()` record.
  Indexing a full-length BAM vector with a filtered reads table (or the reverse) has
  misaligned filters before. Supplementary copies are renamed `<qname>_suppN`, so read
  names are unique; code that matches on the original qname must account for that.
- **Zero-row and `NA` cases.** Empty objects, a group that is all `NA` (unphased reads),
  a sample without sites, binary mode where every call is ambiguous, a single read or
  site. `ifelse()`/recycling into a zero-row data frame, `order()` on a missing column
  and `by()`/`tapply()` dropping `NA` keys have each lost rows silently.
- **Groups and colours.** Every panel takes its group colours from
  `.resolve_group_colours()` and its line types from `.linetype_values()`. Flag a panel
  that builds its own palette or line-type order; they drift apart.
- **Two plots, one rule.** `plot_methylation()` and `plot_insertion_locus()` share the
  call-drawing helper (`.add_mod_prob_segments()`), the binary-call rule
  (`.classify_calls()`: a probability equal to the threshold is methylated) and the
  smoother (`.smooth_group()`). Flag a copy of any of these instead of a call.

## R conventions

- Assignment is `=`, not `<-`. The one exception is an assignment inside a call's
  arguments (`expect_warning(x <- f())`).
- Base R data frames only; no new hard dependency without a `DESCRIPTION` entry. Calls to
  other packages are namespaced (`pkg::fn`). A package in `Suggests` needs a
  `requireNamespace()` guard in code, `skip_if_not_installed()` in tests and
  `@examplesIf` in examples.
- Exported functions validate their arguments with the shared helpers in `R/checks.R`
  when that file exists; error and warning messages name the argument in backticks and
  use `call. = FALSE`. Flag a new local validator and an argument that is used unchecked.
- Internal helpers start with a dot or carry `@keywords internal`; only user-facing
  functions are exported. A new S3 method needs its `NAMESPACE` line.

## Plots

- Text drawn on a plot must work on the default `pdf()` device: ASCII or Latin-1 only, or
  plotmath for symbols. Characters such as `Δ`, `⋈` and `…` stopped `pdf()`, and with it
  `R CMD check`'s examples and `ggsave("x.pdf")`.
- Panels of one figure share the x range through `coord_cartesian(xlim = ...)`; a scale
  with `limits` would drop data instead of clipping the view.
- Legends that several panels share must be identical (same levels, same colours) or
  patchwork will not merge them.
- A figure built from a few hundred reads has to stay quick: flag a new per-read or
  per-read-per-variant loop that builds a data frame per iteration.

## Documentation and release hygiene

- Roxygen is the source: a changed signature or behaviour needs its `@param`/`@return`
  text changed and `man/` regenerated with `devtools::document()`. Flag a hand-edited
  `.Rd` file, and `man/` or `NAMESPACE` that do not match the roxygen in the same PR.
- User-visible changes have a `NEWS.md` entry under the development version, in the
  right section (a changed default or a new error is a breaking change).
- `README.md`, the vignette and `CLAUDE.md` describe what the code does; flag a change
  that makes one of them wrong. Examples and vignette chunks run on the shipped fixture
  and write only to `tempdir()`.
- New top-level files that are not part of the package need a `.Rbuildignore` entry.

## Do not comment on

- Formatting, line wrapping and comment wording.
- Generated files: `man/*.Rd`, `NAMESPACE` (beyond being out of date), the binary
  fixtures and their indexes.
- Hard-coded cluster paths in `CLAUDE.md` and the default of `test-integration.R`.
