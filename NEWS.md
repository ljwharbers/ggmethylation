# ggmethylation 0.8.0

Support for Fiber-seq m6A (6-methyladenine) from PacBio, a binned profile
for signal at nucleosome scale, shaded regions from other tools, and the
full alignment span in the exported reads table. Reading and plotting with
the default arguments give the same results as in 0.7.0.

## New features

- `read_methylation(implicit_unmodified = )` takes modification codes (each
  one of `mod_code`) whose unlisted canonical bases are reported as
  unmodified (`mod_prob = 0`), whatever the MM entry's flag. fibertools
  `ft predict-m6a` writes unflagged `A+a` and `T-a` entries that list only
  the bases it calls modified (all with ML >= 244), and ggmethylation treats
  an entry without a flag like `?`, so `$sites` held only those calls and
  every mean was close to 1. On the fibertools test data (14 reads on chr1),
  `mod_code = "a"` gives 13,014 rows with a mean of 0.9996, and adding
  `implicit_unmodified = "a"` gives 141,663 rows with a mean of 0.092, close to the
  fraction of A/T bases called modified. The option adds about 570 rows per
  read per kb of aligned sequence. It is set per code because the same
  switch on 5mC would report every non-CpG C as unmodified. ONT data from
  dorado (`A+a.`) needs no option: the output is identical with and without
  it. The codes are stored as `$implicit_unmodified` (only when set), and
  `print()` and `summary()` name them.
- `plot_methylation(smooth_method = "bin", bin_width = 20L)` replaces the
  loess curve by a binned mean. The bins are anchored at the region start
  and shared by all groups, codes, samples and the delta panel. Each bin
  shows the mean over all calls in it, reads and positions pooled, with a
  band of +/- 1.96 standard errors (`sd / sqrt(n)`); because calls on one
  read are not independent, the band is a lower bound on the uncertainty.
  An empty bin breaks the line, and a bin between two empty bins is drawn as
  a point. At a consensus deletion, the bins lying wholly inside it are
  left empty (in the smooth and the delta panel) and a bin that only partly
  overlaps it keeps its value, so a deletion shorter than a bin does not
  break the line. The loess default span (at least 15% of the region) is too wide
  for nucleosome-scale m6A signal; bins of 20 bp are not. The new arguments
  of `plot_methylation()` come after `show_delta`, so positional calls
  written for 0.7.0 work unchanged.
- `plot_methylation(highlight = , highlight_colour = )` shades regions, such
  as DMRs or peaks called by another tool, behind the data of every panel
  (gene track, read panels, smooth and delta panels). `highlight` is a data
  frame with `start` and `end` (and an optional `chrom`) or a `GRanges`;
  ranges on another contig are dropped and the rest are clipped to the
  region. When no range overlaps the region, a warning is given.
- `smooth_methylation()` (internal) has the arguments `method`, `bin_width`
  and `range` for the binned profile.

## Behaviour changes

- The reads TSV of `write_methylation()` ends with two columns, `bam_pos`
  and `bam_end` (the full alignment span; `start` and `end` stay clipped to
  the region). For a `multi_methylation_data` object, the reads and sites TSV
  files of each sample also end with a `sample` column, and when any sample
  is grouped every sample's files have the `group` column (`NA` for an
  ungrouped sample), so the files of all samples can be stacked with
  `rbind()`. Code that reads these files by column position, or stacks them
  with files written by 0.7.0, needs updating. The BED output is unchanged.
- `merge_methylation()` warns when the samples were read with different
  `implicit_unmodified` codes (a sample without them counts as none),
  naming the samples and codes: a mean over a zero-filled code is a rate per
  base, over the same code without zero rows a mean call probability. The
  `print()` method of the merged object names the zero-filled codes when all
  samples agree, and says when they differ.

# ggmethylation 0.7.0

A correctness pass over reading, the insertion-locus functions, the variant
and gene tracks and the main plot, plus CI checks on every pull request.
Several figures and tables that looked plausible were wrong; those are under
"Bug fixes".

## Breaking changes

- `read_methylation()` errors on a non-whole or out-of-range `min_mapq`,
  `min_read_length` or `seed`, a fractional or non-numeric `snv$position`,
  and a non-character `mod_code` (write `"76792"`, not `76792`; a factor
  still works). These were truncated silently (`min_mapq = 20.5`), failed
  with "missing value where TRUE/FALSE needed" (`min_read_length = 3e9`) or
  gave a raw `set.seed()` error.
- An invalid `strand_filter` gives "`strand_filter` must be NULL or one or
  more of "+", "-"."; `character(0)` and `NA` are errors.
- With several modification codes, `summary()` reports
  `overall_mean_mod_prob` per code (a named vector) and `$groups` has one row
  per group and code (new `mod_code` column); `print()` shows a mean per
  code. Different modifications were pooled into one "mean methylation".
  Objects with one code print and summarise as before.
- `read_annotations()` errors for an unsupported or non-string `genome`
  (`genome = 1` silently downloaded hg38), a `gtf` that is neither an
  existing file nor a URL, and a `txdb` that is not a `TxDb`. `region` is
  checked before anything is downloaded or imported.
- `read_variants()` types a symbolic ALT with a subtype by its base type
  (`<DUP:TANDEM>` is `"DUP"`, not `"DUP:TANDEM"`), and a sequence-resolved
  record with `SVTYPE` DEL/DUP/INV and an `END` or `SVLEN` spanning at least
  50 bp (as pbsv and Sniffles2 write them) as `"DEL"`/`"DUP"`/`"INV"` instead
  of `"deletion"`. Both are now drawn.
- GFF3 input to `read_annotations()` labels genes with the parent gene's
  `Name`/`gene`/`gene_name` (else its ID) instead of transcript names, and
  `collapse_transcripts` collapses per gene.

## New features

- `$reads` has the columns `sa_end`, `sa_end_left` and `sa_end_right`: the
  last reference base of the first, left-flank and right-flank SA partner.
- `list_insertion_loci()` returns `anchor_min` and `anchor_max` (the span of
  the carriers' anchors) and a `carrier_anchors` list-column (each carrier's
  insertion anchor, named by read).
- `print()` of a `variant_data` object has an "other" line, so the per-type
  counts add up to the total.

## Behaviour changes

- Ungrouped single-sample plots with several modification codes tell the
  codes apart by line type in one colour, like every other smooth panel,
  instead of by ggplot2's default colours.
- The gap between reads in a lane grows with the region: two arrowhead
  widths between reads, two SA-marker widths next to a marker (never below
  the previous 10 / 100 bp). In wide regions an arrowhead no longer covers
  the next read. Lanes shift slightly, also in the fixture figures.
- In binary mode the "Call" legend always lists unmethylated and methylated
  (and ambiguous when `call_ambiguous` > 0), also for classes absent from the
  data, in `plot_methylation()` and `plot_insertion_locus()`.
- The smoothed panel of `plot_insertion_locus()` has the same y-axis title
  as `plot_methylation()`.
- Gene track: a transcript without a visible intron gets a white strand
  arrow on its exon, arrows stay inside introns, and the minimum intron
  width for an arrow is 3% of the view instead of 200 bp.

## Bug fixes

- `read_methylation(strand_filter = NULL)` kept plus-strand reads only; it
  now means both strands.
- SA markers are validated against a VCF BND when either end of the
  supplementary alignment lies within `bnd_match_tol` of the mate position.
  Only the leftmost position counted, so partners of `t]p]` / `]p]t`
  breakends, which end at the mate, never validated.
- `per_group_downsample = TRUE` warns when no read with a group is left
  after filtering (it returned an empty object silently).
- `merge_methylation()` accepts samples with the same modification codes in
  a different order; the first sample's order is used.
- `list_insertion_loci()`: for a locus whose anchors chain further than
  `tol_pos` from the median anchor, every carrier's inserted-base calls count
  towards `mean_ins_mod_prob` (only those within `tol_pos` of `anchor_pos`
  did), a read with another-length insertion anywhere in the locus is no
  longer a non-carrier, and non-carriers must span `anchor_min - tol_pos` to
  `anchor_max + tol_pos`. A carrier's calls come from its recorded insertion
  only. `plot_insertion_locus()` draws every carrier's inserted bases for
  such loci and still accepts locus rows from older versions.
- `list_insertion_loci()` reported zero non-carriers for objects whose
  `$reads` has no `bam_pos` column.
- `plot_insertion_locus()` shortens flanks that reach past the region of
  `data`, where there are no calls, and says so; read bars used to continue
  past the last call. Its lanes are packed on what is drawn, so carriers of a
  chained locus no longer overlap in one lane, and axis labels on a
  shortened flank no longer collide.
- A deletion crossing the edge of the plotted region no longer breaks the
  smooth line and the delta area when only a few reads carry it: reads count
  as spanning a deletion by their full alignment, not the region-clipped
  span.
- `plot_methylation(show_delta = TRUE)` stopped with "arguments imply
  differing number of rows" when the two groups share no smoothed position;
  the delta panel is now skipped with a message.
- Multi-sample binary figures show one merged "Call" legend, and a sample
  without sites no longer adds a probability colour bar.
- In multi-sample figures with several modification codes every read panel
  has the same code strips, in `mod_code` order.
- SV bars start at `POS + 1` (POS is the padding base before the event); the
  stored `position` is still the VCF POS. The `<DEL>` in the shipped
  `synthetic.vcf.gz` has `END=4049`, matching the reads' deletion of
  3900-4049.
- Gene track: a coding transcript whose CDS lies outside the view keeps
  UTR-height boxes (it was drawn as non-coding), and a view inside an intron
  gets a strand arrow.
- `read_annotations()` with a `TxDb` labels genes with gene IDs; the
  documented symbol lookup could never succeed and is removed from the code
  and the documentation.
- An interrupted or timed-out genome GTF download is no longer reused as
  the cache: it is written to a `.part` file, with a longer timeout. A cache
  file that cannot be imported (left by an older version) is removed with an
  error asking to run the call again.
- A written-out duplication with `END = POS` takes its span from `SVLEN`.

## Performance

- Lane packing and SA markers are vectorised: packing 2,000 mutually
  overlapping reads takes about 0.05 s instead of 3-4 s, with the same
  lanes.
- CIGAR decomposition, query-to-reference mapping and SNV genotyping are
  vectorised (3-8x faster on long CIGARs), and the reference width is
  computed once per read instead of three times before downsampling.
- `list_insertion_loci()` clusters lengths in linear time.

## Internal

- Pull requests run, next to `R CMD check` (now also on Windows): the
  integration tests on the shipped synthetic BAM (they compare
  `read_methylation()` with what Rsamtools reads, and a skip fails the job),
  a check that `man/` and `NAMESPACE` are current, the `=`-assignment and
  ASCII-string rules, identical fixture copies, a rendered figure set
  uploaded as an artifact, and coverage (informational). The scripts are in
  `tools/`.
- `ref_to_seq()` is replaced by `.ref_to_query()`; the MM entry grammar and
  the REF/ALT classification each exist once. `.check_choice()` and
  `.check_character()` join the shared argument checks. `BiocGenerics` is no
  longer used.
- `sort_by = "mean_mod_prob"` is documented as pooling all modification
  codes.

# ggmethylation 0.6.0

A maintenance release: hard-clipped reads no longer get misplaced calls,
every exported function checks its arguments and names the offending one,
`plot_insertion_locus()` draws calls the way `plot_methylation()` does, and
the VCF overlay is fast enough for a few hundred variants.

## Breaking changes

- A hard-clipped alignment (CIGAR `H`) without an `MN` tag keeps no
  modification calls and is counted in the malformed-tags warning, which now
  says how many of the skipped reads were hard-clipped without `MN`. Without
  `MN` there is no way to tell whether MM/ML were rewritten for the clipped
  SEQ; when they were not, calls landed on the wrong bases without a warning.
  A hard-clipped record whose `MN` equals its SEQ length is still read. This
  is stricter than htslib, which accepts such records. minimap2 hard-clips
  supplementary alignments unless run with `-Y`, so supplementary reads from
  a pipeline that does not write `MN` lose their calls.
- `read_methylation()` validates its arguments: `bam` must be one file path,
  `group_tag` `NULL` or one two-character SAM tag name, `per_group_downsample`
  and `drop_na_group` `TRUE` or `FALSE`, and `max_reads` a whole number >= 1
  or `Inf` (`2.5` was accepted). These gave R or Rsamtools errors before.
- A `region` on a contig that is not in the BAM header is an error that names
  the contig, lists the header's contigs and hints at `chr1` vs `1` (was a raw
  Rsamtools error). A region without reads still gives a warning and an empty
  object.
- `summary()` on a `methylation_data` or `multi_methylation_data` object no
  longer prints as a side effect. It returns an object of class
  `summary.methylation_data` / `summary.multi_methylation_data` that prints
  the same report, so console use looks as before, but `s = summary(md)` and
  calls inside functions are silent.
- `plot_methylation()` checks its colour and layout arguments before drawing.
  `colour_low`, `colour_high` and `colour_ambiguous` must each be a single
  valid colour (was ggplot2's "Unknown colour name"), and `strand_colours`
  must hold valid colours when `colour_strand = TRUE` (was a render-time
  error). `panel_heights` must be `NULL` or finite positive numbers
  (`c(-1, 1)` was accepted). `sort_by` must be `NULL` or a non-empty
  character vector without `NA`s.
- `write_methylation()` validates `prefix`, `reads`, `sites` and `gzip`
  (`reads = NA` failed with "missing value where TRUE/FALSE needed");
  `read_annotations()` validates `collapse_transcripts`; `read_variants()`
  checks that `vcf` is one path to an existing file (or a URL) and rejects
  `bnd_match_tol` beyond the integer range.

## New features

- `read_methylation(include_duplicates = TRUE)` and `include_qc_fail = TRUE`
  read alignments flagged as duplicates (0x400) or QC-fail (0x200), which are
  skipped by default. Secondary alignments are never read.
- `plot_insertion_locus()` gains `call_threshold`, `call_ambiguous`,
  `colour_ambiguous` and `line_width`, with the same meaning and checks as in
  `plot_methylation()`. With `call_threshold` set, calls are drawn as
  methylated / unmethylated / ambiguous and the smoothed panel shows the
  fraction of methylated calls.
- `write_methylation()` accepts a `multi_methylation_data` object (from
  `merge_methylation()`) and writes one set of files per sample, named
  `<prefix>_<sample>_reads.tsv` etc. Sample names containing a path separator
  are an error.
- The help pages have examples that run on the shipped synthetic modBAM and
  VCF instead of `\dontrun{}` blocks with made-up file names.

## Behaviour changes

- `plot_insertion_locus()` draws modification calls the same way as
  `plot_methylation()`. With several modification codes each read bar is
  split into one strip per code, named on the y axis, so calls of different
  codes at the same base no longer hide each other. The read-panel legend
  title is now "Modification probability", and each code gets the same
  linetype in the smoothed panel as in `plot_methylation()` (the third and
  fourth codes were swapped).
- `print()` and `summary()` of a `methylation_data` object report the length
  of each read's full alignment (`bam_end - bam_pos + 1`), labelled "aligned
  length". They used the span clipped to the queried region, which
  understated every read longer than the window. An object without reads
  says so instead of printing `min=NA, median=NA, max=NA`.
- The "No reads found" warning of `read_methylation()` names only the kinds
  of alignment that were skipped.
- The help pages of `plot_methylation()` and `plot_insertion_locus()` show
  the default colours (`"#BDBDBD"`, `"#C62828"`, ...) instead of the names of
  internal constants.

## Bug fixes

- `read_annotations()` on a GTF without `transcript` rows (e.g. a UCSC Table
  Browser export) gave `NA` gene names, and with `collapse_transcripts = TRUE`
  an empty gene track. Gene names are now taken from the exon rows; a
  transcript without a gene name falls back to its transcript name and is
  kept when collapsing.
- `read_annotations()` skips the AnnotationDbi gene-name lookup when
  AnnotationDbi (a suggested package) is not installed.
- Plots can be drawn on the default `pdf()` device (so `ggsave("x.pdf")`
  works without `device = cairo_pdf`). The delta panel's "Δ" is drawn with
  plotmath, the breakend label reads `BND chr:pos` instead of `⋈ chr:pos`,
  and the insertion axis label uses `...`; these characters stopped `pdf()`
  with a "conversion failure" error or warning.
- A VCF breakend without a parseable mate (a single breakend, `<BND>`) is
  labelled "BND" instead of "⋈ NA:NA".
- The SNV overlay skips reads whose stored sequence or CIGAR is `NA` (was an
  error).
- Supplementary-alignment (SA) markers are drawn only on the flank where the
  partner joins the read. The side used to come from `clip_side`, which is
  `"both"` for most long reads (adapter and quality trimming), so reads with
  one partner got a marker on both ends; and only the first SA entry was
  used, so a read spanning two breakpoints showed one partner on both ends.
  `read_methylation()` now places the alignment and each SA entry on the
  read as sequenced (counting hard clips; the one clipped end decides when
  only one is clipped) and adds the `$reads` columns `sa_side` (`"left"`,
  `"right"`, `"both"` or `NA`) and `sa_chrom_left` / `sa_pos_left` /
  `sa_chrom_right` / `sa_pos_right` (the partner on each flank). Each flank's
  marker is filled by its own partner, and with `variants` gets a border when
  that partner matches a breakend (`match_sa_to_vcf_bnd()` adds
  `vcf_validated_left` / `vcf_validated_right`; `vcf_validated` is `TRUE`
  when either flank or the first SA entry matches). `sa_chrom` / `sa_pos`
  still hold the first SA entry and `clip_side` still reports raw clipping.
  An alignment with no clipped end, or an SA entry that contains or is
  contained in it in the read, has no side and no marker; a partner that
  only partly overlaps the alignment at the junction is placed as usual. Lane packing keeps its wider gap only
  next to a marker, so trimmed reads without a partner pack as closely as
  other reads. Objects without `sa_side` (built by hand or by an older
  version) are marked at their clipped ends as before, without a warning.

## Performance

- The VCF overlay maps all variants of a read in one step: 200 reads x 300
  SNVs take 0.2 s instead of 13 s, and the SV overlay pairs reads and SVs
  without a data frame per pair.
- Read bars are split at deletions and turned into polygons for all reads at
  once (about 25% faster plot build at ~1400 reads; output unchanged).

## Internal

- One set of argument validators (`R/checks.R`) replaces three local copies;
  error messages name the argument in backticks.
- `R/plot_methylation.R` is split: the smooth and delta panels are in
  `R/smooth_panel.R`, the consensus-deletion breaks in `R/deletion_breaks.R`.
- Removed the unused internal `seq_to_ref()` and `complement_base()`, and the
  tracked scratch files `test2.R`, `showcase.R` and `docs/superpowers/`.
  `tools/diagnose_site_coverage.R` defaults to the shipped fixture.
- Tests cover `panel_heights`, `variants`, the colour arguments and custom
  `sort_by` in `plot_methylation()`, `strand_filter` and
  `per_group_downsample` in `read_methylation()`, `collapse_transcripts`, and
  multi-sample `summary()` and export.
- CI runs R CMD check on Linux (release and oldrel-1) and macOS.

## Known limitations

- `$sites` does not record which strand a modification call is on
  (`C+m` vs `G-m`).
- Secondary alignments are never read.
- An MM entry without a `?` or `.` flag is treated like `?` (unlisted bases
  are not reported), deliberately deviating from the SAM specification,
  because older basecallers that write no flag list only CpG sites.

# ggmethylation 0.5.0

A correctness release from a full audit: MM/ML parsing follows the SAM
specification, insertion loci are clustered and their non-carriers defined
as documented, group colours are consistent across panels, VCF breakends are
matched against the right coordinate, and the docs describe what the code
does.

## Breaking changes

- `read_methylation()` skips secondary (FLAG 0x100), QC-fail (0x200) and
  duplicate (0x400) alignments. Supplementary alignments (0x800) are still
  read. There is no argument yet to include the skipped ones.
- MM entries with a `-` strand field (e.g. `G-m`) are placed on the correct
  base: bases are counted on the original read, and only the alignment
  strand decides which base is searched and in which direction.
- A read whose MM/ML tags are malformed or do not fit its sequence keeps no
  modification calls, and one warning gives the number of such reads. This
  covers a wrong number of ML values, a missing or non-numeric skip count,
  an unparseable entry, skip counts running past SEQ, an empty SEQ, and an
  `MN` tag that differs from the SEQ length. Previously these gave `NA`
  probabilities, calls at wrong positions, or an error.
- When `group_tag` is found in no read, the result is ungrouped
  (`group_tag = NULL`, no `group` column) with a warning.
- `write_methylation(format = "bed")` writes the integer score
  `round(mod_prob * 1000)`, `<read_name>:<mod_code>` in the name column, and
  rows sorted by chromosome and start.
- `read_methylation(snv = )`: a position outside `region`, alleles other
  than A/C/G/T, and `ref == alt` are errors.
- `list_insertion_loci()`: a non-carrier must span the locus on both sides
  (start <= `anchor_pos - tol_pos` and end >= `anchor_pos + tol_pos`);
  previously any overlap counted, so reads clipped at the breakpoint were
  non-carriers. The full alignment end (`bam_end`) is used, not the end
  clipped to the region, so loci near the region edge get their
  non-carriers. Reads with an insertion of a different length at the locus
  are neither carriers nor non-carriers.
- `list_insertion_loci()` and `plot_insertion_locus()` reject `NA`,
  non-numeric, negative or (where a count is expected) non-whole `tol_pos`,
  `tol_len`, `min_reads`, `min_length` and `flank`, and non-logical
  `show_smoothed` / `include_noncarriers`.
- `merge_methylation()` errors on duplicated or `NA` sample names, on no
  samples, and on `.list` being a single object instead of a list.
- `plot_methylation()` validates `call_threshold` (including `NA`),
  `call_ambiguous`, `smooth_span`, `group_colours`, `line_width`,
  `min_indel_size` and the `show_*` flags. An unnamed `group_colours` with
  fewer colours than groups is an error.
- `read_variants()` warns and returns an empty object when the region's
  chromosome is not among the VCF's contigs (was a cryptic `readVcf()`
  error). Equal-length multi-base variants are typed `"MNV"` (were
  `"deletion"`), and records whose first ALT is `*` are dropped (were
  `"SNV"`). `bnd_match_tol` must be a single finite non-negative number.

## Behaviour changes

- Groups that `group_colours` does not name (SNV `"REF"`/`"ALT"`, a third
  haplotype) get further colour-blind-safe colours instead of grey, with a
  message when you supplied the palette. An unnamed `group_colours` is
  matched to the sorted groups by position. The read bars, smooth lines and
  delta area use the same colours.
- Legends shared by several panels are collected and shown once; the smooth
  panel no longer repeats the group legend; supplementary-alignment (SA)
  partner colours are identical across samples.
- With several modification codes, each read bar is split into one strip
  per code, multi-sample smooth panels draw one line per code, and the delta
  panel is skipped with a message.
- The delta area is filled by sign as ribbons that meet at the zero
  crossings.
- Smooth lines (and the delta area and CI ribbon) break at a deletion when at
  least 75% of the group's reads spanning the whole deletion carry it
  (previously: of all reads in the window).
- Loess fits are clamped to `[0, 1]`.
- With a delta panel, the default `panel_heights` are `1, 0.35, 0.3` (were
  `1, 0.25, 0.2`), so the smooth and delta y-axis titles no longer overlap.
- `show_delta = TRUE` on ungrouped data gives a message.
- `plot_methylation()` warns when `variants` or `annotations` do not overlap
  the plotted region, or are on another chromosome.
- `plot_insertion_locus()` has a labelled x axis: reference coordinates in
  the flanks and `+1...+W bp` in the insertion. Non-carriers are drawn below
  the carriers as documented, with a centred separator and no lane numbers.
- The gene track uses `theme_ggmethylation()` like the other panels.

## Bug fixes

### Parsing and reading

- Combined-code MM entries (`C+mh`) are supported, with interleaved ML
  values and correct ML offsets for later entries; numeric ChEBI codes count
  as one code.
- Every MM entry carrying the requested code is used, not only the last.
- Canonical base `N` matches any base, also on reverse-strand reads.
- `summary()` works on an empty object and when every group is `NA`.
- An `snv` request with no reads left still reports group tag `"SNV"`.
- `parse_region()` handles contig names containing colons and rejects
  reversed, out-of-range and non-scalar regions with a clear message.
- `max_reads`, `min_mapq` and `min_read_length` are validated.
- `.csi` BAM indexes are accepted.

### Insertion loci

- Insertions are clustered by position first and then by length, so a
  single off-length insertion no longer splits a locus or turns its carriers
  into non-carriers.
- `mean_ins_mod_prob` uses only each carrier's own insertion.
- `plot_insertion_locus()`: the reference base right after the insertion is
  drawn in the right flank instead of on top of the first inserted base, and
  both flanks show exactly `flank` bases. Inserted bases beyond the locus
  median length are clipped at the insertion boundary. The read and smooth
  panels share one x range, and each modification code gets its own smooth
  line (line type) instead of being averaged.

### Main plot

- SNV and three-haplotype grouping are no longer drawn in grey with
  "No shared levels" warnings.
- An unnamed `group_colours` now reaches the delta panel.
- The delta area and the CI ribbon are interrupted at consensus deletions.
- Binary mode no longer loses smooth-line segments when the fit leaves
  `[0, 1]`.
- Multi-sample smooth panels no longer pool 5mC and 5hmC.
- A read with an SA tag and a large deletion no longer gets a second SA
  marker.
- Sites next to a clipped read end are no longer dropped.
- A group with a single position no longer crashes the delta track; `NA`
  probabilities are ignored when smoothing.
- Two ungrouped samples in a mixed merge no longer share one CI ribbon.
- More than four modification codes no longer give `NA` line
  types (up to 13 are supported, with a clear error beyond).

### Annotations and variants

- Reads' SA positions are matched against the BND mate position. Previously
  they were compared with the BND's own position, so correct breakpoints
  were never validated.
- The gene track's x axis lines up with the other panels (it was stretched
  by about 10%); strand arrows at the region edge are clamped instead of
  dropped.
- `SVTYPE`/`END`/`SVLEN` declared `Number=.` are handled; VCFs without
  `##contig` lines can be read; a declared contig with no records returns an
  empty object.
- `read_annotations()` warns clearly when the region's chromosome is not in
  the annotation, and uses `txdbmaker` to build TxDbs when it is installed.

## New

- `read_methylation(seed = )` for reproducible downsampling; the caller's
  random number stream is restored afterwards.
- `$reads$bam_end`: the alignment end, next to `bam_pos`, not clipped to the
  region.
- The `MN` tag is read and checked against the SEQ length.
- `read_methylation()` warns when no read carries MM/ML tags (mentioning
  legacy `Mm`/`Ml` tags when those are present) and when a requested
  `mod_code` is in no MM tag.
- `list_insertion_loci(min_length = )` ignores insertions shorter than
  `min_length` (default 1 keeps all; e.g. 50 for real ONT/PacBio data).
- `read_variants()` reads only the INFO fields it uses and no genotypes.
- The synthetic modBAM/VCF fixture is shipped in `inst/extdata/`, and the
  vignette runs on it instead of a cache built from a non-public BAM.

## Internal

- MM/ML tags are parsed once per read for all requested codes (new core
  `.parse_mods()`; `parse_mm_ml()` is a thin wrapper).
- One resolver, `.resolve_group_colours()`, provides the group colours for
  every panel.
- DESCRIPTION: `Depends: R (>= 4.0)`, `URL`/`BugReports`, `grDevices` and
  `tools` in Imports, the optional Bioconductor packages in Suggests; the
  licence file is the standard MIT stub (full text in `LICENSE.md`).
- GitHub Actions R-CMD-check workflow; shared test helper; integration tests
  can be pointed at another BAM with `GGMETHYLATION_TEST_BAM` /
  `GGMETHYLATION_TEST_REGION`.

## Known limitations

- Hard-clipped records without an `MN` tag whose skip counts still fit the
  clipped sequence are placed without a warning; this cannot be detected.
- `$sites` does not record which strand a modification call is on
  (`C+m` vs `G-m`).
- Secondary and duplicate alignments cannot be re-included yet.
- An MM entry without a `?` or `.` flag is treated like `?` (unlisted bases
  are not reported), deliberately deviating from the SAM specification,
  because older basecallers that write no flag list only CpG sites.

# ggmethylation 0.4.0

A simplification release: fewer arguments, one code path per concept. Plots
for equivalent calls are unchanged except where noted under "Behaviour
changes".

## Breaking changes

| 0.3.0 | 0.4.0 |
|---|---|
| `plot_methylation(call_mode = "binary", call_threshold = 0.5)` | `plot_methylation(call_threshold = 0.5)` |
| `plot_methylation(call_mode = "continuous")` (default) | `plot_methylation()` (`call_threshold = NULL`) |
| `read_methylation(snv_position = 1500, ref_base = "C", alt_base = "T")` | `read_methylation(snv = list(position = 1500, ref = "C", alt = "T"))` |
| `plot_methylation(variants = vd, bnd_match_tol = 100)` | `vd = read_variants(vcf, region, bnd_match_tol = 100)`; `plot_methylation(variants = vd)` |
| `plot_insertion_locus(m, loci$locus_id[1], tol_pos = 10, tol_len = 0.2)` | `plot_insertion_locus(data, loci[1, ])` |
| `insertion_sites(m)`, `list_insertion_loci(m, ...)` | `insertion_sites(data)`, `list_insertion_loci(data, ...)` |
| `plot_methylation(mod_code_shapes = ...)` | removed (it was never drawn) |
| `write_methylation(...)` | the unused `...` is removed |

- `call_ambiguous` without `call_threshold` is now an error instead of being
  silently ignored.
- `list_insertion_loci()` gains list-columns `carriers` (insertion length per
  carrier read, named by `read_name`) and `noncarriers`, plus the `tol_pos` /
  `tol_len` used. `plot_insertion_locus()` uses them directly instead of
  re-clustering, so its tolerances can no longer drift from the table's.
- `variant_data` objects carry a `bnd_match_tol` element.

## Behaviour changes

- Multi-sample plots (`merge_methylation()`) now pack reads with the same
  clip-aware lane spacing as single-sample plots, and draw the loess CI ribbon
  (`show_ci`) on the shared smooth panel.
- Reads without a group (e.g. no HP tag) no longer get a stray `"NA"` smooth
  line in grouped multi-code panels or in multi-sample panels. They were
  already excluded from the single-code smooth panel; the line only appeared
  because group names were pasted into a string key.

## Bug fixes

- `read_methylation(drop_na_group = TRUE)` combined with `min_mapq` or
  `min_read_length` filtered the wrong reads (or failed with "subscript
  contains NAs"): the filters indexed full-length BAM vectors against the
  already-shortened reads table.
- `plot_methylation()` failed when merging a grouped with an ungrouped sample.
- An unknown `sort_by` column silently dropped every read; it is now an error.
  The vignette example that hit this (`sort_by = "position"`) is fixed.

## Internal

- `plot_methylation()` and the multi-sample renderer share one pipeline
  (`.prepare_reads()`, `.build_smooth_panel()`, ...) instead of duplicated
  branches; `build_read_panel()`, `read_methylation()` and
  `smooth_methylation()` are split into small helpers.
- Unused `GenomicAlignments` import removed.
- A synthetic modBAM/VCF fixture (`tests/testthat/fixtures/`, generated by
  `data-raw/make_test_fixture.R`) gives `read_methylation()` and
  `read_variants()` unit tests that run without the staging BAM.

# ggmethylation 0.3.0

## Breaking changes

- `parse_mm_ml()` now returns a named list with two data frames (`$sites` and
  `$insertion_sites`) instead of a single data frame. Code calling this
  internal function directly must be updated.

## New features

- `read_methylation()` now retains modification calls on inserted bases (CIGAR
  `I` operations). These are stored in `methylation_data$insertion_sites` with
  columns `read_name`, `ref_anchor`, `query_pos`, `ins_offset`, `ins_length`,
  `mod_prob`, and `mod_code`. The `$cigar_features` data frame is also
  populated for all reads.
- `insertion_sites(m)` — convenience accessor for `m$insertion_sites`.
- `list_insertion_loci(m, tol_pos, tol_len, min_reads)` — discovers recurrent
  insertion loci across reads using a greedy single-pass clustering algorithm.
  Returns a summary data frame with carrier counts, length statistics, and
  mean modification probability per locus.
- `plot_insertion_locus(m, locus_id, ...)` — visualises modification
  probabilities at a single insertion locus in a stitched coordinate system
  (left reference flank | insertion bases | right reference flank), with an
  optional loess-smoothed comparison panel for carrier vs. non-carrier reads.
- `parse_mm_ml()` now honours the trailing `?`/`.` flag on MM tag entries:
  `.` emits explicit `mod_prob = 0` rows for unlisted canonical positions
  (implicit-unmodified); `?` or no flag continues to omit them.
- `theme_ggmethylation()` exposes the shared panel theme.
- `plot_methylation()` gains `show_ci` (default `TRUE`) to draw a shaded loess
  confidence-interval ribbon behind the smoothed modification probability
  line(s) in the bottom panel, using the `lower`/`upper` columns from
  `smooth_methylation()`.
- `plot_methylation()` gains `call_mode` (`"continuous"` default or
  `"binary"`), `call_threshold` (default `0.5`), and `call_ambiguous`
  (default `NULL`) to render read-panel modification sites as discrete
  methylated/unmethylated/ambiguous calls instead of a continuous
  probability gradient.
- `plot_methylation()` gains `show_delta` (default `FALSE`). When grouping
  yields exactly two groups, setting `show_delta = TRUE` appends a bottom
  panel showing the signed difference in loess-smoothed modification
  probability between the two groups (group2 - group1), rendered as a
  diverging area coloured by sign. Not supported for multi-sample data.
- `plot_methylation()` gains `colour_ambiguous` (default `"#78909C"`) to set
  the read-panel colour of ambiguous calls, alongside the existing
  `colour_low`/`colour_high`. Only used when `call_mode = "binary"` and
  `call_ambiguous` is non-`NULL`.

## Bug fixes

- The delta panel's y-axis title was long enough to overflow its (short) panel
  and collide with the smooth panel's y-axis title above it. It is now
  `"Δ fraction methylated"` / `"Δ methylation"`; the `"(group2 - group1)"` line
  is dropped, since the fill colour now identifies which group is higher.
- Ambiguous calls were drawn in `grey75`, which is indistinguishable from the
  default `colour_low` (`"#BDBDBD"`) — setting `call_ambiguous` therefore did
  not actually make low-confidence calls visible. They now use a slate
  blue-grey deliberately off the `colour_low`/`colour_high` ramp.
- `.insert_deletion_breaks()` (internal) now also nulls the `lower`/`upper`
  confidence-interval columns inside consensus deletion gaps, matching the
  existing `mean_prob` masking, so the CI ribbon does not bridge across
  deletion breaks.

## Changes

- Default `group_colours` updated to a colorblind-safe Okabe-Ito blue/orange
  pair. Pass an explicit `group_colours` vector to restore prior colours.
- The `show_delta` panel now takes its fills from `group_colours` rather than
  a fixed diverging pair: the area is coloured by whichever group is higher at
  each position (positive = group 2, negative = group 1), so all panels agree
  on which colour means which group. Falls back to the previous diverging
  palette when `group_colours` is `NULL` or does not name both groups.

## Internal changes

- `.smooth_xy()` helper extracted from `smooth_methylation()` for reuse by
  `plot_insertion_locus()`.
