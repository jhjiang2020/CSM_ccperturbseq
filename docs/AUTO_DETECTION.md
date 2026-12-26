# Layout auto-detection and run checks

From v3.0 the pipeline checks that the barcode layout in your config matches
the reads, before it decodes anything, and checks the result of each step
after it runs. This page lists every check: what it measures, the config key
that sets its threshold (with the default), what a failure means and what to
do about it.

All thresholds are keys of the `auto_detect` block. The shipped config
templates list every key with its default as a comment; uncomment a key to
change it. An unknown key is a config error.

## How the checks run

**Two families.**

- **A checks** read a small sample of one library's FASTQ files and compare it
  with the declared layout. Step 1a runs them for the GEX arm inside
  preprocessing (after the calibration sample is read and before decoding);
  Step 2 runs them for the gRNA arm. You can also run them on their own (below).
- **B checks** run on the statistics a step produced: B1 and B2 after decoding
  (Step 1a and Step 2), B5 before alignment, B6 after alignment and before
  counting, B3 at cell calling, B4 in Step 5. B checks always run.

**Statuses.** Each result is `ok`, `warn`, `error`, `insufficient` or `skipped`.

| Status | Meaning | Stops the run? |
| --- | --- | --- |
| `ok` | passed | no |
| `warn` | passed, but something deserves a look | no |
| `error` | failed | yes |
| `insufficient` | too few reads to judge (see "Sample" below) | yes, unless `auto_detect.allow_small_input: true` |
| `skipped` | not evaluated; the result always gives the reason | no |

**Switches.**

| Key | Default | Effect |
| --- | --- | --- |
| `enabled` | `true` | `false` skips the A checks (the B checks still run) |
| `on_mismatch` | `error` | `warn` lets A-check errors through as warnings; the findings let through are listed as `overrides` in the report and copied into the final object. B checks are not affected |
| `allow_small_input` | `false` | `true` lets `insufficient` results through (small test inputs) |
| `on_cell_bound` | `error` | `warn` turns a cell call pinned at its bound (B3) into a warning |
| `on_missing_cell_bound` | `error` | `warn` lets Step 1a run when no cell bound is configured |

Settings that let a finding through are recorded in the run definition and in
`combined_adata.h5ad` (`uns['barcode_detection']`). Step 5 refuses a library
whose detection verdict is `error`.

**Thresholds in force.** Every `auto_detect` key whose value differs from its
default is recorded as `auto_detect_overrides` (`{key: value}`; empty when all
keys are at their defaults) beside `on_mismatch` and `overrides`: in the A-check
report (`layout_detection.json`, and the `detection` block of
`run_definition.json`), in the post-run records (`preprocess.complete.json`,
`star_alignment.json`, `cell_calling_qc.json`, the sealed `star.complete.json`
or `kallisto.complete.json`, and the Step 2 statistics of each gRNA library).
Reused preprocessing does not rewrite its records, so a level changed for a
rerun shows only in the records of the stages that ran again. Step 5 records,
per library, the union over these Step 1a records as the JSON-text column
`auto_detect_overrides` of `uns['barcode_detection']` (each record's own
mapping in `auto_detect_overrides_by_stage`), and the keys off their defaults
in its own config (for example `pairing_alpha` and `allow_small_input`) as
`step5_auto_detect_overrides` there and as `auto_detect_overrides` in
`combined_adata.record.json`.

**Reports.**

- GEX: `gex_<library>/process/layout_detection.json` and `.txt`.
- gRNA: `grna_barcodes/<library>_layout_detection.json` and `.txt`.
- Run on its own: `<paths.output_dir>/layout_detection/<library>_<arm>_layout_detection.json`
  and `.txt` (or `--out-dir DIR`).

Each line of the text report reads `[ID] status (scope): message -- remedy`.
In a kit-style config (`splitpipe.kit`, `splitpipe.chemistry`,
`splitpipe.sample_wells`) the remedies of the A checks name those keys:
`splitpipe.chemistry` for the read structure, `splitpipe.kit` and
`splitpipe.chemistry` for the barcode sets, `splitpipe.sample_wells` for the
samples. Declared Round-2/3 wells, `min_hamming` and
`restrict_to_declared_wells` exist only in a `barcode_layout` block; a remedy
that needs them says so ([migration guide](MIGRATING_TO_V3.md#what-keeps-working)).

**Running the A checks on their own** (4 slots × 4 GiB, 2 h; exit 0 when
nothing blocks, 1 when something blocks, 2 on an invalid config or argument):

```bash
qsub -o <log dir> -v CSM_CONFIG=/medpop/rgupta/Jiahao/<your checkout>/<config>.yaml \
     submit/submit_barcode_detect.sh --library C1 --arm gex    # or --arm grna
```

`--arm grna` is held on the library's GEX Step 1a, as Step 2 is (A8 and A8b
read the Step 1a `process/` directory): submit it after Step 1a, for example
with `-hold_jid <Step 1a job>`. A Step 1a `process/` directory that exists but
has not finished (no `run_definition.json`, or no `barcode_calibration.tsv.gz`
beside it) stops the gRNA arm with exit 2 and a message naming it;
`barcode_extraction.require_step1a_contract: false` lifts the hold. Without a
Step 1a directory A8 and A8b are `skipped`.

`--suggest` prints a `barcode_layout` block inferred from the reads: for each
round the smallest set (or sets) covering the occupied barcodes, the read
structure and the occupied wells. `samples` is left as a placeholder; the block
is marked "inferred from reads, not verified against the run sheet".
`--write-baseline --stats FILE` stores the valid-barcode fraction of a good run
as the B1 baseline for its whitelist (only on this explicit request).

## The read sample

| Key | Default | Meaning |
| --- | --- | --- |
| `sample_head_records` | 100000 | records read from the start of the first FASTQ pair |
| `sample_window_first_record` | 3000000 | first record of a second window in the first pair (the end of the file when shorter) |
| `sample_window_records` | 300000 | records in that window |
| `other_pair_records` | 20000 | records read from each other pair (lane); raised to 50 × the number of declared Round-1 barcodes when that is more |
| `min_expected_exact_per_barcode` | 50 | a check whose expected exact reads per declared barcode fall below this returns `insufficient` |

**Occupancy levels**, used by A4, A4b, A5 and B2, per round (Round 1: the two
primers of a well summed): the reference is the mean of the busiest
`max(3, occupancy_top_fraction × wells)` wells (`occupancy_top_fraction`
0.05). A well is *occupied* at ≥ `occupied_fraction` (0.10) × the reference,
*empty* below `empty_fraction` (0.01) × the reference, and *low* in between.

## A checks (before decoding)

### A1 — FASTQ pairing and integrity

Every pair opens, its two files pair record by record and end together in the
part read. **Error** means a file is truncated, unreadable or not the mate of
the other. Check `libraries[].gex_prefix` / `grna_prefix` (or the explicit
`gex_fastqs` / `grna_fastqs` lists) and the files themselves.

### A1b — lanes of one library agree

Compares each other pair's Round-1 well profile with the first pair's. A lane
passes when the total-variation distance between the two profiles is at most
`lane_noise_factor` (2.0) × the distance expected from read sampling alone,
**or** when the first pair's wells are clearly uneven (index of dispersion at
least `lane_min_dispersion`, 3.0) and the correlation reaches
`min_lane_correlation` (0.8). Correlation alone is not used: on an evenly
loaded plate two lanes of the same library correlate near zero.
**Error** means a lane looks like another sublibrary: a file of a different
library matched the prefix. Fix the prefix or list the files explicitly.
`insufficient` here means the other pair was too small; raise
`other_pair_records`. A lane of a **sibling sublibrary of the same
split-pool plate** usually passes: its Round-1 well profile is the same as the
library's own (see [what the checks cannot catch](#what-the-checks-cannot-catch)).

### A2 — read roles; A3 — read structure

Score: the fraction of barcode reads (R2) carrying the first 10 nt of the
Round-3/Round-2 linker within one mismatch at the declared offset. Passes when
the score is ≥ `min_linker_score` (0.20) **and** ≥ `min_linker_ratio` (3.0) ×
the best alternative. A2 compares against the other read (R1); A3 against the
other read-structure presets and shifts of 1–4 nt. The Round-2/Round-1 linker
is reported, not tested.
**A2 error**: R1 and R2 are swapped. **A3 error**: wrong
`barcode_layout.read_structure` (for example `v2` declared for `v3` chemistry)
or a shifted read.

When both fail, the check supported by the evidence is primary: the linker found
in the other read makes A2 primary; found in the same read at another offset or
with another chemistry makes A3 primary. The other check keeps its status, but
its message begins "follows from A2" (or "follows from A3") and its remedy
points to the primary check. When no alternative reaches `min_linker_score`,
neither is primary.

### A3b — read lengths

At least `min_barcode_read_length_fraction` (0.9) of barcode reads reach the
length of the read structure, and at least `min_cdna_length_fraction` (0.5) of
cDNA reads reach `barcode_decoding.<arm>.min_cdna_length` (GEX 45, gRNA 20).
**Error**: reads were trimmed or sequenced shorter than the layout needs. Check
the sequencing run, the read structure and the minimum cDNA length.

### A4 — declared sets and undeclared barcodes

Per round:

1. each declared set has at least `min_set_occupied_fraction` (0.05) of its
   expected wells occupied — otherwise the set is wrong or in the wrong round;
2. no barcode of another set of the same length in the set library (custom and
   stock folders) that is outside the declared whitelist is occupied. The error
   names the set and wells and estimates the share of reads that would be lost
   (a smaller set that also fits is never an error);
3. two sets with the same sequences but different well maps: warning, naming
   both (reads cannot tell them apart; check the run sheet).

When neither the declared sets nor any set in the library explains a round
(its busiest wells are below `min_expected_exact_per_barcode`), A4 gives one
error for that round and A5 is `skipped`.
**Error**: correct `barcode_layout.round<N>.sets` to the plates actually used;
if a plate is in no set file, import it or add its set file under
`paths.barcode_set_dirs`. Suggested sets are listed by the reads they explain,
most first.

**Altered declared row.** When one sequence explains at least 90 % of a round's
unexplained reads and lies within Hamming distance 2 of a sequence of a
declared set whose well is empty, A4 and A4b say first — before any
suggestion to add a set — that this sequence of the declared set may be
altered, naming the set, the well and both sequences. Check that row of the
set file.

### A4b — unexplained abundant barcodes

On reads whose linkers are exact and whose other two rounds are exact
whitelist barcodes, counts the raw 8-mers of the round that are not in the
whitelist. **Error** if any reaches the occupied level, after ignoring 8-mers
one mismatch from a declared barcode that is at least `hamming1_abundance_ratio`
(20) × more abundant (sequencing errors). The message lists the sequences and
the nearest set. Remedy: add the set that holds them. `skipped` (not
`insufficient`) when the sample is large enough but too few reads have exact
linkers and exact other rounds — A3, A4 and A7 then report the cause.

**Chemistry artefacts.** An unexplained sequence that occurs in the
template-switching oligo (TSO) or its reverse complement is not a barcode and
is left out of the test. The common one is `CCCATTCA`, the first 8 nt of the
reverse complement of the TSO, in Round 1 of GEX libraries; its count does not
fall with the number of wells while the occupied level does. Such sequences
are listed under `chemistry_artifact` in the report, at any count, with
`reads`, `share` and `reads_over_cut` (reads over the occupied level), so
their distance from the level stays visible. A declared barcode that happens
to equal a TSO-derived sequence is counted as that barcode, as before.

### A5 — well occupancy

- **Round 1**: an occupied well that is in no sample and not declared in
  `libraries[].excluded_round1_wells` is an **error**; a sample well that is
  empty is an **error**; wells with low occupancy warn. Declared excluded wells
  are exempt and reported.
- **Rounds 2 and 3**: a declared well that is empty warns; an occupied well
  outside `round<N>.wells` warns (an **error** under
  `barcode_layout.restrict_to_declared_wells: true`, because its reads would be
  dropped).

Remedy: correct `barcode_layout.samples` / `libraries[].samples` against the run
sheet, or declare the wells under `excluded_round1_wells` with a reason.
`skipped` when A4 found the round unexplained. With the stock Round-2 plate
the Round-2 warning is expected for wells A9, B8, G2 (and F9 in most guide
arms); see [Known open issues](#known-open-issues).

### A6 — whitelist geometry

No repeated sequence within a round; minimum Hamming distance at least
`barcode_layout.min_hamming` (2); barcode length equal to the read window.
**Error**: the declared sets cannot be decoded safely together; change the sets
or `min_hamming`.

### A7 — orientation

Per round, the exact-match fraction of the whitelist must be ≥
`min_linker_score` (0.20) and ≥ `min_orientation_ratio` (3.0) × the fraction
matching its reverse complement. **Error**: a set file is reverse-complemented,
or the read structure is wrong.

### A8 — the gRNA layout equals the GEX layout (Step 2 only)

The gRNA arm's whitelist identity, allowed Round-1 wells and excluded wells
must equal those recorded by GEX Step 1a for the same library (against an
output directory made by the Parse-based pipeline: the per-round
sequence-to-well maps, the read-structure spans and the allowed wells).
**Error**: use the same `barcode_layout` and samples for both arms, or rerun
Step 1a. `skipped` when the GEX Step 1a `process/` directory does not exist yet.

### A8b — the two arms come from the same cells (Step 2 only)

A8b and B4 answer the same question with the same statistic, the
[pairing test](#the-pairing-test-a8b-and-b4) below. A8b runs before the guide
arm is decoded, on what Step 2 has at that point: the GEX side is the
library's Step 1a calibration table (1,000,000 records; the barcodes above the
GEX calibration threshold), the guide side is Step 2's calibration sample
(the first 200,000 guide records). Set D is the guide barcodes above the
sample's own calibration threshold; set R is the top guide barcodes by reads.
The run-level comparison uses the Step 1a calibration tables of the other
libraries of the run.

What each outcome does at Step 2:

- **error** stops Step 2 (unless `on_mismatch: warn`, which records the
  override as for every A check).
- **insufficient** is a **warning**, not a stop. A8b sees fixed samples, so
  reads per cell fall as a sublibrary grows; above roughly 200,000–300,000
  cells per sublibrary it can no longer decide. B4 judges the full data at
  Step 5.
- When a GEX or guide set holds more barcodes than the cell bound, the sets
  are not sets of cells (a small custom barcode space, or much ambient RNA).
  A8b then warns with the reason `sets_exceed_cell_bound`, whatever the
  evidence says; B4 still decides at Step 5.

`skipped` when the GEX calibration file of the library is absent. The fields
of the old share rule (`share`, `permuted_share`, `chance`,
`chance_corrected_share`, `round1_wells`) are still recorded and listed in
`not_judged`; they decide nothing.

### A9 — arm identity

Fraction of cDNA reads (R1, first 20,000) carrying the gRNA TSO
(`grna_structure.fixed_seq_1`) within `grna_tso_max_edit` (3) edits at offset
`grna_tso_offset` (7) ± `grna_tso_offset_tolerance` (1). A GEX library needs a
fraction below `max_gex_grna_tso_fraction` (0.5); a gRNA library needs at least
`min_grna_tso_fraction` (0.2). **Error**: `gex_prefix` points at a gRNA library
or `grna_prefix` at a GEX library.

### A10-A15 — guide layout (Step 2 only)

Do the guide reads fit the configured guide layout (`grna_structure`: the
anchors `fixed_seq_1` to `fixed_seq_5`, `grna_lengths`, `ibar_length`,
`single_guide_mode`) and `paths.grna_reference`? Step 2 answers before it
decodes any barcode, on the guide reads of the A-check sample (pair 0: the
first 100,000 records and the window, pooled).

**What is measured.** The pipeline's own Step 3 extraction and reference
matching is run on the sample, first with the configured layout, then with the
alternatives the reads suggest: a TSO extended by the commonest next base or
two, a TSO consensus, stems and tracrs read off the reads, spacer and iBAR
lengths of the reference, single or dual mode towards the reference, the
reference's iBAR or spacer column reverse-complemented. Nothing the reads
suggest is trusted: every alternative is measured the same way. Two numbers
are counted for each layout:

- **usable** reads: Step 3 assigns the read to a reference spacer and, where an
  iBAR is configured, its iBAR is a reference iBAR (any guide's);
- **exact** reads: the spacer (and the iBAR) match the reference at distance 0.

The **loss** of the configured layout is the smaller of the two relative
losses against the best measured layout. A layout that only gains fuzzy
matches, or gains usable reads while losing exact ones, is never a finding (an
information line at most).

| Row | Question | Result |
| --- | --- | --- |
| A10 | config against reference, no reads: spacer and iBAR lengths of the reference guides that `grna_lengths` / `ibar_length` do not cover, single/dual mode | **error** when at least 10 % of the reference guides are not covered or the mode contradicts the reference; warning for any guide not covered or a configured length no reference spacer has |
| A11 | measured loss | **error** when the loss is at least `guide_layout_stop_loss` (0.5: the measured layout at least **doubles** both measures) and at least 100 reads are recovered on each measure; **warning** from a loss of 1 %; **error** `nothing_usable` when no measured layout yields a usable read for 1 % of the reads that carry the TSO; warning when fewer than 10 % are usable and nothing explains it |
| A12 | reads long enough for the configured layout (TSO end + shortest spacer + stem + iBAR) | **error** when fewer than 1 % are |
| A13 | a second scaffold sequence that no measured layout uses, in at least 10 % of the reads with the TSO | **error**; the message says "dual-guide library" when the reads before it carry reference spacers, otherwise "another library mixed in, or a dual-guide library with a single-guide reference" |
| A14 | fewer than 1 % of the extracted spacers are reference spacers | **error** (foreign reference; it replaces every reference-dependent finding and the remedy is "give the reference of this library"); warning when fewer than half of the reads of the 200 commonest extracted spacers carry reference spacers (incomplete or related reference) |
| A15 | iBARs | warning only: reads with a reference spacer but no reference iBAR, or iBARs on their own guide at chance (the spacer decides which guide a read counts for) |

A stop prints one line naming the config keys, both measures for the
configured and the measured layout, and the measured layout as the remedy. The
report and the record print the remedy as one dotted key per line with the
configured value beside each, for example:

```text
[A11] error (guide layout): grna_structure.fixed_seq_1: Step 3 with the configured guide layout yields
  a usable read (...) for 41.0 % and an exact one for 6.2 % of the 400,000 sampled reads ...: loss 83.1 %
  ... -- remedy: grna_structure.fixed_seq_1: "...GGG" (configured "...GG")
Remedy (measured layout): change only these values, then run again; set each grna_structure.<key> inside
  the existing grna_structure block and keep its other keys:
    grna_structure.fixed_seq_1: "AAGCAGTGGTATCAACGCAGAGTGAATGGG"   # configured: "AAGCAGTGGTATCAACGCAGAGTGAATGG"
```

Change each named value inside the existing `grna_structure` block. Do not
paste a new `grna_structure:` block: YAML keeps the last of two equal keys, so
a second block would replace the first with only the changed keys. The
measured layout is the one Step 3 measures best; it need not be the vector
sequence. Applying all printed values gives the measured layout's result on a
second run. Below the default stop level the stop line says by how much the
measured layout raises both measures (for example "by at least 11%" at 0.1).

**Stricter or looser.** `auto_detect.guide_layout_stop_loss` (default 0.5;
0.01-1) is the loss that stops a run. 0.25 stops when the measured layout
recovers a third more of both measures; 1 means the measured loss never stops
a run (it still warns from 1 %). The warning level (1 %) and the other levels
are constants. `on_mismatch: warn` turns every stop of these rows into a
warning and records it; `allow_small_input` lifts `insufficient` (fewer than
100 sampled reads carry the TSO).

**Stops without a config remedy.** A10 (the config contradicts the reference,
also when Step 3 loses nothing on the sample, because Steps 4 and 5 read the
same keys), A12 (reads too short), A13 (unexplained second scaffold), A14
(foreign reference) and A11 `nothing_usable`. When A10 stops and no measured
layout fixes it, the message adds the reference statistics and a hint about
the reference: when the commonest extracted spacers are reference spacers it
says that the statistics do not point to another library's reference and asks
to correct the named keys or the reference column they are compared with;
otherwise it asks to check that `paths.grna_reference` is the reference of this
library. When a measured layout passes A10 but does not raise both measures, the
message names it with both measures; it is not printed as a remedy. The A12 hint
to use short-read mode (`ibar_length: 0` with `single_guide_mode: true`) is
given only for a single-guide reference.

**Reference cells.** An empty `grna_seq`, or an empty `ibar_seq` where an iBAR
is configured, stops the check before any read is matched (A10
`reference_unreadable`, at Step 1a as well) and names the table rows: Step 3
itself fails on such a cell. A position that is not an integer is named in an
A10 warning and left out of the single/dual comparison; positions read as
`1.0` count as `1`.

**Also at config validation.** Step 1a runs the part that needs no reads before
any work starts: A10 (an error stops Step 1a unless `on_mismatch: warn`), a
warning with the number of nested spacer pairs in the reference (one spacer
equals another without its first or last one or two bases; reads that a
measured layout assigns to the nested partner of their configured guide are
not counted for that layout), and a warning for each tolerance key
(`grna_structure.tso_max_edit_dist`, `fixed_seq_max_mismatches`,
`grna_matching.max_lev_dist`, `max_lev_dist_ibar`) that is 0 or below Step 3's
default (3, 2, 3, 2): tolerance keys are never measured, so a loss from a tight
tolerance is not found.

**Not checked.** Guide reads taken from the GEX library (Step 1c): a
`not checked (Step 1c)` row in the GEX detection report and in the final
object. The design-aware route (`guide_design.enabled`): `skipped`. Reads the
relaxed-structure recovery would add are not counted.

**Record.** The full record (every measured layout, both measures, the
proposals, the remedy) is the `guide_layout` entry of
`grna_barcodes/<library>_layout_detection.json`; a compact record is
`layout_detection.guide_layout` of the Step 2 statistics; Step 5 writes one row
per library to `uns['guide_layout_detection']` (status, reason, loss on both
measures, recovered reads, both measures of the configured and the measured
layout, remedy, the record as JSON). The Step 3 guide preflight prints this
result and keeps only the rules it does not cover (invalid or empty reference
iBARs).

**Limits.**

- A config error whose fix the alternatives do not include passes with at most
  a warning (for example a tolerance key, which only config validation flags).
- A config error that costs less than half of the reads on either measure is a
  **warning** by default, not a stop: a wrong stop blocks a production run, a
  wrong warning does not. In the validation one common case was the TSO of the
  single-guide run without its last G: exact reads fall by 83 %, usable reads by 19 %, so the
  check warns. Lower `guide_layout_stop_loss` to stop on such errors; at 0.25 a
  few correct configs on heavily altered reads (a bad last TSO cycle in 90 % of
  the reads, the junction G missing in most reads) stopped as well.
- Reference-content errors (guides missing or added, an incomplete or related
  reference) are warnings; only a foreign reference stops.
- A one-base typo in the TSO that mostly costs exactly matching reads (usable
  reads fall little) only warns at the default stop level; lower
  `guide_layout_stop_loss` to stop on it.
- A config that contradicts the reference (A10) stops without a printed fix
  when no measured layout is better: the message gives the reference statistics
  and names the keys to correct, but no value to paste.
- Short-read mode (`ibar_length: 0` with `single_guide_mode: true`) is refused
  on a dual-guide reference: it is never printed as a remedy there.
- The tolerance-key warning and the nested-pair warning also fire on values
  chosen deliberately (for example `max_lev_dist: 0` for an exact-match run, or
  a reference that holds nested spacers on purpose); they cannot be told from a
  mistake, and are not measured.
- Exchanging both anchor pairs (for example `fixed_seq_2`/`fixed_seq_3` with
  `fixed_seq_4`/`fixed_seq_5`) passes the check: variant labels are not
  measured, so the exchange changes no read count.
- A remedy can be printed beside a second-scaffold stop (A13): the printed
  layout fixes the loss of the configured one but does not explain the second
  scaffold, so the run still stops after it is applied unless the reads change.
- Under a reference whose every guide has a nested copy, a layout that assigns
  every read to the copy cannot be told apart from the configured one.
- The rules were revised three times after reviews of earlier forms, and parts
  of the candidate search were changed after seeing the first acceptance run.
  They were validated on fixture reads of two experiments (a dual-guide pilot
  and an eight-sublibrary single-guide iBAR run), cut, mutated and mixed by
  generators; no third experiment was tested.

## B checks (after each step)

### B1 — valid-barcode fraction (Step 1a and Step 2)

Reads with a valid barcode over all reads must be ≥ `min_valid_fraction`
(`{gex: 0.30, grna: 0.60}`), else **error**. Each round's exact-match fraction
below `min_round_exact_fraction` (0.30) is an **error**, below
`warn_round_exact_fraction` (0.50) a warning. With a stored baseline for the
same whitelist (`references/barcode_baselines/<whitelist identity>.<arm>.json`,
written only by `--write-baseline`), a drop of more than `max_baseline_drop`
(0.10) warns; baselines of another whitelist are never compared.
**Error**: run the A checks on the library; the layout or the inputs are wrong.

### B2 — reads outside the layout (Step 1a and Step 2)

Reads decoded to Round-1 wells that are in no sample (and, under
`restrict_to_declared_wells`, to undeclared Round-2/3 wells). **Error** if any
such well is occupied, or if their share of decoded reads exceeds
`max_offlayout_fraction` (0.01); **warning** above `warn_offlayout_fraction`
(0.001). Reads of declared excluded wells are exempt and reported on a separate
line. In Step 2 this covers the reads outside the Round-1 wells of the GEX run.
Remedy: add the wells to a sample or declare them excluded.

### B3 — cell calling (Step 1a)

Per sample, written to `gex_<library>/process/cell_calling_qc.json`:

- **Bound check.** The call is repeated with the rank bound doubled. A relative
  change above `cell_bound_change_error` (0.12) means the call is pinned at its
  bound: **error** (a warning under `on_cell_bound: warn`). Above
  `cell_bound_change_warn` (0.06): warning. The change is always recorded.
  Remedy: check `libraries[].loaded_cells` (or the other bound source), or set
  `cell_calling.cell_umi_threshold`.
- **Sanity flags** (warnings): `bound_inactive` — a bound was configured but
  did not close the search window, so a bound this large could not stop a
  collapsed call; `threshold_at_floor` — the threshold equals the minimum count.
  Look at the knee plot; `cell_calling.cell_umi_threshold` overrides the knee.
- **Comparison rules** (warning only): an inflection-point rule and an
  order-of-magnitude rule are computed beside the knee for comparison and never
  used. A difference from the knee above `cell_rule_disagreement` (0.15) warns.
- **Knee ambiguity** (warning only, provisional; not an `auto_detect` key).
  On shallow data the slope curve can have several maxima of almost the same
  height that give very different cell numbers. The record's `knee_ambiguity`
  lists every local maximum within 1 % of the best with its cutoff and cell
  number; when one of them differs from the chosen cell number by more than
  25 % the sample warns. The call itself is unchanged. Remedy: look at the knee
  plot; `cell_calling.cell_umi_threshold` fixes the threshold.
- **Cells per well, between samples.** Within a sublibrary with at least two
  called samples, a sample whose called cells per Round-1 well are more than
  `cells_per_well_gross_factor` (3.0) × the median over the sublibrary's
  samples, or less than the median divided by that factor, warns (recorded
  under `cells_per_well`). With fewer than two samples this is `skipped`.
  Remedy: check the sample's wells against the run sheet and its knee plot.
- **Loaded cells.** At config time, `r` = barcode combinations / loaded cells
  below 1 is an **error** (more loaded cells than combinations); below
  `min_combinations_per_loaded_cell` (5) a warning giving the expected share of
  cells sharing a barcode. After the call, more called cells than the sample's
  loaded cells is an **error**; called over loaded outside
  `called_over_loaded_range` (`[0.10, 0.90]`) warns. Without declared loaded
  cells these checks are `skipped`.

### B4 — arm overlap (Step 5)

Per sublibrary with a guide arm, the [pairing test](#the-pairing-test-a8b-and-b4)
on the full data: the GEX side is the library's called cells; set D is the
barcodes with at least one detected guide; set R is the top guide barcodes by
guide UMIs, taken from every barcode of the Step 4 count matrix (so set R
exists even when no guide was detected). The run-level comparison runs in both
directions: this library's guide arm against every other library's cells, and
this library's cells against every other library's guide arm. A library
without cells or without a guide arm skips its comparisons with one printed
notice each, and the skip is recorded.

What each outcome does at Step 5: **error** stops; **insufficient** stops
unless `allow_small_input: true`, where it is a printed warning; **ok** passes
(a warning when it carries one). B assertions ignore `on_mismatch`. A stop
prints one `ERROR` line with the library, the counts, the evidence and the
config keys to check (when several libraries stop, the one line names each;
the fields of the retired share rule are in the record, not in that line). A sublibrary without a guide arm is exempt and recorded
(its numbers are missing).

Also **errors**: two libraries with the same input FASTQ identity, and two
libraries whose cell-level calibration triples overlap above
`max_calibration_overlap` (0.90).

### The pairing test (A8b and B4)

**What it measures.** If the GEX barcodes and the guide barcodes of a library
come from the same cells, they share many more barcodes than two unrelated
sets of the same sizes would. The test counts the shared barcodes and compares
the count with two reference points:

- *chance* (`chance_overlap`): the overlap expected if the two sets were
  unrelated, computed from how each set fills the wells of each round (well
  occupancy is uneven, so the plain "set size / barcode space" figure would
  understate chance);
- *the least overlap of a correct pairing* (`min_overlap_if_same_cells`): the
  product of the two set sizes divided by the most cells the sublibrary can
  hold. That number is the library's **cell bound**, the same number cell
  calling uses (from `libraries[].loaded_cells` or
  `cell_calling.loaded_cells_per_sublibrary`, or from
  `cell_calling.expected_cells_per_sublibrary` or
  `cell_calling.max_cells_per_sublibrary`), summed over the library's samples.
  When a set is larger than the bound, the larger set size is used.

The *evidence* is the log likelihood ratio of "same cells" against "chance"
for the observed count. The *lift* is the shared count divided by chance,
with an exact Poisson interval: about 1 for a wrong pairing, about "effective
barcode space / cells" for a correct one, at any depth.

Barcodes are compared as well triples (the Round-1 T and R barcodes of a well
are one well). Two guide sets are always tested, set D and set R (see A8b and
B4 for what they hold); set R ties are broken by the zero-padded well triple.

**The three outcomes.** With `auto_detect.pairing_alpha` (default 0.001), a set
is *ok* when its evidence is at least ln(2 / `pairing_alpha`), *error* when it
is at most minus that, and *insufficient* in between, or when a set is empty,
no cell bound is declared, or the cell bound is not below the effective
barcode space. The same set-R statistics are computed against every other
library of the run, each judged at `pairing_alpha` / (2 × number of
comparisons). Then:

- **error** when set R is error, or when another library is ok on set R and
  its lift interval lies wholly above the declared pairing's (a swap; the
  message names that library);
- otherwise **ok** when set D or set R is ok. It carries a **warning** when
  set D is error although set R is ok, or when another library is also ok on
  set R without lying wholly above: the sublibraries then share barcodes, for
  example through index hopping or carry-over. The full-depth pilot does not
  trigger this warning: its four true pairings are plain ok, and their best
  other comparison on set R is error in all four (C2 against T1: lift 1.90).
  The C2-T1 shared barcodes show only in set D of the wrong pairing C2 GEX with
  T1 guides (lift 2.48), which is called error (swap);
- otherwise **insufficient**: the message gives the counts and about how many
  shared barcodes would be needed.

A library seen in both directions of the run level is named once in
`swap_libraries`, `warning_libraries` and the message (every direction stays
a row of the run-level record). When the declared pairing is itself ok on set
R but another library lies wholly above it, the result is still an error
(swap), and the message names both causes: swapped prefixes, or two
sublibraries that hold the same cells (one listed twice, or a cell call of one
with more non-cells than the other).

An error whose lift interval excludes 1 means the overlap is above chance but
below what the same cells would give; the message then names contamination
between sublibraries and a wrong cell bound as causes, besides swapped
prefixes. Every message that uses the cell bound names the config key that set
it.

**Limits.** The test cannot detect:

- both arms of a library mislabelled together (they still match each other);
- a guide arm whose true partner is not in the run, when the guide arm is
  shallow (the result is insufficient, not error);
- a wrong or missing cell bound: without one the result is insufficient; a
  bound far too low (about 3.5 times) makes A8b call correct pairings error.
  The OPS sublibraries use a placeholder of 80,000 loaded cells, which gave
  the same results when halved or doubled;
- very dense loading, where the cell bound approaches the barcode space and
  the two reference points meet.

Set R was chosen after the validation data had been looked at and has not yet
been tested on independent data.

**The record.** A8b in the Step 2 detection report, B4 in the Step 5 report
and in `uns['grna_arm_overlap']`. The observed record holds `decision` (ok,
error or insufficient), `error_reason` (`set_r_error` or `swap`),
`swap_libraries`, `warnings` (`set_d_error_set_r_ok`, `shared_barcodes`,
`sets_exceed_cell_bound`, `insufficient_at_step2`) with `warning_libraries`,
`insufficient_reason` (`no_gex_barcode`, `no_guide_barcode`, `no_cell_bound`,
`space_not_above_cell_bound`, `evidence_between_levels`), `pairing_alpha`,
`cell_bound` with `cell_bound_source` and `cell_bound_key`, `sets` (for D and
R: `n_a`, `n_b`, `overlap`, `chance_overlap`, `min_overlap_if_same_cells`,
`cells_assumed_at_most`, `lift`, `lift_interval`, `lift_floor`, `evidence`,
`evidence_log10`, `evidence_needed`, `status`, `shared_needed` and more) and
`run_level` (`state`, `comparisons`, `level`, the best other library with its
lift, `lift_ratio`, every comparison and every skipped one). Values that do
not exist (a lift when chance is 0) are null. `uns['grna_arm_overlap']`
holds the scalar forms as columns: `decision`, `d_*` and `r_*` (`n_a`, `n_b`,
`overlap`, `chance_overlap`, `lift`, `lift_low`, `lift_high`, `lift_floor`,
`evidence_log10`, `status`, `insufficient_reason`), `cell_bound`,
`cell_bound_source`, `pairing_alpha`, `evidence_needed_log10`,
`warning_reasons`, `warning_libraries`, `swap_libraries`, `run_level_state`,
`run_comparisons`, `run_level`, `run_best_library`, `run_best_direction`,
`run_best_lift`, `run_best_status`, `run_lift_ratio` and `run_skipped`; a float
is NaN where the check did not run or the value does not exist, and an
unbounded evidence is +inf. The fields of the old share rule
(`share`, `chance`, `chance_corrected_share`, `expected_overlap_by_chance`,
`e_gex`, `chance_gex`, `n_ranked`, `overlap_ranked`, `share_grna`,
`chance_grna`, `e_grna`, `e_grna_used`, `e_judged`, `judged_on`,
`min_barcodes`, `ranking`, and the retired levels) are still recorded, with
`old_fields_judged` false: they decide nothing.

Remedies: for an error, check `libraries[].gex_prefix` and
`libraries[].grna_prefix` (for a swap, `grna_prefix` of both named libraries);
for insufficient, sequence the guide arm deeper, declare or check the cell
bound, or set `allow_small_input: true` to continue without a verdict of B4.

### B5 — outputs made under other settings

Before alignment, `process/preprocess.complete.json` must match the current
settings, layout and inputs; every later step compares its own completion
record the same way. **Error**: the outputs belong to other settings. Rerun
the step, or choose a new `paths.output_dir` (see the
[migration guide](MIGRATING_TO_V3.md#settings-that-need-a-new-output-directory)).

### B6 — alignment (Step 1a, before counting)

Recorded in `gex_<library>/process/star_alignment.json`:

- unique-mapped fraction ≥ `min_unique_map_fraction` (0.10), else **error**;
  below `warn_unique_map_fraction` (0.33) a warning;
- every contig named in the gene table is present in the alignment header,
  else **error** naming up to five missing contigs, those with the most
  gene-table genes first (with the gene count), and `paths.genome_dir`
  (`B6_gene_contigs_present`);
- share of mapped reads on contigs of the gene table: **error** below
  `min_contig_fraction` (0.50), **warning** below `warn_contig_fraction`
  (0.90). Both messages list the five contigs outside the gene table that hold
  the most reads, with counts. The STAR step counts these reads with samtools
  and writes `reads_align_gene_contigs` to `pre_align_stats.csv`; the counter
  checks the share again while it reads the BAM;
- at least `min_valid_barcode_reads` (50000) valid-barcode reads, else
  `insufficient`.

**Error**: wrong `paths.genome_dir` (species or reference), or a STAR index and
gene table that do not belong together (a mismatched pair puts the share near
zero). **Warning** on the contig share: reads on contigs without genes are
commonly rRNA on unplaced scaffolds (correct pilot data reached 0.985); see the
rRNA QC (`scripts/rrna_barcode_diagnostic.py`). Only an error holds the BAM
back: a BAM that failed B6 is kept as
`barcode_headAligned_sorted.B6_failed.bam` for inspection; after a warning it
keeps its countable name.

## Barcode evidence warnings (Step 5)

Step 5 labels every barcode that is not a cell but carries guide evidence
(`barcode_evidence/<sublibrary>.tsv.gz`). Two warnings per sublibrary, both
over the sublibrary's called cells, with barcodes of excluded wells left out:

| Key | Default | Warns when |
| --- | --- | --- |
| `max_guide_not_called_fraction` | 0.25 | barcodes with a detected guide that are not called, and are not copies or neighbours of a cell, exceed this number per called cell — the cell threshold may be too high |
| `max_copy_fraction` | 0.20 | barcodes that copy a cell of another sublibrary (same three wells, same top construct) exceed this number per called cell |

Both values are ratios per called cell, not shares: the labelled barcodes are
not called cells, so a value can exceed 1 (a shallow GEX arm beside a deep
guide arm gives values of 10 or more). The message names the labelled
barcodes, the called cells and the ratio. The labels never change the cell set.

## What the checks cannot catch

Some mistakes leave no trace in the reads:

- a wrong sample-to-well map when every well of the plate is loaded;
- the order of sets within a round (it changes well labels only);
- two sets with the same sequences but different well maps (A4 warns);
- two sets swapped between Round 2 and Round 3 when both rounds declare the
  same sets.

- a lane (FASTQ pair) of a sibling sublibrary of the same split-pool plate
  given to a library: its Round-1 well profile equals the library's own, so A1b
  passes. Check the FASTQ names against the sample sheet.

Step 1a prints the Round-1 plate map of every sample. Compare it with the run
sheet: for a fully loaded plate the run sheet is the only check of the sample
map.

## Known open issues

- **Stock Round-2 wells A9, B8, G2 (and F9) are empty.** In every library
  validated so far with the stock Round-2 plate (28 libraries of two
  experiments), A5 warns that the declared Round-2 wells A9, B8 and G2 are
  empty, and F9 in most guide arms:
  - a four-sublibrary dual-guide pilot: A9, B8, F9 and G2 hold 1-13 of
    400,000 sampled reads;
  - an eight-sublibrary single-guide run (the GEX arms of two sequencing runs
    and the guide arms, 24 libraries): A9, B8 and G2 are empty in all 24; the
    smallest declared well holds 0.0026-0.0038 of the occupancy reference in
    the GEX arms and 0.0003-0.0013 in the guide arms, against the empty level
    0.01; F9 is empty in 7 of the 8 guide arms.

  The two experiments used different kits and operators, so the wells point to the
  stock Round-2 set or plate rather than to one run. The warning keeps its
  level and the warning's remedy text names this issue. The whitelist is
  unchanged pending more libraries; no well is removed from the stock set.

## All `auto_detect` keys

| Key | Default | Used by |
| --- | --- | --- |
| `enabled` | true | A checks |
| `on_mismatch` | error | A checks |
| `allow_small_input` | false | all `insufficient` results |
| `on_missing_cell_bound` | error | Step 1a start |
| `on_cell_bound` | error | B3 |
| `sample_head_records` | 100000 | read sample |
| `sample_window_first_record` | 3000000 | read sample |
| `sample_window_records` | 300000 | read sample |
| `other_pair_records` | 20000 | read sample, A1b |
| `min_lane_correlation` | 0.8 | A1b |
| `lane_noise_factor` | 2.0 | A1b |
| `lane_min_dispersion` | 3.0 | A1b |
| `min_expected_exact_per_barcode` | 50 | A1b, A4, A4b, A5 |
| `occupancy_top_fraction` | 0.05 | occupancy levels |
| `occupied_fraction` | 0.1 | occupancy levels |
| `empty_fraction` | 0.01 | occupancy levels |
| `min_linker_score` | 0.2 | A2, A3, A7 |
| `min_linker_ratio` | 3.0 | A2, A3 |
| `min_barcode_read_length_fraction` | 0.9 | A3b |
| `min_cdna_length_fraction` | 0.5 | A3b |
| `min_orientation_ratio` | 3.0 | A7 |
| `min_set_occupied_fraction` | 0.05 | A4 |
| `hamming1_abundance_ratio` | 20.0 | A4b |
| `pairing_alpha` | 0.001 | A8b, B4 (error rate of the pairing test; a probability in (0, 0.05]) |
| `min_arm_concordance` | 0.3 | retired: recorded, decides nothing |
| `warn_arm_concordance` | 0.5 | retired: recorded, decides nothing |
| `max_gex_grna_tso_fraction` | 0.5 | A9 |
| `min_grna_tso_fraction` | 0.2 | A9 |
| `grna_tso_offset` | 7 | A9 |
| `grna_tso_offset_tolerance` | 1 | A9 |
| `grna_tso_max_edit` | 3 | A9 |
| `min_valid_fraction` | {gex: 0.3, grna: 0.6} | B1 |
| `min_round_exact_fraction` | 0.3 | B1 (error) |
| `warn_round_exact_fraction` | 0.5 | B1 (warning) |
| `max_baseline_drop` | 0.1 | B1 |
| `max_offlayout_fraction` | 0.01 | B2 (error) |
| `warn_offlayout_fraction` | 0.001 | B2 (warning) |
| `min_overlap_fraction` | 0.3 | retired: recorded, decides nothing |
| `min_arm_overlap` | 0.5 | retired: recorded, decides nothing |
| `min_arm_overlap_barcodes` | 100 | retired: recorded, decides nothing |
| `max_calibration_overlap` | 0.9 | B4 |
| `min_unique_map_fraction` | 0.1 | B6 (error) |
| `warn_unique_map_fraction` | 0.33 | B6 (warning) |
| `min_contig_fraction` | 0.5 | B6 (error) |
| `warn_contig_fraction` | 0.9 | B6 (warning) |
| `min_valid_barcode_reads` | 50000 | B6 |
| `cell_bound_change_warn` | 0.06 | B3 |
| `cell_bound_change_error` | 0.12 | B3 |
| `cell_rule_disagreement` | 0.15 | B3 comparison rules |
| `cells_per_well_gross_factor` | 3.0 | B3 cells per well |
| `max_guide_not_called_fraction` | 0.25 | barcode evidence |
| `max_copy_fraction` | 0.2 | barcode evidence |
| `min_combinations_per_loaded_cell` | 5.0 | loaded-cells check |
| `called_over_loaded_range` | [0.1, 0.9] | loaded-cells check |
| `guide_layout_stop_loss` | 0.5 | A11 (stop level of the measured loss; 0.01-1, 1 = never stops on the loss) |

An error level may not be set above its warning level
(`min_contig_fraction` ≤ `warn_contig_fraction`,
`cell_bound_change_warn` ≤ `cell_bound_change_error`); such a config is
refused. The five retired keys of the old share rules of A8b and B4
(`min_arm_concordance`, `warn_arm_concordance`, `min_overlap_fraction`,
`min_arm_overlap`, `min_arm_overlap_barcodes`) are still accepted and recorded,
give one notice per key when set, and decide nothing; their order is not
checked. On the pilot data the tuned error levels are held to a twofold
margin, only where the statistic can move: not for A6 (a property of the
barcode set) or A3b (a share bounded at 1 against a 0.9 level). For a share
with upper limit 1 and a high error level, the margin is measured on the
shortfall: `1 - value` must be at most half of `1 - error level` (gRNA B1:
0.08 against 0.40; B6: 0.015 against 0.50). A
physical bound is not a tuned threshold and needs no margin (called cells
over loaded cells). Warning levels need no margin; every pilot value within
twofold of an error level is listed in the validation report.

In v3.0 the keys `min_arm_concordance_ratio` and `min_overlap_chance_ratio`
of the development versions no longer exist. A8b and B4 decide by the pairing
test (`pairing_alpha`), not by a share.
