# Release Notes

## v3.0

Parse split-pipe is no longer run by any step. Read the
[migration guide](docs/MIGRATING_TO_V3.md) before rerunning a v2.1 project.

### GEX arm without Parse

- Removed the retired Parse wrapper files (`scripts/splitpipe_wrapper.py`, `scripts/splitpipe_gex_wrapper.py`, `scripts/fix_splitpipe_combine.py`, `scripts/01_run_gex_splitpipe.sh`, `patches/parsebio_splitpipe_1.6.4_gex_decontamination.patch`, `tests/test_splitpipe_gex_wrapper.py`); they remain in commit 1e65ba9.

- Native preprocessing decodes barcodes with the same correction rule and
  statistics as Parse 1.6.4, trims reads and applies the optional GEX gRNA
  carry-over removal directly. STAR and samtools are called directly; unique
  and fractional counting, kallisto, Step 1b combining and the completion
  records are native.
- Barcode plates are set files under `references/barcode_sets/` (custom CSM
  sets shipped; Parse stock sets imported once per checkout with
  `scripts/import_stock_barcode_sets.py`). Configs describe plates and samples
  with a `barcode_layout` block or, as before, the kit-style `splitpipe` keys.
  Custom plates, several samples per sublibrary and several sets per round are
  supported.
- `scripts/build_gex_reference.py` builds a reference directory from FASTA and
  GTF; existing Parse-made reference directories still work.
- Gene names carry no genome suffix by default (`gex_output.gene_names:
  symbol`; `symbol_genome` keeps `<gene>_<genome>`). Notebooks that look up
  `<gene>_hg38` need the suffix dropped or `symbol_genome`.
- STAR and samtools are direct requirements (`requirements_extra.txt`).
- Kallisto fractional counting caps how far one molecule is spread
  (`gex_alignment.kallisto.max_genes_per_molecule`, default 1000; `0` = off,
  the default under `grna_matching.compat: v2_1`): a molecule with more
  candidate genes is written to no gene but still counts in `tscp_count`
  (new column `tscp_capped`). On one OPS-B lane 491,593 molecules (0.37 %) were
  capped; `tscp_count` and the cell call (129,160 cells at 227) did not change;
  called-cell gene counts fell 0.30 % in total (per cell median -0.27 %, at most
  -5.1 %; long genes such as CNTNAP2, DMD, CTNNA3 -2 to -5 %; 100 genes with only
  sliver counts became zero); matrix entries fell from 1.13 billion to 262
  million and molecule-table rows from 1.77 billion to 382 million; wall time
  2 h 59 min -> 1 h 47 min, largest process 43.8 GB -> 21.2 GB (`kallisto bus`),
  node scratch 221 GB -> 59 GB (qacct `maxvmem` unchanged at 190 G). With the
  cap off every count product is byte-identical to the uncapped route
  ([CONFIGURATION.md](docs/CONFIGURATION.md#kallisto-fractional-gene-cap)).

### Cell calling

- The kit's per-sublibrary cell number is gone. The knee call is bounded by the
  declared loaded cells (`libraries[].loaded_cells` or
  `cell_calling.loaded_cells_per_sublibrary`), or by
  `cell_calling.expected_cells_per_sublibrary`,
  `cell_calling.max_cells_per_sublibrary` or a fixed
  `cell_calling.cell_umi_threshold`. A run with none stops before any work.
  A fixed threshold declares no cell bound; the pairing checks A8b and B4 need
  one, so declare `libraries[].loaded_cells` with it (otherwise B4 is
  `insufficient` in every library and Step 5 stops unless
  `auto_detect.allow_small_input`).
- Each call reports the effect of doubling its bound, two comparison rules and
  a loading record (barcode space, expected sharing, called over loaded).
- `libraries[].excluded_round1_wells` declares loaded Round-1 wells that belong
  to no sample; their reads are counted apart. It is valid in both config forms.

### Checks

- Layout auto-detection before decoding (both arms) and checks after each step;
  see [auto-detection](docs/AUTO_DETECTION.md). An occupied Round-1 well that
  is in no sample and not excluded now stops the run.
- Guide-layout checks A10-A15 at Step 2: Step 3's own extraction and
  matching runs on the detection sample of guide reads with the configured
  `grna_structure` and with the alternatives the reads suggest (TSO, stems,
  tracrs, spacer and iBAR lengths, single or dual mode, reversed reference
  columns). A run stops only when a measured layout at least doubles both the
  usable and the exactly matching reads (`auto_detect.guide_layout_stop_loss`,
  default 0.5; 1 never stops on the loss), warns from a 1 % loss, and prints
  both measures and the measured layout as the remedy; the config against the
  reference, reads too short, an unexplained second scaffold, a foreign
  reference and nothing usable stop on their own. `on_mismatch: warn` and
  `allow_small_input` apply as for the barcode checks; the result is in the
  detection report, the Step 2 statistics and `uns['guide_layout_detection']`.
  Step 1a runs the read-free part (A10, nested-pair and tolerance-key warnings)
  and warns when a fixed `cell_calling.cell_umi_threshold` declares no cell
  bound. A config error that costs less than half the reads is a warning by
  default; the rules were revised three times after reviews and tested on two
  experiments only ([details](docs/AUTO_DETECTION.md#a10-a15--guide-layout-step-2-only)).
- `submit/submit_barcode_detect.sh` runs the layout checks alone and can
  suggest a `barcode_layout` block from the reads. Its gRNA arm is held on the
  library's GEX Step 1a, as Step 2 is: an unfinished Step 1a stops it with one
  error line (exit 2).
- Step 5 on a v2.1 output directory keeps the old cell call and does not apply
  `libraries[].excluded_round1_wells`; it now prints the number of cells per
  library in excluded wells and records it as
  `legacy_cells_in_excluded_wells`.
- Messages: exchanged Step 2 statistics are named as such; a missing Step 1b
  marker is an `ERROR:` line of Step 5, not a traceback; a degenerate cell
  calling window names the bound that closed it (the count bound is not
  helped by a higher cell bound); the B6 missing-contig error lists the
  contigs with the most gene-table genes first.
- The quality decoder (`barcode_decoding.<arm>.mode: quality`) is opt-in and
  experimental; see the README.
- FASTQ prefixes are literal tokens. A leading or trailing `*` of
  `gex_prefix` / `grna_prefix` (v2.1 configs) is ignored with a notice; any
  other wildcard, whitespace or `/` is one ERROR line naming the key, in
  Step 1a, Step 2 and the layout check. A sublibrary that names a
  `grna_prefix` without guide FASTQs still stops; the message says to drop
  `grna_prefix` for a GEX-only sublibrary.
- A4b leaves out unexplained sequences that occur in the TSO or its reverse
  complement (`CCCATTCA` in GEX Round 1) and lists them under
  `chemistry_artifact` with their counts; no level changed.
- Cell calling records the cell numbers of every slope maximum within 1 % of
  the best (`knee_ambiguity`) and warns when one differs from the chosen number
  by more than 25 %; the call is unchanged.
- Step 2 and Step 4 stops print one `ERROR` line instead of a traceback. The
  barcode-evidence warnings print their value as a ratio per called cell. In a
  kit-style config the A-check remedies name the `splitpipe` keys.
- Single-guide outputs: the eight legacy `obs` guide columns stay categorical
  as in v2.1; dual-guide-only class counts in `grna_qc_stats.yaml` are null;
  `uns['grna_calls']['r2_count_key']` is empty when the 2-read layer is absent.
- The pairing checks A8b (Step 2) and B4 (Step 5) no longer judge on a
  chance-corrected share. Both compare the barcodes shared by the GEX arm and
  the guide arm with the overlap expected by chance (from the occupancy of the
  wells) and with the least overlap the same cells would give (from the
  library's cell bound), on two guide sets (barcodes with a detected guide,
  and the top guide barcodes by reads or guide UMIs), and compare the guide
  arm with every other library of the run, so a swap between two libraries is
  named; see the [pairing test](docs/AUTO_DETECTION.md#the-pairing-test-a8b-and-b4).
  The outcome is ok, error or insufficient; B4 stops on error, and on
  insufficient unless `auto_detect.allow_small_input: true`; A8b stops on
  error only (insufficient is a warning). New key `auto_detect.pairing_alpha`
  (0.001). The keys `min_arm_concordance`, `warn_arm_concordance`,
  `min_overlap_fraction`, `min_arm_overlap` and `min_arm_overlap_barcodes` are
  still accepted and recorded with the old share fields, give one notice when
  set, and decide nothing.

  Measured on the validation data (rerun of both data sets from Step 1a with
  this rule, no override, and the pairing study replayed through the
  production functions; `output/native_gex_v3_validation_20261224/reports/c1_rerun.md`,
  sections 2, 3 and 5). In the reruns A8b and B4 are ok in every library,
  with no warning: the four pilot sublibraries (5,000,000-read-pair slices)
  and the eight OPS-A sublibraries. In the replay, each GEX arm instance is
  paired with each guide arm instance of the same data set; "correct" pairs a
  library's own arms, "wrong" pairs one library's GEX arm with another's
  guide arm:

  | check | scenarios (GEX x guide) | correct: ok / ok with warning / insufficient / error | wrong: error / insufficient / ok | wrong, pairing alone (no run level): error / insufficient / ok |
  |---|---|---|---|---|
  | B4 | 54 (pilot 36: 3 GEX x 12 guide depths, 2,000 pairs to full depth; OPS-A 18: 3 GEX x 6 guide instances) | 288 / 0 / 0 / 0 | 1,432 / 8 / 0 | 1,270 / 170 / 0 |
  | A8b | 34 (pilot 18: 2 GEX x 9 guide samples; OPS-A 16: 2 GEX x 8 guide samples) | 200 / 0 / 0 / 0 | 1,112 / 0 / 0 | 1,112 / 0 / 0 |

  No correct pairing is error (0 of 488) and no wrong pairing is ok (0 of
  2,552). The 8 wrong B4 pairings that are insufficient all pair the 505-cell
  OPS-A sub2 GEX fixture arm with a 50,000-pair guide arm (chance overlap
  below 1); B4 stops on them unless `allow_small_input`. Every wrong-pairing
  error is decided by the run level (a swap), because the true partner was in
  the run; without it B4 leaves 170 wrong OPS-A pairings insufficient (GEX
  fixture arms of 505-2,178 cells) and calls none ok. The full-depth pilot
  does not trigger the shared-barcodes warning: its four true pairings are
  plain ok. Limits: set R (the ranked guide set) was chosen after these tables
  had been read, and has been tried only on the same sublibraries at a new
  GEX depth (one lane of the second OPS run, OPS-B sub7, against the eight
  OPS-A guide arms: the correct pairing ok and the seven wrong ones error),
  not on new libraries. Cross-experiment pairings (pilot x OPS) are not in the
  table.
- B6 gene contigs: every contig of the gene table must be in the alignment
  header (error); the share of mapped reads on gene-table contigs is an error
  below `auto_detect.min_contig_fraction` (now 0.50) and a warning below the
  new `auto_detect.warn_contig_fraction` (0.90). Both messages name the five
  busiest contigs outside the gene table; the warning points to rRNA on
  unplaced scaffolds, not to a mismatched index.
- A2/A3 name one primary check when both fail (the other's message begins
  "follows from"); A4 lists suggested sets by reads explained and, with A4b,
  first names a declared row that looks altered.
- `auto_detect_overrides` (every `auto_detect` key off its default) is recorded
  in the pre-run and post-run QC records (including the STAR alignment record
  and the sealed Step 1a completion), in `uns['barcode_detection']` (the union
  over a library's Step 1a records, and the keys off their defaults in the
  Step 5 config) and in `combined_adata.record.json`.
- `code_sha256` (file contents at record time, modules loaded at that moment)
  and `peak_rss_bytes` (peak memory of the process and of its children so far)
  are recorded in `run_definition.json` and every step record that carries the
  code identity; both are never compared and outside every hashed body.
- STAR's empty `barcode_head_STARtmp/` is removed and `barcode_headSJ.out.tab`
  is kept as `barcode_headSJ.out.tab.gz`.
- Known issue: A5 warns that the declared stock Round-2 wells A9, B8 and G2
  (and F9 in most guide arms) are empty. They were empty in every library
  validated so far (28 libraries of two experiments); the whitelist is
  unchanged pending more libraries, and the A5 remedy says so when the
  layout uses the stock Round-2 set (`parse-v1`); see
  [Known open issues](docs/AUTO_DETECTION.md#known-open-issues).

### Guide steps

- Three guide-counting fixes, on by default: the UMI count no longer depends on
  read order; an exact match to another designed iBAR is no longer corrected
  away; guide names with two spacers keep both. `grna_matching.compat: v2_1`
  restores the two matcher rules for comparison.
- Every detected guide is recorded per barcode (`grna_cell_guides.tsv.gz`),
  with construct annotation (`grna_cell_constructs.tsv.gz`) and counts from
  UMIs with at least 2 reads (`umi_count_r2`, `grna_umi_matrix_r2.mtx`).
  `guide_assignment.min_reads_per_umi` now selects the count used for
  detection only.
- iBAR UMI counts (single-guide runs with iBARs only): each detected guide's
  UMIs in a cell are classed by their reads' iBAR after Step 3's correction as
  own (an iBAR the reference gives this guide), other (an iBAR the reference
  gives only to other guides) or unmatched (none, or not a reference iBAR);
  the three sum to the guide's UMI count. Step 4 adds `umi_count_ibar_own`,
  `umi_count_ibar_other` and `umi_count_ibar_unmatched` to
  `grna_cell_guides.tsv.gz` and the totals `ibar_umis` to
  `grna_qc_stats.yaml`; Step 5 carries the columns with the guide table and
  adds `obs['grna_ibar_own_umis']`, `obs['grna_ibar_other_umis']`,
  `obs['grna_ibar_unmatched_umis']` and `uns['grna_calls']['ibar_umis']`
  (totals and shares per library; also in `combined_adata.record.json`).
  Information only: no call, threshold or class reads them. Absent in dual
  mode, without iBARs (`grna_structure.ibar_length: 0`, or a guide design
  whose reference has no iBAR) and under `grna_matching.compat: v2_1`.
- Steps 3, 4 and 5 write records with output hashes; Step 3 output order is
  deterministic; gzip outputs are byte-reproducible. Step 4 QC statistics that
  count barcodes are renamed (listed in the migration guide).
- Step 5 adds new `obs`, `obsm` and `uns` fields (guide calls, cell calling,
  loading, layout-check verdicts, arm overlap, barcode evidence), writes
  `combined_adata.record.json` and `barcode_evidence/<sublibrary>.tsv.gz`, and
  stops on inconsistent inputs unless a named override is given.
  `uns['library_info']` is now a table. `var.index.name` is `gene` as in
  v2.1, `feature_id` / `feature_type` are dropped from `var`, and categorical
  `obs` columns store categories in lexicographic order (compare decoded
  values, not codes).
- New flags `--legacy-step3`, `--allow-missing-library` and `--legacy-step4`
  (also on `submit/submit_pipeline.sh`) accept older or incomplete inputs and
  are recorded.

### Removed or changed

- Step 1a options of the Parse wrapper are refused (exit 2). The
  existing-alignment sandbox route is refused. v2.1 output directories are not
  resumable by Step 1a; Step 5 can rebuild their final object with
  `--legacy-step4`.
- Not produced any more: the annotated BAM, the Parse `report/` folder,
  `run_proc_def.json`, `gex_umi_policy.json`, `gex_star_parameters/`.
- QC: the GEX carry-over QC reads `molecule_estimation.process_dir_template`;
  its Parse-model barcode keys are ignored with a warning, and its
  guide-impact audit requires `guide_assignment.min_reads_per_umi: 1`. QC and
  benchmark scripts that reuse Step 3 follow the new matcher rules unless
  `grna_matching.compat: v2_1`.
- Pilot audit products: the barcode crossover `decoder_summary.csv` gains
  `barcode_source`, the Step 2 profile is labelled as the config layout, and
  `downsampling/grna_<lib>_ledger_parity.json` is new.

### Validation

- v3.0 was compared with the previous pipeline on 5,000,000-read-pair slices
  of the four pilot sublibraries (C1, C2, T1, T2) and, where noted, on the
  full pilot.
- Barcode decoding and read preprocessing are exact: the same accepted reads
  and the same counters in all four sublibraries, with decontamination on and
  off. The Step 2 guide tables are byte-identical.
- Cell calls are exact: cutoffs 53 / 50 / 33 / 30 and 7,130 / 7,040 / 11,301 /
  11,755 cells, the same cells as before. The gene of every read is unchanged;
  native counting keeps 16 reads per sublibrary that the old counter dropped,
  so 6-11 matrix entries per sublibrary are higher by 1.
- With the new defaults, Round-1 wells A1/B1 are excluded and the cell bound
  comes from the loaded cells. The full-depth native chain on the pilot calls
  7,163 / 6,968 / 11,349 / 11,622 cells (37,102), against 7,187 / 6,994 /
  11,284 / 11,621 (37,086) before; 31,274 cells have a guide. Each call is
  within 0.009 % of the number expected from Parse's counts.
- The guide-rule fixes change the guide call of 182 of 37,086 pilot cells:
  cells with a guide go from 31,246 to 31,232.
- The kallisto and STAR fractional routes reproduce their count products
  exactly. Their filtered cell calls move by -121 to +34 cells per sublibrary
  at the default `input_min_tscp: 1` and are exact with `input_min_tscp: 3`.
- Step 1a on a full-depth sublibrary (363.6 M read pairs) took 1 h 27 min at
  16 slots, peaking at 41 G of memory.
- Pairing checks A8b and B4: replayed on the pilot and OPS-A, no correct
  pairing is an error and no wrong pairing is ok (3,040 B4 pairings).
- Guide-layout checks A10-A15: 0 of 180 correct configurations on unmodified
  reads stop, 650 of 650 gross errors stop, 0 crashes in 3,506 cases; 0 false
  stops in the re-check of the implemented module (412 cases). The six
  documented limits are in `docs/AUTO_DETECTION.md`.
- kallisto fractional on one OPS-B lane (402 M pairs): the memory fix and the
  gene cap of 1,000 take the run from 10,907 s and 142 GB in one process to
  6,436 s and 21 GB, matrix entries from 1.13 billion to 262 million; the
  129,160 cells are unchanged.
- OPS: the loaded-cell number 80,000 is a placeholder and too low; read
  volume above one lane (about 400 M pairs) is not validated.
- Settled by the designer after validation: the twofold margin applies to
  tuned thresholds, measured on the shortfall for shares whose error level is
  above 0.5, and not to the physical bound of called over loaded cells; the R
  reference check of the inflection rule is not required (it can only warn);
  the per-cell bound on the two guide fixes is sufficient; the quality
  decoder stays opt-in and experimental, judged on the duplicate-concordance
  key without TSO-led and homopolymer-led reads; the inaccurate stop message
  for exchanged Step 2 statistics is fixed. Not run: the a6 reader. These
  items and every open question are listed in
  `output/native_gex_v3_validation_20261224/reports/SUMMARY.md`. The full
  evidence is indexed in `output/native_gex_v3_validation_20261224/MANIFEST.md`.

## v2.1 (2026-11-04)

- Added `grna_structure.relaxed_structure` and annotated limits to the standard
  configs. Automatic selection uses one validated policy across all sublibraries,
  including TSO endpoint shifts, spacer shortening and iBAR orientation checks.
- Recovery requires unique spacer identity and observed scaffold anchors.
  iBAR corroboration is optional; absent/asymmetric-iBAR constructs are supported.
- Existing GEX identity/merge switches include captured guide reads before UMI
  filtering and correction. A guide-only `--step 3,4,5` restart includes Step 1c
  when enabled, while reusing GEX expression products.
- Compact read/count provenance records relaxed calls. Step 5 stores policy and
  molecule summaries in AnnData and archives the previous file with a warning
  that downstream annotations are not merged. Stale config/input checks remain.
- Defaults stay off. The [configuration and evidence guide](docs/GRNA_RECOVERY_V2_1_EVIDENCE.md)
  summarizes technical gains and biological limits. The updated four-library benchmark gained
  4.92 million matched reads and 437 assigned cells, but only 127 net singlets;
  primary cis-KD and shortened-only efficacy remain inconclusive.

## v2.0 (2026-10-23)

### Asymmetric guide designs

- Added an opt-in design-aware gRNA arm with per-position iBAR lengths,
  including 1-nt and intentionally absent iBARs, and reference-derived spacer
  lengths. Existing configurations retain the legacy symmetric path.
- Step 0 emits design capabilities and conservative correction policies;
  bounded pilots independently assess boundaries, orientation and scaffold
  agreement. Validated orientation changes can be frozen for all sources.
- Matching preserves candidate construct sets. Assignment resolves only
  supported identities and allocates each observed unit once. UMI correction
  remains independent of iBAR correction, including for no-iBAR designs.
- Added linked design compatibility QC and explicit unavailable-model states,
  source-merge/fingerprint validation, AnnData metadata and validation tests.
- See [asymmetric guide designs](docs/ASYMMETRIC_GUIDE_DESIGNS.md) for activation,
  capabilities, limitations and migration.
- Added a small pooled pilot-derived 7/4-nt fixture and
  [production UGER validation report](docs/ASYMMETRIC_GUIDE_UGER_VALIDATION.md),
  including symmetric legacy agreement and asymmetric/no-iBAR regressions.

### Step 1a assignment harmonization

- Added fractional gene assignment for STAR from complete name-sorted BAMs,
  with NH/primary checks and Parse stranded gene-span annotation.
- Moved gene/output/count-thread policy keys to `gex_alignment`, independently
  of aligner and UMI correction. Legacy nested kallisto keys remain accepted;
  conflicting values fail validation. All twelve gene-policy combinations are
  available. STAR transcript output is explicitly unsupported.
- Shared molecule counting, Parse DGE initialization, fractional MTX/H5AD output,
  combination and completion validation between fractional STAR and kallisto.
  Native unique STAR retains its Parse behavior. Vendor sources remain pristine.
- Added [counting choices and Parse/Tony comparison](docs/GEX_COUNTING.md).
  Tony’s checked-in settings correspond most closely to kallisto + fractional
  + none, unstranded; this is not a claim of identical end-to-end counts.


### Native kallisto and tunable GEX UMI correction

All maintained UGER stages now share optional YAML resources: CPU slots, memory
per slot, wall time, array concurrency, queue/OS/PE/account and site complexes.
Old configs retain their previous requests. Exact submitted IDs/resources are
recorded, and main-workflow holds use those IDs. See
[UGER resources](docs/UGER_RESOURCES.md).

The transcriptomic backend is selectable in Step 1a while Parse split-pipe
1.6.4 remains a dependency for preprocessing, barcode/sample handling and cell
calling. STAR remains the default. The Parse installation is unchanged.

- Added native kallisto BUS counting with Parse-compatible UMI families,
  sparse per-library products and a matching Step 1b combine path. Counts feed
  the existing guide/AnnData workflow without a pseudo-BAM projection.
- Added `gex_alignment.umi_correction: parse|directional|none` to **both STAR
  and kallisto**. Parse remains the default; directional uses the fixed-count
  `n_high >= 2*n_low - 1` rule and bustools-compatible traversal. Exact duplicate
  grouping remains when neighbor correction is disabled. Step 4 gRNA UMI
  correction remains independent.
- Gene output and unique gene assignment are default. Optional fractional
  gene assignment preserves noninteger values; `output_level: both` adds target
  matrices, and `transcript` selects targets as the primary expression level.
- Parallelized native counting by complete corrected-barcode shards, cached
  EC/gene annotation and ordered disk-backed merging. `count_threads: 0` uses
  allocated cores; a positive cap, including serial `1`, is supported. Workers
  read an immutable spool and merge into a separate database.
- Added reference/settings/output completion checks and STAR UMI policy markers
  to prevent mixed or stale quantification at combination/integration.
- GEX decontamination and optional Step 1c remain available with either backend;
  historical BAM reuse and coordinate-specific QC remain STAR-only.

The [quick start](docs/QUICKSTART.md), [installation](docs/INSTALLATION.md),
[configuration reference](docs/CONFIGURATION.md), [execution runbook](docs/RUNNING.md)
and [migration guide](docs/MIGRATING_TO_V2.md) cover colleagues with and without
shared rgupta access. Earlier operating guides now describe the backend boundary
and current worker entry points. Historical reports retain their measured
methods/results and point to the current guides.

The optional lab tools companion uses the stable public name
`/medpop/rgupta/Jiahao/conda/envs/csm_kallisto-share`, pointing to the validated
`csm_kallisto-share_20261022` build, with 60 checks
passed against the unchanged `splitpipe-share` environment. See
[shared installation](docs/INSTALLATION.md#shared-kallisto-companion-published-2026-10-22)
for the pinned versions and completion manifest. The targeted UGER regression
suite for resources, report templates and backend fixtures passed 144 tests and
49 subtests; shell/YAML examples and local documentation links were checked.

The current [50M-pair Step 1a experiment](docs/GEX_BENCHMARK_V2.md) covers all
twelve configurations using shared alignment/assignment caches. The completed
[measured report](docs/GEX_BENCHMARK_V2_REPORT.md) covers all 48 products, stage
resources, 264 agreement comparisons, 72 fixed-cohort UMI-change comparisons and
complete scheduler accounting. It supersedes the earlier nine-arm 10M-pair
reports, assets and runners, which remain in Git history and the ignored local
UGER archive.

Run-specific root `qc_config*.yaml` files and single-use audit wrappers are no
longer distributed. Reusable QC schemas live under `examples/qc/`; GEX QC
launchers require an explicit configuration.


This file records user-visible behavior changes. New users should begin with
the [README quick start](README.md); architecture is summarized in
[pipeline_overview.md](pipeline_overview.md), and implementation details are in
the [step-by-step workflow](docs/DETAILED_WORKFLOW.md).

## v1.5 — iBAR Preflight and Step 3 Scaling (2026-10-14)

This release adds early checks for possible iBAR reference misspecification
and improves Step 3 resource control and memory behavior for large libraries
and deep sequencing. Existing configs retain their matching settings and
resource defaults. See the [preflight and scaling guide](docs/SCALABILITY_AND_PREFLIGHT.md)
for usage, optional configuration, and the review of all pipeline stages.

**Early iBAR diagnostics**

- Step 3 automatically samples up to 10,000 reads per sublibrary before
  starting matching workers or opening production match files. It compares
  exact iBAR support for the stored and reverse-complemented reference both
  globally and conditional on an exact guide match.
- Flushed log warnings flag possible strand reversal, incompatible iBAR
  lengths, empty/invalid reference iBARs, low reference support, and low
  structure-extraction support. Shared guides, multiple iBARs per guide, and
  strand-neutral sequences are handled explicitly; sparse evidence is
  reported as inconclusive. No-iBAR mode skips the check.
- Each library writes `grna_matches/<library>_preflight.yaml` with sample
  counts, reference context, and diagnostic messages. Warnings are advisory:
  production continues using the configured reference and thresholds.
- Added `--preflight-only` for diagnostics without production matching and
  `--preflight-fastq` to check raw gRNA R1 before Step 2 or the full pipeline.
  Optional `grna_matching.preflight.enabled` and `sample_reads` settings
  control automatic checking; existing configs enable it by default.
- Diagnostics explain that Step 3 reads the existing reference CSV. Changing
  the Step 0 `design.rev_comp_ibar` flag alone does not repair that CSV, and
  no automatic reference correction is performed.

**Step 3 execution and resources**

- Bound submitted, unconsumed chunks to twice the worker count so completed
  results cannot accumulate with sequencing depth behind a slower gzip writer.
  Input parsing selects only the five required columns and preserves strings.
- Removed unused parent-process fuzzy matchers. Actual matchers still
  initialize once per worker. The distance-two fallback stops when two
  distinct references prove an ambiguity, preserving matching decisions.
- Progress is flushed after the first completed chunk and subsequently every
  ten chunks. The UGER worker uses unbuffered Python and pins numerical-library
  threads to one per matching process.
- The master launcher accepts optional `uger.step3.slots`,
  `memory_per_slot_gb`, and `runtime_hours`, with matching CPU binding and
  `NSLOTS`-based worker counts. Defaults remain 8 slots, 4 GB per slot
  (32 GB total), and 12 hours. Direct worker submissions retain their existing
  directives unless overridden at `qsub` submission.

**Compatibility and validation**

- Existing config files, library arrays, matching output columns, barcode
  correction, UMI grouping/collapse, and AnnData schemas are retained.
- Added a stage-by-stage scaling review identifying where additional cores,
  memory, or a future code refactor would help; larger Step 0/2/4/5 refactors
  are recommendations rather than changes in this release.
- Thirty synthetic regression tests passed in the production `splitpipe`
  environment on UGER, covering warning detection, standalone raw-R1 checks,
  bounded work submission, exhaustive fuzzy-match agreement, serial/parallel
  output agreement, resource overrides, and Step 1c compatibility.

## v1.4 — Pre-STAR GEX gRNA Decontamination (2026-07-17)

This release adds an optional, auditable GEX decontamination path while keeping
guide removal and guide identity assignment as separate decisions. See the
[v1.4 operating guide](docs/GEX_DECONTAMINATION_V1_4.md) for configuration,
outputs, and validation commands.

**Pilot contamination QC module**

- Documented the assay origin of GEX carry-over: universal reverse
  transcription uses both poly(A) and gRNA probes, then size selection
  separates long cDNA from short gRNA products. The dedicated gRNA fraction's
  later circularization-capture amplification adds the R1 N7 prefix; GEX
  carry-over lacks it. Completed C1/C2 scans measured 32.1–36.6 structural
  contaminant reads per million.
- Added a standalone, HPC-oriented QC workflow that scans the pilot 300-cycle
  paired FASTQs, estimates raw-read and corrected-cell/exact-UMI contamination,
  and benchmarks candidate filters after in-silico R1 truncation to 54 nt.
- Full-length structural truth uses TSO plus the downstream guide-cassette
  structure; TSO alone is never contaminant truth. Intact GEX-derived guide
  reads are expected at TSO offset 0, while offsets 1–2 only rescue rare 5' end
  damage/sequencing error. The dedicated gRNA N7 prefix is not assumed in GEX.
- Added matched full-versus-short54 controlled STAR arms. Truth is sampled by
  corrected `(CB,pB)` group to retain PCR/UMI families, and primary uncertainty
  intervals bootstrap those groups rather than treating reads as independent.
- Added an audit of historical split-pipe annotated BAMs, including unique and
  gene-assigned contaminant reads, guide-target concordance, and lower/upper
  molecule-impact bounds after split-pipe-equivalent Hamming-1 UMI collapse.
- Added code/config/input digests, truth-panel tokens, safety-cap checks, and
  `audit_completeness.csv` so partial or stale outputs cannot silently enter the
  aggregate report.
- Added per-library `benchmark_summary.yaml`, `bam_audit_summary.yaml`, filter
  metrics, controlled alignment summaries, cross-library CSVs/plots, and a
  generated audit report. See the consolidated
  [GEX gRNA contamination QC guide](docs/GEX_GRNA_CONTAMINATION_QC.md) for the
  rationale, execution steps, denominators, and field-by-field interpretation.
- The corrected eight-worker C2 QC scan processed all 363,646,678 pairs at
  68,089 pairs/s (5,340.7 seconds scan time), finding 11,683 structural
  contaminants and 10,559 with valid corrected barcodes. The bounded
  one-versus-four-worker benchmark reproduced all detailed artifacts and
  measured a 4.019x scan speedup. The launcher requests and binds the same
  number of cores; eight is the production default for full scans, while one
  core is used for the compact Step 1c arm.
- Controlled STAR job `60030670` aligned all 10,559 C2 valid-barcode
  structural contaminants in matched full and short54 arms. No full-length
  read mapped, whereas 8,113 short54 reads mapped, 6,965 mapped uniquely, and
  4,008 (37.96%) received a false gene assignment. Split-pipe-equivalent
  collapse produced 3,099 false gene molecules (37.62%). The v1.4 production
  decision removed 95.63% of false assigned reads and 95.61% of false
  molecules in this counterfactual.
- Normalized Parse gene-name serialization showed that 2,431 false reads and
  1,894 collapsed false molecules were assigned to their own intended guide
  target. Every target-concordant event was in the v1.4 removal stratum; the
  retained false assignments in this C2 panel were off-target.

**Runtime integration and removal**

- Added a checksum-validated, in-memory overlay for the split-pipe 1.6.4
  preprocessing and molinfo seams. The Parse source tree remains pristine;
  disabling `gex_decontamination.enabled` invokes the original executable.
- Added a packed, exact-first Hamming-1 guide filter designed for references
  containing 20–50k unique guides. It uses complementary seed tables plus
  full-guide verification rather than materializing every mismatch neighbor.
- A read is removed only when it contains a full/fuzzy 30-bp TSO plus a complete
  reference-supported guide. Offset 0 is expected for an intact GEX-derived
  contaminant; offsets 1–2 only tolerate rare 5' damage/sequencing error. Indels
  and more than one guide mismatch are not accepted by this removal backend.
- Filter-positive, valid-barcode reads are omitted before human STAR. Step 1a
  writes compact corrected-barcode evidence for Step 1c during the same pass;
  synchronized raw paired evidence is retained by default for provenance, QC,
  and the historical-BAM route.
- Promoted the precomputed edlib TSO matcher, exact/pigeonhole fast path,
  compact guide routing, and fused fixed-counter hook. Full-C2 production prep
  retained all removal invariants and completed in 3,215.796 seconds versus the
  immutable 2,923.947-second pristine baseline (9.98% overhead).
- Step 1a resources now default to 16 slots, 8 GB per slot, and 48 hours and are
  configurable under `uger.step1a`; `-pe smp` and linear binding are always
  emitted with the same slot count.

**Reproducible environments**

- `requirements_extra.txt` is the single add-on installation command for the
  splitpipe environment; `edlib>=1.3` is required when decontamination is
  enabled.
- All production pipeline, v1.4 decontamination, controlled-alignment, and QC
  jobs use the configured `splitpipe` environment. `csm_analysis` and
  `environment_qc.yml` are reserved for separate downstream analysis modules
  and notebooks. UGER wrappers activate the production environment inside each
  job, and both master launchers support dry-run verification.

**TSO survivor policy and auditability**

- Filter-negative reads with a full/fuzzy TSO are now trimmed at the detected
  full-TSO endpoint. Reads without a full-TSO call retain Parse's exact terminal
  17-mer fallback; reads matching neither rule remain unchanged.
- The full-TSO call by itself is never sufficient for removal, preserving short
  cDNA fragments that legitimately contain full or partial TSO sequence.
- Manifest schema 4 records the survivor policy
  `full_tso_endpoint_then_parse_exact_17mer`, full-TSO/guide statistics,
  survivor trim routes, exact input identities, synchronized artifact hashes,
  and reference/removal-policy checksums. Incompatible earlier preprocessing
  manifests are rejected and regenerated.

**Short reads, Step 1c, and source merging**

- A 54-bp R1 can support removal with the standard 30-bp TSO and 20/21-bp
  guides at expected offset 0 and damage/error-tolerant offsets 1–2. It is
  generally too short to recover the full
  dual-guide stem+iBAR structure; Step 1c warns and does not invent identity.
  Single-guide/no-iBAR identity continues to use the v1.2 short-read logic.
- Added optional Step 1c processing that applies ordinary Step 3 directly to
  Step 1a's compact full-run corrected-barcode evidence. It neither rescans the
  GEX FASTQs nor recalibrates barcodes from rejected reads. Ordinary matches are
  retained for audit; a stricter guide/iBAR subset feeds Step 4 in a separate
  output namespace.
- On full C2, Step 1c reduced 363,646,678 input pairs to 9,511 Step 1a evidence
  rows, obtained 9,060 ordinary Step 3 matches, and retained 9,014 under the
  conservative dual-guide policy. The one-core task completed in about 5.4
  seconds; these read-evidence counts precede UMI collapse.
- Added optional dedicated-plus-GEX evidence union before
  `min_reads_per_umi` filtering and directional UMI collapse. Source provenance,
  overlap, GEX-only, dedicated-only, and incremental-GEX statistics are kept.
- In C2-only QC, 6,788 collapsed GEX UMI clusters added only 693 clusters to
  the 789,746-cluster dedicated stream. Exactly 5,995
  `(CB,guide,iBAR,UMI)` keys overlapped across sources and all also matched pB.
  Four cells gained a guide-pair assignment and two changed. In the separate
  four-library AnnData integration test, the dedicated-only total was
  reproduced at 3,272,782 UMIs and the combined total was 3,273,475.
- Step 5 can retain GEX-only, dedicated-only, and combined sparse matrices,
  while preserving dedicated-only calls for comparison when combined calls
  drive the final result.

**Existing split-pipe runs**

- Added a sandboxed route for compatible historical runs: preprocess the raw
  FASTQs, remove every positive QNAME from the historical name-sorted/annotated
  BAM, install a harmonized BAM in a new output tree, and resume split-pipe at
  `--mode mol`. The historical output is never overwritten and STAR is not
  rerun.
- The BAM route cannot retroactively apply the new full/fuzzy-TSO survivor
  trimming because those sequences were already aligned. A fresh alignment is
  required when that trimming change is part of the test objective.
## v1.3 — Failed Read Recording & Sequencing Saturation QC (2026-03-31)

**Step 3 — Save Failed Reads:**
- Added `save_failed_reads` option under `grna_matching`. When enabled, reads that fail Step 3 matching are written to `grna_matches/<lib>_grna_failed.tsv.gz` with a `failure_reason` column. Default: `false`.

**Step 4 — UMI Read-Depth Filtering & Saturation QC:**
- Added `min_reads_per_umi` (default: `1`) under `guide_assignment`. Filters out UMIs supported by fewer reads than the threshold before directional collapsing — removes noise from singleton UMIs in deeply-sequenced libraries.
- Added `compute_saturation_curve` (default: `true`). Computes a CellRanger-style sequencing saturation downsampling curve via Poisson approximation.
- **New QC plots**:
  - `reads_per_umi_distribution.png` — histogram + reverse CDF of reads-per-UMI, with threshold annotation.
  - `saturation_curve.png` — UMI discovery & saturation % vs subsampled read depth, per-library + combined.
  - `median_reads_per_umi_per_cell.png` — violin plot of per-cell sequencing depth by sublibrary.
- **New QC stats** in `grna_qc_stats.yaml`: `sequencing_saturation`, `total_umis_raw`, `umis_filtered_low_reads`, `median_reads_per_umi`.

## v1.2 — Short Read Support (2026-03-20)

> [!IMPORTANT]
> This update applies only to **single-guide mode without iBAR** (`single_guide_mode: true`, `ibar_length: 0`). Dual-guide and iBAR-enabled pipelines are unaffected.

**Problem**: In libraries with shorter sequencing reads (e.g., R1 ≈ 50–55bp), R1 may be too short to capture the full `TSO + gRNA + stem` structure. Previously, these reads were silently discarded by the fixed-length `ibar_end > len(r1_seq)` boundary check, even though the gRNA sequence itself may be fully or partially recoverable.

**Fix — Four-scenario graceful degradation in `extract_grna_single_short()`:**

| Scenario | Condition | Behavior |
|---|---|---|
| 1. Full stem | R1 ≥ TSO + gRNA + stem | Normal extraction; highest confidence |
| 2. Partial stem | TSO + gRNA ≤ R1 < TSO + gRNA + stem | Partial stem boundary check with strict mismatch rules; shortest matching gRNA length preferred on ambiguity |
| 3. Truncated gRNA | TSO < R1 < TSO + min(gRNA) | Rescue all bases after TSO; matched against truncated reference |
| 4. Discard | No TSO or R1 ≤ TSO | Read discarded |

**Partial stem mismatch rules:**
- Partial stem ≤ 2bp: Exactly 0 mismatches allowed (overrides `fixed_seq_max_mismatches`)
- Partial stem > 2bp: 1 mismatch allowed (if user config ≥ 1)
- A one-time warning is printed if the applied thresholds differ from the user config

**Truncated gRNA matching:**
- The pipeline automatically samples the first 100,000 reads per library to detect all naturally-occurring gRNA lengths (no user input required)
- Detected lengths are logged alongside the expected lengths from `config.yaml`
- Pre-built `NeighborhoodMatcher` dictionaries are constructed for each detected truncated length during worker initialization, avoiding per-read computational overhead
- Truncated references may collapse uniqueness — reads matching multiple references at the same distance are flagged as `grna_ambiguous`

**New output columns** (single-guide short-read mode only):

| Column | Type | Description |
|---|---|---|
| `stem_truncated` | bool | `True` if stem was partially or fully absent |
| `grna_truncated` | bool | `True` if gRNA itself was truncated (Scenario 3) |
| `observed_grna_length` | int | Actual extracted gRNA length |

**New Step 3 stats:**

| Stat | Description |
|---|---|
| `short_read_scenario_1/2/3` | Read counts per scenario |
| `short_read_discarded` | Reads discarded (Scenario 4) |
| `truncated_matcher_used` | Reads routed to a truncated matcher |
| `grna_ambiguous_truncated` | Ambiguous matches caused by truncation |
| `grna_no_matcher_for_length` | Reads with no pre-built matcher for their length |

## v1.1 — Multi-FASTQ Support (2026-03-19)

**Changes:**
- **Graceful Multi-FASTQ Handling**: Added native support for processing multiple lane FASTQ files corresponding to a single sublibrary. Users can now provide a `gex_prefix` or `grna_prefix` that utilizes standard shell wildcard globbing (e.g., `library_S*_L00*` to match `L001`, `L002` lane files simultaneously). The pipeline locates matching files using the pattern `*{prefix}*_R1_*.fastq.gz`. To verify your pattern works, test it with: `find /path/to/fastq_dir -name "*<prefix>*_R1_*.fastq.gz"`. The pipeline aggregates all matched files seamlessly without overwriting outputs.
- **Step 1a (split-pipe) Update**: Replaced `head -1` discovery. Step 1a now groups the full list of matched GEX `_R1_` and `_R2_` FASTQ files and passes them simultaneously into the `split-pipe` execution command.
- **Step 2 (Barcode Extraction) Update**: Refactored the internal file loop. The script now establishes a single `.tsv.gz` writable stream per sublibrary and continuously appends the barcode extraction data across all matching gRNA FASTQ pairs, eliminating catastrophic overwrites.

## v1.0 — Single-Guide & No-iBAR Modes (2026-03-17)

**Changes:**
- **Single-Guide Mode**: Added robust support for single-guide libraries via `single_guide_mode: true` under `grna_structure` in `config.yaml`. The pipeline safely bypasses dual-specific matching steps (stem2, tracr2, inferred pairing) and employs a streamlined `assign_single_guides()` assignment algorithm.
- **Optional iBAR Support**: The pipeline now seamlessly supports processing libraries without iBARs. Setting `ibar_length: 0` natively skips all iBAR-based extraction, fuzzy matching, disambiguation, and UMI grouping logic.
- **Consolidated Metadata**: The final AnnData builder (`05_build_anndata.py`) intelligently aligns detection semantics between dual and single mode, populating compatible `combo_type`, `n_guides`, and unified single-guide metadata mappings.
- **Revised UGER Submission Wrapper**: Now support custom conda environment names, which can be set under the `environment` section in `config.yaml`.

## v0.4 — iBAR Unresolved Handling (2026-03-16)

**Changes:**
- **Retaining Unresolved iBARs**: For gRNAs where `ibar_seq_corrected` could not be resolved, the pipeline now keeps the raw iBAR sequence in a new mutually exclusive column `ibar_seq_unresolved`.
- **Accurate UMI Deduplication**: UMI deduplication now groups reads utilizing both `ibar_seq_corrected` and `ibar_seq_unresolved`. This ensures that reads with distinct, unresolved raw iBAR sequences are correctly maintained as separate molecules rather than being falsely collapsed together into an empty iBAR bin, thus retaining quantitative accuracy.
- **Output Format Update**: The `grna_umi_counts.csv` post-deduplication output file format is now saved directly as `grna_umi_counts.csv.gz` to improve storage efficiency across large single-cell datasets.

## v0.3 — Robust Matching (2026-03-10)

**Changes:**
- **Ambiguous Stem Handling**: When reads have equally good matches to both stem variants (`score_A == score_B`), they are now explicitly flagged as `AMBIGUOUS`. Previously, they arbitrarily tie-broke to `pos1`.
- **Strict Disambiguation**: For shared gRNAs, if the stem is `AMBIGUOUS` and `iBAR` cannot resolve it, the read is now marked unresolved (preventing silent mis-assignment).
- **Case-Insensitive Reference**: The pipeline now robustly handles user-provided reference CSVs (`grna_ibar_reference.csv`) containing lowercase sequences. All reference and query sequences are internally normalized to uppercase during extraction.

## v0.2 — Shared gRNA Disambiguation (2026-03-04)

> [!IMPORTANT]
> This release fixes a critical bug where gRNA sequences shared across positions (e.g., TLNRD1_TF vs CCM2_TLNRD1) were silently mis-assigned due to `NeighborhoodMatcher.exact` dict using last-write-wins.

**Problem**: `NeighborhoodMatcher.exact` stored `seq → single_index`, silently overwriting earlier entries for duplicate sequences. Exact matches for shared gRNAs returned an arbitrary position based on reference row order. This also caused false decoupling detection and inflated `cross_swap` rates in Q3.

**Fix — Three-layer disambiguation:**

| Layer | Signal | Method |
|---|---|---|
| 1. Exact combined lookup | `(grna_seq, ibar_seq)` | Already unique — resolves ~60-70% of reads |
| 2. iBAR-based (fuzzy path) | Within-guide iBAR match | For each candidate `grna_name`, try iBAR match against its iBAR set. 0 iBAR overlaps across positions → exactly one candidate matches |
| 3. Stem+tracr variant (fallback) | Combined stem+tracr Hamming | `extract_grna_ibar()` now scores all 4 stem+tracr combos jointly; filter by `position == variant` |

**Changes:**

- **`NeighborhoodMatcher`**: `exact` dict stores lists of indices; `match()` returns `list[str]` for position-ambiguous matches
- **`extract_grna_ibar()`**: Combined stem+tracr anchor scoring (`score = stem_mm + tracr_mm`); reports `anchor_combo` (A/B/cross) for QC stats
- **`_process_rows()`**: Uses `_resolve_shared_grna()` — tries iBAR disambiguation first, falls back to stem variant
- **`00_format_reference.py`**: Detects shared gRNA sequences across positions, checks iBAR uniqueness
- **`config.yaml`**: `fixed_seq_max_mismatches` documented as combined stem+tracr threshold (safe limit: ≤ `⌊(combined_hamming - 1) / 2⌋ = 2`)

**New Step 3 stats:**

| Stat | Description |
|---|---|
| `anchor_combo_A` / `_B` / `_cross` | Stem+tracr pairing distribution |
| `shared_grna_hit` | Reads matching a shared gRNA sequence |
| `shared_grna_ibar_resolved` | Resolved via iBAR disambiguation |
| `shared_grna_variant_resolved` | Resolved via stem variant fallback |
| `shared_grna_unresolved` | Could not be disambiguated (expected ~0) |
