# Migrate a v2.1 run to v3.0

v3.0 removes Parse split-pipe from every step of the pipeline. Decoding,
trimming, alignment, counting, cell calling and combining are done by the
pipeline's own code, and guide counting gets three corrections. This page is
for someone who has a v2.1 config and v2.1 outputs. It lists what to change in
the config, what changes in the output files and in `combined_adata.h5ad`, and
the switches that reproduce the old behaviour where one exists.

Removed in v3 (recoverable from commit 1e65ba9): `scripts/splitpipe_wrapper.py`, `scripts/splitpipe_gex_wrapper.py`, `scripts/fix_splitpipe_combine.py`, `scripts/01_run_gex_splitpipe.sh`, `patches/parsebio_splitpipe_1.6.4_gex_decontamination.patch` and `tests/test_splitpipe_gex_wrapper.py`.

Keep the old config, outputs and logs read-only, record the code commit you
run, and start v3 runs in a **new** `paths.output_dir`.

## Checklist

1. Import the Parse stock barcode sets once per checkout
   ([below](#stock-barcode-sets)).
2. Declare the loaded cells of every sublibrary ([below](#cell-calling-without-the-kit-cell-number)).
3. If some Round-1 wells were loaded with cells that are not part of this run,
   declare them as excluded wells ([below](#excluded-round-1-wells)).
4. Install STAR and samtools in the pipeline environment if they are not there
   (see `requirements_extra.txt`); Parse itself is no longer needed to run.
5. Set a new `paths.output_dir`.
6. Run the layout check on one library of each arm
   (`submit/submit_barcode_detect.sh --library <L> --arm gex|grna`), then the
   pipeline. Run `--arm gex` before Step 1a and `--arm grna` after that
   library's GEX Step 1a: the guide arm's cross-arm checks (A8, A8b) read the
   Step 1a `process/` directory and are `skipped` without it (an unfinished
   one holds the guide arm; [auto-detection](AUTO_DETECTION.md#how-the-checks-run)).
7. If you used the QC example configs, update them ([below](#qc-scripts-and-their-configs)).

## Config changes

### What keeps working

Your v2.1 config loads, with the changes listed on this page (declare the
loaded cells, set a new output directory) and three about the `libraries`
entries:

- **FASTQ prefixes are literal.** v2.1 searched `*<prefix>*`; v3 matches
  `gex_prefix` / `grna_prefix` as a whole token of the file name. A leading or
  trailing `*` (as in `"*_GEX_1_"`) is ignored with one notice line; any other
  wildcard, whitespace or `/` stops Steps 1a and 2 and the layout check with an
  ERROR line naming the key. The value as written enters the run's identities,
  so do not edit it for an existing output directory
  ([configuration](CONFIGURATION.md)).
- **A GEX-only sublibrary must not name a `grna_prefix`.** v3 resolves both
  arms of every library at config load, and a named guide arm without FASTQs
  stops the run (also for the GEX arm alone): it is the early catch of a wrong
  prefix. Drop `grna_prefix` for a sublibrary without a guide library; v2.1
  Step 1 ignored it.
- An ambiguous prefix (one that also matches a longer name, `S1` vs `S10`) is
  an error listing the extra files; make it unique or list the files under
  `gex_fastqs` / `grna_fastqs`.

The kit-style keys are translated once per run with a note on the log:

| v2.1 key | Read in v3.0 as |
| --- | --- |
| `splitpipe.kit`, `splitpipe.chemistry`, `splitpipe.sample_wells`, `libraries[].sample_name` | a `barcode_layout` block with the kit's stock sets and one sample per library |
| `barcode_extraction.bc_max_edit_dist` | `barcode_decoding.grna.max_distance` |
| `barcode_extraction.min_r1_length` | `barcode_decoding.grna.min_cdna_length` |
| `barcode_extraction.min_r2_length` | `barcode_decoding.grna.min_barcode_read_length` |
| `gex_alignment.kallisto.cell_umi_threshold` | `cell_calling.cell_umi_threshold` |

Setting a v2.1 key together with its replacement is an error; keep one.
Kits whose samples are defined by two barcode rounds (`WT_mega_384`,
`WT_penta_384`) are not translated: write a `barcode_layout` block.

No longer read: `splitpipe.threads`, `splitpipe.memory_gb`,
`splitpipe.bypass_kit_score` (Step 1a resources come from `uger.step1a`), and
`paths.splitpipe_dir` except by the stock importer.

To move to the native form instead, write a `barcode_layout` block and delete
`splitpipe.kit`, `splitpipe.chemistry`, `splitpipe.sample_wells` and every
`libraries[].sample_name`; a config holding both forms is refused. The shipped
templates carry the native form of the pilot as commented `>>> native-layout`
regions. The [README](../README.md#configure-a-run) describes both forms.

New blocks are validated strictly: an unknown key in `barcode_layout`,
`barcode_decoding`, `auto_detect`, `cell_calling`, `gex_output`,
`paths.barcode_set_dirs` or a `libraries[]` entry is an error rather than
being ignored.

An `auto_detect` error level above its warning level is refused. A config
written for a v3.0 development version that sets `auto_detect.min_contig_fraction`
near the old 0.99 now fails with "min_contig_fraction (...) is above
warn_contig_fraction (0.9)": drop the key (the error level is now 0.50 and
`warn_contig_fraction`, 0.90, is the new warning level) or raise
`auto_detect.warn_contig_fraction` with it.

### Stock barcode sets

The Parse barcode tables used to be read from the Parse installation. They are
now set files under `references/barcode_sets/`. The custom CSM sets are in the
repository; the Parse stock sets are imported once per checkout:

```bash
python scripts/import_stock_barcode_sets.py --parse-dir <paths.splitpipe_dir>
```

Run it in a compute allocation. It reads only data files, checks each table
against the hashes of Parse 1.6.4 and writes
`references/barcode_sets/stock/` (not committed). Without it, a kit-style
config stops with a message naming this command.

### Cell calling without the kit cell number

Parse bounded its cell call with a per-sublibrary number taken from the kit:
30,000 for a WT sublibrary and 150,000 for a WT_mega sublibrary (both measured
from v2.1 runs, which they reproduce). That number is gone. The cell call is the same
knee rule, bounded by what you declare, one source per run:

| Source | Key | Bound for a sample |
| --- | --- | --- |
| Loaded cells (recommended) | `libraries[].loaded_cells`, or `cell_calling.loaded_cells_per_sublibrary` (one number or `{sublibrary_name: number}`) | loaded cells × the sample's share of the sublibrary's sample wells |
| Expected cells | `cell_calling.expected_cells_per_sublibrary` | 3 × expected, scaled by the sample's wells |
| Explicit bound | `cell_calling.max_cells_per_sublibrary` | the number, scaled by the sample's wells; `30000` reproduces a v2.1 WT call, `150000` a v2.1 WT_mega call |
| Fixed threshold | `cell_calling.cell_umi_threshold` | no knee and no bound: a fixed transcript threshold (declare loaded cells as well: see below) |

A fixed threshold alone gives the arm-pairing checks A8b and B4 no cell bound:
B4 is then `insufficient` (`no_cell_bound`) in every library and Step 5 stops
unless `auto_detect.allow_small_input: true`, which also lets every other
`insufficient` result pass. With a fixed threshold, declare
`libraries[].loaded_cells` too; it sets the bound of the pairing checks.

"Loaded cells" means the cells physically put into the sublibrary's sample
wells at the bench, before any QC. Loaded cells may be given together with
expected cells or the explicit bound; they are then logged and checked but do
not set the bound. With no source Step 1a stops before doing any work.

Because the bound changes, cell counts can differ slightly from v2.1 even on
identical reads. To reproduce a v2.1 call, keep the v2.1 sample wells (no
excluded wells) and set `cell_calling.max_cells_per_sublibrary` to the kit's
number (`30000` for WT, `150000` for WT_mega), in a separate output directory.
To read the number from an old output: `max_cells` in
`gex_<lib>/<sample>/report/tscp_cutoff_calc.csv` is the bound Parse used for
that sample, the kit's number times the sample's share of the kit's Round-1
wells (48 for WT, 96 for WT_mega). For example, a WT sample in 24 of the 48
wells shows 15000; a WT_mega sample in all 96 wells shows 150000.

On shallow data the knee rule can choose between slope maxima of almost the
same height that give very different cell numbers. `cell_calling_qc.json`
records them under `knee_ambiguity` and warns when one differs from the chosen
number by more than 25 %; the call itself is the v2.1 rule
([auto-detection, B3](AUTO_DETECTION.md#b3--cell-calling-step-1a)).

New per-sample records describe loading: barcode space, combinations per loaded
cell, expected share of cells sharing a barcode, expected doublets, called
cells and called over loaded. They are in
`gex_<lib>/process/cell_calling_qc.json`, `gex_combined/agg_sample_summary.csv`
and `uns['cell_loading']`. The checks on them are described in
[auto-detection](AUTO_DETECTION.md#b3--cell-calling-step-1a).

### Excluded Round-1 wells

`libraries[].excluded_round1_wells: {wells: "A1", reason: "..."}` declares
Round-1 wells that were loaded but belong to no sample of this run (for
example another cell type sequenced under other sublibrary indices). It works
in both config forms; in the kit-style form the wells are removed from that
library's sample. Reads in those wells are counted apart
(`reads_excluded_wells`) and enter no sample, no cell call and no loaded-cells
share. In v3.0 an **occupied** Round-1 well that is in no sample and not
declared excluded stops the run (checks A5 and B2), where v2.1 silently
dropped its reads.

### Settings that need a new output directory

Step 1a binds its counts to a settings identity. Changing any of the following
makes the existing GEX products belong to other settings; the run then stops
and asks for a separate `paths.output_dir`:

- `gex_alignment` (resource keys such as `count_threads` excluded; the kallisto
  gene cap `max_genes_per_molecule` only while it is in force, so a cap-off
  kallisto fractional config still matches an uncapped output),
- `gex_decontamination`,
- the barcode layout (`barcode_layout` or the kit-style keys, samples, sets),
  `libraries[].excluded_round1_wells`,
- `barcode_decoding.gex`,
- `cell_calling`, `libraries[].loaded_cells`,
- the reference (`paths.genome_dir`).

`barcode_decoding.<arm>.mode` defaults to `parity` (the decoding of v2.1).
`mode: quality` is opt-in and **experimental**; its evaluation key is the
duplicate-concordance key with TSO-led and homopolymer-led reads left out (see
the [README](../README.md)).

`gex_output.gene_names` is bound to Step 1b only: after changing it, rerun
Step 1b and Step 5. `auto_detect` and `barcode_decoding.grna` do not enter the
GEX identity.

An output directory made by v2.1 (it holds `process/run_proc_def.json`) is not
resumable by the v3 Step 1a: point `paths.output_dir` elsewhere. One output
directory cannot mix v2.1 and v3 GEX libraries; Steps 1b and 5 refuse it.

### Options and routes that are gone

- The Parse wrapper options of Step 1a (`--write-star-policy`,
  `--validate-star-policies`, `--write-star-parameters`, `--parfile`, `--kit`,
  `--wrapper_*`, and the other split-pipe flags) stop the run with exit
  status 2 and a pointer to this page. Kit, chemistry, samples and FASTQs come
  from the config.
- `gex_decontamination.existing_alignment.enabled: true` (decontaminating an
  existing Parse alignment in a sandbox) is refused: it needs a Parse-made
  alignment and the v2.1 checkout. Use the fresh route
  (`gex_decontamination.enabled: true` on a new run).

## Output changes

### GEX files

| v2.1 | v3.0 |
| --- | --- |
| `process/run_proc_def.json` (Parse) | `process/run_definition.json`; the barcode whitelist is `process/barcode_data.csv` |
| Parse `report/` folder, `tscp_counts.csv` | `process/aw_uf_bc_counts.csv` (all-barcode counts) and `process/cell_calling_qc.json` (bound, threshold, comparison rules, checks) |
| `process/tscp_assignment.csv` | `process/tscp_assignment.csv.gz`, with an `assignment_weight` column |
| annotated BAM `barcode_headAligned_anno.bam` | not produced; the name-sorted `process/barcode_headAligned_sorted.bam` is kept |
| `gex_umi_policy.json`, `gex_star_parameters/` | not written; `process/star.complete.json` (or `kallisto.complete.json`) holds the settings and file hashes |
| — | new: `process/barcode_calibration.tsv.gz`, `barcode_decode_stats.json`, `layout_detection.json/.txt`, `preprocess.complete.json`, `star_alignment.json` |
| `agg_sample_summary.csv` | one row per sample with a `sample` column; select rows by sample, not by position |
| `barcode_headSJ.out.tab`, empty `barcode_head_STARtmp/` | `process/barcode_headSJ.out.tab.gz` (gzip, mtime 0); the empty STAR temporary directory is removed |

`pre_align_stats.csv` keeps its keys and gains `reads_bc_no_match`,
`reads_bc_ambiguous`, `reads_bc_below_threshold`,
`reads_round1_unassigned_well`, `reads_excluded_wells` and
`reads_align_gene_contigs`. `cell_metadata.csv` gains `sublibrary`, `sample`
and `bc1_set`.

**Kallisto fractional counts.** v3.0 caps how far one molecule is spread:
`gex_alignment.kallisto.max_genes_per_molecule` (default 1000) writes a molecule
with more candidate genes to no gene. Gene counts in called cells fall by about
0.3 % in total (long genes 2-5 %, about 100 sliver-only genes become zero);
`tscp_count` and the cell call do not change, and the new column `tscp_capped`
makes `matrix_count = tscp_count - tscp_capped` (up to float roundoff). Set the key
to `0` to reproduce the uncapped v2.1 counting rule (configs with
`grna_matching.compat: v2_1` are off by default unless the key is written; an
explicit value wins); see [CONFIGURATION.md](CONFIGURATION.md#kallisto-fractional-gene-cap).

**Code identity.** `run_definition.json`, `preprocess.complete.json`,
`star_alignment.json`, `cell_calling_qc.json`, `star.complete.json` (or
`kallisto.complete.json`), the Step 1b completion record, the Step 2
statistics and every gRNA step record (`*.record.json`, outside the hashed
`body`) carry `code_sha256`: one SHA-256 over the sorted (relative path, file
SHA-256) pairs of the in-repository modules (`scripts/`) the step loaded. It
is recorded only: it is never compared, is not part of any settings identity
and never blocks a run, so a changed source file does not invalidate a
completed step. Its meaning: file contents at record time, modules loaded at
that moment. It is computed when the record is written, so a module the step
imports later is not covered and a file edited while the job runs is hashed
as edited; two records of one job can carry different values. The same
records carry `peak_rss_bytes`, `{"process": bytes, "children": bytes}`: the
peak resident memory of the step's process and of its largest waited-for
child process (STAR, sort, a worker) up to the moment the record is written.
`children` is the single largest waited-for child, not a sum, and a forked
worker starts at the size of the parent at the fork, so a value equal to
`process` can mean only that a forked child never grew beyond the parent.
It is recorded only, outside every hashed body and identity, like
`code_sha256`.
**Thresholds in force**: `auto_detect_overrides` (every
`auto_detect` key that differs from its default) is recorded in
`layout_detection.json`, the `detection` block of `run_definition.json`,
`preprocess.complete.json`, `star_alignment.json`, `cell_calling_qc.json`, the
sealed `star.complete.json` or `kallisto.complete.json`, the Step 2 statistics
and, for the Step 5 config, `combined_adata.record.json`.

**Gene names lose the genome suffix.** With the default
`gex_output.gene_names: symbol` the gene axis holds bare symbols (`GAPDH`, not
`GAPDH_hg38`); duplicates get `-1`, `-2`. `var` keeps `gene_id`, `gene_name`
and `genome`. Step 5 also renames older products (`X_hg38` → `X`). Code that
looks genes up as `f"{gene}_hg38"` (for example the QC notebooks) either
drops the suffix (look up `gene`), or the run sets
`gex_output.gene_names: symbol_genome`, which keeps `<gene>_<genome>`.

### gRNA files

Step 2 decodes barcodes with the same decoder as Step 1a, so its barcode table
agrees with the GEX whitelist by construction. Step 3 now writes its chunks in
a fixed order and a record `grna_matches/<lib>_grna_matches.record.json`; Step 4
writes `grna_assignment/grna_dedicated.record.json` (`grna_gex.record.json`,
`grna_combined.record.json` for the other sources). Gzip outputs of Steps 3 and
4 are byte-identical for identical content.

New in `grna_assignment/` (dedicated source; the other sources follow their
own naming, for example `gex_grna_cell_guides.tsv.gz`):

| File | Content |
| --- | --- |
| `grna_cell_guides.tsv.gz` | one row per barcode and detected guide: the primary guide record (single-guide iBAR runs add three iBAR count columns, below) |
| `grna_cell_constructs.tsv.gz` | one row per barcode and construct: construct status and `grna_construct_class` (annotation) |
| `grna_umi_matrix_r2.mtx` | barcode × guide counts from UMIs seen in at least 2 reads |
| `grna_umi_counts.csv.gz` | gains `umi_count_r2`; keeps every group; rows sorted |

**iBAR counts in single-guide iBAR runs.** In single-guide mode with
`grna_structure.ibar_length` above 0 (not in dual-guide mode, not with
`ibar_length: 0`, not under `grna_matching.compat: v2_1`) the guide table has
three more integer columns: `umi_count_ibar_own`, `umi_count_ibar_other` and
`umi_count_ibar_unmatched`. They split the guide's `umi_count` (the same UMIs,
so the three sum to it) by the iBAR of the UMI's reads after Step 3's
correction: an iBAR the reference gives this guide (own, also when the
reference gives the same iBAR to other guides too), an iBAR the reference gives
only to other guides (other), or no reference iBAR or none extracted
(unmatched). A UMI whose reads disagree takes the class of most reads, ties in
the order own, other, unmatched. The guide's identity stays the spacer's. In a
library with spacer-iBAR recombination (about half of the reads in the
single-guide validation run) these counts show it per cell and never change a
call: no call, threshold, class or label reads them. The ledger, the
assignment table and the matrices do not carry them.

`grna_cell_assignment.csv` is still produced, with the v2.1 columns of each
mode and these changes: in single-guide mode it gains `umi_count_r2` after
`umi_count`, `umi_count` is the detection count (the 2-read count under
`min_reads_per_umi: 2`, as in v2.1), and `umi_count_raw` and `read_count`
count all reads.

**Renamed Step 4 QC statistics** (`grna_qc_stats.yaml`), because they count
barcodes rather than cells:

| v2.1 | v3.0 |
| --- | --- |
| `lib_<X>_unique_cells` | `lib_<X>_barcodes_with_reads` |
| `total_unique_cells_with_reads` | `barcodes_with_reads` |
| `cells_with_assignment` | `barcodes_with_assignment` |
| `n_singlet_cells`, `n_multiplet_cells` | `n_singlet_barcodes`, `n_multiplet_barcodes` |
| `n_multiplet_with_inferred_cells`, `n_multiplet_all_detected_cells` | `n_multiplet_with_inferred_barcodes`, `n_multiplet_all_detected_barcodes` |
| `unique_cell_guide_pairs` | `ledger_groups` (plus new `barcode_guide_entries`) |
| `median_umi_per_cell_guide`, `mean_umi_per_cell_guide` | `median_umi_per_group`, `mean_umi_per_group` |
| `median_reads_per_umi`, `mean_reads_per_umi` | `median_group_reads_per_umi`, `mean_group_reads_per_umi` |
| `mean_pairs_per_cell` | `mean_pairs_per_assigned_barcode` and `mean_pairs_per_barcode_with_reads` (the two denominators, named apart) |
| `median_pairs_per_cell`, `max_pairs_per_cell` | `median_pairs_per_assigned_barcode`, `max_pairs_per_barcode` |
| `mean_guides_per_cell`, `median_guides_per_cell`, `max_guides_per_cell` | `mean_guides_per_assigned_barcode`, `median_guides_per_assigned_barcode`, `max_guides_per_barcode` |

In the GEX-derived and combined summaries: `cells_with_evidence` →
`barcodes_with_evidence`, `cells_with_assignment` → `barcodes_with_assignment`,
`exact_umis_after_source_only_read_filter` → `exact_umis_of_source`,
`collapsed_umis_after_source_only_read_filter` → `collapsed_umis_of_source`.
Removed, because nothing is filtered any more: `total_umis_after_filter`,
`umis_filtered_low_reads`, `reads_filtered_low_reads`. Added: `total_umis_r2`,
`barcodes_with_detected_guide`, `barcodes_class_<class>`,
`construct_status_<status>`, `min_reads_per_umi`, `grna_matching_compat`,
`saturation_curve`, `saturation_curve_method`, and in single-guide iBAR runs
`ibar_umis` (per library and over all: the UMIs of the detected guides, the
own, other and unmatched counts and their shares; also in the GEX-derived and
combined summaries). Statistics over cells are added by Step 5. In single-guide mode the class counts that only have a dual-guide
meaning (`barcodes_class_cross_pair`, `_multiple`, `_unresolved`, `_single`)
are null, not 0; `barcodes_class_guides_only` counts the barcodes.

**Under `guide_assignment.min_reads_per_umi: 2`** some kept names now count
every UMI, because v3 no longer removes one-read UMIs (see
[the three fixes](#guide-counting-the-three-fixes)): `total_umis_after_collapse`
and `sequencing_saturation` in `grna_qc_stats.yaml`, and in the final object
`obsm['gRNA_counts']`, `obs['grna_observed_umis']`,
`obs['grna_observed_n_guides']`, `uns['gRNA_names']` and the rows of
`uns['grna_features']` (a guide seen only in one-read UMIs now appears).
The v2.1 values are kept exactly as `obsm['gRNA_counts_r2']` and
`obs['grna_observed_umis_r2']`. Detection and the calls use the 2-read count
as before, so the calls do not change. With `min_reads_per_umi: 1` none of
these change basis.

### Final object

`combined_adata.h5ad` still holds GEX-called cells only; guide data never adds
or removes a cell. Step 5 now also writes:

- `combined_adata.record.json` beside the object (written last; hashes of the
  inputs it read and the files it wrote);
- `barcode_evidence/<sublibrary>.tsv.gz`: every barcode with transcripts or
  guide UMIs, with a class (`cell`, `copy_other_sublibrary`,
  `neighbour_one_round`, `guide_detected_not_called`, `near_threshold`,
  `background`). These labels are QC only.

New fields:

| Field | Content |
| --- | --- |
| `obsm['gRNA_counts_r2']` | cells × guides from UMIs seen in at least 2 reads |
| `obs['grna_n_guides_detected']`, `obs['grna_n_constructs']`, `obs['grna_construct_class']`, `obs['grna_observed_umis_r2']` | per-cell guide summaries |
| `uns['grna_calls']` | detection rule, threshold, `min_reads_per_umi`, collapse rule, `compat`, the path and content hash of the guide table |
| `obs['grna_ibar_own_umis']`, `obs['grna_ibar_other_umis']`, `obs['grna_ibar_unmatched_umis']`, `uns['grna_calls']['ibar_umis']` | single-guide iBAR runs only: per cell, the sums of the guide table's three iBAR counts over the cell's detected guides (0 without a detected guide); per library, their totals and shares over the cells (also in `combined_adata.record.json`). Information only: in a library with spacer-iBAR recombination they show it per cell and never change a call |
| `uns['grna_cell_constructs']` | the construct table for the cells |
| `uns['cell_calling']` | per sublibrary and sample: rule, bound and its source, threshold, cells, bound-doubling change, comparison rules, flags |
| `uns['cell_loading']` | the loading record |
| `uns['barcode_detection']` | per library: verdict of the layout checks, `enabled`, `on_mismatch`, the findings let through (`overrides`), `auto_detect_overrides` (JSON text: every `auto_detect` key that differed from its default in any Step 1a record of the library; `{}` for legacy inputs and older runs), `auto_detect_overrides_by_stage` (each Step 1a record's own mapping) and `step5_auto_detect_overrides` (the keys off their defaults in the Step 5 config); for a v2.1 (legacy) directory also `legacy_cells_in_excluded_wells` (cells kept in Round-1 wells the config excludes) |
| `uns['grna_arm_overlap']` | check B4 per sublibrary. The status follows the [pairing test](AUTO_DETECTION.md#the-pairing-test-a8b-and-b4): `decision`, the two guide sets as `d_*` and `r_*` columns (`n_a`, `n_b`, `overlap`, `chance_overlap`, `lift`, `lift_low`, `lift_high`, `lift_floor`, `evidence_log10`, `status`, `insufficient_reason`), `cell_bound` and its source, `pairing_alpha`, the warnings, and the comparison with the other libraries (`run_*`). The fields of the old share rule (`share`, `chance`, `chance_corrected_share`, `expected_overlap_by_chance`, `e_gex`, `e_grna`, `e_judged`, `judged_on`, `n_ranked`, `min_barcodes`, `ranking` and the others) and the retired levels (`min_overlap_fraction`, `min_arm_overlap`) are still recorded with `old_fields_judged` false; they decide nothing. `allow_small_input` is recorded |
| `uns['barcode_evidence']` | class counts, chance expectations, the sublibraries compared, table paths and hashes |

Changed: `uns['library_info']` is now a table (one row per library, string
columns) instead of a nested mapping; in `uns['ccperturbseq_pipeline']` the
barcode-layout summary (set ids, whitelist identities) replaces `kit` and
`chemistry`, and the Step 5 overrides used are listed under `step5_overrides`.
The legacy `obs` guide columns (`combo_type`, `detection_status`, `pair_id`,
`target_combo`, `pos1_*`, `pos2_*`, `has_grna`, ...), `obsm['gRNA_counts']`,
`obsm['gRNA_assignment']` and `uns['grna_schema']` are kept. In single-guide
mode the legacy columns `grna_names`, `target_genes`, `target_combos`,
`pair_ids`, `positions`, `gi_pairs`, `gi_versions`, `target_versions` and
`ibar_seqs` stay categorical as in v2.1. `uns['grna_calls']['r2_count_key']` names
`gRNA_counts_r2`, or is empty when the object has no such layer (a
`--legacy-step4` object whose Step 4 wrote no 2-read matrix). The duplicate
`layers['counts']` is no longer stored in the final object (the per-sample
products keep it).

**Index names and var columns** are those of the v2.1 object:
`var.index.name` is `gene` and `obs.index.name` is unset. `var` holds
`gene_id`, `gene_name` and `genome`; the native GEX products' `feature_id` and
`feature_type` are dropped at Step 5, so a native run and a run on legacy GEX
inputs give the same var columns.

**Category order.** Categorical `obs` columns store their categories in
lexicographic order. The integer codes may therefore differ from those of a
v2.1 object for the same values (for example `bc1_well`, `pair_id`,
`pos1_grna`); compare categorical columns by their decoded values
(`adata.obs[column].astype(str)`), never by codes.

Tables in `uns` are **not subset** when you subset the object; filter them by
`cell_id` (or sublibrary and sample) yourself.

Cells of a sublibrary without a guide arm have `has_grna` false; analysis code
that treats guide-free cells as controls should exclude them.

## Guide counting: the three fixes

On by default:

1. **The UMI count no longer depends on read order.** UMIs are ranked by read
   count, ties broken by UMI sequence, so the count is a function of the reads
   alone. (v2.1 could differ between two runs on the same data.) No switch: the
   old result was not reproducible.
2. **An exact iBAR match is kept.** v2.1 corrected an observed iBAR to one of
   the guide's own iBARs even when it matched another designed iBAR exactly.
   v3.0 keeps the exact match and marks the read as decoupled (`ibar_decoupled`
   true), so it forms a group with no construct.
3. **Guide names that carry two spacers keep both.** v2.1 kept only the first.

`grna_matching.compat: v2_1` restores rules 2 and 3 (both are Step 3 matcher
rules) for comparison. It cannot be combined with a guide design
(`guide_design.enabled` or `grna_structure.ibar_lengths_by_position`), which
already behaves the v3 way. Step 4 checks that every Step 3 record carries the
same value as the config; a relaxed-structure policy frozen under one value is
refused under the other (rerun the preflight).

`guide_assignment.min_reads_per_umi` (1 or 2) now selects **which count
detection uses** (`umi_count` or `umi_count_r2`); the ledger and matrices
keep every UMI. In v2.1 the value 2 removed one-read UMIs from every output.

Every guide detected in a barcode is recorded, with any number of constructs
per cell; construct labels are annotation. In single-guide mode
`multiplet_strategy: top` / `discard` and `min_dominance_fraction` no longer
remove anything from the guide record; they still shape
`grna_cell_assignment.csv` and `obsm['gRNA_assignment']`.

A run without `edlib` installed now stops at the start of Step 3 instead of
using a slower search.

## Flags for older or incomplete inputs

All are recorded where they are used. Pass these three to
`submit/submit_pipeline.sh` (which hands each to the steps that read it) or
to the scripts directly.

| Flag | Step | Effect |
| --- | --- | --- |
| `--legacy-step3` | 4 (and the Step 1c aggregate) | accept Step 3 match files without a record (made by v2.1); they are taken as matched under `compat: v2_1` |
| `--allow-missing-library` | 3, 4 (and the Step 1c aggregate) | skip and record a library whose input is missing; without it a missing file for a library with a guide arm is an error |
| `--legacy-step4` | 5 | accept Step 4 products without a record (made by v2.1) |

Step 5 stops on each of the following unless you pass the named override,
which is then recorded in the object and in its record. These overrides are
**not** accepted by `submit/submit_pipeline.sh` or
`submit/submit_step5_anndata.sh`; run Step 5 directly in a compute job, for
example `python scripts/05_build_anndata.py --config <config> --allow-missing-sample`
in a `qsub` script with the resources of `submit/submit_step5_anndata.sh`:

| Stop | Override |
| --- | --- |
| a configured sample has no GEX product | `--allow-missing-sample` |
| `cell_metadata.csv` is missing | `--allow-missing-cell-metadata` |
| well columns are missing from the cell metadata | `--allow-missing-well-metadata` |
| cell keys that do not parse | `--allow-unparsed-keys` |
| duplicate cell keys | `--allow-duplicate-keys` |
| a configured sublibrary with no cells | `--allow-library-without-cells` |
| a Step 4 product older than its inputs or made under other settings | `--allow-stale-step4` |

Step 5 has no override for: a Step 4 record that does not match its files,
a sublibrary order that differs from Step 4's record, gRNA barcode stamps that
differ from the GEX run, a library whose layout check verdict is `error`,
check B4 at error, and gene tables that differ between samples.
Check B4 is `insufficient` when the pairing test cannot decide: too few shared
barcodes, an empty set, no cell bound, or a cell bound that is not below the
effective barcode space. `insufficient` stops Step 5 unless
`auto_detect.allow_small_input: true`, where it is a warning that the pairing
could not be verified, naming the counts. The old B4 and A8b keys
(`min_arm_concordance`, `warn_arm_concordance`, `min_overlap_fraction`,
`min_arm_overlap`, `min_arm_overlap_barcodes`) are still accepted, give one
notice and decide nothing; `auto_detect.pairing_alpha` (0.001) sets the error
rate of the test.

**Rebuilding the final object of a v2.1 output directory.** Step 5 of v3.0 can
read a v2.1 directory (GEX made by Parse, Step 4 without a record), with the
config that made it: keep its guide blocks (`grna_structure`, `grna_matching`,
`guide_design`, `guide_assignment`) and its `libraries` entries exactly as
v2.1 had them, prefixes included. A relaxed-structure Step 4 completion record
fingerprints these blocks, so a changed value (an edited prefix, an added
`compat` key, a `loaded_cells` added to a `libraries` entry) makes the product
stale and Step 5 stops. Put new v3 settings outside these blocks (for example
`cell_calling.loaded_cells_per_sublibrary` instead of `libraries[].loaded_cells`):

```bash
python scripts/05_build_anndata.py --config <config> --legacy-step4 --destination <new.h5ad>
```

The barcode evidence tables are not built for a v2.1 directory (the log says
so). Step 2 can likewise run against a v2.1 GEX directory; its cross-arm check
then compares the barcode maps directly.

Step 5 on a v2.1 directory keeps the old cell call and does **not** apply
`libraries[].excluded_round1_wells`: cells in a Round-1 well that the config
now excludes stay in the object. Step 5 prints a warning with the number of
such cells per library and records it in `uns['barcode_detection']` (column
`legacy_cells_in_excluded_wells`) and in the Step 5 record
(`extra.legacy_cells_in_excluded_wells`). To drop those wells, rerun the GEX
steps natively.

## QC scripts and their configs

- **Matcher rules.** Q1 (`qc_q1_guideseq.py`), `benchmark_grna_recovery.py`,
  `qc_grna_5prime_benchmark.py`, `refresh_pilot_guides.py` and the
  `validate_*` scripts that reuse Step 3 follow the v3 matcher rules unless the
  config sets `grna_matching.compat: v2_1`. Their numbers on old data can
  therefore differ from v2.1 reports.
- **GEX carry-over QC** (`qc_gex_grna_contamination.py`): under
  `gex_grna_contamination_qc.molecule_estimation`, `barcode_data_template`,
  `amplicon_sequence`, `barcode_sample_start`, `barcode_sample_end` and
  `perfect_barcode_cell_fraction` no longer apply (a one-time warning is
  printed): the QC decodes with the run's barcode layout and decoder settings
  from the library's Step 1a `process/` directory, set with
  `process_dir_template` (default `{output_dir}/gex_{library}/process`).
  `barcode_max_mismatches` may only narrow the distance Step 1a decoded with;
  a larger value is an error. The guide-assignment impact audit
  (`guide_assignment_impact.enabled`) requires
  `guide_assignment.min_reads_per_umi: 1`. The BAM cross-check
  (`bam_audit`) needs an annotated BAM, which v3 no longer writes.
- The example configs in `examples/qc/` carry the current keys.

## Pilot audit products

Regenerated pilot audit outputs differ in labels: the barcode crossover
`decoder_summary.csv` gains a `barcode_source` column, and its manifest names
the Step 2 profile's source `config_barcode_layout` (the config's barcode
layout, equal to the Step 1a whitelist); the audit report labels that profile
"Step 2 (config layout)" and no longer describes a Parse auxiliary Round-1
superset. `downsampling/grna_<lib>_ledger_parity.json` is new; on a ledger made
before v3, collapsed guide UMI totals may differ from the ledger because of the
new tie rule — rerun Step 4 for exact parity.
