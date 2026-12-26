# v2.1 configuration reference

Start with `config_dual.yaml` or `config_single.yaml`, copy it under a run-specific
name, and edit the copy. The public files are complete examples with lab-specific
paths; they are not ready-to-run configs for another project. Use
[the quick start](QUICKSTART.md) for the shortest setup route.

**rgupta lab users on UGER:** copy [`config_rgupta.yaml`](../config_rgupta.yaml)
instead. It preconfigures the shared production environment, Parse distribution,
kallisto executable and both precomputed GRCh38 references. Replace every
`EDIT_ME` input/output path or FASTQ prefix, then confirm your analysis name,
libraries, kit, chemistry, wells and guide construct. Keep the shared dependency
paths. STAR is the default; changing `gex_alignment.backend` to `kallisto` is
enough to select the shared kallisto stack. Complete standalone examples cover
[single-target with iBAR](../config_rgupta_single.yaml) and
[single-target without iBAR](../config_rgupta_single_no_ibar.yaml).
`config_rgupta.yaml` has the same settings as the single-target/iBAR example.
See the [preset selection table](QUICKSTART.md#3-make-your-run-configuration)
for their output semantics and read-layout requirements.

## Paths, environment and libraries

| Section/key | Used by | What to set |
| --- | --- | --- |
| `environment.conda_prefix` | Workers | Conda base containing `condabin/conda`; shared standalone prefix is a documented exception. |
| `environment.conda_env` | Workers | Production `splitpipe` environment name or absolute prefix. |
| `paths.project_dir` | Workers | Absolute pipeline checkout path; determines the scripts actually executed. |
| `paths.fastq_dir` | Steps 1a/2 and raw-read QC | Your paired FASTQ directory. |
| `paths.splitpipe_dir` | Steps 1a/1b, barcode decoding and QC | Pristine Parse 1.6.4 distribution. |
| `paths.genome_dir` | Step 1 and controlled QC | split-pipe-generated reference directory: canonical gene metadata for both backends, plus the alignment index used by STAR. |
| `paths.grna_reference` | Guide matching, GEX filtering, assignment | Formatted guide/iBAR CSV. |
| `paths.output_dir` | All processing stages | New writable output root for this parameter set. |
| `paths.log_dir` | Launcher/workers | Writable scheduler log directory. |
| `libraries[].sublibrary_name` | All stages | Unique stable identifier for a paired GEX/dedicated-guide sublibrary. |
| `libraries[].gex_prefix` | Step 1a | Literal FASTQ name prefix of the GEX library, matched as a whole token (not a glob). |
| `libraries[].grna_prefix` | Step 2 | The same for the dedicated-guide library; leave it out for a GEX-only sublibrary. |
| `libraries[].sample_name` | Steps 1/5 | Biological sample label; equal labels pool sublibraries in Step 1b. |

Use absolute production paths, particularly in copied configs passed to compute
nodes. Shell variables in YAML are not expanded. Kallisto's `reference_dir` and
slash-containing `executable` are resolved relative to the YAML when relative;
this behavior is not a promise that every legacy path key is config-relative.

`paths.genome_dir` supplies Parse's canonical gene IDs, names, feature order and
genome/species labels for the integrated GEX outputs and QC. Kallisto uses this
metadata to check target-to-gene assignments and produce consistently annotated
matrices; its pseudoalignment index comes from `gex_alignment.kallisto.reference_dir`.
Generate the Parse reference **directly with split-pipe**, outside this pipeline,
or reuse the shared lab directory. The current config uses one directory for
Parse metadata and the STAR index; see the [current layout and future separation](INSTALLATION.md#future-separation-of-parse-metadata-and-star-index).

Step 1a, Step 2 and the layout check resolve FASTQs with one rule. GEX: R1
files whose names end in `fastq.gz` anywhere under `paths.fastq_dir`
(sub-directories included); gRNA: R1 files whose names end in `.fastq.gz`
directly in `paths.fastq_dir`; R2 is the same name with `_R2_`. The prefix is
a literal string that must occur as a whole token, so `S1` never picks up
`S10` (an ambiguous prefix is an error that lists the extra files). A leading
or trailing `*` (written by v2.1 configs, whose search was `*<prefix>*`) is
ignored with one notice line; any other wildcard, whitespace or `/` is an
error naming the key. The value as written is what the run's identities
record, so keep it unchanged for an existing output directory. To list the
files yourself, use `libraries[].gex_fastqs` / `grna_fastqs`
(`[{r1: ..., r2: ...}]`). A sublibrary that names a `grna_prefix` must have
its guide FASTQs, even when only the GEX arm runs (an early catch of a wrong
prefix): for a GEX-only sublibrary leave `grna_prefix` out. Keep `libraries`
order unchanged after counting: Step 1b's sample-local suffixes (`__s1`, etc.)
and Step 5's sublibrary mapping depend on that order.

## Step 0: guide reference and identity model

Steps 1–5 read the formatted CSV at `paths.grna_reference`. Only Step 0 reads
`design.design_file`. `design.rev_comp_ibar: true` converts CSM design-strand
iBARs to read orientation during formatting; changing it does not modify an
already generated reference.

The minimum matching columns are `grna_name`, `grna_seq`, `ibar_seq` and
`target_gene`. A no-iBAR reference retains an empty `ibar_seq` column. Dual-guide
inference also needs correct position/pair annotations such as `position`,
`stem_variant`, `pair_id`, `target_combo` and `target_version`; generate these
with Step 0 from the actual CSM design rather than inventing pair IDs from
individual guide names. The formatter's required design fields are documented
in [the detailed workflow](DETAILED_WORKFLOW.md#step-0-format-reference) and the
public YAML comments.

| Identity model | `grna_structure.single_guide_mode` | `grna_structure.ibar_length` | `guide_assignment.dual_guide_counting_mode` |
| --- | --- | --- | --- |
| Standard dual CSM with iBAR | `false` | Actual iBAR length (example: `7`) | `true` |
| Single guide with iBAR | `true` | Actual iBAR length (example: `7`) | `false` |
| Single guide, no iBAR | `true` | `0` | `false` |
| Guide-only analysis of reads too short for iBAR | Choose the guide-only parsing configuration in the sequencing guide | `0` | `false` |

The single/no-iBAR preset uses `umi_dedup_ibar: false`, zero iBAR edit distances
and no resolved-iBAR/decoupling gates. The single/iBAR preset matches
`config_single.yaml`: iBAR matching is enabled, with guide-level UMI grouping
(`umi_dedup_ibar: false`).

For Step 0, the shared single-target presets accept `sgRNA_ID`, `spacer` and
`target`, plus `iBAR` when used (`target_version` is optional).
Omit or leave the iBAR column empty for no-iBAR designs. A supplied formatted
reference always retains the `ibar_seq` column, including when its values are
empty.

The standard examples use 20/21-nt guides. Confirm `grna_lengths`, TSO,
stem/tracr anchors and iBAR length against the construct. Do not turn off iBARs
merely to suppress orientation warnings in a dual-guide analysis.
[Read-length scenarios](ILLUMINA_100_CYCLE_SEQUENCING.md) and
[bounded reference preflight](SCALABILITY_AND_PREFLIGHT.md) explain those choices.

## Optional v2.1 guide recovery

The standard templates contain `grna_structure.relaxed_structure: false` and
annotated `relaxed_*` limits. Change it to `auto` for one pilot-selected setting
shared by all sublibraries, or `true` to apply specified limits. To also include
captured GEX guide evidence, enable the existing
`gex_decontamination.step1c.enabled` and
`gex_decontamination.combine_with_grna_arm.enabled` switches.

Edit these entries in the same run config; no overlay is needed. The
[annotated configuration and evidence guide](GRNA_RECOVERY_V2_1_EVIDENCE.md)
explains each parameter, pros/cons, measured gains and safe restarts. A v2.1 code
upgrade is required before using the option. General guide edit distances, UMI
correction and cell-assignment thresholds remain unchanged.

## Step 1a: GEX backend, assignment and UMI correction

```yaml
gex_alignment:
  backend: star
  gene_assignment: unique
  umi_correction: parse
```

Omitting the entire section preserves STAR and Parse-default correction.

| Key | Default | Effect |
| --- | --- | --- |
| `gex_alignment.backend` | `star` | `star` or `kallisto`; only the transcriptomic alignment/counting path changes. |
| `gex_alignment.gene_assignment` | `unique` | `unique` or `fractional`, on either aligner. |
| `gex_alignment.output_level` | `gene` | STAR: gene only; kallisto: gene, both, transcript. |
| `gex_alignment.transcript_assignment` | `fractional` | Kallisto target assignment: unique or fractional. |
| `gex_alignment.count_threads` | `0` | Shared counter uses allocated cores; positive integer caps workers. |
| `gex_alignment.star.max_multimaps` | `3` | Maximum STAR loci per read; all reported hits are retained for fractional counting. |
| `gex_alignment.umi_correction` | `parse` | Applies to **both** GEX backends; independent of Step 4 gRNA correction. |
| `splitpipe.kit`, `chemistry` | Values in copied template | Must match the Parse experiment, not the aligner choice. |
| `splitpipe.sample_wells` | Example: `A1-B12` | Sample well range used for each configured sublibrary/sample. |
| `splitpipe.bypass_kit_score` | Template: `true` | Adds `--kit_score_skip` when enabled. |
| `splitpipe.threads` | Legacy example: `16` | Compatibility field; current workers use allocated `NSLOTS`. |
| `splitpipe.memory_gb` | Legacy example: `64` | Does not set the launcher's UGER reservation; use the resource controls below. |

| GEX UMI flavor | Molecule semantics |
| --- | --- |
| `parse` | Original Parse 1.6.4 strict-abundance Hamming-one, non-transitive correction. Equal-abundance neighbors do not merge. |
| `directional` | Hamming-one graph edges satisfy `n_high >= 2*n_low - 1` using original read support; transitive traversal follows bustools-compatible root ownership. Singleton ties can merge. |
| `none` | No correction between distinct UMI strings; exact duplicates within a counting group still form one molecule. |

Corrected barcode-index/RT identities remain separate while counting and are
aggregated to physical wells afterward. Parse's cell-calling algorithm is
retained; its selected cells can differ when a backend or assignment policy
changes the counts. A new output root is required when comparing policies.

### Kallisto-specific keys

```yaml
gex_alignment:
  backend: kallisto
  gene_assignment: unique
  umi_correction: parse
  output_level: gene
  count_threads: 0
  transcript_assignment: fractional
  kallisto:
    executable: kallisto
    reference_dir: references/kallisto_GRCh38
    strand: forward
    cell_umi_threshold: null
    max_genes_per_molecule: 1000
```

| Key under `gex_alignment.kallisto` | Default | Meaning |
| --- | --- | --- |
| `executable` | `kallisto` | Executable on production PATH or an explicit path into a separate tools environment. |
| `reference_dir` | Required | Reference directory with the repository builder's validated manifest and index. |
| `strand` | `forward` | `forward`, `reverse` or `unstranded`, according to the assay. |
| `cell_umi_threshold` | `null` | Initialized Parse automatic cell calling; a positive number explicitly fixes the cutoff. Now `cell_calling.cell_umi_threshold` ([MIGRATING_TO_V3.md](MIGRATING_TO_V3.md)). A fixed threshold declares no cell bound: declare `libraries[].loaded_cells` with it, or check B4 is `insufficient` in every library and Step 5 stops unless `auto_detect.allow_small_input`. |
| `max_genes_per_molecule` | `1000` (`0` under `grna_matching.compat: v2_1`) | Gene cap of the fractional route: a molecule with more candidate genes is written to no gene. `0` turns the cap off; any other value must be a whole number of at least 1. See [the gene cap](#kallisto-fractional-gene-cap) below. |

For rgupta users, the [shared GRCh38 setup](INSTALLATION.md#shared-grch38-kallisto-reference)
provides exact production-environment, executable and reference paths. The
[personal installation options](INSTALLATION.md#optional-kallisto-tools-and-reference)
also cover mixing a shared reference with your own tools, or shared tools with
your own reference.

Legacy nested policy keys remain accepted; conflicting common/nested values
are rejected. See [counting choices](GEX_COUNTING.md) for STAR fractional BAM
requirements and the Parse/Tony settings comparison.

Fractional gene assignment is optional and is **not** an EM or TPM estimate.
It changes the definition of the gene count, so compare it as a separate policy.
Transcript output is UMI-derived target support; a mature-plus-nascent reference
also contains nascent targets. It is not a bulk kallisto abundance table or a
separate RNA-velocity result. Some gene-resolved molecules have unresolved
transcript intersections and cannot appear in the target matrix. Cell calls
use whole gene-molecule totals, with float roundoff excluded from cutoffs.

The backend writes raw sparse counts and preserves fractional values through
Step 1b/5. `output_level: both` is the convenient choice when colleagues need
gene-based QC plus transcript exploration. Kallisto does not create the genomic
BAM required by coordinate-specific STAR QC. See [the backend guide](KALLISTO_BACKEND.md)
for collision resolution, family membership, QC and completion contracts.

### Kallisto fractional gene cap

`gex_alignment.kallisto.max_genes_per_molecule` (default `1000`) applies only to
kallisto with `gene_assignment: fractional`; STAR routes and kallisto `unique`
are never capped. A molecule whose candidate-gene set has **more than** this many
genes is written to no gene: it gets no matrix entry and no row in
`process/tscp_assignment.csv.gz`. A molecule with exactly that many genes is kept,
so the smallest share written is 1/1000. Such molecules match the nascent
(intronic) targets of thousands of genes at once; on one OPS-B lane they are
**0.37 % of the molecules** but made 78 % of the assignment rows, and the cap
removes about three quarters of the matrix entries.

What changes with the default cap, measured on one OPS-B lane
([UGER_RESOURCES.md](UGER_RESOURCES.md) has the resource figures):

- `tscp_count` and the cell call **do not change**: a capped molecule still counts
  in its barcode's `tscp_count` and read support (`mread_count`). The new column
  `tscp_capped` (next to `tscp_count` in `aw_uf_bc_counts.csv` and every
  `cell_metadata.csv` / `obs`) holds the capped molecules per barcode, so the
  matrix row sum (`matrix_count`) equals `tscp_count - tscp_capped` up to float
  roundoff (for example 889.9999999999999 for 890).
- Gene counts in called cells fall by **about 0.3 % in total**; long genes
  (for example CNTNAP2, DMD, CTNNA3) lose **2-5 %**, and **about 100 genes** whose
  counts in called cells were only these tiny shares become zero.
- `process/kallisto_qc.json` records `max_genes_per_molecule`, `capped_molecules`,
  `capped_molecules_in_tscp`, `capped_molecule_share` and `assignment_rows`; the
  Step 1a and Step 1b h5ad products record the cap and their capped-molecule count in
  `uns["gex_quantification"]`. The final Step 5 AnnData carries the per-cell
  `tscp_capped` in `obs` (its sum is the capped-molecule count) and the cap value in
  `uns["ccperturbseq_pipeline"]["gex_max_genes_per_molecule"]` (0 when no cap is in
  force: STAR routes and kallisto `unique`).

Turn the cap off with `max_genes_per_molecule: 0`. Off reproduces the uncapped
route byte for byte, but it needs the **larger resource request** of the uncapped
route (about 190 G summed virtual memory and 300 GB of node scratch per lane;
see [UGER_RESOURCES.md](UGER_RESOURCES.md)). Configs with
`grna_matching.compat: v2_1` (parity/compat form) are off unless the key is set;
an explicit value always wins, which is why the templates leave the key commented.
Any other value must be a whole number of at least 1; negative numbers,
fractions, strings and `null` stop at config validation. The value is part of the
settings identity, so a run with a different cap needs a new `paths.output_dir`.
A library in which every counted molecule is capped has no gene-resolved molecule:
Step 1a stops with a message that names the cap and the number of capped molecules.

## Step 1a/1c: GEX gRNA decontamination

The complete block in the public templates is the starting point. These options
apply before **either** transcriptomic backend:

| Key | Template/default behavior |
| --- | --- |
| `gex_decontamination.enabled` | Public templates: `true`; enables reference-supported guide removal during Parse preprocessing. |
| `integration` | `splitpipe_pre_router` production route. |
| `tso_max_edit_dist`, `max_tso_start` | Template: `3`, `2`; full TSO detection near the beginning of GEX R1. |
| `tso_matching.backend` | Required production matcher: `edlib`. |
| `filter_matching` | Packed full-guide Hamming matching, maximum one mismatch, no guide indels. |
| `io.write_rejected_raw_pairs` | Template: `true`; retain synchronized raw evidence. |
| `step1c.enabled` | `false`; optional guide identity recovery from compact corrected-barcode evidence. |
| `step1c.strict_matching` | Conservative acceptance after ordinary matching; actual guide/iBAR reach is required. |
| `combine_with_grna_arm.enabled` | `false`; optional dedicated/GEX guide-source union in Step 4. |
| `combine_before_umi_collapse` | `true`; union reads before depth filtering/collapse, so exact overlap is counted once. |
| `existing_alignment.enabled` | `false`; historical compatible STAR BAM reuse only, incompatible with kallisto. |

TSO alone never justifies removal. Removal and optional identity recovery are
separate decisions; leave Step 1c/source merging off for short dual-guide GEX
reads that cannot reveal the iBAR. Full policies and manifest fields are in the
[decontamination guide](GEX_DECONTAMINATION_V1_4.md).

## Steps 2–4: dedicated-guide processing

| Section/key | Scope and example default |
| --- | --- |
| `barcode_extraction.bc_max_edit_dist` | Step 2 Parse barcode correction; example: `1`. |
| `barcode_extraction.min_r1_length`, `min_r2_length` | Step 2 extraction limits, not replacements for chemistry-specific GEX/R2 requirements. |
| `barcode_extraction.max_reads` | `0` means all reads; positive values are diagnostic subsampling. |
| `barcode_extraction.n_processes` | Legacy field; current per-library Step 2 FASTQ loop remains serial. |
| `grna_matching.max_lev_dist`, `max_lev_dist_ibar` | Step 3 fuzzy guide/iBAR distances; examples: `3`, `2`. |
| `grna_matching.save_failed_reads` | `false`; optional reason-annotated failed-read TSV. |
| `grna_matching.preflight` | Enabled by default with a bounded 10,000-read check. |
| `guide_assignment.min_reads_per_umi` | `1`; gRNA read-depth filter before directional collapse. |
| `guide_assignment.max_umi_edits` | `1`; gRNA Hamming-one correction, or `0` for exact-only. |
| `guide_assignment.umi_dedup_ibar` | Include corrected/unresolved iBAR identity in appropriate groups; disabled in no-iBAR mode. |
| `guide_assignment.min_umi_threshold` | Example: `5`; pair-sum threshold for complete dual pairs, single-side threshold for half pairs. |
| `multiplet_strategy`, `min_dominance_fraction` | Call handling; examples: `all`, `0.0`. |
| `compute_saturation_curve` | `true`; guide sequencing-depth QC. |

`gex_alignment.umi_correction` does not alter any row in this table. GEX-derived
**guide** evidence from Step 1c also uses the Step 4 policy. The GEX directional
implementation and the existing gRNA traversal share an abundance condition,
but are not interchangeable algorithms. GEX read-support cutoffs come from
initialized Parse molecule parameters, not `guide_assignment.min_reads_per_umi`.

## Pairing checks A8b and B4 (`auto_detect`)

Checks A8b (Step 2) and B4 (Step 5) test that the GEX arm and the guide arm of
each library come from the same cells; see the
[pairing test](AUTO_DETECTION.md#the-pairing-test-a8b-and-b4). Both use the
library's cell bound, the number cell calling uses (`libraries[].loaded_cells`
or `cell_calling.loaded_cells_per_sublibrary`, or
`cell_calling.expected_cells_per_sublibrary` /
`cell_calling.max_cells_per_sublibrary`); without one they cannot decide.

| Key | Scope and default |
| --- | --- |
| `auto_detect.pairing_alpha` | `0.001`; error rate of the pairing test, shared by its two guide sets (evidence level ln(2 / alpha)); comparisons with the other libraries of the run are judged at alpha / (2 × number of comparisons). A probability above 0 and at most 0.05; other values are refused. |
| `auto_detect.min_arm_concordance`, `warn_arm_concordance` | Retired (old A8b share levels, 0.3 and 0.5). Still accepted and recorded; one notice per key when set; they decide nothing and their order is not checked. A value is still range-checked (a fraction between 0 and 1); an out-of-range value is a config error. |
| `auto_detect.min_overlap_fraction`, `min_arm_overlap`, `min_arm_overlap_barcodes` | Retired (old B4 share levels and ranked-barcode floor, 0.3, 0.5 and 100). Still accepted and recorded; one notice per key when set; they decide nothing. A value is still range-checked (fractions between 0 and 1, the floor an integer of at least 0); an out-of-range value is a config error. |
| `auto_detect.allow_small_input` | `false`; with `true` an `insufficient` B4 result is a warning instead of a stop. An `insufficient` A8b result is always a warning. |
| `auto_detect.on_mismatch` | `error`; `warn` lets an A8b error through and records the override, as for every A check. B4 is not affected. |

## Guide-layout checks A10-A15 (`auto_detect`)

Step 2 runs Step 3's own extraction and matching on a sample of guide reads with
the configured `grna_structure` and with the alternatives the reads suggest
([guide-layout checks](AUTO_DETECTION.md#a10-a15--guide-layout-step-2-only)).
The loss of the configured layout is the smaller of its relative losses in
usable and in exact reads against the best measured layout.

| Key | Scope and default |
| --- | --- |
| `auto_detect.guide_layout_stop_loss` | `0.5`; a loss at least this stops the run (with 100 reads recovered on each measure). 0.5 means a measured layout at least doubles both measures; a smaller value is stricter (for example 0.25); `1` means the measured loss never stops a run. A number from 0.01 to 1; other values are refused. A loss from 1 % is always a warning. |
| `auto_detect.on_mismatch` | `warn` turns every guide-layout stop into a warning and records it, as for every A check. |
| `auto_detect.allow_small_input` | `true` lets an `insufficient` result through (fewer than 100 sampled reads carry the TSO). |

Step 1a also runs the part that needs no reads (A10 against `paths.grna_reference`,
nested spacer pairs, tolerance keys below Step 3's default); an A10 error stops it
unless `on_mismatch: warn`. A fixed `cell_calling.cell_umi_threshold` with no
declared cell bound gives one warning at the start of Step 1a: the pairing check
B4 at Step 5 then stops unless `libraries[].loaded_cells` is declared.

## Resources and output

All UGER resource options are optional and use one interface across Steps
1a/1b/1c/2/3/4/5, reference builds and maintained QC drivers. Old configs keep
the previous requests. A focused override is sufficient:

```yaml
uger:
  queue: broad
  defaults:
    max_concurrent: 2
  step1a: {slots: 16, memory_per_slot_gb: 8, runtime_hours: 48}
  step1b: {slots: 4, memory_per_slot_gb: 24, runtime_hours: 8}
  step5: {slots: 1, memory_per_slot_gb: 64, runtime_hours: 8}
```

Memory is **per slot**. The Step 1a example reserves 128 GB per array task;
Step 1b reserves 96 GB. See [UGER resources](UGER_RESOURCES.md) for every
profile/default, scheduler-wide fields, precedence, QC compatibility and tuning
examples. The master's dry run shows resolved resources; direct `qsub` worker
submissions use their fallback directives. `NSLOTS` controls parallel workers;
`gex_alignment.count_threads` caps counting within that allocation.

`output` contains plotting/intermediate preferences, but not every historical
key is a global switch: Step 5 currently writes `combined_adata.h5ad` directly.
Setting `output.output_format: loom` does not convert that deliverable. Preserve
intermediates and manifests needed for provenance/restarts. See
[outputs and success checks](RUNNING.md#outputs-and-success-checks).
