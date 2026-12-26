# CSM ccPerturbSeq Pipeline — v3.0

Process Parse Biosciences GEX and CROPseq-multi guide FASTQs into an
analysis-ready `combined_adata.h5ad`. The workflow supports single-guide and
dual-guide/iBAR designs, multiple lanes and sublibraries, optional removal of
gRNA carry-over from GEX, and optional recovery of those guide identities.

**Start with the [quick start](docs/QUICKSTART.md).** It covers a new installation,
the optional shared rgupta setup, and running on Broad UGER or another Linux
compute environment. Access to the rgupta folder is not required.

## What changes in v3.0

From v3.0 the pipeline **no longer runs Parse split-pipe** at any step. Barcode
decoding, read trimming, alignment, counting and cell calling are done by the
pipeline's own code, and the gRNA arm decodes its barcodes with the same
decoder as the GEX arm. Existing configurations keep working after two
additions (the stock barcode import and the loaded cells, below); existing
output directories are read but not resumed. Read the
[migration guide](docs/MIGRATING_TO_V3.md) before you rerun anything.

| Before (Parse split-pipe) | From v3.0 |
| --- | --- |
| `split-pipe --mode pre`: barcode correction, trimming | Native preprocess (`scripts/gex_preprocess.py`), same correction rule and statistics |
| Kit tables inside the Parse install | Barcode set files under `references/barcode_sets/` (custom sets shipped, Parse stock sets imported once) |
| `split-pipe --mode all` STAR alignment and gene counting | STAR and samtools called directly (`scripts/gex_star.py`), counting in `scripts/run_star_fractional.py` (unique or fractional genes); kallisto kept, with lower memory use, and its fractional mode now leaves molecules with more than 1,000 candidate genes out of the gene matrix by default ([setting](docs/CONFIGURATION.md#kallisto-fractional-gene-cap)) |
| Parse cell calling with a kit cell number (for example 30,000 per WT sublibrary) | The same knee rule, bounded by the **loaded cells** you declare per sublibrary |
| `split-pipe --mode comb` | `scripts/combine_kallisto_gex.py` for every route |
| `split-pipe --mode mkref` | `scripts/build_gex_reference.py`; existing Parse-made reference directories still work |
| No check that the config matches the reads | Layout auto-detection before decoding, guide-layout checks on a sample of guide reads (Step 3's own matching with the configured and the measured layouts), and checks after each step ([what is checked](docs/AUTO_DETECTION.md)) |

Guide counting also changes by default: the guide UMI count no longer depends
on read order, an iBAR that matches another designed iBAR exactly is no longer
corrected away, and guide names that carry two spacers keep both. Every guide
detected in a cell is recorded, with construct labels as annotation. For
single-guide libraries with an iBAR the spacer decides the guide, and each cell
also gets the UMI counts whose iBAR is the guide's own, another guide's, or
unmatched. The
[migration guide](docs/MIGRATING_TO_V3.md#guide-counting-the-three-fixes) lists the
switch that restores the v2.1 rules for comparison.

## Features retained from v2.1 and v2.0

- **Guide recovery (v2.1, opt-in).** Set `grna_structure.relaxed_structure: auto`
  in your normal run config to recover uniquely identified short spacers and
  uncertain TSO boundaries. The [configuration and evidence guide](docs/GRNA_RECOVERY_V2_1_EVIDENCE.md)
  gives the settings, guide-only restart instructions and measured gains.
- **Asymmetric guide/iBAR designs are opt-in.** Per-position iBAR lengths,
  including no-iBAR designs, preserve ambiguity and expose QC capabilities. See
  [design configuration](docs/ASYMMETRIC_GUIDE_DESIGNS.md) and the
  [synthetic validation report](docs/ASYMMETRIC_GUIDE_UGER_VALIDATION.md).
- **STAR stays the default.** The optional kallisto backend changes transcriptomic
  alignment and counting in Step 1a.
- **GEX UMI correction is configurable for both backends:**
  `gex_alignment.umi_correction: parse` (default; the name keeps the v2 value,
  the rule is now implemented natively), `directional`, or `none`. The
  directional condition is `n_high >= 2*n_low - 1`. This setting does not
  change gRNA UMI correction in Step 4.
- **Both aligners support unique/fractional gene assignment** through
  `gex_alignment.gene_assignment`.
- **Parallel molecule counting** keeps each corrected barcode intact and merges
  results in barcode order. `gex_alignment.count_threads: 0` uses the allocated cores;
  `1` selects serial counting.

See [counting choices](docs/GEX_COUNTING.md), the [release notes](RELEASE_NOTES.md)
and the [backend guide](docs/KALLISTO_BACKEND.md). Use a separate output
directory whenever you change a setting that enters the GEX counts (listed in
the [migration guide](docs/MIGRATING_TO_V3.md#settings-that-need-a-new-output-directory)).

## Quick start

```bash
git clone https://github.com/jhjiang2020/CSM_ccperturbseq.git
cd CSM_ccperturbseq
cp config_dual.yaml my_project.v3.yaml    # or config_single.yaml
```

Use the checkout containing the v3.0 implementation; record its commit. A Git
release tag is not assumed by these instructions. For your own installation,
follow [installation and references](docs/INSTALLATION.md) and install the
Python packages and command-line tools listed in
[`requirements_extra.txt`](requirements_extra.txt) (STAR and samtools are now
direct requirements). Edit the copied YAML's environment, paths, libraries,
barcode layout, loaded cells and guide reference.

**rgupta lab users on UGER:** start with
[`config_rgupta.yaml`](config_rgupta.yaml):
`cp config_rgupta.yaml my_project.v3.yaml`. It already configures the shared
production environment, kallisto executable and **both precomputed GRCh38
references** together:

```yaml
environment:
  conda_prefix: "/medpop/rgupta/Jiahao/conda/envs/splitpipe-share"
  conda_env: "/medpop/rgupta/Jiahao/conda/envs/splitpipe-share"
paths:
  # Read only by the one-time stock barcode import (step 1 below).
  splitpipe_dir: "/medpop/rgupta/Jiahao/TIMI/CSM_ccperturbseq/ParseBiosciences-Pipeline.1.6.4"
  # Gene tables for both backends; STAR also uses its index.
  genome_dir: "/medpop/rgupta/Jiahao/reference_genome/parse_refdata-gex-GRCh38-2024-A"
gex_alignment:
  backend: star                 # change to kallisto to use the shared stack below
  gene_assignment: unique        # or fractional
  umi_correction: parse          # or directional / none
  output_level: gene
  count_threads: 0
  kallisto:
    executable: "/medpop/rgupta/Jiahao/conda/envs/csm_kallisto-share/bin/kallisto"
    reference_dir: "/medpop/rgupta/Jiahao/reference_genome/kallisto_refdata-gex-GRCh38-2024-A_nac_20261023"
    strand: forward
```

No personal Conda/kallisto installation, module loading or reference build is
needed with this preset. Replace every `EDIT_ME` value with your own absolute
cluster path, FASTQ prefix or loaded-cell number, and confirm the libraries,
wells and guide construct. Keep the shared dependency paths; use your own
writable checkout, output and logs. Complete shared examples cover
[single-target with iBAR](config_rgupta_single.yaml) and
[single-target without iBAR](config_rgupta_single_no_ibar.yaml).
`config_rgupta.yaml` uses the single-target/iBAR settings.
See the [preset table](docs/QUICKSTART.md#3-make-your-run-configuration)
for read-layout requirements and the [shared setup](docs/INSTALLATION.md#optional-shared-rgupta-setup)
for validation, permissions and [personal installation options](docs/INSTALLATION.md#optional-kallisto-tools-and-reference).

## Set up a checkout (once)

Run these in a compute allocation (`qrsh`), not on a login host.

**1. Import the Parse stock barcode sets.** The repository ships only the
custom CSM barcode sets (`references/barcode_sets/custom/`). Configs that use
Parse plates — every kit-style config, and any `barcode_layout` that names a
`parse-*` set — need the stock sets copied once into
`references/barcode_sets/stock/` (a folder that is not committed):

```bash
python scripts/import_stock_barcode_sets.py --parse-dir <paths.splitpipe_dir>
```

`--parse-dir` is a Parse installation or its barcodes folder; only its data
files are read. Each table is checked against the row counts and hashes of
Parse 1.6.4 in `references/barcode_sets/stock_expected.json`, and the result is
written to `references/barcode_sets/stock/import_report.json`. A different Parse
version is refused unless you pass `--accept-different-version` and set
`barcode_layout.accept_unpinned_stock: true`. `--out-dir` writes elsewhere; then
list that folder under `paths.barcode_set_dirs`. If a set is missing, the
pipeline stops and prints this command.

**2. Choose a GEX reference** (`paths.genome_dir`). An existing reference
directory made by Parse's `mkref` works as it is. To build a new one from a
FASTA and a GTF, submit the builder (16 slots × 8 GiB, 12 h):

```bash
qsub -o /medpop/rgupta/Jiahao/logs/<your log folder>/ \
     -v CSM_CONFIG=/medpop/rgupta/Jiahao/<your checkout>/my_project.v3.yaml \
     submit/submit_build_gex_reference.sh \
     --genome-name hg38 --fasta <genome.fa> --gtf <genes.gtf.gz> \
     --output-dir <new reference directory>
```

Repeat `--genome-name/--gtf/--fasta` once per genome for a mixed-species
reference. `--tables-only` writes the gene tables without the STAR index;
`--compare-to <existing reference>` diffs the new tables against an existing
directory (exit 1 on a difference). The directory appears only when the build
is complete: wait for `<output-dir>/gex_reference_manifest.json`. The config is
read only for `environment.*` and `paths.project_dir`.

## Configure a run

A config describes the barcode plates and samples in one of two forms. Keep
one form per config; a config with both is refused.

**Kit-style form** (the v2 keys, still accepted, with a one-time note that they
are translated):

```yaml
splitpipe:
  kit: "WT"            # WT, WT_mini, WT_mega (and WT_penta with v3)
  chemistry: "v3"      # v1, v2, v3
  sample_wells: "A1-B12"
libraries:
  - sublibrary_name: "C1"
    gex_prefix: "CSMC1"
    grna_prefix: "CSMS12_C1"
    sample_name: "Control"
    loaded_cells: 16250
    excluded_round1_wells: {wells: "A1", reason: "other cell type; sequenced under different sublibrary indices"}
```

The kit and chemistry select stock barcode sets; each library has one sample
named `sample_name` holding `sample_wells`. `excluded_round1_wells` is accepted
in this form too: those wells are removed from that library's sample.
`splitpipe.threads`, `memory_gb` and `bypass_kit_score` are no longer read.

**Native form** (`barcode_layout`), needed for custom plates, several samples
per sublibrary, or plates from more than one set in a round:

```yaml
barcode_layout:
  schema: 1
  read_structure: v3                       # preset v3 or v2 (= v1), or explicit spans
  round1: {sets: [parse-n141_R1_v3_8]}
  round2: {sets: [parse-v1]}
  round3: {sets: [parse-R3_v3]}
  samples:                                 # sample -> Round-1 wells, for every library
    Control: "A2:A12,B1:B12"
libraries:
  - sublibrary_name: "C1"
    gex_prefix: "CSMC1"
    grna_prefix: "CSMS12_C1"
    loaded_cells: 16250
    samples: {Control: "A2:A12,B1:B12"}    # optional: replaces barcode_layout.samples for this library
    excluded_round1_wells: {wells: "A1", reason: "other cell type"}
```

- Wells: `A1` (one well), `A1:H6` (rectangle, top-left:bottom-right), `A1-B12`
  (whole rows only), `all`, with `p2.` in front for plate 2 of a multi-plate
  set; comma-separated. When a round has several sets, a sample is a mapping
  `{set_id: wells}`.
- `round2.wells` / `round3.wells` (per set) state which wells you expect to be
  used; they are not a filter unless `barcode_layout.restrict_to_declared_wells: true`.
- Other keys: `min_hamming` (default 2), `accept_unpinned_stock` (default false).
- Set ids are file names without `.tsv` in the folders of `paths.barcode_set_dirs`
  (default `references/barcode_sets/custom`, then `references/barcode_sets/stock`).
- The commented `>>> native-layout` regions of the shipped templates show the
  native form of the pilot; to switch, uncomment them and delete
  `splitpipe.kit`, `splitpipe.chemistry`, `splitpipe.sample_wells` and every
  `libraries[].sample_name`.

**Loaded cells** (required unless you set another bound). Cell calling is
bounded by the cells physically loaded into each sublibrary's sample wells:
`libraries[].loaded_cells`, or `cell_calling.loaded_cells_per_sublibrary` (one
number for all, or `{sublibrary_name: number}`; the per-library key wins). The
bound for a sample is the loaded cells times its share of the sublibrary's
sample wells. Alternatives, one per run:
`cell_calling.expected_cells_per_sublibrary` (bound = 3 × expected) or
`cell_calling.max_cells_per_sublibrary` (an explicit bound; 30000 reproduces
the Parse-era call of a WT sublibrary), or a fixed transcript threshold
`cell_calling.cell_umi_threshold`. With none of these Step 1a stops before any
work (`auto_detect.on_missing_cell_bound: warn` lets it run unbounded). A fixed
threshold declares no cell bound, and the arm-pairing checks A8b and B4 need
one: with the threshold alone B4 is `insufficient` (`no_cell_bound`) in every
library and Step 5 stops unless `auto_detect.allow_small_input: true` (Step 1a
warns about this at its start). Declare
`libraries[].loaded_cells` as well; it then sets the bound of the pairing checks.

**Excluded Round-1 wells.** `libraries[].excluded_round1_wells: {wells, reason}`
names wells that were loaded but belong to no sample of this run (for example
another cell type sequenced under other indices). Their reads are counted
apart and enter no sample; an occupied well that is in no sample and not
excluded stops the run.

Other new blocks, all optional: `cell_calling` (`input_min_tscp` 1,
`scale_by_sample_wells` true), `barcode_decoding.gex` / `.grna` (decoder mode
`parity`, maximum distance 2 for GEX and 1 for gRNA; `mode: quality` is an
opt-in, **experimental** quality-aware decoder, see below), `auto_detect` (every
threshold of the [checks](docs/AUTO_DETECTION.md); `enabled: true`,
`on_mismatch: error`), `gex_output.gene_names` (`symbol`, the default, gives
bare gene names; `symbol_genome` keeps `<gene>_<genome>`), and
`paths.scratch_dir` (default `$TMPDIR`, the STAR counter's spool). Unknown keys
in these blocks and in `libraries[]` are errors. The shipped templates list
every `auto_detect` key with its default as a comment.

**Quality decoder (experimental).** `barcode_decoding.<arm>.mode: quality`
uses base qualities to decide which barcode reads to accept and how to
correct them (the default `parity` decoder reproduces v2.1). It is opt-in and
experimental: its model defaults rest on one data set and are
not tuned. Its wrong-assignment rate is judged on the duplicate-concordance
key with TSO-led and homopolymer-led reads left out (pilot GEX: 0.023 with
`parity`, 0.021 with `quality`); the plain duplicate-concordance key is
confounded on GEX and is not used. On the pilot it changed GEX reads by
-0.50 % net and left the guide calls unchanged. `parity` stays the default.

Check a new config against the reads before the full run (4 slots × 4 GiB,
2 h; the report appears as
`<paths.output_dir>/layout_detection/<library>_<arm>_layout_detection.json`):

```bash
qsub -o <log dir> -v CSM_CONFIG=/medpop/rgupta/Jiahao/<your checkout>/my_project.v3.yaml \
     submit/submit_barcode_detect.sh --library C1 --arm gex
```

Add `--suggest` to print a `barcode_layout` block inferred from the reads; the
`samples` are left for you to fill in from the run sheet.

## Run

On Broad UGER, initialize the scheduler and submit from the project checkout:

```bash
source /broad/software/scripts/useuse
reuse -q UGER
CONFIG="$(realpath my_project.v3.yaml)"
bash submit/submit_pipeline.sh --config "${CONFIG}" --dry-run
bash submit/submit_pipeline.sh --config "${CONFIG}"
qstat -u "$USER"
```

`--step 1,2` (or any comma list of `1`–`5`, default `all`) submits a subset;
Step 1 covers 1a, 1b and the optional 1c. Three flags reach older inputs and
are recorded wherever they are used: `--legacy-step3`, `--allow-missing-library`
and `--legacy-step4` ([migration guide](docs/MIGRATING_TO_V3.md#flags-for-older-or-incomplete-inputs)).
The master launcher only reads the YAML and submits; every step runs on a
compute node. For another scheduler, follow the
[portable worker recipe](docs/RUNNING.md#another-scheduler-or-an-existing-linux-allocation).

| Step | Script (one array task per library where noted) | Writes under `paths.output_dir` |
| --- | --- | --- |
| 0 (optional) | `scripts/00_format_reference.py` | `paths.grna_reference` from the design file |
| 1a (array) | `submit/submit_step1a_gex_array.sh` → `scripts/run_gex_step1a.py`: layout checks, decode and trim, optional gRNA carry-over removal, STAR (or kallisto), counting, cell calling | `gex_<lib>/process/`: `run_definition.json`, `barcode_data.csv`, `barcode_calibration.tsv.gz`, `barcode_decode_stats.json`, `pre_align_stats.csv`, `layout_detection.json/.txt`, `preprocess.complete.json`, `star_alignment.json`, `tscp_assignment.csv.gz`, `cell_calling_qc.json`, `star.complete.json` (or `kallisto.complete.json`); `gex_<lib>/<sample>/DGE_filtered/` and `DGE_unfiltered/`; `gex_<lib>/agg_sample_summary.csv`; with decontamination, `gex_grna_filter/<lib>/` |
| 1b | `scripts/combine_kallisto_gex.py` (after `validate_gex_filter_manifests.py`) | `gex_combined/<sample>/DGE_*`, `gex_combined/agg_sample_summary.csv` (with the loading record), `gex_combined/<backend>.complete.json` |
| 1c (optional) | `scripts/01c_process_gex_grna.py` | guide evidence from GEX under `gex_decontamination.step1c.output_namespace` |
| 2 (array) | `scripts/02_extract_grna_barcodes.py`: same decoder and checks as Step 1a | `grna_barcodes/<lib>_barcodes.tsv.gz`, `<lib>_extraction_stats.yaml`, `<lib>_layout_detection.json/.txt` |
| 3 (array) | `scripts/03_match_grna_ibar.py` | `grna_matches/<lib>_grna_matches.tsv.gz`, `<lib>_matching_stats.yaml`, `<lib>_grna_matches.record.json` |
| 4 | `scripts/04_assign_grna_to_cells.py` | `grna_assignment/`: `grna_umi_counts.csv.gz`, `grna_umi_matrix.mtx` and `grna_umi_matrix_r2.mtx` with their axes, `grna_cell_guides.tsv.gz`, `grna_cell_constructs.tsv.gz`, `grna_cell_assignment.csv`, `grna_qc_stats.yaml`, `grna_dedicated.record.json` |
| 5 | `scripts/05_build_anndata.py` | `combined_adata.h5ad`, `combined_adata.record.json`, `barcode_evidence/<sublibrary>.tsv.gz` |

Each step refuses outputs made under other settings and writes a record listing
its outputs with hashes. Step 1a exits 0 when complete, 1 when a stage failed
and 2 on an invalid config or argument (including options of the retired Parse
wrapper). One library can be run by hand in a compute allocation:

```bash
python scripts/run_gex_step1a.py --config my_project.v3.yaml --library C1 --threads 16
```

(`--task-index N` picks the N-th library; `--force-preprocess` recomputes
preprocessing that would otherwise be reused.)

The final object holds GEX-called cells only. Guide data never adds or removes
a cell; barcodes with guide evidence that are not cells are labelled in
`barcode_evidence/`. The [migration guide](docs/MIGRATING_TO_V3.md#final-object)
lists the new fields of `combined_adata.h5ad`.

## Documentation

| Need | Guide |
| --- | --- |
| First successful run | [Quick start](docs/QUICKSTART.md) |
| Own installation or optional shared Broad setup | [Installation and reference preparation](docs/INSTALLATION.md) |
| YAML options, defaults and which stage consumes them | [Configuration reference](docs/CONFIGURATION.md) |
| Submit, monitor, resume and check outputs | [Execution runbook](docs/RUNNING.md) |
| CPU, memory, time, queues and array limits | [UGER resources](docs/UGER_RESOURCES.md) |
| Overall data flow | [Architecture](pipeline_overview.md) |
| Stage inputs, outputs and counting logic | [Detailed workflow](docs/DETAILED_WORKFLOW.md) |
| What the layout checks test, and what to do when one fails | [Auto-detection](docs/AUTO_DETECTION.md) |
| Existing v2.1 config or output → v3.0 | [Migration to v3](docs/MIGRATING_TO_V3.md) |
| Kallisto, fractional genes, transcript output, GEX UMI policies | [Backend guide](docs/KALLISTO_BACKEND.md) |
| GEX gRNA removal, Step 1c and source merging | [Decontamination guide](docs/GEX_DECONTAMINATION_V1_4.md) |
| Read length, iBAR reach and short-read configurations | [Sequencing scenarios](docs/ILLUMINA_100_CYCLE_SEQUENCING.md) |
| Reference preflight and resource scaling | [Preflight/scaling guide](docs/SCALABILITY_AND_PREFLIGHT.md) |
| Existing run → v2.0 | [Migration guide](docs/MIGRATING_TO_V2.md) |
| QC and historical validation reports | [Documentation index](docs/README.md) |
| Guide UMI cache, primary calls and optional rescue | [Guide metadata contract](docs/GUIDE_METADATA.md) |

Some guides above still describe the Parse-based v2 workflow in places; where
they disagree with this page or the migration guide, this page and the
migration guide are current.

The final product is `paths.output_dir/combined_adata.h5ad`. Per-library GEX,
combined GEX, guide counts and optional contaminant evidence remain available
under that output root; [the runbook](docs/RUNNING.md#outputs-and-success-checks)
explains their contracts.

This repository owns FASTQ-to-AnnData processing and count/QC validation.
`analysis/` is the separate `CSM_analysis` Git submodule for downstream analyses;
it is not required to run Steps 0–5. Historical reports record their original
methods and datasets and are not current installation recipes.
