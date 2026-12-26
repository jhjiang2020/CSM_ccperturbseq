#!/usr/bin/env python3
"""
Step 5: build the final AnnData (GEX cells + guide fields) and the barcode evidence tables.

Specification: `.agents/dev/native_gex_v3/cell_calling/BARCODE_TO_CELL_DESIGN.md`
(B2C) sections 5 and 6, and `.agents/dev/native_gex_v3/DESIGN.md` sections
7.6-7.8, 8 (check B4), 9 and 10.1.

* Rows are GEX-called cells, nothing else (decision D8). Cell ids are
  `<position>_<w1>_<w2>_<w3>`, the 0-based position of the sublibrary in
  `libraries[]` followed by its three-well key (choice 9f); `sublib_index`,
  `sublibrary` and `sample` are columns.
* Guide fields: the versioned contract of `uns['grna_schema']` and the
  guide-first record of decision D14 (`scripts/guide_anndata.py`), filled
  from Step 4's record `grna_<source>.record.json`.
* Per sublibrary with a guide arm, the barcode evidence table
  `<paths.output_dir>/barcode_evidence/<sublibrary>.tsv.gz`
  (`scripts/barcode_evidence.py`), bound to the object by path and hash.
* Stops (each with a named override recorded in the object): a sample's GEX
  product missing (`--allow-missing-sample`), missing `cell_metadata.csv`
  (`--allow-missing-cell-metadata`), missing well columns
  (`--allow-missing-well-metadata`), keys that do not parse
  (`--allow-unparsed-keys`), duplicate keys (`--allow-duplicate-keys`), a
  configured sublibrary with no cells (`--allow-library-without-cells`), a
  Step 4 product older than its inputs or made under other settings
  (`--allow-stale-step4`), and a Step 4 product without a record
  (`--legacy-step4`). The records of the sources attached beside the final
  calls (`dedicated`, `gex`) get the same checks. Without an override: a Step 4 record that does not match
  its outputs, sublibrary order differing from Step 4's record, gRNA-arm
  stamps differing from the GEX run definition, a detection verdict `error`,
  check B4 at its error level, var tables differing between samples.
* The object replaces the previous one by hard link then one rename
  (`scripts/grna_restart.py`); Step 5 writes its record
  `combined_adata.record.json` last.

Usage:
  python scripts/05_build_anndata.py --config config.yaml [--destination new.h5ad]
"""

import argparse
import json
import os
import secrets
import sys
import types
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy import io as sio
from scipy import sparse

try:
    import scripts.pipeline_config as pipeline_config
except ModuleNotFoundError as _error:
    if _error.name not in ("scripts", "scripts.pipeline_config"):
        raise
    import pipeline_config
try:
    import scripts.barcode_layout as barcode_layout
except ModuleNotFoundError as _error:
    if _error.name not in ("scripts", "scripts.barcode_layout"):
        raise
    import barcode_layout
try:
    import scripts.grna_io as grna_io
except ModuleNotFoundError as _error:
    if _error.name not in ("scripts", "scripts.grna_io"):
        raise
    import grna_io
try:
    import scripts.barcode_evidence as barcode_evidence
except ModuleNotFoundError as _error:
    if _error.name not in ("scripts", "scripts.barcode_evidence"):
        raise
    import barcode_evidence
try:
    import scripts.guide_anndata as guide_anndata
except ModuleNotFoundError as _error:
    if _error.name not in ("scripts", "scripts.guide_anndata"):
        raise
    import guide_anndata
try:
    import scripts.gex_alignment as gex_alignment
except ModuleNotFoundError as _error:
    if _error.name not in ("scripts", "scripts.gex_alignment"):
        raise
    import gex_alignment
try:
    import scripts.gex_counting as gex_counting
except ModuleNotFoundError as _error:
    if _error.name not in ("scripts", "scripts.gex_counting"):
        raise
    import gex_counting
try:
    import scripts.barcode_contract as barcode_contract
except ModuleNotFoundError as _error:
    if _error.name not in ("scripts", "scripts.barcode_contract"):
        raise
    import barcode_contract
try:
    import scripts.grna_restart as grna_restart
except ModuleNotFoundError as _error:
    if _error.name not in ("scripts", "scripts.grna_restart"):
        raise
    import grna_restart
try:
    import scripts.gex_run_context as gex_run_context
except ModuleNotFoundError as _error:
    if _error.name not in ("scripts", "scripts.gex_run_context"):
        raise
    import gex_run_context

assignment_matrix = guide_anndata.assignment_matrix
attach_contract = guide_anndata.attach_contract
summarize_cache = guide_anndata.summarize_cache

RECORD_SUFFIX = '.record.json'
CELL_CALLING_QC_NAME = 'cell_calling_qc.json'
COUNTS_TABLE_NAME = 'aw_uf_bc_counts.csv'
CALIBRATION_NAME = 'barcode_calibration.tsv.gz'
WELL_COLUMNS = ('bc1_well', 'bc2_well', 'bc3_well')
# guide_assignment keys that Step 5 alone reads, or that change no count or
# call of Step 4; a change in them does not make a Step 4 product stale.
STEP4_NEUTRAL_GUIDE_KEYS = ('legacy_anndata_metadata', 'compute_saturation_curve')
ASSIGNMENT_DTYPES = {'bc_wells': str, 'grna_name': str, 'pair_id': str, 'pos1_grna': str, 'pos2_grna': str,
                     'inferred_pos1_grna': str, 'inferred_pos2_grna': str}


class Step5Error(RuntimeError):
    """A condition that stops Step 5; the message names the file or config key."""


def _anndata():
    try:
        import anndata
    except ImportError as error:
        raise Step5Error(
            "anndata is required to build combined_adata.h5ad; load the pipeline environment "
            f"(splitpipe) before running Step 5 ({error})") from None
    return anndata


def load_config(config_path):
    """The validated config (`pipeline_config.load_config`)."""
    return pipeline_config.load_config(config_path)


# ---------------------------------------------------------------------------
# Overrides
# ---------------------------------------------------------------------------


OVERRIDE_FLAGS = {
    'allow_missing_sample': ('--allow-missing-sample', "a sample's GEX product is missing"),
    'allow_missing_cell_metadata': ('--allow-missing-cell-metadata', 'a cell_metadata.csv is missing'),
    'allow_missing_well_metadata': ('--allow-missing-well-metadata', 'well columns are missing'),
    'allow_unparsed_keys': ('--allow-unparsed-keys', 'cell keys do not parse'),
    'allow_duplicate_keys': ('--allow-duplicate-keys', 'duplicate cell keys after concatenation'),
    'allow_library_without_cells': ('--allow-library-without-cells', 'a configured sublibrary has no cells'),
    'allow_stale_step4': ('--allow-stale-step4', 'the Step 4 product is older than its inputs or '
                                                 'was made under other settings'),
}


@dataclass
class Overrides:
    legacy_step4: bool = False
    allow_missing_sample: bool = False
    allow_missing_cell_metadata: bool = False
    allow_missing_well_metadata: bool = False
    allow_unparsed_keys: bool = False
    allow_duplicate_keys: bool = False
    allow_library_without_cells: bool = False
    allow_stale_step4: bool = False
    used: list = field(default_factory=list)

    def stop_or_record(self, name, message):
        """Raise `Step5Error` naming the override, or record that it was used."""
        flag = OVERRIDE_FLAGS[name][0]
        if not getattr(self, name):
            raise Step5Error(f"{message} (override: {flag}, recorded in the object)")
        self.used.append(f"{flag}: {message}")
        print(f"  WARNING ({flag}): {message}", flush=True)

    def note(self, flag, message):
        self.used.append(f"{flag}: {message}")
        print(f"  NOTE ({flag}): {message}", flush=True)


# ---------------------------------------------------------------------------
# Plan: every config-derived value, resolved before data is opened
# ---------------------------------------------------------------------------


@dataclass
class Plan:
    cfg: dict
    config_path: str
    output_dir: Path
    libraries: list
    positions: dict
    samples: dict
    sample_libraries: dict
    gene_names: str
    auto_detect: dict
    guide_options: dict
    gex_namespace: str
    combined_calls: bool
    final_source: str
    recovery_sources: list
    step1c_enabled: bool
    legacy_metadata: bool
    final_path: Path
    evidence_dir: Path
    record_path: Path
    destination: bool


def resolve_plan(cfg, config_path, destination=None):
    paths = cfg.get('paths') or {}
    if not paths.get('output_dir'):
        raise Step5Error('config key paths.output_dir is required')
    output_dir = gex_alignment.resolve_path(paths['output_dir'], config_path)
    libraries = pipeline_config.library_names(cfg)
    if len(libraries) != len(set(libraries)):
        raise Step5Error('config key libraries has duplicated sublibrary_name values')
    positions = {name: index for index, name in enumerate(libraries)}
    samples = {name: pipeline_config.library_samples(cfg, name) for name in libraries}
    sample_libraries = {}
    for name in libraries:
        for sample in samples[name]:
            sample_libraries.setdefault(sample, []).append(name)
    decontam = cfg.get('gex_decontamination') or {}
    step1c_cfg = decontam.get('step1c') or {}
    combine_cfg = decontam.get('combine_with_grna_arm') or {}
    combined_calls = bool(combine_cfg.get('enabled', False))
    step1c_enabled = bool(step1c_cfg.get('enabled', False))
    recovery_sources = ['dedicated']
    if step1c_enabled or combined_calls:
        recovery_sources.append('gex')
    if combined_calls:
        recovery_sources.append('combined')
    legacy_metadata = (cfg.get('guide_assignment') or {}).get('legacy_anndata_metadata', True)
    if not isinstance(legacy_metadata, bool):
        raise Step5Error('config key guide_assignment.legacy_anndata_metadata must be true or false')
    if destination is not None:
        final_path = Path(destination).resolve()
        evidence_dir = final_path.parent / f'{final_path.stem}_{barcode_evidence.DIRECTORY}'
    else:
        final_path = output_dir / 'combined_adata.h5ad'
        evidence_dir = output_dir / barcode_evidence.DIRECTORY
    return Plan(
        cfg=cfg, config_path=str(config_path), output_dir=output_dir, libraries=libraries,
        positions=positions, samples=samples, sample_libraries=sample_libraries,
        gene_names=pipeline_config.gex_output_options(cfg)['gene_names'],
        auto_detect=pipeline_config.auto_detect_options(cfg),
        guide_options=pipeline_config.guide_options(cfg),
        gex_namespace=step1c_cfg.get('output_namespace', 'gex_grna_identity'),
        combined_calls=combined_calls, final_source='combined' if combined_calls else 'dedicated',
        recovery_sources=recovery_sources, step1c_enabled=step1c_enabled,
        legacy_metadata=legacy_metadata, final_path=final_path, evidence_dir=evidence_dir,
        record_path=final_path.with_suffix(RECORD_SUFFIX), destination=destination is not None,
    )


def library_process_dir(plan, library):
    return gex_alignment.library_output_dir(plan.cfg, plan.config_path, library) / 'process'


# ---------------------------------------------------------------------------
# Step 4 products
# ---------------------------------------------------------------------------


def load_design_metadata(output_dir, libraries):
    metadata = {}
    for library in libraries:
        name = library['sublibrary_name']
        design_path = Path(output_dir) / 'grna_matches' / f'{name}_design.yaml'
        if design_path.is_file():
            with design_path.open() as handle:
                contract = yaml.safe_load(handle)
            metadata[name] = json.dumps({key: contract.get(key) for key in
                                         ('schema_version', 'fingerprint', 'input_fingerprint', 'profiles', 'capabilities', 'resolved_orientation')}, sort_keys=True)
    return metadata


def attach_recovery_metadata(adata, output_dir, libraries, gex_namespace='gex_grna_identity', compact=False, sources=('dedicated', 'combined', 'gex')):
    """Attach guide-evidence provenance without touching expression counts."""
    if compact:
        policy = Path(output_dir) / 'grna_matches/relaxed_structure.json'
        policies = {lib['sublibrary_name']: path.read_text() for lib in libraries
                    if (path := Path(output_dir)/'grna_matches'/f"{lib['sublibrary_name']}_recovery.json").is_file()}
        metadata = {'molecule_counts': {}}
        if policy.is_file():
            metadata['policy'] = policy.read_text()
        if policies:
            metadata['library_policies'] = policies
        for source in sources:
            base = Path(output_dir) / (gex_namespace if source == 'gex' else '') / 'grna_assignment'
            path = base / f'grna_recovery_cells_{source}.csv.gz'
            if path.is_file():
                table = pd.read_csv(path, index_col='bc_wells')
                table.index = pd.Index(table.index.astype(str), dtype=object, name='bc_wells')
                metadata['molecule_counts'][source] = table
        adata.uns['grna_structure'] = metadata
        return
    recovery_policies = {}
    for library in libraries:
        name = library['sublibrary_name']
        path = Path(output_dir) / 'grna_matches' / f'{name}_recovery.json'
        if path.is_file():
            recovery_policies[name] = path.read_text()
    if recovery_policies:
        adata.uns['grna_recovery_policies'] = recovery_policies
    for source in ('dedicated', 'combined', 'gex'):
        base = Path(output_dir) / (gex_namespace if source == 'gex' else '') / 'grna_assignment'
        path = base / f'grna_recovery_cells_{source}.csv.gz'
        if path.is_file():
            recovery_cells = pd.read_csv(path, index_col='bc_wells')
            for column in recovery_cells:
                adata.obs[f'{source}_{column}'] = recovery_cells[column].reindex(adata.obs_names).fillna(0).astype(int)


def _guide_product_paths(output_dir, source, gex_namespace='gex_grna_identity'):
    """Return the matrix/assignment paths for one Step 4 evidence product."""
    paths = guide_anndata.product_paths(output_dir, source, gex_namespace)
    return {key: paths[key] for key in ('assignment', 'counts', 'matrix', 'barcodes', 'guides')}


def _read_guide_product(paths, required=True):
    """Load a Step 4 cells-by-guides sparse matrix and its labels."""
    required_paths = [paths['matrix'], paths['barcodes'], paths['guides']]
    missing = [str(path) for path in required_paths if not Path(path).exists()]
    if missing:
        if not required:
            return None
        raise FileNotFoundError(
            "Incomplete Step 4 guide matrix product:\n  " + "\n  ".join(missing)
        )
    matrix = sio.mmread(paths['matrix']).tocsr()
    barcodes = Path(paths['barcodes']).read_text().splitlines()
    guides = Path(paths['guides']).read_text().splitlines()
    if matrix.shape != (len(barcodes), len(guides)):
        raise ValueError(
            f"Matrix/label shape mismatch for {paths['matrix']}: "
            f"{matrix.shape} versus {len(barcodes)} x {len(guides)}"
        )
    return matrix, barcodes, guides


def _align_guide_matrix(matrix, source_barcodes, target_barcodes):
    """Sparse row reindexing without densifying individual guide rows."""
    target_index = {barcode: idx for idx, barcode in enumerate(target_barcodes)}
    source_to_target = np.fromiter(
        (target_index.get(barcode, -1) for barcode in source_barcodes),
        dtype=np.int64,
        count=len(source_barcodes),
    )
    coo = matrix.tocoo()
    mapped_rows = source_to_target[coo.row]
    keep = mapped_rows >= 0
    aligned = sparse.coo_matrix(
        (coo.data[keep], (mapped_rows[keep], coo.col[keep])),
        shape=(len(target_barcodes), matrix.shape[1]),
    ).tocsr()
    aligned.sum_duplicates()
    return aligned


def _attach_guide_matrix(adata, matrix, barcodes, guides, source, min_umi, assignment=None):
    """Attach one source matrix under stable source-specific AnnData keys."""
    aligned = _align_guide_matrix(matrix, barcodes, list(adata.obs.index))
    suffix = '' if source == 'final' else f'_{source}'
    adata.obsm[f'gRNA_counts{suffix}'] = aligned
    adata.obsm[f'gRNA_assignment{suffix}'] = (assignment_matrix(
        assignment, aligned, adata.obs_names, guides, 'pos1_umi' in assignment
    ) if assignment is not None else (aligned >= min_umi).astype(np.uint8))
    adata.uns[f'gRNA_names{suffix}'] = list(guides)
    return aligned


def _assignment_comparison_table(assign_df):
    """Compact per-cell metadata used to compare dedicated and union calls."""
    if len(assign_df) == 0 or 'bc_wells' not in assign_df:
        return pd.DataFrame()

    dual_mode = 'detection_status' in assign_df.columns
    aggregations = {}
    if dual_mode:
        first_cols = ('combo_type',)
        string_cols = (
            'detection_status', 'pair_id', 'target_combo', 'gi_pair',
            'pos1_grna', 'pos2_grna',
            'inferred_pos1_grna', 'inferred_pos2_grna',
        )
        sum_cols = ('pos1_umi', 'pos2_umi')
        max_cols = ('n_combos',)
    else:
        first_cols = ('combo_type',)
        string_cols = ('grna_name', 'target_gene', 'pair_id', 'target_combo')
        sum_cols = ('umi_count',)
        max_cols = ()

    for col in first_cols:
        if col in assign_df:
            aggregations[col] = 'first'
    for col in string_cols:
        if col in assign_df:
            aggregations[col] = lambda values: ','.join(
                sorted(values.dropna().astype(str).unique())
            )
    for col in sum_cols:
        if col in assign_df:
            aggregations[col] = 'sum'
    for col in max_cols:
        if col in assign_df:
            aggregations[col] = 'max'
    return assign_df.groupby('bc_wells').agg(aggregations)


def read_assignment(path):
    """An assignment table; only empty fields are missing (a guide named `NA` stays a name)."""
    return pd.read_csv(path, dtype=ASSIGNMENT_DTYPES, keep_default_na=False, na_values=[''])


def _json_round_trip(value):
    return json.loads(json.dumps(value, sort_keys=True, default=str))


def step4_staleness(record, cfg):
    """Reasons a Step 4 product is older than its inputs or made under other settings."""
    problems = []
    settings = record['body'].get('settings') or {}
    for block in ('guide_assignment', 'grna_matching'):
        recorded = dict(settings.get(block) or {})
        current = dict(cfg.get(block) or {})
        if block == 'guide_assignment':
            for key in STEP4_NEUTRAL_GUIDE_KEYS:
                recorded.pop(key, None)
                current.pop(key, None)
        if _json_round_trip(recorded) != _json_round_trip(current):
            changed = sorted(key for key in set(recorded) | set(current)
                             if _json_round_trip(recorded.get(key)) != _json_round_trip(current.get(key)))
            problems.append(f"config block {block} differs from the one Step 4 ran with (keys {changed})")
    reference = settings.get('reference') or {}
    reference_path = (cfg.get('paths') or {}).get('grna_reference')
    if reference.get('content_sha256') and reference_path:
        if not Path(reference_path).is_file():
            problems.append(f"paths.grna_reference {reference_path} does not exist")
        elif grna_io.content_sha256(reference_path) != reference['content_sha256']:
            problems.append(f"paths.grna_reference {reference_path} changed since Step 4")
    for entry in (record['body'].get('inputs') or {}).get('match_files') or []:
        stored, digest = entry.get('record'), entry.get('record_sha256')
        if not stored or not digest:
            continue
        try:
            current = grna_io.read_step_record(stored)
        except ValueError as error:
            problems.append(f"Step 3 record {stored} is unreadable: {error}")
            continue
        if current is None:
            problems.append(f"Step 3 record {stored} ({entry.get('sublibrary')}) no longer exists")
        elif current.get('record_sha256') != digest:
            problems.append(f"Step 3 record {stored} ({entry.get('sublibrary')}) was rewritten after Step 4 ran")
    return problems


@dataclass
class Step4:
    record: dict = None
    record_path: Path = None
    paths: dict = field(default_factory=dict)
    guide_libraries: list = field(default_factory=list)
    skipped: list = field(default_factory=list)
    legacy: bool = False


def _check_step4_record(plan, record, record_path, source, overrides):
    """Verify one Step 4 record against its outputs, its source and the current config."""
    problems = grna_io.verify_step_record(record_path)
    if problems:
        raise Step5Error(f"Step 4 record {record_path} does not match its outputs: " + '; '.join(problems)
                         + '. Rerun Step 4')
    body = record['body']
    settings = body.get('settings') or {}
    if body.get('step') != 'step4' or settings.get('source_mode') != source:
        raise Step5Error(
            f"{record_path} is the record of step {body.get('step')!r}, source "
            f"{settings.get('source_mode')!r}; Step 5 needs the Step 4 record of source {source} "
            "(gex_decontamination.combine_with_grna_arm.enabled and gex_decontamination.step1c.enabled "
            "select the sources)")
    stale = step4_staleness(record, plan.cfg)
    if stale:
        overrides.stop_or_record('allow_stale_step4', f"Step 4 product {record_path} is stale: "
                                 + '; '.join(stale) + '. Rerun Step 4')


def read_optional_step4(plan, source, overrides, legacy_step4):
    """Read and check the Step 4 record of a source attached beside the final one.

    The same checks as the final source (`read_step4`): a record that does not
    match its outputs stops; a stale product stops unless --allow-stale-step4;
    a product without a record stops unless --legacy-step4 (`legacy_step4`, the
    flag as given). Returns the record, or None for an accepted legacy product.
    """
    record_path = guide_anndata.product_paths(plan.output_dir, source, plan.gex_namespace)['record']
    try:
        record = grna_io.read_step_record(record_path)
    except ValueError as error:
        raise Step5Error(f"Step 4 record {record_path} is damaged ({error}); rerun Step 4") from None
    if record is None:
        if not legacy_step4:
            raise Step5Error(
                f"Step 4 record {record_path} of the {source} product attached beside the final calls is "
                "missing. Rerun Step 4, or pass --legacy-step4 for an output directory made before Step 4 "
                "wrote records")
        overrides.note('--legacy-step4', f"{source} Step 4 product without a record accepted ({record_path})")
        return None
    _check_step4_record(plan, record, record_path, source, overrides)
    return record


def read_step4(plan, overrides):
    """Read, verify and check Step 4's record of the final source (B2C 6.3)."""
    paths = guide_anndata.product_paths(plan.output_dir, plan.final_source, plan.gex_namespace)
    record_path = paths['record']
    try:
        record = grna_io.read_step_record(record_path)
    except ValueError as error:
        raise Step5Error(f"Step 4 record {record_path} is damaged ({error}); rerun Step 4") from None
    if record is None:
        if not overrides.legacy_step4:
            raise Step5Error(
                f"Step 4 record {record_path} is missing: Step 4 has not completed for source "
                f"{plan.final_source}. Rerun Step 4, or pass --legacy-step4 for an output directory "
                "made before Step 4 wrote records")
        overrides.note('--legacy-step4', f"Step 4 product without a record accepted ({record_path})")
        guide_libraries = []
        for name in plan.libraries:
            entry = pipeline_config.library_entry(plan.cfg, name)
            if entry.get('grna_prefix') or entry.get('grna_fastqs'):
                guide_libraries.append(name)
        return Step4(record=None, record_path=record_path, paths=paths,
                     guide_libraries=guide_libraries or list(plan.libraries), legacy=True)
    if overrides.legacy_step4:
        overrides.note('--legacy-step4', f"not needed: {record_path} exists and is used")
        overrides.legacy_step4 = False
    _check_step4_record(plan, record, record_path, plan.final_source, overrides)
    body = record['body']
    extra = body.get('extra') or {}
    guide_libraries = [name for _, name in extra.get('sublibrary_positions') or []]
    return Step4(record=record, record_path=record_path, paths=paths, guide_libraries=guide_libraries,
                 skipped=list(extra.get('skipped_sublibraries') or []))


def check_sublibrary_order(plan, step4):
    """Stop when Step 4's (position, sublibrary) list disagrees with `libraries[]` (B2C 6.3)."""
    if step4.record is None:
        return {'checked': False, 'reason': 'Step 4 product without a record (--legacy-step4)'}
    extra = step4.record['body'].get('extra') or {}
    seen = {}
    for position, name in extra.get('sublibrary_positions') or []:
        seen[name] = int(position)
    for item in extra.get('skipped_sublibraries') or []:
        seen.setdefault(item['sublibrary'], int(item['position']))
    for name, position in sorted(seen.items(), key=lambda item: item[1]):
        if name not in plan.positions:
            raise Step5Error(
                f"Step 4 ({step4.record_path}) holds sublibrary {name} at position {position}, which is not "
                "in config key libraries; rerun Step 4 with this config")
        if plan.positions[name] != position:
            raise Step5Error(
                f"sublibrary {name} is at position {plan.positions[name]} in config key libraries but at "
                f"position {position} in Step 4's record {step4.record_path}; cell keys carry the position, "
                "so the libraries[] order must not change after Step 4. Restore the order or rerun Step 4")
    absent = [name for name in plan.libraries if name not in seen]
    if absent:
        raise Step5Error(
            f"config key libraries holds {absent}, which Step 4 ({step4.record_path}) neither saw nor "
            "recorded as skipped; rerun Step 4 with this config")
    return {'checked': True, 'positions': [[plan.positions[name], name] for name in plan.libraries]}


def _step2_stats(plan, library, foreign=None):
    """`(path, statistics of library)` from Step 2's statistics files, or `(None, None)`.

    `foreign`, when a dict, receives `{path: [libraries]}` for a statistics
    file of this library that holds other libraries' statistics instead
    (Step 2 outputs exchanged between libraries; DESIGN.md 18.4 item 13).
    """
    folder = plan.output_dir / 'grna_barcodes'
    for name in (f'{library}_extraction_stats.yaml', 'all_extraction_stats.yaml'):
        path = folder / name
        if path.is_file():
            with path.open() as handle:
                stats = yaml.safe_load(handle) or {}
            if isinstance(stats, dict) and isinstance(stats.get(library), dict):
                return path, stats[library]
            if (foreign is not None and name != 'all_extraction_stats.yaml' and isinstance(stats, dict)
                    and stats):
                foreign[path] = sorted(map(str, stats))
    return None, None


def guide_layout_table(plan):
    """`uns['guide_layout_detection']`: the guide-layout checks of Step 2, one row per library.

    Read from `layout_detection.guide_layout` of each library's Step 2
    statistics (dedicated guide arm). A library whose guide reads Step 1c takes
    from the GEX library is `not_checked`; a library with a guide arm but no
    record (an older Step 2) is `absent`.
    """
    try:
        import scripts.guide_layout as guide_layout
    except ModuleNotFoundError as error:
        if error.name not in ('scripts', 'scripts.guide_layout'):
            raise
        import guide_layout
    entries = {str(entry.get('sublibrary_name')): entry for entry in (plan.cfg.get('libraries') or [])
               if isinstance(entry, dict)}
    rows = []
    for name in plan.libraries:
        entry = entries.get(name) or {}
        if entry.get('grna_prefix') or entry.get('grna_fastqs'):
            _, stats = _step2_stats(plan, name)
            record = ((stats or {}).get('layout_detection') or {}).get('guide_layout')
            rows.append(guide_layout.uns_row(name, record, source=guide_layout.SOURCE_DEDICATED))
        elif plan.step1c_enabled:
            rows.append(guide_layout.uns_row(name, None, source=guide_layout.SOURCE_STEP1C))
        else:
            rows.append(guide_layout.uns_row(name, {'status': 'skipped', 'reason': 'no guide arm'}, source='none'))
    table = pd.DataFrame(rows, columns=list(guide_layout.UNS_COLUMNS))
    table.index = pd.Index([str(i) for i in range(len(table))], dtype=object)
    return table


def check_stamps(plan, layouts, vintage, step4, overrides):
    """gRNA-arm stamps of Step 2 against the GEX layout (DESIGN.md 7.7)."""
    results = {}
    if plan.final_source == 'gex':
        return {name: 'not applicable: source gex has no Step 2' for name in step4.guide_libraries}
    for name in step4.guide_libraries:
        layout = layouts[name]
        winds = barcode_contract.round1_winds_sha256(layout.allowed_round1_winds())
        foreign = {}
        path, stats = _step2_stats(plan, name, foreign)
        if stats is None or 'allowed_round1_winds_sha256' not in stats:
            where = path or plan.output_dir / 'grna_barcodes' / f'{name}_extraction_stats.yaml'
            if vintage == gex_alignment.LEGACY or step4.legacy:
                results[name] = f'absent ({where})'
                continue
            if stats is None and foreign:
                # The library's own statistics file holds other libraries: the Step 2
                # outputs were exchanged (or mislabelled), not written without a stamp.
                where, others = next(iter(foreign.items()))
                raise Step5Error(
                    f"library {name}: the Step 2 statistics {where} hold the statistics of "
                    f"{', '.join(others)}, not of {name}; the Step 2 outputs of the libraries were exchanged "
                    f"or mislabelled. Restore {name}'s own Step 2 outputs or rerun Steps 2-4")
            raise Step5Error(
                f"library {name}: the Step 2 statistics {where} carry no allowed_round1_winds_sha256 stamp; "
                "rerun Step 2 (or pass --legacy-step4 for an output directory made before the stamps existed)")
        problems = []
        if stats['allowed_round1_winds_sha256'] != winds:
            problems.append('allowed Round-1 wells (allowed_round1_winds_sha256)')
        if vintage == gex_alignment.NATIVE and stats.get('whitelist_identity') != layout.whitelist_identity:
            problems.append('whitelist_identity')
        if problems:
            raise Step5Error(
                f"library {name}: {', '.join(problems)} of the Step 2 statistics {path} differ from the GEX "
                f"run definition in {library_process_dir(plan, name)}; the arms were run with different "
                "barcode layouts. Rerun Step 2-4 with the layout of Step 1a")
        results[name] = 'match'
    return results


def validate_relaxed_assignments(plan, cfg, relaxed, policy):
    """The relaxed-structure completion marker of every Step 4 source against the config.

    `relaxed.validate_assignment` raises ValueError for a missing, stale or
    changed marker; this is a Step5Error (one ERROR line, exit 1), not a
    traceback, as the other Step 5 stops (DESIGN.md 18.4 item 13). Gating is
    unchanged. The marker's identity covers the config blocks named below and
    the guide reference, so the message names them.
    """
    for source in plan.recovery_sources:
        directory = plan.output_dir / (plan.gex_namespace if source == 'gex' else '') / 'grna_assignment'
        try:
            relaxed.validate_assignment(cfg, directory, source, policy)
        except (ValueError, OSError) as error:
            raise Step5Error(
                f"{error} ({directory / f'grna_{source}.complete.json'}: its identity covers the config blocks "
                "grna_structure, grna_matching, guide_design, guide_assignment and libraries (all keys, "
                "gex_prefix included) and the guide reference; a change in any of them since Step 4 ran "
                "makes the product stale)") from error


# ---------------------------------------------------------------------------
# GEX products
# ---------------------------------------------------------------------------


def validate_gex(plan):
    """Validate Step 1b through `gex_alignment.validate_combined`; return the vintage.

    `validate_combined` dispatches every directory itself: native ones to the
    native validator, legacy shared-counter ones to the v2 combined validator
    and legacy (Parse-made) STAR-unique ones, which have no combined marker of
    the shared counter, to the v2 STAR policy validator (DESIGN.md 10.1).
    """
    vintage = gex_alignment.output_vintage(plan.cfg, plan.config_path)
    try:
        gex_alignment.validate_combined(plan.cfg, plan.config_path)
    except (ValueError, OSError) as error:
        # DESIGN.md 18.4 item 13: a missing or invalid Step 1b product is an
        # ERROR line of Step 5, not a traceback.
        raise Step5Error(f"Step 1b products under {plan.output_dir / 'gex_combined'} are not usable: "
                         f"{error}") from error
    return vintage


def load_sample_gex(output_dir, sample_name, sublibs_info, *, anndata_module=None, overrides=None,
                    layouts=None):
    """Load one sample's combined GEX AnnData and give its cells the final keys.

    `sublibs_info`: `(position, libraries[] entry)` of the libraries carrying
    the sample, in config order; the combine suffix `__s<k>` is the k-th of
    them (the explicit `sublibrary` column is checked against it when
    present). Returns None when the product is missing and
    `--allow-missing-sample` is given. `layers['counts']` is removed.
    """
    ad = anndata_module or _anndata()
    overrides = overrides or Overrides()
    base = Path(output_dir) / 'gex_combined' / sample_name / 'DGE_filtered'
    gex_path = base / 'anndata.h5ad'
    if not gex_path.is_file():
        overrides.stop_or_record('allow_missing_sample',
                                 f"sample {sample_name}: the combined GEX product {gex_path} is missing")
        return None
    print(f"    Loading sample {sample_name}: {gex_path}")
    adata = ad.read_h5ad(gex_path)
    if hasattr(adata, 'layers') and 'counts' in adata.layers:
        del adata.layers['counts']
    adata.uns = {}
    meta_path = base / 'cell_metadata.csv'
    if meta_path.is_file():
        metadata = gex_counting.read_cell_metadata(meta_path)
        columns = [column for column in metadata.columns if column not in adata.obs.columns]
        if columns:
            adata.obs = adata.obs.join(metadata[columns], how='left')
    else:
        overrides.stop_or_record('allow_missing_cell_metadata',
                                 f"sample {sample_name}: {meta_path} is missing")
    missing_wells = [column for column in WELL_COLUMNS if column not in adata.obs.columns]
    if missing_wells:
        overrides.stop_or_record('allow_missing_well_metadata',
                                 f"sample {sample_name}: no well column(s) {missing_wells} in {gex_path} or {meta_path}")

    members = [(int(position), entry['sublibrary_name']) for position, entry in sublibs_info]
    by_suffix = {str(k): member for k, member in enumerate(members, start=1)}
    names = [str(name) for name in adata.obs.index]
    recorded = (adata.obs['sublibrary'].astype(object).to_numpy() if 'sublibrary' in adata.obs.columns
                else [None] * len(names))
    keys, positions, libraries, problems, keep = [], [], [], [], []
    for row, name in enumerate(names):
        base_key, separator, suffix = name.rpartition('__s')
        member = by_suffix.get(suffix) if separator else None
        problem = None
        if member is None:
            problem = f"{name}: no combine suffix __s<k> of {sorted(by_suffix)}"
        elif recorded[row] is not None and isinstance(recorded[row], str) and recorded[row] != member[1]:
            problem = f"{name}: sublibrary column {recorded[row]} but suffix {suffix} means {member[1]}"
        elif layouts is not None:
            try:
                layouts[member[1]].parse_cell_key(base_key)
            except ValueError as error:
                problem = f"{name}: {error}"
        if problem:
            problems.append(problem)
            continue
        keep.append(row)
        keys.append(f"{member[0]}_{base_key}")
        positions.append(member[0])
        libraries.append(member[1])
    if problems:
        overrides.stop_or_record('allow_unparsed_keys',
                                 f"sample {sample_name}: {len(problems)} cell key(s) of {gex_path} do not parse "
                                 f"(first: {problems[0]})")
        adata = adata[np.asarray(keep, dtype=np.int64)].copy()
    adata.obs_names = pd.Index(np.asarray(keys, dtype=object), dtype=object)
    adata.obs['sublib_index'] = np.asarray(positions, dtype=np.int64)
    adata.obs['sublibrary'] = pd.Series(libraries, index=adata.obs.index, dtype=object)
    if 'sample' in adata.obs.columns and not adata.obs['sample'].astype(object).eq(sample_name).all():
        adata.obs['sample_original'] = adata.obs['sample']
    adata.obs['sample'] = pd.Series([sample_name] * adata.n_obs, index=adata.obs.index, dtype=object)
    return adata


def check_gene_tables(adatas):
    """All samples must share one gene table (var index and gene_id)."""
    first_name, first = adatas[0]
    for name, adata in adatas[1:]:
        if list(adata.var_names) != list(first.var_names):
            raise Step5Error(f"var index of sample {name} differs from sample {first_name}; all samples must "
                             "share one gene table (rerun Step 1b)")
        if 'gene_id' in first.var.columns or 'gene_id' in adata.var.columns:
            left = first.var.get('gene_id')
            right = adata.var.get('gene_id')
            if left is None or right is None or list(left.astype(str)) != list(right.astype(str)):
                raise Step5Error(f"var['gene_id'] of sample {name} differs from sample {first_name}")


# The final object's var index name (as in the v2.1 object) and the GEX var
# columns that are not part of its schema (DESIGN.md 18.2 item 5).
VAR_INDEX_NAME = 'gene'
NONSCHEMA_VAR_COLUMNS = ('feature_id', 'feature_type')


def apply_gene_names(adata, style):
    """`gex_output.gene_names` as the final renaming step (decision D7).

    Gene-level products are renamed from `var['gene_id']`, `var['gene_name']`
    and `var['genome']` whatever style they carry (legacy `X_hg38` becomes
    `X`, `X_hg38-1` becomes `X-1`); transcript-level products keep their ids.
    Returns `(style applied, genomes)`.
    """
    var = adata.var
    if 'transcript_id' in var.columns:
        return 'transcript', []
    missing = [column for column in ('gene_id', 'gene_name', 'genome') if column not in var.columns]
    if missing:
        raise Step5Error(f"gex_output.gene_names: the GEX products' var lacks {missing}; rerun Step 1b")
    features = pd.DataFrame({column: np.asarray(var[column].astype(object).where(var[column].notna(), ''),
                                                dtype=object)
                             for column in ('gene_id', 'gene_name', 'genome')})
    try:
        names = gex_counting.gene_var_names(features, style)
    except ValueError as error:
        raise Step5Error(str(error)) from None
    # var.index.name keeps the v2.1 name (DESIGN.md 18.2 item 5).
    adata.var_names = pd.Index(np.asarray(names, dtype=object), dtype=object, name=VAR_INDEX_NAME)
    return style, sorted({str(genome) for genome in features['genome']})


def drop_nonschema_var_columns(adata):
    """Drop the var columns that are not part of the final schema (DESIGN.md
    18.2 item 5): `feature_id` and `feature_type` of native GEX products, so a
    native run and a legacy-input run give the same var columns. Returns the
    columns dropped."""
    dropped = [column for column in NONSCHEMA_VAR_COLUMNS if column in adata.var.columns]
    if dropped:
        adata.var = adata.var.drop(columns=dropped)
    return dropped


def read_cell_calling(plan, vintage):
    """Per library, `process/cell_calling_qc.json` (native only)."""
    records = {}
    if vintage != gex_alignment.NATIVE:
        return records
    for name in plan.libraries:
        path = library_process_dir(plan, name) / CELL_CALLING_QC_NAME
        if not path.is_file():
            raise Step5Error(f"library {name}: {path} is missing; rerun Step 1a counting")
        records[name] = json.loads(path.read_text())
    return records


def _number(value):
    if value is None or isinstance(value, bool):
        return np.nan if value is None else float(value)
    try:
        return float(value)
    except (TypeError, ValueError):
        return np.nan


def cell_calling_table(qc_by_library):
    """`uns['cell_calling']`: one row per (sublibrary, sample), with the full record as JSON."""
    rows = []
    for library, qc in qc_by_library.items():
        for record in qc.get('cell_calling') or []:
            rules = record.get('comparison_rules') or {}
            flags = record.get('sanity_flags') or {}
            row = {
                'sublibrary': library, 'sample': str(record.get('sample', '')),
                'rule': str(record.get('rule') or ''), 'status': str(record.get('status') or ''),
                'ok': bool(record.get('ok')), 'problem': str(record.get('problem') or ''),
                'cell_bound': _number(record.get('cell_bound')),
                'cell_bound_source': str(record.get('cell_bound_source') or ''),
                'threshold': _number(record.get('threshold')), 'cells': _number(record.get('cells')),
                'input_min_tscp': _number(record.get('input_min_tscp')),
                'bound_change': _number(record.get('bound_change')),
                'bound_change_status': str(record.get('bound_change_status') or ''),
                'pinned_at_bound': bool(record.get('pinned_at_bound')),
                'bound_inactive': bool(flags.get('bound_inactive')),
                'threshold_at_floor': bool(flags.get('threshold_at_floor')),
            }
            for rule in ('inflection', 'order_of_magnitude'):
                result = rules.get(rule) or {}
                row[f'{rule}_threshold'] = _number(result.get('threshold'))
                row[f'{rule}_n_cells'] = _number(result.get('n_cells'))
                row[f'{rule}_relative_difference'] = _number(result.get('relative_difference_from_knee'))
            row['record_json'] = json.dumps(record, sort_keys=True, default=str)
            rows.append(row)
    table = pd.DataFrame(rows)
    table.index = pd.Index([str(i) for i in range(len(table))], dtype=object)
    return table


def cell_loading_table(plan, vintage):
    """`uns['cell_loading']`: gex_combined/agg_sample_summary.csv (native)."""
    if vintage != gex_alignment.NATIVE:
        return None
    path = plan.output_dir / 'gex_combined' / gex_counting.SAMPLE_SUMMARY_NAME
    if not path.is_file():
        raise Step5Error(f"{path} is missing; rerun Step 1b")
    table = pd.read_csv(path, dtype={'sample': str, 'sublibrary': str}, keep_default_na=False, na_values=[''])
    table.index = pd.Index([str(i) for i in range(len(table))], dtype=object)
    return table


# Step 1a records that carry `auto_detect_overrides` (DESIGN.md 18.2 item 6), in
# run order after the run definition. Preprocessing is reused without rewriting
# the run definition, while the STAR and counting records are rewritten by every
# run, so a threshold changed for a rerun is found only in the later records.
STAGE_OVERRIDE_RECORDS = (('preprocess', 'preprocess.complete.json'), ('star_alignment', 'star_alignment.json'),
                          ('cell_calling', CELL_CALLING_QC_NAME), ('star_complete', 'star.complete.json'),
                          ('kallisto_complete', 'kallisto.complete.json'))


def stage_auto_detect_overrides(process, detection):
    """`({stage: overrides}, union)` over the Step 1a records of one library.

    `detection` is the run definition's detection record. A stage whose record
    is absent or predates the field is left out. The union holds every key
    that was off its default at any stage (a later stage wins on a key that
    two stages hold with different values; the per-stage mapping keeps both).
    """
    stages = {}
    if 'auto_detect_overrides' in detection:
        stages['run_definition'] = detection.get('auto_detect_overrides') or {}
    for stage, file_name in STAGE_OVERRIDE_RECORDS:
        path = Path(process) / file_name
        if not path.is_file():
            continue
        try:
            record = json.loads(path.read_text())
        except (OSError, ValueError):
            continue
        if isinstance(record, dict) and 'auto_detect_overrides' in record:
            stages[stage] = record.get('auto_detect_overrides') or {}
    union = {}
    for overrides in stages.values():
        union.update(overrides)
    return stages, union


def detection_table(plan, vintage):
    """Detection verdicts and overrides per library; refuses a verdict `error`.

    DESIGN.md 18.2 item 6: `auto_detect_overrides` is the union over the Step 1a
    records of the library (`auto_detect_overrides_by_stage` keeps each one);
    `step5_auto_detect_overrides` holds the keys off their defaults in the
    config of this Step 5 run (B4 levels, floor, allow_small_input and the rest).
    """
    rows, identities, calibrations = [], {}, {}
    step5_overrides = json.dumps(pipeline_config.auto_detect_overrides(plan.cfg), sort_keys=True, default=str)
    for name in plan.libraries:
        process = library_process_dir(plan, name)
        if vintage != gex_alignment.NATIVE:
            rows.append({'library': name, 'vintage': vintage, 'verdict': '', 'enabled': False,
                         'on_mismatch': '', 'overrides': '[]', 'auto_detect_overrides': '{}',
                         'auto_detect_overrides_by_stage': '{}',
                         'step5_auto_detect_overrides': step5_overrides})
            continue
        definition = barcode_layout.read_run_definition(process)
        detection = definition.get('detection') or {}
        verdict = str(detection.get('verdict', ''))
        stages, union = stage_auto_detect_overrides(process, detection)
        rows.append({'library': name, 'vintage': vintage, 'verdict': verdict,
                     'enabled': bool(detection.get('enabled', True)),
                     'on_mismatch': str(detection.get('on_mismatch', '')),
                     'overrides': json.dumps(detection.get('overrides') or [], sort_keys=True, default=str),
                     # DESIGN.md 18.2 item 6: auto_detect keys off their defaults at Step 1a
                     # ('{}' for runs made before the field existed).
                     'auto_detect_overrides': json.dumps(union, sort_keys=True, default=str),
                     'auto_detect_overrides_by_stage': json.dumps(stages, sort_keys=True, default=str),
                     'step5_auto_detect_overrides': step5_overrides})
        if verdict == 'error':
            raise Step5Error(
                f"library {name}: the layout detection verdict in {process / barcode_layout.RUN_DEFINITION_NAME} "
                "is error; Step 5 refuses the library. Fix the barcode layout (or record an auto_detect "
                "override) and rerun Step 1a")
        identity = (definition.get('inputs') or {}).get('identity_sha256')
        if identity:
            identities[name] = identity
        if (process / CALIBRATION_NAME).is_file():
            calibrations[name] = process / CALIBRATION_NAME
    table = pd.DataFrame(rows)
    table.index = pd.Index([str(i) for i in range(len(table))], dtype=object)
    return table, identities, calibrations


def legacy_cells_in_excluded_wells(plan, adata, layouts, vintage, skip_keys=()):
    """`{library: cells}` in the config's excluded Round-1 wells, legacy vintage only.

    DESIGN.md 18.4 item 8: legacy Step 5 rebuilds the object from the old cell
    call and does not apply `libraries[].excluded_round1_wells`. The cells of
    each library whose Round-1 well the config excludes are counted, printed
    as a warning and recorded (`uns['barcode_detection']` column and the
    Step 5 record), never removed. None for a native output directory, whose
    cell call already left those wells out. `skip_keys`: object row names
    that are not cell keys (renamed duplicates).
    """
    if vintage == gex_alignment.NATIVE:
        return None
    skip_keys = set(map(str, skip_keys))
    sublibraries = np.asarray(adata.obs['sublibrary'].astype(object)) if adata.n_obs else np.array([], dtype=object)
    names = np.asarray(adata.obs_names.astype(str)) if adata.n_obs else np.array([], dtype=object)
    entries = {str(entry.get('sublibrary_name')): entry for entry in (plan.cfg.get('libraries') or [])
               if isinstance(entry, dict)}
    counts, wells = {}, {}
    for name in plan.libraries:
        excluded = set()
        if (entries.get(name) or {}).get('excluded_round1_wells') is not None:
            configured = barcode_layout.load_layout(plan.cfg, plan.config_path, name, quiet=True)
            excluded = {configured.well_label(1, wind) for wind in configured.excluded_round1_winds()}
        wells[name] = sorted(excluded)
        n = 0
        if excluded:
            layout = layouts[name]
            for key in names[sublibraries == name]:
                if key in skip_keys:
                    continue
                _, base = barcode_layout.split_prefixed_key(str(key))
                if layout.well_label(1, layout.parse_cell_key(base)[0]) in excluded:
                    n += 1
        counts[name] = n
    if any(wells.values()):
        print("  WARNING: legacy output directory: Step 5 keeps the old cell call and does not apply "
              "libraries[].excluded_round1_wells; cells in excluded Round-1 wells: "
              + ", ".join(f"{name} {counts[name]} ({','.join(wells[name]) or 'none excluded'})"
                          for name in plan.libraries)
              + " (recorded as legacy_cells_in_excluded_wells)")
    return counts


def check_inputs_distinct(plan, identities, calibrations):
    """B4, second clause: distinct FASTQ identities and calibration overlap."""
    try:
        import scripts.barcode_detect as barcode_detect
    except ModuleNotFoundError as error:
        if error.name not in ('scripts', 'scripts.barcode_detect'):
            raise
        import barcode_detect
    results = []
    if len(identities) > 1:
        results.append(barcode_detect.check_distinct_inputs(identities))
    if len(calibrations) > 1 and len(calibrations) == len(plan.libraries):
        try:
            import scripts.barcode_decoder as barcode_decoder
        except ModuleNotFoundError as error:
            if error.name not in ('scripts', 'scripts.barcode_decoder'):
                raise
            import barcode_decoder
        loaded = {name: barcode_decoder.read_calibration(str(path)) for name, path in calibrations.items()}
        results.append(barcode_detect.check_calibration_overlap(loaded, plan.cfg))
    for result in results:
        print(f"  [B4] {result.status}: {result.message}")
        if result.status == 'error':
            raise Step5Error(f"check B4 ({result.scope}): {result.message}; {result.remedy}")
    return results


# ---------------------------------------------------------------------------
# Guide fields
# ---------------------------------------------------------------------------


def _join_unique(values):
    return ','.join(sorted(values.replace('', pd.NA).dropna().astype(str).unique()))


def attach_legacy_columns(adata, assign_df, legacy_metadata):
    """Legacy `obs` guide columns, today's rules (choice 9c). Returns the columns written."""
    before = set(adata.obs.columns)
    is_dual = 'detection_status' in assign_df.columns
    if legacy_metadata and is_dual:
        agg_dict = {
            'combo_type': ('combo_type', 'first'),
            'detection_status': ('detection_status', lambda x: ','.join(sorted(x.unique()))),
            'pair_id': ('pair_id', lambda x: ','.join(sorted(x.dropna().astype(str).unique()))),
            'target_combo': ('target_combo', lambda x: ','.join(sorted(x.dropna().astype(str).unique()))),
            'gi_pair': ('gi_pair', lambda x: ','.join(sorted(x.dropna().astype(str).unique()))),
            'pos1_grna': ('pos1_grna', _join_unique), 'pos1_ibar': ('pos1_ibar', _join_unique),
            'pos1_target': ('pos1_target', _join_unique), 'pos1_umi': ('pos1_umi', 'sum'),
            'pos2_grna': ('pos2_grna', _join_unique), 'pos2_ibar': ('pos2_ibar', _join_unique),
            'pos2_target': ('pos2_target', _join_unique), 'pos2_umi': ('pos2_umi', 'sum'),
            'inferred_pos1_grna': ('inferred_pos1_grna', _join_unique),
            'inferred_pos1_target': ('inferred_pos1_target', _join_unique),
            'inferred_pos2_grna': ('inferred_pos2_grna', _join_unique),
            'inferred_pos2_target': ('inferred_pos2_target', _join_unique),
            'n_combos': ('n_combos', 'max'),
        }
        for column in ('pair_resolution_basis', 'pos1_ibar_status', 'pos2_ibar_status', 'unpositioned_grna'):
            if column in assign_df.columns:
                agg_dict[column] = (column, lambda values: ','.join(sorted(set(values.fillna('').astype(str)))))
        if 'pair_candidates' in assign_df.columns:
            agg_dict['pair_candidates'] = ('pair_candidates', lambda values: json.dumps(sorted({candidate for value in values.fillna('[]') for candidate in json.loads(value)})))
        if 'unpositioned_umi' in assign_df.columns:
            agg_dict['unpositioned_umi'] = ('unpositioned_umi', 'sum')
        missing = sorted({source for source, _ in agg_dict.values()} - set(assign_df.columns))
        if missing:
            raise Step5Error(f"the dual-guide assignment table lacks the columns {missing}; rerun Step 4")
        cell_grna_info = assign_df.groupby('bc_wells').agg(**agg_dict)
        numeric_cols = [column for column in ('pos1_umi', 'pos2_umi', 'n_combos', 'unpositioned_umi') if column in cell_grna_info]
        str_cols = [c for c in cell_grna_info.columns if c not in numeric_cols]
        aligned = cell_grna_info.reindex(adata.obs.index)
        for col in str_cols:
            values = aligned[col].astype(object)
            values = values.where(values.notna() & values.ne(''), 'unassigned')
            adata.obs[col] = pd.Series(np.asarray(values, dtype=object), index=adata.obs.index, dtype=object)
        for col in numeric_cols:
            adata.obs[col] = aligned[col].fillna(0).astype(int).to_numpy()
        adata.obs['target_gene'] = adata.obs['target_combo'].map(
            lambda x: x.split(',')[0] if x != 'unassigned' else 'unassigned').astype(object)
        adata.obs['has_grna'] = adata.obs['target_gene'] != 'unassigned'
        if 'pair_resolution_basis' in assign_df.columns:
            adata.obs['has_resolved_pair'] = adata.obs['pair_id'].ne('unassigned')
            adata.obs['has_grna'] = (adata.obs['pos1_umi'] + adata.obs['pos2_umi'] + adata.obs.get('unpositioned_umi', 0)) > 0
    elif legacy_metadata and (not assign_df.empty or 'combo_type' in assign_df):
        agg_dict = {
            'grna_names': ('grna_name', lambda x: ','.join(sorted(x.unique()))),
            'target_genes': ('target_gene', lambda x: ','.join(sorted(x.astype(str).unique()))),
            'total_grna_umi': ('umi_count', 'sum'),
            'n_guides': ('grna_name', 'nunique'),
            'combo_type': ('combo_type', 'first'),
        }
        if 'ibar_seq' in assign_df.columns:
            agg_dict['ibar_seqs'] = ('ibar_seq', lambda x: ','.join(sorted(x.astype(str).unique())))
        elif 'ibar_seq_corrected' in assign_df.columns:
            agg_dict['ibar_seqs'] = ('ibar_seq_corrected', lambda x: ','.join(sorted(x.astype(str).unique())))
        for col in ['pair_id', 'target_combo', 'target_version', 'gi_pair', 'gi_version', 'position']:
            if col in assign_df.columns:
                agg_dict[f'{col}s'] = (col, lambda x: ','.join(sorted(str(v) for v in x.dropna().unique())))
        cell_grna_info = assign_df.groupby('bc_wells').agg(**agg_dict)
        aligned = cell_grna_info.reindex(adata.obs.index)
        for col in [c for c in cell_grna_info.columns if c not in ['total_grna_umi', 'n_guides']]:
            adata.obs[col] = pd.Series(np.asarray(aligned[col].astype(object).fillna('unassigned'), dtype=object),
                                       index=adata.obs.index, dtype=object)
        for col in ['total_grna_umi', 'n_guides']:
            adata.obs[col] = aligned[col].fillna(0).astype(int).to_numpy()
        adata.obs['target_gene'] = adata.obs['target_genes'].map(
            lambda x: x.split(',')[0] if x != 'unassigned' else 'unassigned').astype(object)
        adata.obs['has_grna'] = adata.obs['target_gene'] != 'unassigned'
    elif legacy_metadata:
        adata.obs['target_gene'] = pd.Series(['unassigned'] * adata.n_obs, index=adata.obs.index, dtype=object)
        adata.obs['has_grna'] = False
    return [column for column in adata.obs.columns if column not in before]


def _prefix_library(plan, keys):
    """Map prefixed keys to `(library, three-well key)`; unknown positions are skipped."""
    by_position = {position: name for name, position in plan.positions.items()}
    result = {}
    for key in keys:
        position, base = barcode_layout.split_prefixed_key(str(key))
        if position not in by_position:
            raise Step5Error(f"Step 4 key {key} names sublibrary position {position}, which is not in config "
                             "key libraries")
        result[key] = (by_position[position], base)
    return result


def library_cell_bounds(plan, layouts, qc_by_library):
    """`{library: (cell bound, source)}` for check B4: the sum over the library's
    samples of `cell_calling[].cell_bound` of its `process/cell_calling_qc.json`
    (native); without that record, the bound the config gives
    (`gex_run_context.library_cell_bound`). `(None, 'none')` when there is none."""
    bounds = {}
    for name in plan.libraries:
        records = (qc_by_library.get(name) or {}).get('cell_calling') if qc_by_library else None
        if records:
            values = [record.get('cell_bound') for record in records]
            sources = sorted({str(record.get('cell_bound_source') or 'none') for record in records})
            if all(isinstance(value, (int, float)) and not isinstance(value, bool) and value > 0
                   for value in values):
                bounds[name] = (float(sum(values)), ','.join(sources))
            else:
                bounds[name] = (None, 'none')
            continue
        try:
            bounds[name] = gex_run_context.library_cell_bound(plan.cfg, layouts[name], name)
        except (pipeline_config.ConfigError, AttributeError, KeyError, TypeError):
            bounds[name] = (None, 'none')
    return bounds


# Scalar fields of check B4 (DESIGN.md 18.6 item 8) per set, as columns `d_<field>` / `r_<field>`.
B4_SET_COLUMNS = ('n_a', 'n_b', 'overlap', 'chance_overlap', 'lift', 'lift_low', 'lift_high', 'lift_floor',
                  'evidence_log10', 'status', 'insufficient_reason')


def _b4_pairing_columns(observed, plan):
    """The scalar pairing fields of one B4 result for `uns['grna_arm_overlap']`.

    Floats are NaN only where the check did not run or the value does not
    exist (a lift when the chance overlap is 0); an evidence that is unbounded
    (chance overlap 0 with shared barcodes) is +inf."""
    sets = observed.get('sets') or {}
    run = observed.get('run_level') or {}
    row = {'decision': str(observed.get('decision') or ''),
           'pairing_alpha': float(plan.auto_detect['pairing_alpha']),
           'evidence_needed_log10': _number(None if observed.get('evidence_needed') is None
                                            else observed['evidence_needed'] / np.log(10)),
           'cell_bound': _number(observed.get('cell_bound')),
           'cell_bound_source': str(observed.get('cell_bound_source') or ''),
           'insufficient_reason': str(observed.get('insufficient_reason') or ''),
           'warning_reasons': ','.join(observed.get('warnings') or []),
           'warning_libraries': ','.join(observed.get('warning_libraries') or []),
           'swap_libraries': ','.join(observed.get('swap_libraries') or []),
           'run_level_state': str(run.get('state') or ''),
           'run_comparisons': _number(run.get('comparisons')),
           'run_level': _number(run.get('level')),
           'run_best_library': str(run.get('best_other_library') or ''),
           'run_best_direction': str(run.get('best_other_direction') or ''),
           'run_best_lift': _number(run.get('best_other_lift')),
           'run_best_status': str(run.get('best_other_status') or ''),
           'run_lift_ratio': _number(run.get('lift_ratio')),
           'run_skipped': ','.join(f"{item.get('library')}:{item.get('direction', 'all')}"
                                   for item in run.get('skipped') or []),
           'old_fields_judged': False}
    for name in ('D', 'R'):
        record = sets.get(name) or {}
        interval = record.get('lift_interval') or (None, None)
        values = dict(record, lift_low=interval[0], lift_high=interval[1])
        if record.get('evidence_unbounded'):
            values['evidence_log10'] = np.inf
        for field in B4_SET_COLUMNS:
            column = f'{name.lower()}_{field}'
            if field in ('status', 'insufficient_reason'):
                row[column] = str(values.get(field) or '')
            else:
                row[column] = _number(values.get(field))
    return row


def arm_overlap(plan, adata, layouts, step4, grna_keys, guide_barcodes, *, allow_library_without_cells=False,
                skip_keys=(), guide_umis=None, cell_bounds=None):
    """Check B4 per sublibrary (DESIGN.md 18.6, B2C 6.3) and the guide barcodes outside the cell set.

    `grna_keys`: prefixed keys of barcodes with at least one detected guide
    (set D). `guide_umis`: prefixed key -> guide UMIs of every barcode of the
    Step 4 count matrix (row sums); set R ranks all guide barcodes of a
    library by it. Without it set R holds the barcodes with a detected guide,
    ranked by key. `cell_bounds`: `{library: (bound, source)}`
    (`library_cell_bounds`; default from the config). Every library's set R
    is also compared with every other library in both directions (its guide
    arm against their cells, its cells against their guide arms); a library
    without cells or without a guide arm skips that comparison with one
    notice. Calls `barcode_detect.check_arm_overlap`; an `error` stops, and
    `insufficient` stops unless `auto_detect.allow_small_input`; each stop
    prints one ERROR line.
    A sublibrary with no GEX-called cells is recorded as `skipped` instead of
    checked when `allow_library_without_cells` (--allow-library-without-cells,
    already recorded by `main`). `skip_keys`: object row names that are not
    cell keys (the renamed copies of duplicated keys under
    --allow-duplicate-keys); they are left out of the cell sets.
    """
    try:
        import scripts.barcode_detect as barcode_detect
    except ModuleNotFoundError as error:
        if error.name not in ('scripts', 'scripts.barcode_detect'):
            raise
        import barcode_detect
    cells_by_library = adata.obs.groupby('sublibrary', observed=True).groups if adata.n_obs else {}
    detected_by_library = {}
    for key, (library, _) in _prefix_library(plan, grna_keys).items():
        detected_by_library.setdefault(library, set()).add(key)
    umi_by_library = {}
    for key, (library, _) in _prefix_library(plan, guide_barcodes).items():
        umi_by_library.setdefault(library, set()).add(key)
    skip_keys = set(map(str, skip_keys))
    if cell_bounds is None:
        cell_bounds = library_cell_bounds(plan, layouts, {})
    cells_of = {name: set(map(str, cells_by_library.get(name, []))) - skip_keys for name in plan.libraries}

    def umis_of(name):
        if guide_umis is None:
            return None
        return {key: guide_umis.get(key, 0) for key in umi_by_library.get(name, set())}

    def others_of(name):
        others = []
        for other in plan.libraries:
            if other == name:
                continue
            bound, source = cell_bounds.get(other, (None, 'none'))
            has_guides = other in step4.guide_libraries
            entry = {'library': other, 'cell_bound': bound, 'cell_bound_source': source,
                     'gex_keys': sorted(cells_of[other]) if cells_of[other] else None,
                     'grna_umis': (umis_of(other) if guide_umis is not None
                                   else {key: 1 for key in detected_by_library.get(other, set())})
                     if has_guides else None}
            others.append(entry)
        return others

    rows, errors = [], []
    for name in plan.libraries:
        cells = cells_of[name]
        has_arm = name in step4.guide_libraries
        if not cells and has_arm and allow_library_without_cells:
            result = types.SimpleNamespace(
                status='skipped', observed={'n_gex': 0, 'n_grna': len(detected_by_library.get(name, set()))},
                message='no GEX-called cells (--allow-library-without-cells); check B4 not run', remedy='')
            blocked = False
        else:
            library_detected = detected_by_library.get(name, set())
            bound, source = cell_bounds.get(name, (None, 'none'))
            result = barcode_detect.check_arm_overlap(
                cells, library_detected if has_arm else None,
                layouts[name].barcode_space(), plan.cfg, library=name,
                grna_umis=umis_of(name), cell_bound=bound, cell_bound_source=source,
                others=others_of(name) if has_arm else None)
            blocked = bool(barcode_detect.assertion_report([result], library=name, arm='grna',
                                                           cfg=plan.cfg).blocking())
            for item in ((result.observed or {}).get('run_level') or {}).get('skipped') or []:
                print(f"     NOTICE: B4 {name}: comparison with library {item['library']} "
                      f"({item.get('direction', 'both directions')}) skipped: {item['reason']}")
            skipped_by_step4 = [str(item.get('reason', '')) for item in step4.skipped or []
                                if isinstance(item, dict) and item.get('sublibrary') == name]
            if not has_arm and skipped_by_step4:
                # The library may have a guide arm in the config: say why Step 4 has none,
                # instead of "no guide arm configured" (status and gating unchanged).
                result = types.SimpleNamespace(
                    status=result.status, observed=result.observed, remedy=result.remedy,
                    message=f"no guide arm in the Step 4 product: Step 4 skipped {name} "
                            f"({skipped_by_step4[0]}); check B4 not run")
        observed = result.observed if isinstance(result.observed, dict) else {}
        print(f"  [B4] {name}: {result.status}: {result.message}")
        umi = umi_by_library.get(name, set())
        detected = detected_by_library.get(name, set())
        rows.append({
            'sublibrary': name, 'status': result.status, 'guide_arm': has_arm,
            'basis': 'detected_guide' if not step4.legacy or step4.paths['cell_guides'].is_file()
            else 'legacy_assignment_table',
            'n_gex': _number(observed.get('n_gex')), 'n_grna': _number(observed.get('n_grna')),
            # Fields of the retired share rule, recorded and no longer judged (DESIGN.md
            # 18.6 item 8; `old_fields_judged` is False): `share`, `chance` and
            # `chance_corrected_share` (= `e_gex`) are shares of the GEX cells;
            # `e_judged` is the one of `e_gex` and `e_grna` that rule followed.
            # A row whose check did not run (status `skipped`) holds NaN.
            'overlap': _number(observed.get('overlap')), 'share': _number(observed.get('share')),
            'chance': _number(observed.get('chance')),
            'chance_corrected_share': _number(observed.get('chance_corrected_share')),
            'expected_overlap_by_chance': _number(observed.get('expected_overlap_by_chance')),
            'e_gex': _number(observed.get('e_gex')), 'chance_gex': _number(observed.get('chance_gex')),
            'n_ranked': _number(observed.get('n_ranked')),
            'overlap_ranked': _number(observed.get('overlap_ranked')),
            'share_grna': _number(observed.get('share_grna')),
            'chance_grna': _number(observed.get('chance_grna')), 'e_grna': _number(observed.get('e_grna')),
            'e_grna_used': bool(observed.get('e_grna_used', False)),
            'e_judged': _number(observed.get('e_judged')), 'judged_on': str(observed.get('judged_on', '')),
            'min_barcodes': _number(observed.get('min_barcodes')),
            # How the guide barcodes were ranked ('' when the check did not run) and the
            # B4 levels in force at this Step 5 run (DESIGN.md 18.2 item 6).
            'ranking': str(observed.get('ranking', '')),
            'min_overlap_fraction': float(plan.auto_detect['min_overlap_fraction']),
            'min_arm_overlap': float(plan.auto_detect['min_arm_overlap']),
            'allow_small_input': bool(plan.auto_detect['allow_small_input']),
            'message': str(result.message),
            'barcodes_with_guide_umi': len(umi), 'guide_umi_barcodes_not_called': len(umi - cells),
            'barcodes_with_detected_guide': len(detected), 'detected_guide_barcodes_not_called': len(detected - cells),
            # DESIGN.md 18.6 item 8: the pairing rule's scalar fields (the decision follows these).
            **_b4_pairing_columns(observed, plan),
        })
        print(f"     guide barcodes outside the cell set: {len(umi - cells):,} with a guide UMI, "
              f"{len(detected - cells):,} with a detected guide")
        if blocked:
            # The stop's one ERROR line is the Step5Error below (message and remedy);
            # the `[B4]` status line above is not repeated as a second ERROR line.
            errors.append(f"{name}: {result.status}: {result.message} (remedy: {result.remedy})")
        elif result.status == 'insufficient':
            # DESIGN.md 18.4 item 2: `insufficient` is a warning only under allow_small_input.
            sets = observed.get('sets') or {}
            print(f"     WARNING: {name}: the pairing of the GEX and guide arms could not be verified "
                  f"({_number(observed.get('n_gex')):.0f} GEX cells; "
                  + "; ".join(f"set {key}: {sets[key]['n_b']} barcodes, {sets[key]['overlap']} shared"
                              for key in ('D', 'R') if key in sets)
                  + f"; reason {observed.get('insufficient_reason')}); continuing because "
                  "auto_detect.allow_small_input is set")
    table = pd.DataFrame(rows)
    table.index = pd.Index([str(i) for i in range(len(table))], dtype=object)
    if errors:
        raise Step5Error('check B4 (GEX cells against barcodes with a detected guide) failed: '
                         + '; '.join(errors))
    return table


# ---------------------------------------------------------------------------
# Barcode evidence
# ---------------------------------------------------------------------------


def _read_ledger(path):
    header = pd.read_csv(path, nrows=0).columns
    columns = [column for column in ('bc_wells', 'pair_id', 'umi_count', 'umi_count_r2') if column in header]
    ledger = pd.read_csv(path, usecols=columns, keep_default_na=False,
                         dtype={'bc_wells': str, 'pair_id': str})
    return ledger


def build_evidence(plan, adata, layouts, step4, qc_by_library, guides, run_token, skip_keys=()):
    """Evidence tables of the sublibraries with a guide arm, written to staging names.

    `skip_keys`: object row names that are not cell keys (the renamed copies
    of duplicated keys under --allow-duplicate-keys). They are left out; the
    first copy of each duplicated key keeps its name and is labelled `cell`.
    Returns `(staged [(staging, final)], uns record, warnings)`.
    """
    comparison = [name for name in plan.libraries if name in step4.guide_libraries]
    ledger = _read_ledger(step4.paths['counts'])
    split = _prefix_library(plan, ledger['bc_wells'].unique())
    ledger['library'] = ledger['bc_wells'].map({key: value[0] for key, value in split.items()})
    ledger['key'] = ledger['bc_wells'].map({key: value[1] for key, value in split.items()})
    detected_split = _prefix_library(plan, guides['bc_wells'].unique()) if len(guides) else {}
    detected_counts = guides.groupby('bc_wells')['grna_name'].nunique() if len(guides) else pd.Series(dtype=int)
    detected_by_library = {name: {} for name in comparison}
    for key, count in detected_counts.items():
        library, base = detected_split[key]
        if library in detected_by_library:
            detected_by_library[library][base] = int(count)
    called_by_library = {name: set() for name in comparison}
    skip_keys = set(map(str, skip_keys))
    skipped = 0
    for key, library in zip(adata.obs_names, adata.obs['sublibrary'].astype(object)):
        if str(key) in skip_keys:
            skipped += 1
            continue
        if library in called_by_library:
            called_by_library[library].add(barcode_layout.split_prefixed_key(str(key))[1])
    if skipped:
        print(f"     {skipped:,} renamed duplicate rows (--allow-duplicate-keys) left out of the evidence tables")

    cells = {}
    for name in comparison:
        rows = ledger.loc[ledger['library'] == name]
        rows = rows.loc[rows['key'].isin(called_by_library[name])]
        tops = barcode_evidence.top_constructs(rows) if len(rows) else barcode_evidence.top_constructs(
            pd.DataFrame({'key': pd.Series(dtype=object), 'umi_count': pd.Series(dtype='int64')}))
        winds = {key: tuple(layouts[name].parse_cell_key(key)) for key in called_by_library[name]}
        cells[name] = barcode_evidence.SublibraryCells(
            sublibrary=name, n_called=len(called_by_library[name]),
            barcode_space=layouts[name].barcode_space(),
            matchable=barcode_evidence.matchable_cells(winds, tops))

    staged, summaries, warnings = [], [], []
    plan.evidence_dir.mkdir(parents=True, exist_ok=True)
    for name in comparison:
        counts_path = library_process_dir(plan, name) / COUNTS_TABLE_NAME
        if not counts_path.is_file():
            raise Step5Error(f"library {name}: {counts_path} is missing; rerun Step 1a counting")
        counts = pd.read_csv(counts_path, usecols=['bc_wells', 'tscp_count'], dtype={'bc_wells': str},
                             keep_default_na=False)
        counts = pd.Series(counts['tscp_count'].to_numpy(dtype=np.int64),
                           index=pd.Index(counts['bc_wells'].to_numpy(dtype=object), dtype=object))
        records = (qc_by_library.get(name) or {}).get('cell_calling') or []
        thresholds = {str(record['sample']): (int(record['threshold']) if record.get('ok')
                                              and record.get('threshold') is not None else None)
                      for record in records}
        input_min = int(records[0].get('input_min_tscp') or 1) if records else 1
        rows = ledger.loc[ledger['library'] == name, [c for c in ('key', 'pair_id', 'umi_count', 'umi_count_r2')
                                                       if c in ledger.columns]]
        try:
            result = barcode_evidence.classify_sublibrary(
                sublibrary=name, layout=layouts[name], counts=counts, ledger=rows,
                detected=detected_by_library[name], called=called_by_library[name], thresholds=thresholds,
                input_min_tscp=input_min, others={other: cells[other] for other in comparison if other != name},
                comparison_set=comparison)
        except barcode_evidence.EvidenceError as error:
            raise Step5Error(str(error)) from None
        final = plan.evidence_dir / f'{name}.tsv.gz'
        staging = plan.evidence_dir / f'.{name}.tsv.gz.{run_token}.staging'
        barcode_evidence.write_table(staging, result)
        staged.append((staging, final))
        summary = result.summary
        counts_by_class = summary['class_counts']
        print(f"  Evidence {name}: " + ', '.join(f"{cls} {counts_by_class[cls]:,}" for cls in barcode_evidence.CLASSES))
        print(f"     chance: copies {summary['chance'][barcode_evidence.COPY]:.1f}, neighbours "
              f"{summary['chance'][barcode_evidence.NEIGHBOUR]:.1f}; neighbours by round (observed/chance) "
              + ', '.join(f"R{rnd} {summary['neighbours_by_round'][rnd]}/{summary['chance']['neighbour_by_round'][rnd]:.1f}"
                          for rnd in ('1', '2', '3')))
        row = {'sublibrary': name, 'path': os.path.relpath(final, plan.final_path.parent),
               'file_sha256': grna_io.file_sha256(staging), 'content_sha256': grna_io.content_sha256(staging),
               'n_rows': summary['n_rows'], 'n_called': summary['n_called'],
               'n_matchable_cells': summary['n_matchable_cells']}
        for cls in barcode_evidence.CLASSES:
            row[f'n_{cls}'] = counts_by_class[cls]
            row[f'n_{cls}_outside_sample_wells'] = summary['class_counts_outside_sample_wells'][cls]
        row['chance_copy_other_sublibrary'] = summary['chance'][barcode_evidence.COPY]
        row['chance_neighbour_one_round'] = summary['chance'][barcode_evidence.NEIGHBOUR]
        for rnd in ('1', '2', '3'):
            row[f'neighbours_round{rnd}'] = summary['neighbours_by_round'][rnd]
            row[f'chance_neighbours_round{rnd}'] = summary['chance']['neighbour_by_round'][rnd]
        row['guide_not_called_fraction'] = _number(summary['guide_not_called_fraction'])
        row['copy_fraction'] = _number(summary['copy_fraction'])
        row['barcodes_with_guide_umi_not_called'] = summary['barcodes_with_guide_umi_not_called']
        row['barcodes_with_detected_guide_not_called'] = summary['barcodes_with_detected_guide_not_called']
        summaries.append(row)
        warnings += barcode_evidence.evidence_warnings(summary, plan.auto_detect)
    table = pd.DataFrame(summaries)
    table.index = pd.Index([str(i) for i in range(len(table))], dtype=object)
    record = {'version': 1, 'built': True, 'reason': '', 'format': barcode_evidence.TABLE_FORMAT,
              'comparison_set': list(comparison), 'summary': table}
    return staged, record, warnings


# ---------------------------------------------------------------------------
# Metadata
# ---------------------------------------------------------------------------


def _h5_safe(value):
    """Plain values for HDF5: None becomes '' (HDF5 has no null), tuples lists."""
    if value is None:
        return ''
    if isinstance(value, dict):
        return {str(key): _h5_safe(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_h5_safe(item) for item in value]
    if isinstance(value, np.generic):
        return value.item()
    return value


def library_info_table(cfg):
    """`uns['library_info']`: `libraries[]` as a table of strings (nested values as JSON)."""
    rows = []
    for entry in cfg['libraries']:
        rows.append({str(key): (value if isinstance(value, str) else
                                '' if value is None else json.dumps(value, sort_keys=True, default=str))
                     for key, value in entry.items()})
    table = pd.DataFrame(rows).fillna('')
    table.index = pd.Index([str(i) for i in range(len(table))], dtype=object)
    return table


def pipeline_metadata(plan, alignment_options, layouts, vintage, schema_options, style, genomes, overrides):
    cfg = plan.cfg
    alignment_cfg = cfg.get('gex_alignment', {}) or {}
    matching = cfg.get('grna_matching') or {}
    structure = cfg.get('grna_structure') or {}
    layout_summary = {}
    for name in plan.libraries:
        layout = layouts[name]
        layout_summary[name] = {
            'whitelist_identity': layout.whitelist_identity,
            'layout_identity': layout.layout_identity or '',
            **{f'round{rnd}_sets': list(layout.rounds[rnd].set_ids) for rnd in (1, 2, 3)},
            'excluded_round1_wells': [layout.well_label(1, wind) for wind in sorted(layout.excluded_round1_winds())],
        }
    metadata = {
        'analysis_name': cfg.get('analysis_name', ''),
        'gex_alignment_backend': alignment_cfg.get('backend', 'star'),
        'gex_umi_correction': alignment_cfg.get('umi_correction', 'parse'),
        'gex_gene_assignment': alignment_options['gene_assignment'],
        'gex_output_level': alignment_options['output_level'],
        'gex_max_genes_per_molecule': gex_alignment.gene_cap(alignment_options),
        'gene_name_style': style,
        'genome': genomes,
        'output_vintage': vintage,
        'barcode_layout': layout_summary,
        'guide_assignment_threshold': schema_options['min_umi_threshold'],
        'max_lev_dist_grna': matching.get('max_lev_dist', -1),
        'max_lev_dist_ibar': matching.get('max_lev_dist_ibar', -1),
        'grna_lengths': structure.get('grna_lengths', []),
        'ibar_length': structure.get('ibar_length', -1),
        'n_libraries': len(plan.libraries),
        'library_names': list(plan.libraries),
        'guide_call_source': plan.final_source,
        'combined_source_used_for_final_calls': plan.combined_calls,
        'gex_identity_namespace': plan.gex_namespace,
        'legacy_step4': bool(overrides.legacy_step4),
        'step5_overrides': list(overrides.used),
    }
    splitpipe = cfg.get('splitpipe')
    if isinstance(splitpipe, dict):
        # Legacy config: kept for readers of old objects; the whitelist identity is authoritative.
        for key in ('kit', 'chemistry'):
            if key in splitpipe:
                metadata[key] = splitpipe[key]
    return _h5_safe(metadata)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description="Build combined AnnData with GEX + gRNA data")
    parser.add_argument("--config", required=True, help="Path to config.yaml")
    parser.add_argument('--destination', type=Path,
                        help='Write a standalone copy (a new .h5ad file) without replacing the configured output')
    parser.add_argument('--legacy-step4', action='store_true',
                        help='Accept a Step 4 product made before Step 4 wrote records; recorded in the object')
    for name, (flag, what) in OVERRIDE_FLAGS.items():
        parser.add_argument(flag, dest=name, action='store_true',
                            help=f'Continue when {what}; recorded in the object')
    args = parser.parse_args(argv)
    if args.destination is not None and (args.destination.exists() or args.destination.suffix != '.h5ad'):
        parser.error('--destination must be a new .h5ad file')
    return args


def main(argv=None):
    args = parse_args(argv)
    overrides = Overrides(legacy_step4=args.legacy_step4,
                          **{name: getattr(args, name) for name in OVERRIDE_FLAGS})
    cfg = load_config(args.config)
    plan = resolve_plan(cfg, args.config, args.destination)
    alignment_options = gex_alignment.backend_options(cfg)
    policy = None
    relaxed = None
    if 'relaxed_structure' in (cfg.get('grna_structure') or {}):
        try:
            from scripts import relaxed_structure as relaxed
        except ModuleNotFoundError:
            import relaxed_structure as relaxed

    # The record is removed just before the object is replaced (`_finish`) and
    # written last: a run refused by a check leaves the previous object and its
    # record together, and no record certifies a partial rebuild.
    previous_record = plan.record_path.read_text() if plan.record_path.is_file() else None
    ad = _anndata()

    print(f"\n{'='*60}\n  Step 5: Build Combined AnnData\n{'='*60}")
    vintage = validate_gex(plan)
    layouts = {name: barcode_layout.layout_from_run_definition(library_process_dir(plan, name), cfg)
               for name in plan.libraries}
    detection, identities, calibrations = detection_table(plan, vintage)
    check_inputs_distinct(plan, identities, calibrations)
    step4 = read_step4(plan, overrides)
    order = check_sublibrary_order(plan, step4)
    stamps = check_stamps(plan, layouts, vintage, step4, overrides)
    if relaxed is not None:
        policy = (relaxed.load(cfg, pd.read_csv(cfg['paths']['grna_reference'], keep_default_na=False))
                  if relaxed.active(cfg) else None)
        validate_relaxed_assignments(plan, cfg, relaxed, policy)

    # --- 1. GEX cells ---
    print("\n  1. Loading combined GEX AnnData files per sample...")
    loaded = []
    for sample, members in plan.sample_libraries.items():
        info = [(plan.positions[name], {'sublibrary_name': name}) for name in members]
        sample_adata = load_sample_gex(plan.output_dir, sample, info, anndata_module=ad, overrides=overrides,
                                       layouts=layouts)
        if sample_adata is not None:
            loaded.append((sample, sample_adata))
    if not loaded:
        raise Step5Error(f"no GEX AnnData found for any sample under {plan.output_dir / 'gex_combined'}")
    check_gene_tables(loaded)
    adata = ad.concat([item for _, item in loaded], join='outer', merge='same', index_unique=None)
    del loaded
    renamed_duplicates = set()
    if not adata.obs_names.is_unique:
        overrides.stop_or_record('allow_duplicate_keys',
                                 f"{int(adata.obs_names.duplicated().sum())} duplicate cell keys after concatenation")
        repeated = np.asarray(adata.obs_names.duplicated())
        adata.obs_names_make_unique()
        # The first copy keeps the key; the renamed copies (`<key>-1`, ...) are no cell keys.
        renamed_duplicates = set(map(str, np.asarray(adata.obs_names)[repeated]))
    for name in plan.libraries:
        n = int((adata.obs['sublibrary'].astype(object) == name).sum())
        if n == 0:
            overrides.stop_or_record('allow_library_without_cells',
                                     f"configured sublibrary {name} has no GEX-called cells")
    style, genomes = apply_gene_names(adata, plan.gene_names)
    drop_nonschema_var_columns(adata)
    print(f"     Combined Shape: {adata.n_obs:,} cells x {adata.n_vars:,} genes (gene names: {style})")

    qc_by_library = read_cell_calling(plan, vintage)
    if qc_by_library:
        adata.uns['cell_calling'] = cell_calling_table(qc_by_library)
    loading = cell_loading_table(plan, vintage)
    if loading is not None:
        adata.uns['cell_loading'] = loading
    # DESIGN.md 18.4 item 8: legacy Step 5 keeps cells of excluded wells; count and record them.
    legacy_excluded = legacy_cells_in_excluded_wells(plan, adata, layouts, vintage, renamed_duplicates)
    if legacy_excluded is not None:
        detection['legacy_cells_in_excluded_wells'] = [int(legacy_excluded[str(name)])
                                                       for name in detection['library']]
    adata.uns['barcode_detection'] = detection
    adata.uns['guide_layout_detection'] = guide_layout_table(plan)

    # --- 2. Guide calls and counts ---
    print("\n  2. Loading Step 4 products...")
    paths = step4.paths
    if not paths['assignment'].exists():
        raise Step5Error(f"Assignment file not found: {paths['assignment']}; run Step 4 ({plan.final_source})")
    assign_df = read_assignment(paths['assignment'])
    guide_matrix, guide_barcodes, guide_names = _read_guide_product(paths, required=True)
    options = guide_anndata.schema_options(step4.record, cfg.get('guide_assignment'))
    legacy_columns = attach_legacy_columns(adata, assign_df, plan.legacy_metadata)
    # Step 4 records of the sources attached beside the final calls, checked like the final one.
    optional_records = {}

    def check_optional(source):
        if source == plan.final_source:
            return step4.record    # already read and checked by read_step4
        if source not in optional_records:
            optional_records[source] = read_optional_step4(plan, source, overrides, args.legacy_step4)
        return optional_records[source]

    if plan.combined_calls and plan.legacy_metadata:
        dedicated_path = _guide_product_paths(plan.output_dir, 'dedicated', plan.gex_namespace)['assignment']
        if not dedicated_path.exists():
            raise Step5Error("Combined calls are enabled, but the dedicated comparison assignment is missing: "
                             f"{dedicated_path}")
        check_optional('dedicated')
        comparison = _assignment_comparison_table(read_assignment(dedicated_path)).add_prefix('dedicated_')
        adata.obs = adata.obs.join(comparison, how='left')
        legacy_columns += list(comparison.columns)
    aligned_matrix = _attach_guide_matrix(adata, guide_matrix, guide_barcodes, guide_names, source='final',
                                          min_umi=options['min_umi_threshold'], assignment=assign_df)
    optional_sources = []
    if plan.combined_calls:
        optional_sources.extend(('dedicated', 'gex'))
        if plan.legacy_metadata:
            optional_sources.append('combined')
    elif plan.step1c_enabled:
        optional_sources.append('gex')
    for source in optional_sources:
        source_paths = _guide_product_paths(plan.output_dir, source, plan.gex_namespace)
        required = source != 'gex' or plan.combined_calls
        if not required and not all(source_paths[key].exists() for key in ('matrix', 'barcodes', 'guides')):
            print(f"     WARNING: Optional {source} guide matrix not found")
            continue
        check_optional(source)    # before the files are read: a changed file stops with the record's message
        product = _read_guide_product(source_paths, required=required)
        _attach_guide_matrix(adata, *product, source=source, min_umi=options['min_umi_threshold'],
                             assignment=read_assignment(source_paths['assignment']))

    cache = paths['counts']
    evidence, cache_totals, totals_r2 = summarize_cache(cache, adata.obs_names, guide_names, r2=True)
    reference = (pd.DataFrame(policy['design_contract']['rows']) if policy is not None else
                 pd.read_csv(cfg['paths']['grna_reference'], keep_default_na=False, dtype={'grna_name': str}))
    cache_relative = os.path.relpath(cache.resolve(), plan.final_path.resolve().parent)
    attach_contract(adata, aligned_matrix, adata.obsm['gRNA_assignment'], evidence, assign_df,
                    reference, cache, options, plan.final_source, optional_sources, cache_relative, cache_totals)
    adata.uns['grna_schema']['primary_call_path'] = os.path.relpath(paths['assignment'].resolve(),
                                                                    plan.final_path.resolve().parent)

    # --- 3. Guide-first record (D14) ---
    have_tables = paths['cell_guides'].is_file() and paths['cell_constructs'].is_file()
    if not have_tables and not step4.legacy:
        raise Step5Error(f"Step 4 tables {paths['cell_guides']} / {paths['cell_constructs']} are missing; rerun Step 4")
    guides = guide_anndata.read_guide_table(paths['cell_guides']) if have_tables else None
    if have_tables:
        constructs = guide_anndata.read_construct_table(paths['cell_constructs'])
        summary = guide_anndata.cell_guide_summary(guides, constructs, adata.obs_names)
        for column in summary.columns:
            adata.obs[column] = summary[column].to_numpy()
        adata.uns['grna_cell_constructs'] = guide_anndata.cell_construct_table(constructs, adata.obs_names)
    # iBAR UMI counts of single-guide iBAR runs (information only; present only
    # when Step 4 wrote them into the guide table).
    ibar_umis = None
    if have_tables and not options['dual_guide_counting_mode']:
        ibar_obs = guide_anndata.cell_ibar_summary(guides, adata.obs_names)
        if ibar_obs is not None:
            for column in ibar_obs.columns:
                adata.obs[column] = ibar_obs[column].to_numpy()
            ibar_umis = guide_anndata.ibar_umis_record(guides, adata.obs_names)
    if paths['matrix_r2'].is_file():
        r2 = _read_guide_product({'matrix': paths['matrix_r2'], 'barcodes': paths['barcodes'],
                                  'guides': paths['guides']})
        adata.obsm['gRNA_counts_r2'] = _align_guide_matrix(r2[0], r2[1], list(adata.obs.index)).astype(np.int64)
    elif not step4.legacy:
        raise Step5Error(f"Step 4 matrix {paths['matrix_r2']} is missing; rerun Step 4")
    if totals_r2 is not None:
        adata.obs['grna_observed_umis_r2'] = totals_r2
    adata.uns['grna_calls'] = guide_anndata.calls_record(
        step4.record, legacy_step4=step4.legacy,
        guides_path=paths['cell_guides'] if have_tables else None,
        constructs_path=paths['cell_constructs'] if have_tables else None,
        base_dir=plan.final_path.parent, record_path=step4.record_path,
        deprecated_columns=legacy_columns,
        config_options=dict(cfg.get('guide_assignment') or {}, compat=plan.guide_options['grna_matching_compat']),
        r2_layer_present='gRNA_counts_r2' in adata.obsm)
    if ibar_umis is not None:
        adata.uns['grna_calls']['ibar_umis'] = ibar_umis
    print(f"     gRNA_counts shape: {aligned_matrix.shape}, non-zero entries {aligned_matrix.nnz:,}")

    # --- 4. Check B4 ---
    print("\n  4. Check B4 (arm overlap on detected guides)...")
    if have_tables:
        grna_keys = set(guides['bc_wells'])
    else:
        grna_keys = set(assign_df['bc_wells'].dropna().astype(str))
    # Guide UMIs of every barcode of the count matrix (row sums) rank the guide barcodes of set R.
    guide_umis = dict(zip(map(str, guide_barcodes),
                          np.asarray(guide_matrix.sum(axis=1)).ravel().astype(np.int64).tolist()))
    adata.uns['grna_arm_overlap'] = arm_overlap(
        plan, adata, layouts, step4, grna_keys, guide_barcodes,
        allow_library_without_cells=overrides.allow_library_without_cells, skip_keys=renamed_duplicates,
        guide_umis=guide_umis, cell_bounds=library_cell_bounds(plan, layouts, qc_by_library))

    # --- 5. Barcode evidence ---
    print("\n  5. Barcode evidence labels...")
    token = secrets.token_hex(6)
    staged, warnings = [], []
    if vintage != gex_alignment.NATIVE or not have_tables:
        reason = ('output directory made by the old pipeline (legacy GEX vintage)' if vintage != gex_alignment.NATIVE
                  else 'Step 4 product without the guide table (--legacy-step4)')
        print(f"     Evidence tables not built: {reason}")
        adata.uns['barcode_evidence'] = {'version': 1, 'built': False, 'reason': reason,
                                         'format': barcode_evidence.TABLE_FORMAT, 'comparison_set': []}
    else:
        try:
            staged, record, warnings = build_evidence(plan, adata, layouts, step4, qc_by_library, guides, token,
                                                      skip_keys=renamed_duplicates)
        except BaseException:
            _discard_staging(plan, token)
            raise
        adata.uns['barcode_evidence'] = record
    try:
        archive = _finish(plan, adata, args, cfg, alignment_options, layouts, vintage, options, style, genomes,
                          overrides, order, stamps, qc_by_library, warnings, staged, previous_record)
    except BaseException:
        _discard_staging(plan, token)
        raise
    outputs = {'object': plan.final_path}
    outputs.update({f'evidence_{final.name[:-len(".tsv.gz")]}': final for _, final in staged})
    gex_marker = plan.output_dir / 'gex_combined' / gex_alignment.completion_name(alignment_options)
    grna_io.write_step_record(
        plan.record_path, step='step5', library=None,
        settings={'source': plan.final_source, 'gene_names': style, 'output_vintage': vintage,
                  'legacy_step4': step4.legacy, 'overrides': list(overrides.used)},
        inputs={'step4_record': ({'path': str(step4.record_path), 'file_sha256': grna_io.file_sha256(step4.record_path)}
                                 if step4.record is not None else None),
                'gex_combined_marker': ({'path': str(gex_marker), 'file_sha256': grna_io.file_sha256(gex_marker)}
                                        if gex_marker.is_file() else None),
                'optional_step4_records': {
                    source: (_record_stamp(guide_anndata.product_paths(plan.output_dir, source,
                                                                       plan.gex_namespace)['record'], record)
                             if record is not None else None)
                    for source, record in sorted(optional_records.items())},
                'cell_calling_qc': {name: grna_io.file_sha256(library_process_dir(plan, name) / CELL_CALLING_QC_NAME)
                                    for name in qc_by_library}},
        outputs=outputs, extra={
            'archive': str(archive) if archive else None,
            # Thresholds in force (DESIGN.md 18.2 item 6): this run's config, and the
            # union over each library's Step 1a records (uns['barcode_detection']).
            'auto_detect_overrides': pipeline_config.auto_detect_overrides(cfg),
            **({} if ibar_umis is None else {'ibar_umis': guide_anndata.ibar_umis_json(ibar_umis)}),
            'step1a_auto_detect_overrides': {
                str(row['library']): json.loads(row['auto_detect_overrides'])
                for _, row in detection.iterrows()},
            # DESIGN.md 18.4 item 8 (legacy vintage only).
            **({} if legacy_excluded is None else {'legacy_cells_in_excluded_wells': legacy_excluded})})
    print(f"     Saved: {plan.final_path}")
    if archive:
        print(f"     Previous object and evidence tables archived in {archive}")
    print(f"\n{'='*60}\n  Combined AnnData Summary\n{'='*60}")
    print(f"  GEX: {adata.n_vars:,} genes; gRNA: {len(guide_names)} guides; cells: {adata.n_obs:,}")
    if 'grna_n_guides_detected' in adata.obs:
        detected = adata.obs['grna_n_guides_detected'].to_numpy() > 0
        print(f"  Cells with a detected guide: {int(detected.sum()):,} ({detected.mean()*100 if len(detected) else 0:.1f}%)")
    assigned = adata.obs['grna_primary_n_guides'].to_numpy() > 0
    print(f"  Cells with primary gRNA calls: {int(assigned.sum()):,}")
    print(f"\n  Output: {plan.final_path}\n{'='*60}")
    return 0


def _record_stamp(path, record):
    """Path, file hash and body hash of a Step 4 record read by this run."""
    return {'path': str(path), 'file_sha256': grna_io.file_sha256(path),
            'record_sha256': record.get('record_sha256')}


def _discard_staging(plan, token):
    if plan.evidence_dir.is_dir():
        for path in plan.evidence_dir.glob(f'.*.{token}.staging'):
            path.unlink(missing_ok=True)


def _finish(plan, adata, args, cfg, alignment_options, layouts, vintage, options, style, genomes, overrides,
            order, stamps, qc_by_library, warnings, staged, previous_record):
    """Warnings, metadata, the string helper and the replacement of the object."""
    if qc_by_library:
        records = [record for qc in qc_by_library.values() for record in qc.get('cell_calling') or []]
        warnings += barcode_evidence.rule_disagreement_warnings(records, plan.auto_detect['cell_rule_disagreement'])
    for warning in warnings:
        print(f"  WARNING: {warning['message']}")
    adata.uns['barcode_evidence']['warnings'] = [warning['message'] for warning in warnings]

    # --- 6. Metadata ---
    adata.uns['ccperturbseq_pipeline'] = pipeline_metadata(plan, alignment_options, layouts, vintage, options,
                                                           style, genomes, overrides)
    adata.uns['ccperturbseq_pipeline']['sublibrary_order'] = json.dumps(order, sort_keys=True)
    adata.uns['ccperturbseq_pipeline']['grna_arm_stamps'] = json.dumps(stamps, sort_keys=True)
    adata.uns['library_info'] = library_info_table(cfg)
    try:
        from scripts.guide_design import enabled
    except ModuleNotFoundError:
        from guide_design import enabled
    if (cfg.get('grna_structure') or {}).get('relaxed_structure', False) is not False:
        attach_recovery_metadata(adata, plan.output_dir, cfg['libraries'], plan.gex_namespace, compact=True,
                                 sources=plan.recovery_sources)
    elif (cfg.get('grna_recovery') or {}).get('mode', 'off') not in ('off', False):
        attach_recovery_metadata(adata, plan.output_dir, cfg['libraries'], plan.gex_namespace,
                                 compact=not plan.legacy_metadata, sources=plan.recovery_sources)
    design_metadata = load_design_metadata(plan.output_dir, cfg['libraries']) if enabled(cfg) else {}
    if design_metadata:
        adata.uns['guide_design'] = design_metadata
    annotation_path = plan.output_dir / 'grna_assignment' / 'guide_annotations.csv'
    if annotation_path.is_file():
        annotations = pd.read_csv(annotation_path, keep_default_na=False)
        adata.uns['guide_annotations'] = {column: annotations[column].tolist() for column in annotations}

    # --- 7. Save ---
    print("\n  7. Saving combined AnnData...")
    guide_anndata.plain_strings(adata)
    retire = []
    if plan.evidence_dir.is_dir():
        finals = {final for _, final in staged}
        retire = [path for path in sorted(plan.evidence_dir.glob('*.tsv.gz')) if path not in finals]
    plan.final_path.parent.mkdir(parents=True, exist_ok=True)
    # Every check has passed: the record goes now, before the object is replaced,
    # and comes back if the replacement fails (write_anndata then restores the
    # previous object and evidence tables, which the record describes).
    grna_io.remove_step_record(plan.record_path)
    try:
        archive = grna_restart.write_anndata(
            adata, plan.final_path,
            writer=lambda obj, path: obj.write_h5ad(path, convert_strings_to_categoricals=False),
            staged=staged, retire=retire,
            archive_files={plan.record_path.name: previous_record} if previous_record else None)
    except BaseException:
        if previous_record is not None and not plan.record_path.exists():
            _restore_text(plan.record_path, previous_record)
        raise
    return archive


def _restore_text(path, text):
    """Write `text` to `path` through a temporary name and one rename."""
    temporary = path.with_name(f'.{path.name}.{secrets.token_hex(6)}.restore')
    try:
        temporary.write_text(text)
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (Step5Error, pipeline_config.ConfigError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(1)
