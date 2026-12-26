#!/usr/bin/env python3
"""
Step 4: Cell-level gRNA assignment.

Collapses read-level gRNA matches (from Step 3) to per-barcode guide counts,
detects guides and annotates constructs
(`.agents/dev/native_gex_v3/cell_calling/BARCODE_TO_CELL_DESIGN.md`, B2C,
sections 4.1-4.5; `.agents/dev/native_gex_v3/DESIGN.md` sections 9 and 18).

* Counting. Every UMI collapse goes through `scripts/guide_umi.py` (one-hop
  rule, ties by UMI sequence). The ledger (`grna_umi_counts.csv.gz`) keeps
  every group, sorted by group key, with `umi_count`, `umi_count_r2` (UMIs of
  at least two reads), `umi_count_raw` and `read_count`; the last two always
  describe all reads.
* Detection. `guide_assignment.min_reads_per_umi` (1 or 2) selects
  `umi_count` or `umi_count_r2` for detection only; each mode's assignment
  function receives the selected count with zero-count groups left out.
  Guide detection and construct annotation are in `scripts/guide_calls.py`;
  the mode's existing assignment table is still written and is checked
  against the new tables.
* Records. Step 4 verifies the per-library step record of every Step 3 (or
  Step 1c) match file it reads, refuses mixed `grna_matching.compat` values,
  and writes its own record (`grna_<source>.record.json`, schema
  `csm-grna-step-record`) last, in every mode. `--legacy-step3` accepts match
  files made before records existed (recorded as `compat: v2_1`).
* The per-cell sample is the layout's sample of the barcode's Round-1 well
  (`barcode_layout.sample_for_round1_wind`), empty for excluded wells.

Usage:
  python scripts/04_assign_grna_to_cells.py --config config.yaml
"""

import argparse
import io
import json
import os
import sys
import zlib
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml
from scipy import sparse

try:
    from scripts.guide_design import assign_cells, compile_design, eligible_assignments, enabled
except ModuleNotFoundError:
    from guide_design import assign_cells, compile_design, eligible_assignments, enabled

try:
    import scripts.barcode_layout as barcode_layout
    import scripts.grna_io as grna_io
    import scripts.guide_calls as guide_calls
    import scripts.guide_umi as guide_umi
    import scripts.pipeline_config as pipeline_config
except ModuleNotFoundError as _error:
    if _error.name not in ('scripts', 'scripts.barcode_layout', 'scripts.grna_io',
                           'scripts.guide_calls', 'scripts.guide_umi',
                           'scripts.pipeline_config'):
        raise
    import barcode_layout
    import grna_io
    import guide_calls
    import guide_umi
    import pipeline_config


# Per-library step record beside a match file (written by Step 3 and Step 1c);
# the name is owned by grna_io.
MATCH_RECORD_SUFFIX = grna_io.MATCH_RECORD_SUFFIX
# The collapse rule of scripts/guide_umi.py, as stored in the Step 4 record.
COLLAPSE_RULE = 'guide_umi one-hop: rank by reads desc, ties by UMI asc; parent >= 2*child - 1'
LEGACY_STEP3_COMPAT = 'v2_1'


def load_config(config_path):
    """The config, validated by `pipeline_config.load_config` (errors name the key)."""
    return pipeline_config.load_config(config_path)


def _resolve_match_path(output_dir, lib_name):
    """The Step 3 match file of a library (`.tsv.gz` only), or None."""
    path = os.path.join(output_dir, 'grna_matches', f"{lib_name}_grna_matches.tsv.gz")
    return path if os.path.exists(path) else None


def _resolve_gex_match_path(output_dir, namespace, lib_name):
    """The Step 1c match file of a library (`.tsv.gz` only), or None."""
    path = os.path.join(output_dir, namespace, 'grna_matches', f"{lib_name}_grna_matches.tsv.gz")
    return path if os.path.exists(path) else None


def _has_guide_arm(lib):
    """A library has a dedicated guide arm when its gRNA FASTQs are configured
    (`libraries[].grna_prefix` or `grna_fastqs`; the rule of Step 3)."""
    return bool(lib.get('grna_prefix') or lib.get('grna_fastqs'))


def _read_match_header(path):
    return pd.read_csv(path, sep='\t', nrows=0, keep_default_na=False).columns


def _structure_detail(row):
    raw = getattr(row, 'structure_correction', '')
    return json.loads(raw) if isinstance(raw, str) and raw else {}


def _recovery_fingerprint(row):
    return _structure_detail(row).get('policy', getattr(row, 'recovery_policy_fingerprint', ''))


def _recovery_flag(row):
    if hasattr(row, 'structure_correction'):
        detail = _structure_detail(row)
        return {'intact': 2, 'shortened_only': 4, 'uncertain': 8}.get(detail.get('length'), 1)
    if getattr(row, 'recovery_class', 'baseline') == 'baseline':
        return 1
    length = getattr(row, 'recovery_length_state', 'uncertain')
    return {'intact': 2, 'shortened_only': 4, 'uncertain': 8}.get(length, 8)


def _recovery_counts(flags, cluster_map):
    """Annotate the same UMI clusters used for counts; never split by evidence."""
    clusters = defaultdict(int)
    for umi, root in cluster_map.items():
        clusters[root] |= flags.get(umi, 1)
    return {
        'recovery_umi_baseline_only': sum(value == 1 for value in clusters.values()),
        'recovery_umi_rescue_only': sum(not (value & 1) for value in clusters.values()),
        'recovery_umi_mixed': sum(bool(value & 1) and value != 1 for value in clusters.values()),
        'recovery_umi_shortened_only': sum(value == 4 for value in clusters.values()),
        'recovery_umi_length_uncertain': sum(bool(value & 8) or bool(value & 2 and value & 4) for value in clusters.values()),
    }


def _match_column_dtypes(columns):
    """Keep sparse text annotations stable across parser and reader chunks.

    Empty recovery annotations followed by JSON otherwise mix float/object
    inference. With usecols, pandas 2.2 can fail inside its dtype warning path;
    mixed identifier inference can also split one molecule across chunks.
    Numeric and boolean design fields retain their established types.
    """
    inferred = {'position', 'pair_candidate_count', 'legacy_model_eligible'}
    return {column: str for column in columns if column not in inferred}


def _collapse(umi_counts, max_umi_edits, lib_name, group_key):
    """`guide_umi.collapse_group`, with the library and group named in errors."""
    try:
        return guide_umi.collapse_group(dict(umi_counts), max_umi_edits)
    except (TypeError, ValueError) as error:
        raise ValueError(f"library {lib_name}, group {group_key}: {error}") from None


def _sorted_ledger(records, group_cols, leading_cols):
    """The ledger frame, rows sorted by group key (B2C 4.1)."""
    frame = pd.DataFrame(records)
    if frame.empty:
        return pd.DataFrame(columns=list(dict.fromkeys(leading_cols)))
    order = [c for c in leading_cols if c in frame.columns]
    frame = frame[order + [c for c in frame.columns if c not in order]]
    return frame.sort_values(list(group_cols), kind='mergesort').reset_index(drop=True)


LEDGER_COUNT_COLUMNS = ['umi_count', 'umi_count_r2', 'umi_count_raw', 'read_count',
                        'sublibrary', 'sample_name']


def _ibar_class_column(header, ibar_reference, read_cols):
    """Add `ibar_seq_corrected` to `read_cols` for the iBAR counts; its name or None.

    A match file without the column (no iBAR extracted) gives every read the
    class unmatched.
    """
    if ibar_reference is None or 'ibar_seq_corrected' not in list(header):
        return None
    if 'ibar_seq_corrected' not in read_cols:
        read_cols.append('ibar_seq_corrected')
    return 'ibar_seq_corrected'


def _ibar_read_classes(chunk, ibar_reference, ibar_column):
    """Per-read iBAR class (`guide_calls.OWN/OTHER/UNMATCHED`), or None when inactive."""
    if ibar_reference is None:
        return None
    if ibar_column is None:
        return [guide_calls.UNMATCHED] * len(chunk)
    return ibar_reference.read_classes(chunk['grna_name'].tolist(), chunk[ibar_column].tolist())


def _ibar_umi_counts(cluster_map, class_reads):
    """The three iBAR count columns of one ledger group."""
    return dict(zip(guide_calls.IBAR_COUNT_COLUMNS,
                    guide_calls.ibar_umi_classes(cluster_map, class_reads)))


def ibar_count_reference(cfg, reference_rows, compat=None):
    """`guide_calls.IbarReference` when the iBAR UMI counts apply, else None.

    They apply in single-guide mode (`guide_assignment.dual_guide_counting_mode`
    false) with an iBAR length above 0, outside `grna_matching.compat: v2_1`,
    and need reference rows with `grna_name` and `ibar_seq` (the reference
    Step 3 corrected against). The iBAR length is `grna_structure.ibar_length`
    (default 7); on the design-aware path (`guide_design.enabled`) it is the
    design's, which `guide_design.compile_design` takes from the reference, so
    there the counts apply when the reference gives at least one guide an iBAR
    (`grna_structure.ibar_length` is not read).
    """
    if (cfg.get('guide_assignment') or {}).get('dual_guide_counting_mode', False):
        return None
    design = enabled(cfg)
    if not design and not (cfg.get('grna_structure') or {}).get('ibar_length', 7):
        return None
    if compat or pipeline_config.guide_options(cfg)['grna_matching_compat']:
        return None
    if reference_rows is None:
        return None
    frame = pd.DataFrame(reference_rows)
    if not {'grna_name', 'ibar_seq'} <= set(frame.columns):
        return None
    reference = guide_calls.IbarReference(zip(frame['grna_name'], frame['ibar_seq']))
    if design and not reference.pool:
        return None          # a design without iBARs: every iBAR length is 0
    return reference


def stream_library_umi_dedup(match_path, lib_name, sample_name, sublib_index,
                             group_cols, max_umi_edits=1, min_reads_per_umi=1,
                             chunk_size=500_000, ibar_reference=None):
    """Stream one library's match file and count UMIs per group.

    Reads the .tsv.gz in chunks (text, `keep_default_na=False`, so a guide
    named `NA` stays a name), accumulates {group_key: {umi: read_count}} and
    collapses each group with `guide_umi.collapse_group`. Every group is kept;
    `min_reads_per_umi` no longer filters anything (B2C 4.1: it selects the
    detection count, which `_annotate_and_assign` applies) and is accepted
    for existing callers only. `sample_name` fills the column of the same
    name (Step 4 replaces it with the per-cell sample of the layout).
    With `ibar_reference` (a `guide_calls.IbarReference`, single-guide iBAR
    runs only) every row also gets the three `guide_calls.IBAR_COUNT_COLUMNS`
    (`_ibar_umi_counts`); the other columns are unchanged.

    Returns:
        (deduped_df, lib_stats): the ledger rows of this library sorted by
        group key, and read/UMI statistics with the reads-per-UMI
        distribution for QC plotting.
    """
    import time
    t0 = time.time()

    # Columns we actually need (skip the rest to save memory)
    needed_cols = list(dict.fromkeys([c for c in group_cols if c != 'ibar_seq_unresolved'] + ['umi']))
    if 'ibar_seq_unresolved' in group_cols and 'ibar_seq' not in needed_cols:
        needed_cols.append('ibar_seq')

    header = _read_match_header(match_path)
    compact_recovery = 'structure_correction' in header
    has_recovery = compact_recovery or 'recovery_class' in header
    if has_recovery:
        needed_cols += ['structure_correction'] if compact_recovery else ['recovery_class', 'recovery_length_state', 'recovery_policy_fingerprint']
    ibar_column = _ibar_class_column(header, ibar_reference, needed_cols)
    ibar_accum = defaultdict(dict)
    recovery_flags = defaultdict(dict)
    policy_fingerprints = set()
    # Accumulate UMI counts: {group_key_tuple: {umi_string: read_count}}
    umi_accum = defaultdict(Counter)
    total_reads = 0
    unique_cells = set()
    unique_guides = set()
    chunks_read = 0

    for chunk in pd.read_csv(match_path, sep='\t', usecols=needed_cols, keep_default_na=False,
                             chunksize=chunk_size, dtype=_match_column_dtypes(needed_cols)):
        if 'guide_unit_id' in group_cols:
            chunk = chunk.fillna('')
        total_reads += len(chunk)
        chunks_read += 1

        # Prefix the cell barcode with the sublibrary index to match split-pipe combine output
        if sublib_index is not None:
            chunk['bc_wells'] = f"{sublib_index}_" + chunk['bc_wells']

        unique_cells.update(chunk['bc_wells'].unique())
        unique_guides.update(chunk['grna_name'].unique())

        if 'ibar_seq_unresolved' in group_cols:
            chunk['ibar_seq_corrected'] = chunk['ibar_seq_corrected'].fillna('')
            chunk['ibar_seq'] = chunk['ibar_seq'].fillna('')
            unresolved_mask = chunk['ibar_seq_corrected'] == ''
            chunk['ibar_seq_unresolved'] = ''
            chunk.loc[unresolved_mask, 'ibar_seq_unresolved'] = chunk.loc[unresolved_mask, 'ibar_seq']

        classes = _ibar_read_classes(chunk, ibar_reference, ibar_column)
        # Accumulate UMI counts per group
        for position, row in enumerate(chunk.itertuples(index=False)):
            key = tuple(getattr(row, c) for c in group_cols)
            umi_accum[key][row.umi] += 1
            if classes is not None:
                ibar_accum[key].setdefault(row.umi, [0, 0, 0])[classes[position]] += 1
            if has_recovery:
                recovery_flags[key][row.umi] = recovery_flags[key].get(row.umi, 0) | _recovery_flag(row)
                if _recovery_fingerprint(row):
                    policy_fingerprints.add(_recovery_fingerprint(row))
                if len(policy_fingerprints) > 1:
                    raise ValueError('One library contains multiple frozen recovery policies')

        if chunks_read % 20 == 0:
            elapsed = time.time() - t0
            print(f"    {lib_name}: {total_reads:,} reads, "
                  f"{len(umi_accum):,} groups ({elapsed:.0f}s)")

    elapsed = time.time() - t0
    print(f"    {lib_name}: {total_reads:,} reads streamed in {elapsed:.1f}s, "
          f"{len(umi_accum):,} groups")

    # --- Reads-per-UMI distribution of exact UMIs (all reads) ---
    reads_per_umi_dist = Counter()  # {read_count_value: n_umis_with_that_count}
    total_umis_raw = 0
    for umi_counts in umi_accum.values():
        for rc in umi_counts.values():
            reads_per_umi_dist[rc] += 1
            total_umis_raw += 1

    # UMI collapse (scripts/guide_umi.py); every group is kept.
    records = []
    total_umis_after_collapse = 0
    total_umis_r2 = 0
    for group_key, umi_counts in umi_accum.items():
        cluster_map, counts = _collapse(umi_counts, max_umi_edits, lib_name, group_key)
        total_umis_after_collapse += counts.umi_count
        total_umis_r2 += counts.umi_count_r2

        row = dict(zip(group_cols, group_key))
        row['umi_count'] = counts.umi_count
        row['umi_count_r2'] = counts.umi_count_r2
        row['umi_count_raw'] = counts.umi_count_raw
        row['read_count'] = counts.read_count
        row['sublibrary'] = lib_name
        row['sample_name'] = sample_name
        if has_recovery:
            correction = _recovery_counts(recovery_flags[group_key], cluster_map)
            correction['recovery_policy_fingerprint'] = next(iter(policy_fingerprints), '')
            if compact_recovery:
                row['structure_correction'] = json.dumps(correction, separators=(',', ':'))
            else:
                row.update(correction)
        if ibar_reference is not None:
            row.update(_ibar_umi_counts(cluster_map, ibar_accum[group_key]))
        records.append(row)

    # Free the large accumulator
    del umi_accum

    deduped = _sorted_ledger(records, group_cols, list(group_cols) + LEDGER_COUNT_COLUMNS)

    lib_stats = {
        'total_reads': total_reads,
        'barcodes_with_reads': len(unique_cells),
        'unique_guides': len(unique_guides),
        'groups': len(deduped),
        'elapsed_s': time.time() - t0,
        'total_umis_raw': total_umis_raw,
        'total_umis_after_collapse': total_umis_after_collapse,
        'total_umis_r2': total_umis_r2,
        'reads_per_umi_dist': dict(reads_per_umi_dist),
    }

    # Compute sequencing saturation: 1 - unique_umis / total_reads
    if total_reads > 0:
        lib_stats['sequencing_saturation'] = round(
            1.0 - total_umis_after_collapse / total_reads, 4
        )
    else:
        lib_stats['sequencing_saturation'] = 0.0

    if max_umi_edits > 0 and len(deduped) > 0:
        collapsed = total_umis_raw - total_umis_after_collapse
        lib_stats['umis_collapsed'] = int(collapsed)
        print(f"    {lib_name}: UMI collapsing done — {collapsed:,} UMIs collapsed")

    return deduped, lib_stats


def stream_library_umi_dedup_sources(
    source_paths,
    lib_name,
    sample_name,
    sublib_index,
    group_cols,
    max_umi_edits=1,
    min_reads_per_umi=1,
    require_resolved_ibar_sources=None,
    chunk_size=500_000,
    deduplicate_shared_reads=True,
    ibar_reference=None,
):
    """Collapse read evidence from multiple sources in one UMI accumulator.

    ``source_paths`` is an ordered sequence of ``(source_name, match_path)``
    pairs. Read counts from all sources are combined *before* the collapse
    (`guide_umi.collapse_group`), so `umi_count_r2` is computed on the pooled
    reads of the group (B2C 4.5). Source-specific standalone counts (on all
    reads of that source) and union-cluster provenance are retained in the
    returned rows. Every group is kept; `min_reads_per_umi` no longer filters
    (B2C 4.1) and is accepted for existing callers only. Rows are sorted by
    group key.

    In dual/iBAR mode callers may put ``"gex"`` in
    ``require_resolved_ibar_sources``. Those rows must carry a non-empty
    ``ibar_seq_corrected`` from the ordinary Step 3 parser before they are
    eligible for the construct-aware union.

    With ``ibar_reference`` (single-guide iBAR runs) every row also gets the
    three ``guide_calls.IBAR_COUNT_COLUMNS`` over the pooled reads counted
    in ``umi_count``.
    """
    import time

    t0 = time.time()
    require_resolved_ibar_sources = set(require_resolved_ibar_sources or ())
    source_paths = [(str(source), str(path)) for source, path in source_paths]
    source_names = [source for source, _ in source_paths]
    recovery_flags = defaultdict(dict)
    policy_fingerprints = set()
    headers = [_read_match_header(path) for _, path in source_paths]
    compact_recovery = any('structure_correction' in header for header in headers)
    has_recovery = compact_recovery or any('recovery_class' in header for header in headers)

    if len(source_names) != len(set(source_names)):
        raise ValueError(f"Duplicate evidence source names: {source_names}")

    needed_cols = list(
        dict.fromkeys([c for c in group_cols if c != 'ibar_seq_unresolved'] + ['umi'])
    )
    if 'ibar_seq_unresolved' in group_cols and 'ibar_seq' not in needed_cols:
        needed_cols.append('ibar_seq')

    # Only IDs appearing in a secondary source need a cross-source read index.
    # Keep 128-bit digests rather than long instrument names. Molecule counting
    # below remains joint across every source and every recovery class.
    import hashlib
    duplicate_candidates = set()
    seen_shared_reads = {}
    seen_shared_sources = defaultdict(set)
    if has_recovery and deduplicate_shared_reads and len(source_paths) > 1:
        for _, path in source_paths[1:]:
            for chunk in pd.read_csv(path, sep='\t', usecols=['read_id'], chunksize=chunk_size, dtype=str,
                                     keep_default_na=False):
                duplicate_candidates.update(hashlib.blake2b(value.encode(), digest_size=16).digest() for value in chunk.read_id)

    # group -> UMI -> total reads; and group -> UMI -> source -> reads
    umi_accum = defaultdict(Counter)
    ibar_accum = defaultdict(dict)
    source_accum = defaultdict(dict)
    source_stats = {source: Counter() for source in source_names}
    unique_cells = set()
    unique_guides = set()

    for source, match_path in source_paths:
        header_cols = _read_match_header(match_path).tolist()
        missing = [col for col in needed_cols if col not in header_cols]
        if missing:
            raise ValueError(
                f"{source} match file {match_path} is missing columns: {missing}"
            )
        read_cols = list(needed_cols)
        source_compact = 'structure_correction' in header_cols
        source_has_recovery = source_compact or 'recovery_class' in header_cols
        if has_recovery and len(source_paths) > 1:
            read_cols.append('read_id')
        if source_has_recovery:
            read_cols += ['structure_correction'] if source_compact else ['recovery_class', 'recovery_length_state', 'recovery_policy_fingerprint']
        if source in require_resolved_ibar_sources:
            if 'ibar_seq_corrected' not in header_cols:
                raise ValueError(
                    f"{source} evidence requires resolved iBARs, but "
                    f"ibar_seq_corrected is absent from {match_path}"
                )
            if 'ibar_seq_corrected' not in read_cols:
                read_cols.append('ibar_seq_corrected')
        ibar_column = _ibar_class_column(header_cols, ibar_reference, read_cols)

        for chunk in pd.read_csv(
            match_path, sep='\t', usecols=read_cols, chunksize=chunk_size,
            dtype=_match_column_dtypes(read_cols), keep_default_na=False
        ):
            if 'guide_unit_id' in group_cols:
                chunk = chunk.fillna('')
            source_stats[source]['input_reads'] += len(chunk)
            if source in require_resolved_ibar_sources:
                corrected = chunk['ibar_seq_corrected'].fillna('').astype(str)
                if 'guide_unit_id' in group_cols:
                    eligible = chunk['ibar_status'].isin(['present_resolved', 'absent_by_design']) & chunk['structure_status'].eq('concordant')
                    chunk = chunk[eligible].copy()
                else:
                    chunk = chunk[corrected != ''].copy()
            source_stats[source]['eligible_reads'] += len(chunk)
            if len(chunk) == 0:
                continue

            if sublib_index is not None:
                chunk['bc_wells'] = f"{sublib_index}_" + chunk['bc_wells'].astype(str)

            if 'ibar_seq_unresolved' in group_cols:
                chunk['ibar_seq_corrected'] = chunk['ibar_seq_corrected'].fillna('')
                chunk['ibar_seq'] = chunk['ibar_seq'].fillna('')
                unresolved_mask = chunk['ibar_seq_corrected'] == ''
                chunk['ibar_seq_unresolved'] = ''
                chunk.loc[unresolved_mask, 'ibar_seq_unresolved'] = chunk.loc[
                    unresolved_mask, 'ibar_seq'
                ]

            unique_cells.update(chunk['bc_wells'].unique())
            unique_guides.update(chunk['grna_name'].unique())
            classes = _ibar_read_classes(chunk, ibar_reference, ibar_column)
            for position, row in enumerate(chunk.itertuples(index=False)):
                key = tuple(getattr(row, c) for c in group_cols)
                umi = row.umi
                duplicate = False
                if duplicate_candidates:
                    read_key = hashlib.blake2b(str(row.read_id).encode(), digest_size=16).digest()
                    if read_key in duplicate_candidates:
                        identity = (key, umi)
                        previous = seen_shared_reads.get(read_key)
                        if previous is not None:
                            if previous != identity:
                                raise ValueError('Shared read ID has conflicting guide/cell/UMI assignments')
                            duplicate = True
                            source_stats[source]['duplicate_shared_reads'] += 1
                        else:
                            seen_shared_reads[read_key] = identity
                if not duplicate:
                    umi_accum[key][umi] += 1
                    if classes is not None:
                        ibar_accum[key].setdefault(umi, [0, 0, 0])[classes[position]] += 1
                if has_recovery:
                    recovery_flags[key][umi] = recovery_flags[key].get(umi, 0) | _recovery_flag(row)
                if source_has_recovery:
                    if _recovery_fingerprint(row):
                        policy_fingerprints.add(_recovery_fingerprint(row))
                    if len(policy_fingerprints) > 1:
                        raise ValueError('Evidence sources must reuse the same frozen recovery policy')
                if duplicate and source in seen_shared_sources[read_key]:
                    continue
                if duplicate_candidates and read_key in duplicate_candidates:
                    seen_shared_sources[read_key].add(source)
                per_umi = source_accum[key].setdefault(umi, Counter())
                per_umi[source] += 1

    reads_per_umi_dist = Counter()
    total_umis_raw = 0
    for umi_counts in umi_accum.values():
        for read_count in umi_counts.values():
            reads_per_umi_dist[read_count] += 1
            total_umis_raw += 1

    records = []
    total_reads = sum(s['eligible_reads'] - s['duplicate_shared_reads'] for s in source_stats.values())
    total_umis_after_collapse = 0
    total_umis_r2 = 0
    provenance_totals = Counter()

    for group_key, union_counts in umi_accum.items():
        # One collapse of the pooled reads gives the four counts and the
        # cluster membership used for provenance and recovery classes.
        union_map, counts = _collapse(union_counts, max_umi_edits, lib_name, group_key)
        total_umis_after_collapse += counts.umi_count
        total_umis_r2 += counts.umi_count_r2

        cluster_sources = defaultdict(set)
        for umi, root in union_map.items():
            cluster_sources[root].update(source_accum[group_key][umi].keys())

        cluster_provenance = Counter()
        for sources in cluster_sources.values():
            if len(sources) > 1:
                cluster_provenance['both'] += 1
            else:
                cluster_provenance[next(iter(sources))] += 1
        provenance_totals.update(cluster_provenance)

        row = dict(zip(group_cols, group_key))
        row['umi_count'] = counts.umi_count
        row['umi_count_r2'] = counts.umi_count_r2
        if has_recovery:
            correction = _recovery_counts(recovery_flags[group_key], union_map)
            correction['recovery_policy_fingerprint'] = next(iter(policy_fingerprints), '')
            if compact_recovery:
                row['structure_correction'] = json.dumps(correction, separators=(',', ':'))
            else:
                row.update(correction)
        row['umi_count_raw'] = counts.umi_count_raw
        row['read_count'] = counts.read_count
        row['sublibrary'] = lib_name
        row['sample_name'] = sample_name
        if ibar_reference is not None:
            row.update(_ibar_umi_counts(union_map, ibar_accum[group_key]))

        sources_present = set()
        for source in source_names:
            source_raw = {
                umi: per_source[source]
                for umi, per_source in source_accum[group_key].items()
                if per_source.get(source, 0) >= 1
            }
            source_map = (_collapse(source_raw, max_umi_edits, lib_name, group_key)[0]
                          if source_raw else {})
            row[f'exact_umi_count_{source}'] = len(source_raw)
            row[f'umi_count_{source}'] = len(set(source_map.values()))
            row[f'read_count_{source}'] = sum(
                source_accum[group_key][umi].get(source, 0) for umi in union_counts
            )
            if row[f'read_count_{source}'] > 0:
                sources_present.add(source)

        row['exact_umi_count_overlap'] = sum(
            1
            for umi in union_counts
            if sum(
                source_accum[group_key][umi].get(source, 0) > 0
                for source in source_names
            )
            > 1
        )
        row['umi_count_both_sources'] = cluster_provenance.get('both', 0)
        for source in source_names:
            row[f'umi_count_{source}_only'] = cluster_provenance.get(source, 0)
        row['source'] = (
            'both' if len(sources_present) > 1 else next(iter(sources_present))
        )
        records.append(row)

    deduped = _sorted_ledger(records, group_cols, list(group_cols) + LEDGER_COUNT_COLUMNS)
    lib_stats = {
        'total_reads': int(total_reads),
        'barcodes_with_reads': len(unique_cells),
        'unique_guides': len(unique_guides),
        'groups': len(deduped),
        'elapsed_s': time.time() - t0,
        'total_umis_raw': total_umis_raw,
        'total_umis_after_collapse': total_umis_after_collapse,
        'total_umis_r2': total_umis_r2,
        'reads_per_umi_dist': dict(reads_per_umi_dist),
        'source_stats': {
            source: {key: int(value) for key, value in stats.items()}
            for source, stats in source_stats.items()
        },
        'cluster_provenance': dict(provenance_totals),
    }
    lib_stats['sequencing_saturation'] = round(
        1.0 - total_umis_after_collapse / total_reads if total_reads else 0.0, 4
    )
    lib_stats['umis_collapsed'] = int(total_umis_raw - total_umis_after_collapse)
    print(
        f"    {lib_name}: {total_reads:,} eligible reads from "
        f"{', '.join(source_names)} -> {total_umis_after_collapse:,} UMI clusters"
    )
    return deduped, lib_stats


def assign_single_guides(deduped_df, min_umi_threshold=5,
                           multiplet_strategy='all',
                           min_dominance_fraction=0.0):
    """Assign individual guides to cells (Single Guide Mode).

    Args:
        deduped_df: UMI-deduplicated DataFrame
        min_umi_threshold: Minimum UMI count to consider a guide present
        multiplet_strategy: 'all', 'top', or 'discard'
        min_dominance_fraction: For 'top' strategy, minimum fraction of total UMIs

    Returns:
        DataFrame with per-cell guide assignments formatted for single-guide mode.
    """
    # Filter by UMI threshold
    totals = deduped_df.groupby(['bc_wells','grna_name'],as_index=False).umi_count.sum()
    above_thresh = totals.loc[totals.umi_count.ge(min_umi_threshold)].copy()

    print(f"\n  Single-guide assignment (threshold={min_umi_threshold}):")
    print(f"    Entries above threshold: {len(above_thresh):,} "
          f"(of {len(deduped_df):,})")
    print(f"    Cells with ≥1 guide:    {above_thresh['bc_wells'].nunique():,}")

    # Count guides per cell
    guides_per_cell = above_thresh.groupby('bc_wells')['grna_name'].nunique()
    singles = (guides_per_cell == 1).sum()
    multiplets = (guides_per_cell > 1).sum()

    print(f"    Single-guide cells:     {singles:,}")
    print(f"    Multi-guide cells:      {multiplets:,}")

    # Apply multiplet strategy
    if multiplet_strategy == 'all':
        result = above_thresh.copy()
        result['combo_type'] = 'singlet'
        result.loc[
            result['bc_wells'].isin(guides_per_cell[guides_per_cell > 1].index),
            'combo_type'
        ] = 'multiplet'

    elif multiplet_strategy == 'top':
        # For multi-guide cells, keep only the top guide
        result_parts = []

        for bc, group in above_thresh.groupby('bc_wells'):
            if len(group) == 1:
                row = group.iloc[0].copy()
                row['combo_type'] = 'singlet'
                result_parts.append(row)
            else:
                group_sorted = group.sort_values('umi_count', ascending=False)
                top = group_sorted.iloc[0]
                total_umi = group_sorted['umi_count'].sum()
                dominance = top['umi_count'] / total_umi

                if min_dominance_fraction > 0 and dominance < min_dominance_fraction:
                    continue

                row = top.copy()
                row['combo_type'] = 'multiplet'
                result_parts.append(row)

        result = pd.DataFrame(result_parts, columns=[*above_thresh.columns, 'combo_type'])

    elif multiplet_strategy == 'discard':
        # Discard all multi-guide cells
        single_cells = guides_per_cell[guides_per_cell == 1].index
        result = above_thresh[above_thresh['bc_wells'].isin(single_cells)].copy()
        result['combo_type'] = 'singlet'
        print(f"    Discarded {multiplets:,} multi-guide cells")

    else:
        raise ValueError(f"Unknown multiplet_strategy: {multiplet_strategy}")

    if len(result) > 0:
        result['n_guides'] = result['bc_wells'].map(guides_per_cell)

        print("    Combo types (per cell):")
        cell_level = result.drop_duplicates('bc_wells')
        for status, count in cell_level['combo_type'].value_counts().items():
            print(f"      {status:>15}: {count:,}")
            
    print(f"    Final assignments:      {len(result):,}")
    # Keep unit/source annotations, but only for guides passing the cell-level rule.
    output = deduped_df.merge(result.drop(columns='umi_count'),on=['bc_wells','grna_name'],
                              how='inner',validate='many_to_one')
    if 'n_guides' not in output:
        output['n_guides'] = pd.Series(dtype=int)
    return output


def build_guide_umi_matrix(deduped_df, min_umi_threshold=0):
    """Build a cells × guides UMI count matrix (sparse).

    Args:
        deduped_df: UMI-deduplicated DataFrame
        min_umi_threshold: Only include cells with at least this many total UMIs

    Returns:
        sparse matrix, cell_barcodes list, guide_names list
    """
    # 1. First aggregate UMI counts for each cell-guide pair in long format
    # This prevents duplicate pairs if present and acts as a safe base.
    grouped_df = deduped_df.groupby(['bc_wells', 'grna_name'], as_index=False)['umi_count'].sum()

    # 2. Apply UMI threshold directly to cell sums
    if min_umi_threshold > 0:
        cell_totals = grouped_df.groupby('bc_wells')['umi_count'].sum()
        valid_cells = cell_totals[cell_totals >= min_umi_threshold].index
        grouped_df = grouped_df[grouped_df['bc_wells'].isin(valid_cells)]

    # 3. Create categorical variables for mapping barcodes/guides to integer indices
    bc_cat = pd.Categorical(grouped_df['bc_wells'])
    grna_cat = pd.Categorical(grouped_df['grna_name'])

    cell_barcodes = list(bc_cat.categories)
    guide_names = list(grna_cat.categories)
    
    data_vals = grouped_df['umi_count'].values
    row_ind = bc_cat.codes
    col_ind = grna_cat.codes

    # 4. Create the sparse matrix efficiently using COO format, then convert to CSR
    matrix = sparse.coo_matrix(
        (data_vals, (row_ind, col_ind)), 
        shape=(len(cell_barcodes), len(guide_names))
    ).tocsr()

    print(f"\n  Guide UMI matrix: {matrix.shape[0]:,} cells × {matrix.shape[1]:,} guides")
    if matrix.shape[0] > 0 and matrix.shape[1] > 0:
        print(f"    Non-zero entries: {matrix.nnz:,}")
        print(f"    Sparsity: {1 - matrix.nnz / (matrix.shape[0] * matrix.shape[1]):.4f}")
    else:
        print("    Empty matrix.")

    return matrix, cell_barcodes, guide_names


def assign_dual_guide_pairs(deduped_df, ref_df, min_umi_threshold=5, ibar_col='ibar_seq_corrected'):
    """Assign dual-guide pairs to cells, supporting iBAR-based inference for half-detected pairs."""
    if 'guide_unit_id' in deduped_df.columns:
        return assign_cells(deduped_df, ref_df, min_umi_threshold)
    print(f"\n  Dual-guide pair assignment (pair UMI threshold={min_umi_threshold}):")
    
    # 1. Pre-build lookup for inference
    pair_to_guides = {}
    if ref_df is not None:
        for pair_id, group in ref_df.groupby('pair_id'):
            pos1_row = group[group['position'] == 1]
            pos2_row = group[group['position'] == 2]
            
            pair_to_guides[pair_id] = {
                1: pos1_row.iloc[0].to_dict() if len(pos1_row) else {},
                2: pos2_row.iloc[0].to_dict() if len(pos2_row) else {}
            }
            
    cell_records = []
    
    # Sort for deterministic processing
    if 'pair_id' not in deduped_df.columns:
        print("    WARNING: 'pair_id' not found in deduped data. Ensure reference merge was successful.")
        return pd.DataFrame()
        
    sorted_df = deduped_df.dropna(subset=['pair_id']).sort_values(
        ['bc_wells', 'pair_id', 'umi_count'], ascending=[True, True, False]
    )
    
    n_processed = 0
    unique_cells = sorted_df['bc_wells'].unique()
    
    for bc, cell_df in sorted_df.groupby('bc_wells'):
        pairs_for_cell = []
        
        for pair_id, pair_df in cell_df.groupby('pair_id'):
            pos1_obs = pair_df[pair_df['position'] == 1]
            pos2_obs = pair_df[pair_df['position'] == 2]
            
            if len(pos1_obs) > 0 and len(pos2_obs) > 0:
                # Complete pair - take combinations
                for _, r1 in pos1_obs.iterrows():
                    for _, r2 in pos2_obs.iterrows():
                        combo_umi = r1['umi_count'] + r2['umi_count']
                        if combo_umi >= min_umi_threshold:
                            pairs_for_cell.append({
                                'bc_wells': bc,
                                'pair_id': pair_id,
                                'target_combo': r1.get('target_combo', ''),
                                'gi_pair': r1.get('gi_pair', ''),
                                'detection_status': 'complete',
                                
                                'pos1_grna': r1['grna_name'],
                                'pos1_ibar': r1.get(ibar_col, ''),
                                'pos1_target': r1.get('target_gene', ''),
                                'pos1_umi': r1['umi_count'],
                                'pos1_umi_raw': r1.get('umi_count_raw', r1['umi_count']),
                                
                                'pos2_grna': r2['grna_name'],
                                'pos2_ibar': r2.get(ibar_col, ''),
                                'pos2_target': r2.get('target_gene', ''),
                                'pos2_umi': r2['umi_count'],
                                'pos2_umi_raw': r2.get('umi_count_raw', r2['umi_count']),
                                
                                'inferred_pos1_grna': '',
                                'inferred_pos1_target': '',
                                'inferred_pos2_grna': '',
                                'inferred_pos2_target': '',
                                'inference_method': '',
                                
                                'pair_umi_total': combo_umi
                            })
                            
            elif len(pos1_obs) > 0:
                # Half pos1
                for _, r1 in pos1_obs.iterrows():
                    if r1['umi_count'] >= min_umi_threshold:
                        expected_pos2 = pair_to_guides.get(pair_id, {}).get(2, {})
                        pairs_for_cell.append({
                            'bc_wells': bc,
                            'pair_id': pair_id,
                            'target_combo': r1.get('target_combo', ''),
                            'gi_pair': r1.get('gi_pair', ''),
                            'detection_status': 'inferred',
                            
                            'pos1_grna': r1['grna_name'],
                            'pos1_ibar': r1.get(ibar_col, ''),
                            'pos1_target': r1.get('target_gene', ''),
                            'pos1_umi': r1['umi_count'],
                            'pos1_umi_raw': r1.get('umi_count_raw', r1['umi_count']),
                            
                            'pos2_grna': '',
                            'pos2_ibar': '',
                            'pos2_target': '',
                            'pos2_umi': 0,
                            'pos2_umi_raw': 0,
                            
                            'inferred_pos1_grna': '',
                            'inferred_pos1_target': '',
                            'inferred_pos2_grna': expected_pos2.get('grna_name', ''),
                            'inferred_pos2_target': expected_pos2.get('target_gene', ''),
                            'inference_method': 'known_pair_id',
                            
                            'pair_umi_total': r1['umi_count']
                        })
                        
            elif len(pos2_obs) > 0:
                # Half pos2
                for _, r2 in pos2_obs.iterrows():
                    if r2['umi_count'] >= min_umi_threshold:
                        expected_pos1 = pair_to_guides.get(pair_id, {}).get(1, {})
                        pairs_for_cell.append({
                            'bc_wells': bc,
                            'pair_id': pair_id,
                            'target_combo': r2.get('target_combo', ''),
                            'gi_pair': r2.get('gi_pair', ''),
                            'detection_status': 'inferred',
                            
                            'pos1_grna': '',
                            'pos1_ibar': '',
                            'pos1_target': '',
                            'pos1_umi': 0,
                            'pos1_umi_raw': 0,
                            
                            'pos2_grna': r2['grna_name'],
                            'pos2_ibar': r2.get(ibar_col, ''),
                            'pos2_target': r2.get('target_gene', ''),
                            'pos2_umi': r2['umi_count'],
                            'pos2_umi_raw': r2.get('umi_count_raw', r2['umi_count']),
                            
                            'inferred_pos1_grna': expected_pos1.get('grna_name', ''),
                            'inferred_pos1_target': expected_pos1.get('target_gene', ''),
                            'inferred_pos2_grna': '',
                            'inferred_pos2_target': '',
                            'inference_method': 'known_pair_id',
                            
                            'pair_umi_total': r2['umi_count']
                        })
                        
        n_combos = len(pairs_for_cell)
        if n_combos > 0:
            combo_type = 'singlet' if n_combos == 1 else 'multiplet'
            for p in pairs_for_cell:
                p['combo_type'] = combo_type
                p['n_combos'] = n_combos
            cell_records.extend(pairs_for_cell)
            
        n_processed += 1
        if n_processed % 100_000 == 0:
            print(f"    Processed {n_processed:,}/{len(unique_cells):,} cells...")

    result_df = pd.DataFrame(cell_records)
    if result_df.empty:
        result_df = pd.DataFrame(columns=[
            'bc_wells', 'pair_id', 'target_combo', 'gi_pair', 'detection_status', 'inference_method',
            'pair_umi_total', 'combo_type', 'n_combos',
            *(f'pos{arm}_{field}' for arm in (1,2) for field in ('grna','ibar','target','umi','umi_raw')),
            *(f'inferred_pos{arm}_{field}' for arm in (1,2) for field in ('grna','target')),
        ])
    n_assigned_cells = result_df['bc_wells'].nunique()
    print(f"    Total cells with pair assignment: {n_assigned_cells:,}")
    print(f"    Total pair-assignments (rows):    {len(result_df):,}")
    
    if len(result_df) > 0:
        # Cell-level counts (deduplicated by bc_wells)
        cell_level = result_df.drop_duplicates('bc_wells')
        print("    Combo types (per cell):")
        for status, count in cell_level['combo_type'].value_counts().items():
            print(f"      {status:>15}: {count:,}")
        print("    Detection status (per pair-assignment):")
        for status, count in result_df['detection_status'].value_counts().items():
            print(f"      {status:>15}: {count:,}")
            
    return result_df


# QC statistic names renamed in v3 because they count barcodes, not cells, or
# mixed denominators (B2C 4.2; DESIGN.md section 18, WP-G4). Old -> new.
RENAMED_QC_STATISTICS = {
    'lib_<X>_unique_cells': 'lib_<X>_barcodes_with_reads',
    'total_unique_cells_with_reads': 'barcodes_with_reads',
    'cells_with_assignment': 'barcodes_with_assignment',
    'n_singlet_cells': 'n_singlet_barcodes',
    'n_multiplet_cells': 'n_multiplet_barcodes',
    'n_multiplet_with_inferred_cells': 'n_multiplet_with_inferred_barcodes',
    'n_multiplet_all_detected_cells': 'n_multiplet_all_detected_barcodes',
    'unique_cell_guide_pairs': 'ledger_groups',
    'median_umi_per_cell_guide': 'median_umi_per_group',
    'mean_umi_per_cell_guide': 'mean_umi_per_group',
    'median_reads_per_umi': 'median_group_reads_per_umi',
    'mean_reads_per_umi': 'mean_group_reads_per_umi',
    'mean_pairs_per_cell': 'mean_pairs_per_assigned_barcode and mean_pairs_per_barcode_with_reads',
    'median_pairs_per_cell': 'median_pairs_per_assigned_barcode',
    'max_pairs_per_cell': 'max_pairs_per_barcode',
    'mean_guides_per_cell': 'mean_guides_per_assigned_barcode',
    'median_guides_per_cell': 'median_guides_per_assigned_barcode',
    'max_guides_per_cell': 'max_guides_per_barcode',
}


def compute_qc_stats(lib_stats_all, deduped_df, assignment_df, guide_matrix,
                     cell_barcodes, guide_names, dual_guide_counting_mode=False,
                     guides=None, constructs=None):
    """QC statistics of the dedicated product (`grna_qc_stats.yaml`).

    All counts here are over barcodes (Step 4 has no cell call); statistics
    over cells are added by Step 5. Names: `RENAMED_QC_STATISTICS`.

    Args:
        lib_stats_all: dict of {lib_name: {total_reads, barcodes_with_reads, ...}}
        guides, constructs: the new guide and construct tables (optional)
    """
    stats = {}
    design_aware = 'pair_resolution_basis' in assignment_df.columns
    if design_aware:
        stats['guide_observation_records'] = len(assignment_df)
        stats['unresolved_observation_records'] = int(assignment_df['pair_id'].fillna('').eq('').sum())
        assignment_df = eligible_assignments(assignment_df)

    # Per-library stats from streaming summaries
    total_reads = 0
    for lib_name, ls in lib_stats_all.items():
        stats[f'lib_{lib_name}_total_reads'] = ls['total_reads']
        stats[f'lib_{lib_name}_barcodes_with_reads'] = ls.get('barcodes_with_reads', 0)
        total_reads += ls['total_reads']

    # Overall stats
    stats['total_matched_reads'] = total_reads
    stats['barcodes_with_reads'] = int(deduped_df['bc_wells'].nunique())
    stats['total_unique_guides_detected'] = int(deduped_df['grna_name'].nunique())

    # Ledger groups (one per group key) and barcode-guide entries of the matrix
    stats['ledger_groups'] = len(deduped_df)
    stats['barcode_guide_entries'] = int(guide_matrix.nnz) if guide_matrix is not None else 0
    stats['median_umi_per_group'] = float(deduped_df['umi_count'].median()) if len(deduped_df) else 0.0
    stats['mean_umi_per_group'] = float(deduped_df['umi_count'].mean()) if len(deduped_df) else 0.0

    # UMI and saturation stats (all reads; nothing is filtered from the ledger)
    total_umis_raw = sum(ls.get('total_umis_raw', 0) for ls in lib_stats_all.values())
    total_umis_after_collapse = sum(ls.get('total_umis_after_collapse', 0) for ls in lib_stats_all.values())
    stats['total_umis_raw'] = int(total_umis_raw)
    stats['total_umis_after_collapse'] = int(total_umis_after_collapse)
    stats['total_umis_r2'] = int(sum(ls.get('total_umis_r2', 0) for ls in lib_stats_all.values()))
    stats['sequencing_saturation'] = round(
        1.0 - total_umis_after_collapse / total_reads if total_reads > 0 else 0.0, 4
    )
    if 'read_count' in deduped_df.columns and len(deduped_df) > 0:
        rpu = deduped_df['read_count'] / deduped_df['umi_count'].clip(lower=1)
        stats['median_group_reads_per_umi'] = round(float(rpu.median()), 2)
        stats['mean_group_reads_per_umi'] = round(float(rpu.mean()), 2)

    # After assignment (the mode's assignment table)
    stats['barcodes_with_assignment'] = int(assignment_df['bc_wells'].nunique()) if 'bc_wells' in assignment_df else 0
    stats['assignments_total'] = len(assignment_df)

    if dual_guide_counting_mode:
        # --- Barcode-level counts (each barcode counted once) ---
        cell_level = assignment_df.drop_duplicates('bc_wells')
        n_singlet = int((cell_level['combo_type'] == 'singlet').sum())
        n_multiplet = int((cell_level['combo_type'] == 'multiplet').sum())
        stats['n_singlet_barcodes'] = n_singlet
        stats['n_multiplet_barcodes'] = n_multiplet

        if n_multiplet > 0:
            mult_cells = cell_level[cell_level['combo_type'] == 'multiplet']['bc_wells']
            mult_assignments = assignment_df[assignment_df['bc_wells'].isin(mult_cells)]
            cells_with_inferred = mult_assignments[
                mult_assignments['detection_status'] == 'inferred'
            ]['bc_wells'].unique()
            stats['n_multiplet_with_inferred_barcodes'] = len(cells_with_inferred)
            stats['n_multiplet_all_detected_barcodes'] = n_multiplet - len(cells_with_inferred)

        # --- Assignment-level counts (rows = individual pair-assignments) ---
        stats['n_pair_assignments_total'] = len(assignment_df)
        for dtype in sorted(assignment_df['detection_status'].unique(), key=str):
            count = int((assignment_df['detection_status'] == dtype).sum())
            stats[f'pair_assignments_{dtype}'] = count

        # Two denominators, named apart: barcodes with an assignment, and
        # every barcode with reads (zero pairs counted).
        pairs_per_cell = assignment_df.groupby('bc_wells')['pair_id'].nunique()
        over_reads = pairs_per_cell.reindex(deduped_df['bc_wells'].unique(), fill_value=0)
        stats['mean_pairs_per_assigned_barcode'] = float(pairs_per_cell.mean()) if len(pairs_per_cell) else 0.0
        stats['median_pairs_per_assigned_barcode'] = float(pairs_per_cell.median()) if len(pairs_per_cell) else 0.0
        stats['mean_pairs_per_barcode_with_reads'] = float(over_reads.mean()) if len(over_reads) else 0.0
        stats['max_pairs_per_barcode'] = int(pairs_per_cell.max()) if len(pairs_per_cell) else 0

        for tc in sorted(assignment_df['target_combo'].unique(), key=str):
            count = int((assignment_df['target_combo'] == tc).sum())
            stats[f'target_combo_{tc}_assignments'] = count
    else:
        for atype in sorted(assignment_df['combo_type'].unique(), key=str) if 'combo_type' in assignment_df else []:
            count = int((assignment_df['combo_type'] == atype).sum())
            stats[f'combo_type_{atype}'] = count

        guides_per_cell = (assignment_df.groupby('bc_wells')['grna_name'].nunique()
                           if len(assignment_df) else pd.Series(dtype=float))
        stats['mean_guides_per_assigned_barcode'] = float(guides_per_cell.mean()) if len(guides_per_cell) else 0.0
        stats['median_guides_per_assigned_barcode'] = float(guides_per_cell.median()) if len(guides_per_cell) else 0.0
        stats['max_guides_per_barcode'] = int(guides_per_cell.max()) if len(guides_per_cell) else 0

        for gene in sorted(assignment_df['target_gene'].unique(), key=str) if 'target_gene' in assignment_df else []:
            count = int((assignment_df['target_gene'] == gene).sum())
            stats[f'target_{gene}_assignments'] = count

    # The guide-first record (B2C 4.3-4.4)
    if guides is not None:
        stats['guide_detections'] = len(guides)
        stats['barcodes_with_detected_guide'] = int(guides['bc_wells'].nunique())
        # DESIGN 18.5 item 7: dual-guide-only classes are null in single-guide mode.
        call_mode = guide_calls.LEGACY_DUAL if dual_guide_counting_mode else guide_calls.SINGLE
        for name, count in guide_calls.class_counts(guides, call_mode).items():
            stats[f'barcodes_class_{name}'] = count
    if constructs is not None:
        stats['construct_rows'] = len(constructs)
        for status in sorted(constructs['status'].unique()):
            stats[f'construct_status_{status}'] = int((constructs['status'] == status).sum())

    return stats


def plot_umi_threshold_sensitivity(deduped_df, save_path=None):
    """Plot number of cells with valid gRNA at different UMI thresholds.

    Uses the sublibrary column from deduped_df (no merged_df needed).
    """
    thresholds = list(range(1, 21)) + [25, 30, 40, 50]

    sublibraries = sorted(deduped_df['sublibrary'].unique())

    fig, ax = plt.subplots(figsize=(10, 6))

    # For each threshold, count cells with at least one gRNA above threshold
    for lib in sublibraries:
        lib_df = deduped_df[deduped_df['sublibrary'] == lib]
        counts = []
        for t in thresholds:
            n = lib_df[lib_df['umi_count'] >= t]['bc_wells'].nunique()
            counts.append(n)
        ax.plot(thresholds, counts, marker='o', markersize=3, label=lib, linewidth=1.5)

    # Total line
    total_counts = []
    for t in thresholds:
        n = deduped_df[deduped_df['umi_count'] >= t]['bc_wells'].nunique()
        total_counts.append(n)
    ax.plot(thresholds, total_counts, marker='s', markersize=4, label='Total',
            linewidth=2.5, color='black', linestyle='--')

    ax.set_xlabel('UMI Threshold', fontsize=12)
    ax.set_ylabel('Number of Cells with Valid gRNA', fontsize=12)
    ax.set_title('UMI Threshold Sensitivity: Cells with Valid gRNA', fontsize=14)
    ax.legend(fontsize=10, loc='upper right')
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.grid(True, alpha=0.3)
    ax.grid(True, which='minor', alpha=0.1)

    plt.tight_layout()
    if save_path:
        fig.savefig(save_path, dpi=150, bbox_inches='tight')
        print(f"\n  Saved UMI threshold sensitivity plot: {save_path}")
    plt.close(fig)


SATURATION_FRACTIONS = tuple(round(0.1 * step, 1) for step in range(1, 11))
SATURATION_METHOD = 'closed_form: sum_c n_c * (1 - (1 - p)^c) over exact UMIs, all reads'


def saturation_points(reads_per_umi_dist, total_reads, fractions=SATURATION_FRACTIONS):
    """Expected exact UMIs seen when a fraction `p` of the reads is kept (B2C 4.2).

    Closed form of binomial thinning: a UMI read `c` times is seen at least
    once with probability `1 - (1 - p)^c`, so the expectation is
    `sum_c n_c * (1 - (1 - p)^c)` over the read-count classes `n_c`. It is a
    function of the distribution alone (no sampling, no order).
    """
    classes = sorted((int(reads), int(n_umis)) for reads, n_umis in reads_per_umi_dist.items())
    points = []
    for fraction in fractions:
        p = float(fraction)
        expected = sum(n_umis * (1.0 - (1.0 - p) ** reads) for reads, n_umis in classes)
        reads_sampled = total_reads * p
        points.append({
            'fraction': round(p, 4),
            'reads_sampled': round(float(reads_sampled), 2),
            'umis_detected': round(float(expected), 2),
            'saturation': round(1.0 - expected / reads_sampled, 4) if reads_sampled > 0 else 0.0,
        })
    return points


def _compute_saturation_curve(lib_stats_all, min_reads_per_umi=1, n_points=10):
    """Saturation curve per library and combined, by `saturation_points`.

    Returns `{lib_name: [points], 'combined': [points]}`; each point is
    `{fraction, reads_sampled, umis_detected, saturation}`. Detection here
    means at least one read; `min_reads_per_umi` is not used (kept for
    callers).
    """
    fractions = tuple(round(step / n_points, 4) for step in range(1, n_points + 1))
    curve_data = {}
    combined_dist = Counter()
    combined_total_reads = 0
    for lib_name in sorted(lib_stats_all):
        stats = lib_stats_all[lib_name]
        dist = {int(k): int(v) for k, v in stats.get('reads_per_umi_dist', {}).items()}
        combined_dist.update(dist)
        combined_total_reads += stats['total_reads']
        if dist:
            curve_data[lib_name] = saturation_points(dist, stats['total_reads'], fractions)
    if combined_dist:
        curve_data['combined'] = saturation_points(combined_dist, combined_total_reads, fractions)
    return curve_data


def plot_reads_per_umi_distribution(lib_stats_all, min_reads_per_umi=1,
                                     save_path=None):
    """Plot reads-per-UMI distribution: histogram and reverse CDF.

    Left panel: Log-scale histogram with threshold line.
    Right panel: Reverse CDF (fraction of UMIs with >= x reads).
    """
    # Merge all libraries' distributions
    combined_dist = Counter()
    per_lib_dists = {}
    for lib_name, stats in lib_stats_all.items():
        dist = stats.get('reads_per_umi_dist', {})
        lib_dist = Counter()
        for rc, count in dist.items():
            combined_dist[int(rc)] += count
            lib_dist[int(rc)] += count
        per_lib_dists[lib_name] = lib_dist

    if not combined_dist:
        return

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))

    # --- Left panel: Histogram ---
    max_rc = max(combined_dist.keys())
    bins = np.logspace(0, np.log10(max(max_rc, 2)), min(50, max_rc))

    # Expand distribution into array of read counts for histogram
    all_values = []
    for rc, count in combined_dist.items():
        all_values.extend([rc] * count)
    all_values = np.array(all_values)

    ax1.hist(all_values, bins=bins, color='#5B8DEF', edgecolor='white',
             linewidth=0.2, alpha=0.8, label='All UMIs')

    if min_reads_per_umi > 1:
        ax1.axvline(min_reads_per_umi, color='#E74C3C', linewidth=2,
                    linestyle='--', label=f'Detection support = {min_reads_per_umi} reads')
        n_below = sum(c for rc, c in combined_dist.items() if rc < min_reads_per_umi)
        n_total = sum(combined_dist.values())
        pct_filtered = n_below / n_total * 100 if n_total > 0 else 0
        ax1.fill_betweenx([0, ax1.get_ylim()[1] * 10],
                          0.5, min_reads_per_umi,
                          color='#E74C3C', alpha=0.1)
        ax1.text(0.02, 0.95, f'{pct_filtered:.1f}% not counted for detection',
                 transform=ax1.transAxes, fontsize=10, color='#E74C3C',
                 verticalalignment='top')

    ax1.set_xscale('log')
    ax1.set_yscale('log')
    ax1.set_xlabel('Reads per UMI', fontsize=12)
    ax1.set_ylabel('Number of UMIs', fontsize=12)
    ax1.set_title('Reads-per-UMI Distribution', fontsize=13)
    ax1.legend(fontsize=9)
    ax1.grid(True, alpha=0.3)

    # --- Right panel: Reverse CDF per library ---
    for lib_name in sorted(per_lib_dists.keys()):
        lib_dist = per_lib_dists[lib_name]
        sorted_rcs = sorted(lib_dist.keys())
        total = sum(lib_dist.values())
        cumsum = 0
        x_vals, y_vals = [], []
        for rc in sorted_rcs:
            x_vals.append(rc)
            y_vals.append((total - cumsum) / total * 100)
            cumsum += lib_dist[rc]
        ax2.plot(x_vals, y_vals, marker='.', markersize=2, linewidth=1.5,
                 label=lib_name)

    # Combined line
    sorted_rcs = sorted(combined_dist.keys())
    total = sum(combined_dist.values())
    cumsum = 0
    x_vals, y_vals = [], []
    for rc in sorted_rcs:
        x_vals.append(rc)
        y_vals.append((total - cumsum) / total * 100)
        cumsum += combined_dist[rc]
    ax2.plot(x_vals, y_vals, marker='s', markersize=3, linewidth=2.5,
             color='black', linestyle='--', label='Combined')

    if min_reads_per_umi > 1:
        ax2.axvline(min_reads_per_umi, color='#E74C3C', linewidth=2,
                    linestyle='--', alpha=0.7)

    ax2.set_xscale('log')
    ax2.set_xlabel('Min reads per UMI (x)', fontsize=12)
    ax2.set_ylabel('% UMIs with \u2265 x reads', fontsize=12)
    ax2.set_title('UMI Survival (Reverse CDF)', fontsize=13)
    ax2.legend(fontsize=9, loc='upper right')
    ax2.set_ylim(0, 105)
    ax2.grid(True, alpha=0.3)

    plt.tight_layout()
    if save_path:
        fig.savefig(save_path, dpi=150, bbox_inches='tight')
        print(f"  Saved reads-per-UMI distribution plot: {save_path}")
    plt.close(fig)


def plot_saturation_curve(curve_data, save_path=None):
    """Plot sequencing saturation downsampling curve.

    Left panel: UMIs detected vs reads sampled (diminishing returns).
    Right panel: Saturation % vs reads sampled.
    """
    if not curve_data:
        return

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))

    colors = plt.cm.Set2(np.linspace(0, 1, max(len(curve_data), 3)))
    lib_names = [k for k in sorted(curve_data.keys()) if k != 'combined']

    for i, lib_name in enumerate(lib_names):
        points = curve_data[lib_name]
        reads = [p['reads_sampled'] for p in points]
        umis = [p['umis_detected'] for p in points]
        sats = [p['saturation'] * 100 for p in points]

        ax1.plot(reads, umis, marker='o', markersize=4, linewidth=1.5,
                 color=colors[i], label=lib_name)
        ax2.plot(reads, sats, marker='o', markersize=4, linewidth=1.5,
                 color=colors[i], label=lib_name)

    # Combined line
    if 'combined' in curve_data:
        points = curve_data['combined']
        reads = [p['reads_sampled'] for p in points]
        umis = [p['umis_detected'] for p in points]
        sats = [p['saturation'] * 100 for p in points]

        ax1.plot(reads, umis, marker='s', markersize=5, linewidth=2.5,
                 color='black', linestyle='--', label='Combined')
        ax2.plot(reads, sats, marker='s', markersize=5, linewidth=2.5,
                 color='black', linestyle='--', label='Combined')

        # Mark current depth
        ax1.plot(reads[-1], umis[-1], '*', markersize=15, color='#E74C3C',
                 zorder=5, label='Current depth')
        ax2.plot(reads[-1], sats[-1], '*', markersize=15, color='#E74C3C',
                 zorder=5)

    # Left panel formatting
    max_reads = max(p['reads_sampled'] for pts in curve_data.values() for p in pts)
    ax1.plot([0, max_reads], [0, max_reads], 'k:', alpha=0.2, label='No saturation')
    ax1.set_xlabel('Reads sampled', fontsize=12)
    ax1.set_ylabel('Unique UMIs detected', fontsize=12)
    ax1.set_title('Sequencing Depth vs UMI Discovery', fontsize=13)
    ax1.legend(fontsize=8, loc='lower right')
    ax1.grid(True, alpha=0.3)
    ax1.ticklabel_format(style='sci', axis='both', scilimits=(0, 0))

    # Right panel formatting
    for pct, ls in [(50, ':'), (75, '--'), (90, '-.')]:
        ax2.axhline(pct, color='gray', linewidth=0.8, linestyle=ls, alpha=0.5)
        ax2.text(0.02, pct / 100 - 0.01, f'{pct}%', transform=ax2.get_yaxis_transform(),
                 fontsize=8, color='gray')
    ax2.set_xlabel('Reads sampled', fontsize=12)
    ax2.set_ylabel('Sequencing Saturation (%)', fontsize=12)
    ax2.set_title('Sequencing Saturation Curve', fontsize=13)
    ax2.legend(fontsize=8, loc='lower right')
    ax2.set_ylim(0, 105)
    ax2.grid(True, alpha=0.3)
    ax2.ticklabel_format(style='sci', axis='x', scilimits=(0, 0))

    plt.tight_layout()
    if save_path:
        fig.savefig(save_path, dpi=150, bbox_inches='tight')
        print(f"  Saved sequencing saturation curve: {save_path}")
    plt.close(fig)


def plot_median_reads_per_umi_per_cell(deduped_df, save_path=None):
    """Plot distribution of median reads-per-UMI across cells, split by sublibrary.

    Each cell's median reads-per-UMI is computed as median(read_count / umi_count)
    across that cell's groups. Higher values indicate deeper per-cell sequencing.
    """
    if len(deduped_df) == 0 or 'read_count' not in deduped_df.columns:
        return

    # Compute reads-per-UMI ratio per group, then median per cell
    df = deduped_df.copy()
    df['reads_per_umi'] = df['read_count'] / df['umi_count'].clip(lower=1)

    cell_medians = df.groupby(['bc_wells', 'sublibrary'])['reads_per_umi'].median().reset_index()

    sublibraries = sorted(cell_medians['sublibrary'].unique())
    n_libs = len(sublibraries)

    fig, ax = plt.subplots(figsize=(max(6, n_libs * 1.5 + 2), 5))

    # Violin plot
    data_by_lib = [cell_medians[cell_medians['sublibrary'] == lib]['reads_per_umi'].values
                   for lib in sublibraries]

    parts = ax.violinplot(data_by_lib, positions=range(len(sublibraries)),
                          showmedians=True, showextrema=False)

    for pc in parts['bodies']:
        pc.set_facecolor('#5B8DEF')
        pc.set_alpha(0.6)
    parts['cmedians'].set_color('#E74C3C')
    parts['cmedians'].set_linewidth(2)

    # Add quartile markers
    for i, lib_data in enumerate(data_by_lib):
        q25, q50, q75 = np.percentile(lib_data, [25, 50, 75])
        ax.vlines(i, q25, q75, color='black', linewidth=3, alpha=0.5)
        ax.text(i, q50, f' {q50:.1f}', fontsize=8, va='center', ha='left')

    ax.set_xticks(range(len(sublibraries)))
    ax.set_xticklabels(sublibraries, fontsize=11)
    ax.set_xlabel('Sublibrary', fontsize=12)
    ax.set_ylabel('Median reads per UMI (per cell)', fontsize=12)
    ax.set_title('Per-Cell Sequencing Depth', fontsize=13)
    ax.grid(True, axis='y', alpha=0.3)

    # Overall median line
    overall_median = cell_medians['reads_per_umi'].median()
    ax.axhline(overall_median, color='#E74C3C', linewidth=1.5, linestyle='--',
               alpha=0.7, label=f'Overall median = {overall_median:.1f}')
    ax.legend(fontsize=9)

    plt.tight_layout()
    if save_path:
        fig.savefig(save_path, dpi=150, bbox_inches='tight')
        print(f"  Saved per-cell reads-per-UMI plot: {save_path}")
    plt.close(fig)


def _determine_group_cols(match_path, dedup_ibar):
    """Determine grouping columns by peeking at the header of a match file."""
    header_cols = _read_match_header(match_path).tolist()
    if 'guide_unit_id' in header_cols:
        columns = ['bc_wells', 'grna_name', 'target_gene', 'guide_unit_id', 'position',
                   'ibar_seq_corrected', 'ibar_seq_unresolved', 'ibar_status',
                   'pair_candidates', 'pair_candidate_count', 'structure_status',
                   'guide_design_fingerprint', 'resolution_status', 'legacy_model_eligible']
        return columns
    if dedup_ibar:
        if 'ibar_seq_corrected' in header_cols:
            return ['bc_wells', 'grna_name', 'target_gene', 'ibar_seq_corrected', 'ibar_seq_unresolved']
        elif 'ibar_seq' in header_cols:
            return ['bc_wells', 'grna_name', 'target_gene', 'ibar_seq']
        else:
            print("  WARNING: dedup_ibar is True, but no iBAR columns found. Disabling dedup_ibar.")
            return ['bc_wells', 'grna_name', 'target_gene']
    else:
        return ['bc_wells', 'grna_name', 'target_gene']


def _process_one_library(task, group_cols, max_umi_edits, min_reads_per_umi, ibar_reference=None):
    """Module-level wrapper for multiprocessing (must be picklable)."""
    match_path, lib_name, sample_name, sublib_idx = task
    return stream_library_umi_dedup(
        match_path, lib_name, sample_name, sublib_idx,
        group_cols=group_cols,
        max_umi_edits=max_umi_edits,
        min_reads_per_umi=min_reads_per_umi,
        ibar_reference=ibar_reference,
    )




# ---------------------------------------------------------------------------
# Inputs: match files, their step records, per-cell samples
# ---------------------------------------------------------------------------

def _source_mode_tasks(cfg, output_dir, source_mode, gex_namespace,
                       allow_missing_library=False, skipped=None):
    """Resolve per-library inputs for one assignment product.

    Returns `[(paths, sublibrary, '', position)]` with `paths` a list of
    `(source, match_path)`. A missing match file of a library with a guide arm
    (`libraries[].grna_prefix` / `grna_fastqs`, or any library under the
    relaxed-structure option) is an error, and for the GEX-derived and
    combined products every library needs its files; `allow_missing_library`
    (`--allow-missing-library`) skips such libraries instead. A library with
    neither a guide arm nor a match file is skipped. Skipped libraries are
    appended to `skipped` as `{position, sublibrary, reason}`.
    """
    tasks = []
    missing = []
    skipped = skipped if skipped is not None else []
    relaxed = cfg.get('grna_structure', {}).get('relaxed_structure', False) is not False
    for sublib_idx, lib in enumerate(cfg['libraries']):
        lib_name = lib['sublibrary_name']
        dedicated_path = _resolve_match_path(output_dir, lib_name)
        gex_path = _resolve_gex_match_path(output_dir, gex_namespace, lib_name)
        expected_dedicated = os.path.join(output_dir, 'grna_matches', f"{lib_name}_grna_matches.tsv.gz")
        expected_gex = os.path.join(output_dir, gex_namespace, 'grna_matches', f"{lib_name}_grna_matches.tsv.gz")
        if source_mode == 'dedicated':
            if dedicated_path is None:
                if _has_guide_arm(lib) or relaxed:
                    missing.append((sublib_idx, lib_name, f"dedicated match file {expected_dedicated}"))
                else:
                    skipped.append({'position': sublib_idx, 'sublibrary': lib_name,
                                    'reason': 'no guide arm configured and no match file'})
                    print(f"  {lib_name}: no guide arm configured (libraries[].grna_prefix / "
                          "grna_fastqs) and no match file; skipped")
                continue
            paths = [('dedicated', dedicated_path)]
        elif source_mode == 'gex':
            if gex_path is None:
                missing.append((sublib_idx, lib_name, f"GEX Step1c match file {expected_gex}"))
                continue
            paths = [('gex', gex_path)]
        elif source_mode == 'combined':
            absent = []
            if dedicated_path is None:
                absent.append(f"dedicated match file {expected_dedicated}")
            if gex_path is None:
                absent.append(f"GEX Step1c match file {expected_gex}")
            if absent:
                missing.append((sublib_idx, lib_name, ' and '.join(absent)))
                continue
            paths = [('dedicated', dedicated_path), ('gex', gex_path)]
        else:
            raise ValueError(f"Unknown source mode: {source_mode}")
        tasks.append((paths, lib_name, '', sublib_idx))

    if missing:
        if not allow_missing_library:
            raise FileNotFoundError(
                f"Incomplete {source_mode} evidence; refusing a partial matrix "
                "(pass --allow-missing-library to skip these libraries; the skip is recorded):\n  "
                + "\n  ".join(f"{name}: {what}" for _, name, what in missing)
            )
        for position, name, what in missing:
            print(f"  WARNING: {name}: {what} is missing; skipped (--allow-missing-library)")
            skipped.append({'position': position, 'sublibrary': name,
                            'reason': f'missing input allowed: {what}'})
    if not tasks:
        if source_mode == 'dedicated':
            raise FileNotFoundError("No match files found. Run Step 3 first.")
        raise FileNotFoundError(f"No {source_mode} Step 3 match files found.")
    return tasks


def resolve_modes(source_mode, decontam):
    """The products to build: `--source-mode`, or for `auto` the dedicated
    product plus those enabled under `gex_decontamination`."""
    if source_mode != 'auto':
        return [source_mode]
    step1c_cfg = decontam.get('step1c', {})
    combine_cfg = decontam.get('combine_with_grna_arm', {})
    modes = ['dedicated']
    step1c_enabled = bool(step1c_cfg.get('enabled', False))
    combine_enabled = bool(combine_cfg.get('enabled', False))
    if combine_enabled and not step1c_enabled:
        raise ValueError(
            "gex_decontamination.combine_with_grna_arm.enabled requires "
            "gex_decontamination.step1c.enabled"
        )
    if step1c_enabled:
        modes.append('gex')
    if combine_enabled:
        if not combine_cfg.get('combine_before_umi_collapse', True):
            raise ValueError(
                "Only gex_decontamination.combine_with_grna_arm.combine_before_umi_collapse=true "
                "is supported"
            )
        modes.append('combined')
    return modes


def read_reference(ref_path, numeric_position=False, dual_mode=False):
    """Read `paths.grna_reference` as Step 3 reads it (`#` lines are comments).

    `keep_default_na=False`: a guide named NA or None stays a name; blank
    cells are empty strings. With `numeric_position` (legacy assignment) the
    `position` column is numeric (a blank is NaN) so the legacy pairing's
    `position == 1` / `== 2` tests work. With `dual_mode` every row needs a
    numeric position; otherwise the error names the file and the row.
    """
    reference = pd.read_csv(ref_path, keep_default_na=False, comment='#').fillna('')
    if not numeric_position or 'position' not in reference.columns:
        return reference
    raw = reference['position']
    text = raw.map(lambda value: str(value).strip())
    position = pd.to_numeric(text.where(text != '', None), errors='coerce')
    bad = position.isna() & (text != '') if not dual_mode else position.isna()
    if bad.any():
        index = int(np.flatnonzero(bad.to_numpy())[0])
        name = reference['grna_name'].iloc[index] if 'grna_name' in reference.columns else ''
        raise ValueError(
            f"paths.grna_reference ({ref_path}): data row {index + 1} (grna_name {name!r}) has "
            f"position {raw.iloc[index]!r}; "
            + ("dual_guide_counting_mode needs position 1 or 2 on every row"
               if dual_mode else "position must be a number or blank")
            + f" ({int(bad.sum())} such rows)")
    reference['position'] = position
    return reference


def check_config_compat(config_compat, plans):
    """Refuse match files made under another `grna_matching.compat` (B2C 4.2).

    The compat value of every match file with a step record must equal the
    config's `grna_matching.compat`. Only match files without a record
    (`--legacy-step3`, taken as v2_1) may differ from the config; that case is
    a warning and the Step 4 record carries the v2_1 value.
    """
    entries = [entry for plan in plans.values() for entry in plan[2]['inputs']]
    recorded = [entry for entry in entries if not entry['record_absent']]
    differing = [entry for entry in recorded if entry['compat'] != config_compat]
    if differing:
        listed = '; '.join(f"{e['sublibrary']} ({e['source']}): {e['compat'] or 'current rules'} "
                           f"[{e['record']}]" for e in differing[:6])
        raise ValueError(
            f"grna_matching.compat in the config is {config_compat or 'unset (current rules)'} but "
            f"the match-file step records say otherwise: {listed}. Rerun Step 3 (and Step 1c) "
            "under the config's value, or set grna_matching.compat to the records' value")
    absent = [entry for entry in entries if entry['record_absent']]
    if absent and absent[0]['compat'] != config_compat:
        print(f"  WARNING: grna_matching.compat in the config is {config_compat or 'unset'}; "
              f"{len(absent)} match files without a step record (--legacy-step3) are taken as "
              f"{absent[0]['compat']}, and the Step 4 record says so")


EXPECTED_RECORD_STEP = {'dedicated': 'step3', 'gex': 'step1c'}


def match_record_path(match_path, library):
    """The per-library step record beside a match file (Step 3 or Step 1c); `grna_io.match_record_path`."""
    return grna_io.match_record_path(match_path, library)


def _stored_output(record_path, stamp):
    stored = Path(stamp['path'])
    return stored if stored.is_absolute() else Path(record_path).parent / stored


# Outputs of a Step 3 / Step 1c record that Step 4 reads; a problem with any
# other output (failed reads, Step 1c's unfiltered matches) is a warning.
STEP4_READ_OUTPUTS = ('matches', 'design_contract')


def _verify_record_outputs(record_path, body):
    """Re-hash the record's outputs. Returns `(errors, warnings)`: errors for an
    incomplete record and for the outputs in `STEP4_READ_OUTPUTS`."""
    errors, warnings = [], []
    if body.get('complete') is not True:
        errors.append(f"step record {record_path} is not marked complete")
    for name, stamp in sorted(body.get('outputs', {}).items()):
        sink = errors if name in STEP4_READ_OUTPUTS else warnings
        output = _stored_output(record_path, stamp)
        if not output.is_file():
            sink.append(f"output {name!r} missing: {output}")
            continue
        try:
            if (output.stat().st_size == stamp['bytes']
                    and grna_io.file_sha256(output) == stamp['file_sha256']):
                continue
            content = grna_io.content_sha256(output)
        except (OSError, EOFError, zlib.error) as error:
            sink.append(f"output {name!r} is unreadable (truncated or corrupt gzip?): "
                        f"{output}: {type(error).__name__}: {error}")
            continue
        if content == stamp['content_sha256']:
            sink.append(f"output {name!r} was recompressed (content unchanged): {output}")
        else:
            sink.append(f"output {name!r} changed content: {output}")
    return errors, warnings


def check_match_records(tasks, reference_path=None, legacy_step3=False, cache=None):
    """Verify the step record of every match file Step 4 reads (B2C 4.2).

    Each record must be intact, be the Step 3 record (dedicated source) or the
    Step 1c record (GEX-derived source) of that library, list the match file
    being read with unchanged hashes, and (when it stores one) carry the
    content hash of the current `paths.grna_reference`. All records must agree
    on `grna_matching.compat` and on the matcher rules. A match file without a
    record is accepted only with `legacy_step3` (`--legacy-step3`): it is
    taken as matched under the v2.1 rules (`compat: v2_1`) and listed as
    having no record. Returns `{compat, legacy_step3, record_absent, inputs}`.
    `cache` (a dict shared across products) avoids hashing a file twice.
    """
    cache = cache if cache is not None else {}
    entries = []
    current_reference = None
    if reference_path and os.path.isfile(reference_path):
        current_reference = grna_io.content_sha256(reference_path)
    for paths, library, _, position in tasks:
        for source, match_path in paths:
            record_path = match_record_path(match_path, library)
            entry = {'position': int(position), 'sublibrary': library, 'source': source,
                     'match_path': os.path.abspath(match_path), 'record': None}
            cache_key = (str(record_path), os.path.abspath(match_path), source, bool(legacy_step3))
            if cache_key in cache:
                entries.append(dict(entry, **cache[cache_key]))
                continue
            producer = 'Step 1c' if source == 'gex' else 'Step 3'
            try:
                record = grna_io.read_step_record(record_path)
            except ValueError as error:
                raise ValueError(f"{library} ({source}): {error}; rerun {producer} for this library") from None
            if record is None:
                if not legacy_step3:
                    raise ValueError(
                        f"{library} ({source}): no step record {record_path} beside {match_path}. "
                        f"Rerun {producer} for this library, or pass --legacy-step3 for match files "
                        "made before step records existed (they are then taken as matched under "
                        "the v2.1 rules, grna_matching.compat: v2_1, and the missing record is "
                        "recorded)")
                found = dict(compat=LEGACY_STEP3_COMPAT, matcher_rules='v2_1', record_absent=True,
                             match_content_sha256=grna_io.content_sha256(match_path))
                cache[cache_key] = found
                entries.append(dict(entry, **found))
                continue
            body = record['body']
            expected = EXPECTED_RECORD_STEP.get(source, 'step3')
            if body.get('step') != expected or body.get('library') != library:
                raise ValueError(
                    f"{record_path} is not the {producer} record of library {library} "
                    f"(step {body.get('step')!r}, library {body.get('library')!r}); rerun {producer}")
            outputs = body.get('outputs', {})
            problems, others = _verify_record_outputs(record_path, body)
            if problems:
                raise ValueError(f"{library} ({source}): the {producer} record does not match its "
                                 f"outputs; rerun {producer}: " + '; '.join(problems))
            for problem in others:
                print(f"  WARNING: {library} ({source}): {problem} (Step 4 does not read it)")
            if 'matches' not in outputs:
                raise ValueError(
                    f"{library} ({source}): {record_path} lists no match file ({producer} skipped "
                    f"this library: extra {body.get('extra')}); the match file {match_path} is "
                    f"stale. Rerun {producer} with its input, or pass --allow-missing-library "
                    "after removing the stale match file")
            stored = _stored_output(record_path, outputs['matches'])
            if not (stored.exists() and os.path.samefile(stored, match_path)):
                raise ValueError(f"{library} ({source}): {record_path} certifies {stored}, not "
                                 f"{match_path}; rerun {producer}")
            settings = body.get('settings', {})
            recorded_reference = (settings.get('reference') or {}).get('content_sha256')
            if current_reference and recorded_reference and recorded_reference != current_reference:
                raise ValueError(
                    f"{library} ({source}): paths.grna_reference ({reference_path}) changed since "
                    f"{producer} matched this library; rerun {producer} and Step 4")
            found = dict(record=str(record_path), record_sha256=record['record_sha256'],
                         compat=settings.get('compat'), matcher_rules=settings.get('matcher_rules'),
                         record_absent=False,
                         match_content_sha256=outputs['matches']['content_sha256'])
            cache[cache_key] = found
            entries.append(dict(entry, **found))
    compats = {entry['compat'] for entry in entries}
    if len(compats) > 1:
        listed = '; '.join(f"{e['sublibrary']} ({e['source']}): {e['compat'] or 'current rules'}"
                           + (' [no record, --legacy-step3]' if e['record_absent'] else '')
                           for e in entries)
        raise ValueError("match files were made under different grna_matching.compat values; "
                         f"rerun Step 3 (and Step 1c) for every library under one value: {listed}")
    rules = {entry['matcher_rules'] for entry in entries if not entry['record_absent']}
    if len(rules) > 1:
        raise ValueError(f"match files were made with different matcher rules {sorted(map(str, rules))}; "
                         "rerun Step 3 (and Step 1c) for every library with one configuration")
    return {
        'compat': next(iter(compats)) if compats else None,
        'legacy_step3': bool(legacy_step3),
        'record_absent': sorted({f"{e['sublibrary']}:{e['source']}" for e in entries if e['record_absent']}),
        'inputs': entries,
    }


def layout_sample_resolver(layout):
    """`bc_wells` (w1_w2_w3) -> sample of its Round-1 well (DESIGN.md section 9).

    The empty string for an excluded well (B2C 3.5). A key that does not fit
    the layout, or a Round-1 well in no sample and not excluded, is an error:
    Step 2 keeps only sample and excluded wells.
    """
    cache = {}

    def resolve(key):
        if key in cache:
            return cache[key]
        try:
            w1, _, _ = layout.parse_cell_key(key)
            state = layout.round1_well_state(w1)
        except ValueError as error:
            raise ValueError(f"library {layout.library}: barcode {key!r} of the match file does "
                             f"not fit the barcode layout: {error}") from None
        if state == barcode_layout.WELL_STATE_SAMPLE:
            sample = layout.sample_for_round1_wind(w1)
        elif state == barcode_layout.WELL_STATE_EXCLUDED:
            sample = ''
        else:
            raise ValueError(
                f"library {layout.library}: barcode {key!r} lies in Round-1 well "
                f"{layout.well_label(1, w1)}, which is in no sample and not in "
                f"libraries[].excluded_round1_wells; Step 2 keeps only sample and excluded "
                "wells, so the match file was made with another layout (check "
                "barcode_layout.samples / libraries[].samples)")
        cache[key] = sample
        return sample

    return resolve


def sample_resolvers(cfg, config_path, libraries):
    """`{sublibrary: resolver}` from the layouts of the config (`load_layout`)."""
    return {library: layout_sample_resolver(
                barcode_layout.load_layout(cfg, config_path, library, quiet=True))
            for library in libraries}


def _assign_samples(frame, library, position, resolver):
    """Replace `sample_name` by the per-cell sample of each barcode."""
    if frame.empty:
        return frame
    prefix = f"{position}_" if position is not None else ''
    keys = frame['bc_wells'].astype(str)
    if prefix and not keys.str.startswith(prefix).all():
        raise ValueError(f"library {library}: ledger barcodes lack the position prefix {prefix!r}")
    unique = pd.unique(keys)
    samples = {key: resolver(key[len(prefix):]) for key in unique}
    frame = frame.copy()
    frame['sample_name'] = keys.map(samples).astype(object)
    return frame


# ---------------------------------------------------------------------------
# Annotation, assignment and guide detection
# ---------------------------------------------------------------------------

def _min_reads_per_umi(ga):
    """`guide_assignment.min_reads_per_umi`, validated (1 or 2)."""
    return pipeline_config.guide_options({'guide_assignment': ga})['min_reads_per_umi']


def _guide_mode(deduped_df, ga):
    if not ga.get('dual_guide_counting_mode', False):
        return guide_calls.SINGLE
    return guide_calls.DESIGN_AWARE if 'guide_unit_id' in deduped_df.columns else guide_calls.LEGACY_DUAL


def _threshold(ga, mode):
    """`guide_assignment.min_umi_threshold` as each assignment function reads it."""
    if mode == guide_calls.DESIGN_AWARE:
        return ga.get('min_umi_threshold', 5)
    if 'min_umi_threshold' not in ga:
        raise ValueError("config key guide_assignment.min_umi_threshold is required")
    return ga['min_umi_threshold']


def _check_legacy_reference_join(ref_annot):
    """The legacy join needs one annotation row per (guide name, iBAR) (B2C 4.2)."""
    duplicated = ref_annot[ref_annot.duplicated(['grna_name', 'ibar_seq'], keep=False)]
    if duplicated.empty:
        return
    examples = duplicated.sort_values(['grna_name', 'ibar_seq']).head(6)
    described = '; '.join(
        f"{row['grna_name']} + {row['ibar_seq']} -> {row.get('pair_id', '')}"
        for row in examples.to_dict('records'))
    raise ValueError(
        "paths.grna_reference: a (grna_name, ibar_seq) maps to more than one construct or "
        f"annotation ({duplicated[['grna_name', 'ibar_seq']].drop_duplicates().shape[0]} "
        f"pairs, e.g. {described}); the legacy dual-guide join would count those molecules "
        "twice. Give every guide name and iBAR one construct, or use guide_design.enabled")


def _check_detection_counts(deduped_df, min_reads):
    """`umi_count_r2` counts a subset of the molecules of `umi_count`.

    A caller that replaces `umi_count` (for example with one source's count)
    and leaves the pooled `umi_count_r2` would be assigned on the pooled
    count under `guide_assignment.min_reads_per_umi: 2`; a row with more
    two-read molecules than molecules shows that and is an error.
    """
    if min_reads != 2 or 'umi_count_r2' not in deduped_df.columns:
        return
    over = deduped_df['umi_count_r2'] > deduped_df['umi_count']
    if over.any():
        raise ValueError(
            f"guide_assignment.min_reads_per_umi is 2 but {int(over.sum())} ledger rows have "
            "umi_count_r2 above umi_count; a caller that replaces umi_count must also set "
            "umi_count_r2 for the same molecules")


def _annotate_and_assign(deduped_df, ref_df, available_cols, group_cols, ga):
    """Annotate the ledger and run the mode's assignment function.

    Returns `(annotated_ledger, assignment)`. The ledger keeps every group;
    the assignment function receives the count selected by
    `guide_assignment.min_reads_per_umi` with zero-count groups left out
    (`guide_calls.select_for_detection`, B2C 4.1).
    """
    dual_mode = ga.get('dual_guide_counting_mode', False)
    min_reads = _min_reads_per_umi(ga)
    _check_detection_counts(deduped_df, min_reads)
    if 'guide_unit_id' in deduped_df.columns:
        if ref_df is None:
            raise ValueError('Design-aware assignment requires a reference')
        deduped_df = deduped_df.copy()
        candidate_lists = deduped_df['pair_candidates'].map(json.loads)
        deduped_df['pair_id'] = candidate_lists.map(lambda candidates: candidates[0] if len(candidates) == 1 else '')
        metadata = ref_df.drop_duplicates('pair_id').set_index('pair_id') if 'pair_id' in ref_df.columns else None
        if metadata is not None:
            for column in ('target_combo', 'target_version', 'gi_pair', 'gi_version'):
                if column in metadata:
                    deduped_df[column] = deduped_df['pair_id'].map(metadata[column]).fillna('')
        selected = guide_calls.select_for_detection(deduped_df, min_reads)
        if dual_mode:
            assignment = assign_cells(selected, ref_df, ga.get('min_umi_threshold', 5),
                                      infer_missing_partner=ga.get('infer_missing_partner', 'auto') is not False)
        else:
            assignment = assign_single_guides(selected, ga.get('min_umi_threshold', 5),
                                              ga.get('multiplet_strategy', 'all'), ga.get('min_dominance_fraction', 0.0))
            assignment = assignment.drop(columns=['umi_count_all'], errors='ignore')
        return deduped_df, assignment
    if ref_df is not None:
        if dual_mode:
            ibar_cols = [
                c for c in group_cols
                if 'ibar' in c and c != 'ibar_seq_unresolved'
            ]
            if not ibar_cols:
                raise ValueError(
                    "dual_guide_counting_mode requires resolved iBAR grouping"
                )
            ibar_col = ibar_cols[0]
            ref_annot = ref_df[available_cols + ['ibar_seq']].drop_duplicates()
            _check_legacy_reference_join(ref_annot)
            deduped_df = deduped_df.merge(
                ref_annot,
                left_on=['grna_name', ibar_col],
                right_on=['grna_name', 'ibar_seq'],
                how='left',
                validate='many_to_one',
            )
            print(
                "\n  Joined dual-guide design annotations on "
                f"grna_name + {ibar_col}"
            )
        else:
            ref_annot = ref_df[available_cols].drop_duplicates(
                subset=['grna_name']
            )
            deduped_df = deduped_df.merge(
                ref_annot, on='grna_name', how='left'
            )
            print("\n  Joined single-guide design annotations")

    selected = guide_calls.select_for_detection(deduped_df, min_reads)
    if dual_mode:
        if ref_df is None:
            raise ValueError(
                "dual_guide_counting_mode requires paths.grna_reference"
            )
        ibar_cols = [
            c for c in group_cols
            if 'ibar' in c and c != 'ibar_seq_unresolved'
        ]
        if not ibar_cols:
            raise ValueError(
                "dual_guide_counting_mode requires resolved iBAR evidence"
            )
        assignment_df = assign_dual_guide_pairs(
            selected,
            ref_df=ref_df,
            min_umi_threshold=ga['min_umi_threshold'],
            ibar_col=ibar_cols[0],
        )
    else:
        assignment_df = assign_single_guides(
            selected,
            min_umi_threshold=ga['min_umi_threshold'],
            multiplet_strategy=ga['multiplet_strategy'],
            min_dominance_fraction=ga['min_dominance_fraction'],
        )
        assignment_df = assignment_df.drop(columns=['umi_count_all'], errors='ignore')
    return deduped_df, assignment_df


def guide_records(deduped_df, assignment_df, group_cols, ga):
    """Guide and construct tables of B2C 4.3-4.5, checked against the assignment table.

    Returns `(guides, constructs, detection)`; `detection` describes the rule
    for the step record. A disagreement with the mode's assignment table is
    an error (it would mean two definitions of the same call).
    """
    mode = _guide_mode(deduped_df, ga)
    threshold = _threshold(ga, mode)
    min_reads = _min_reads_per_umi(ga)
    infer = ga.get('infer_missing_partner', 'auto') is not False
    ibar_cols = [c for c in group_cols if 'ibar' in c and c != 'ibar_seq_unresolved']
    guides, constructs = guide_calls.guide_tables(
        deduped_df, mode, threshold, min_reads, infer_missing_partner=infer,
        ibar_column=ibar_cols[0] if ibar_cols else 'ibar_seq_corrected')
    problems = guide_calls.assignment_disagreements(
        mode, assignment_df, guides, constructs,
        multiplet_strategy=ga.get('multiplet_strategy', 'all'),
        min_dominance_fraction=ga.get('min_dominance_fraction', 0.0) or 0.0)
    if problems:
        raise RuntimeError("Step 4 internal check: the assignment table and the guide tables "
                           "disagree: " + '; '.join(problems))
    detection = {
        'mode': mode,
        'rule': guide_calls.DETECTION_RULES[mode],
        'min_umi_threshold': threshold,
        'min_reads_per_umi': min_reads,
        'detection_count': guide_calls.detection_count_column(min_reads),
        'infer_missing_partner': bool(infer) if mode == guide_calls.DESIGN_AWARE else None,
    }
    return guides, constructs, detection


def _matrix_on_axes(deduped_df, column, barcodes, guides):
    """Barcode x guide-name sums of `column` on given axes (zeros not stored)."""
    if not barcodes or not guides or deduped_df.empty:
        return sparse.csr_matrix((len(barcodes), len(guides)), dtype=np.int64)
    grouped = deduped_df.groupby(['bc_wells', 'grna_name'], as_index=False)[column].sum()
    grouped = grouped[grouped[column] > 0]
    rows = pd.Categorical(grouped['bc_wells'], categories=barcodes).codes
    cols = pd.Categorical(grouped['grna_name'], categories=guides).codes
    matrix = sparse.coo_matrix((grouped[column].astype(np.int64).to_numpy(), (rows, cols)),
                               shape=(len(barcodes), len(guides))).tocsr()
    matrix.eliminate_zeros()
    return matrix


def _stream_assignment_product(
    cfg,
    output_dir,
    source_mode,
    gex_namespace,
    dedup_ibar,
    max_umi_edits,
    min_reads_per_umi,
    ncpus,
    ref_df,
    available_cols,
    *,
    tasks=None,
    sample_resolvers_by_library=None,
    config_path=None,
    allow_missing_library=False,
    skipped=None,
    step3=None,
):
    """Build one dedicated, GEX-only, or union assignment product.

    `sample_resolvers_by_library` maps each sublibrary to a function of the
    three-well key giving the per-cell sample; when None the layouts are
    loaded from the config (`config_path` locates relative set folders).
    `step3` is the result of `check_match_records`, carried into the product
    for the step record.
    """
    skipped = skipped if skipped is not None else []
    if tasks is None:
        tasks = _source_mode_tasks(cfg, output_dir, source_mode, gex_namespace,
                                   allow_missing_library=allow_missing_library, skipped=skipped)
    group_cols_by_path = {path: _determine_group_cols(path, dedup_ibar)
                          for paths, _, _, _ in tasks for _, path in paths}
    group_cols = next(iter(group_cols_by_path.values()))
    formats = {tuple(columns) for columns in group_cols_by_path.values()}
    if len(formats) > 1:
        raise ValueError(
            "match files of the libraries have different formats (group keys "
            f"{sorted(formats)}): " + '; '.join(f"{path}: {columns}" for path, columns in group_cols_by_path.items())
            + ". Rerun Step 3 (and Step 1c) for every library with one configuration")
    try:
        from scripts import relaxed_structure
    except ModuleNotFoundError:
        import relaxed_structure
    shared = None
    if relaxed_structure.active(cfg):
        reference = read_reference(cfg['paths']['grna_reference'])
        shared = relaxed_structure.load(cfg, reference)
        for paths, library, _, _ in tasks:
            for _, path in paths:
                relaxed_structure.check_completion(path, library, shared)
    elif 'relaxed_structure' in cfg.get('grna_structure', {}):
        for paths, _, _, _ in tasks:
            if any('structure_correction' in _read_match_header(path) for _, path in paths):
                raise ValueError('Relaxed match products remain after disabling the option; rerun Step 3/1c before Step 4')
    completion = relaxed_structure.assignment_record(cfg, shared, tasks) if 'relaxed_structure' in cfg.get('grna_structure', {}) else None
    if not enabled(cfg) and 'guide_unit_id' in group_cols:
        raise ValueError('Design-aware match outputs require guide_design.enabled; use a separate output directory for legacy runs')
    effective_rows = None
    if enabled(cfg):
        expected_contract = compile_design(ref_df, cfg)
        effective_fingerprints = set()
        for paths, lib_name, _, _ in tasks:
            for _, match_path in paths:
                contract_path = Path(match_path).parent / f'{lib_name}_design.yaml'
                if not contract_path.is_file():
                    raise ValueError(f'Missing resolved design: {contract_path}; rerun Step 3')
                with contract_path.open() as handle:
                    saved = yaml.safe_load(handle)
                if saved.get('input_fingerprint', saved['fingerprint']) != expected_contract['fingerprint']:
                    raise ValueError('Reference or guide settings changed since Step 3; rerun matching')
                effective_fingerprints.add(saved['fingerprint'])
                effective_rows = saved.get('rows')
        if len(effective_fingerprints) != 1:
            raise ValueError('Libraries/evidence sources resolved incompatible guide designs; inspect orientation pilots')
        if 'guide_unit_id' not in group_cols:
            raise ValueError('guide_design.enabled requires design-aware Step 3 outputs')
    if shared is not None:
        # Assign against the same oriented reference used for read matching.
        # Input-reference validation above still uses the original user table.
        ref_df = pd.DataFrame(shared['design_contract']['rows'])
    print(f"  Grouping by: {group_cols}")
    if sample_resolvers_by_library is None:
        sample_resolvers_by_library = sample_resolvers(
            cfg, config_path, [library for _, library, _, _ in tasks])

    all_deduped = []
    lib_stats_all = {}
    ga = cfg['guide_assignment']
    dual_mode = ga.get('dual_guide_counting_mode', False)
    # iBAR UMI counts (single-guide iBAR runs; information only): classed
    # against the reference Step 3 corrected against (the resolved design
    # on the design-aware path).
    ibar_reference = ibar_count_reference(
        cfg, effective_rows if enabled(cfg) else ref_df, (step3 or {}).get('compat'))

    # Preserve the established multiprocessing path for the default arm.
    if source_mode == 'dedicated' and ncpus > 1 and len(tasks) > 1:
        from functools import partial
        from multiprocessing import Pool

        legacy_tasks = [
            (paths[0][1], lib_name, sample_name, sublib_idx)
            for paths, lib_name, sample_name, sublib_idx in tasks
        ]
        worker = partial(
            _process_one_library,
            group_cols=group_cols,
            max_umi_edits=max_umi_edits,
            min_reads_per_umi=min_reads_per_umi,
            ibar_reference=ibar_reference,
        )
        with Pool(min(ncpus, len(legacy_tasks))) as pool:
            results = pool.map(worker, legacy_tasks)
        for (deduped, stats), (_, lib_name, _, sublib_idx) in zip(results, legacy_tasks):
            all_deduped.append((lib_name, sublib_idx, deduped))
            lib_stats_all[lib_name] = stats
    else:
        for paths, lib_name, sample_name, sublib_idx in tasks:
            if source_mode == 'dedicated':
                deduped, stats = stream_library_umi_dedup(
                    paths[0][1],
                    lib_name,
                    sample_name,
                    sublib_idx,
                    group_cols=group_cols,
                    max_umi_edits=max_umi_edits,
                    min_reads_per_umi=min_reads_per_umi,
                    ibar_reference=ibar_reference,
                )
            else:
                deduped, stats = stream_library_umi_dedup_sources(
                    paths,
                    lib_name,
                    sample_name,
                    sublib_idx,
                    group_cols=group_cols,
                    max_umi_edits=max_umi_edits,
                    min_reads_per_umi=min_reads_per_umi,
                    # Audit must preserve standard counts, including source copies.
                    deduplicate_shared_reads=(cfg.get('grna_recovery') or {}).get('mode') != 'audit',
                    require_resolved_ibar_sources=(
                        {'gex'} if dual_mode else set()
                    ),
                    ibar_reference=ibar_reference,
                )
            all_deduped.append((lib_name, sublib_idx, deduped))
            lib_stats_all[lib_name] = stats

    nonempty = [
        _assign_samples(frame, lib_name, sublib_idx, sample_resolvers_by_library[lib_name])
        for lib_name, sublib_idx, frame in all_deduped if len(frame) > 0
    ]
    base = {
        'mode': source_mode,
        'completion': completion,
        'group_cols': group_cols,
        'lib_stats': lib_stats_all,
        'tasks': tasks,
        'skipped': skipped,
        'step3': step3,
    }
    if not nonempty:
        if source_mode == 'gex':
            # Zero rejected pairs or zero ordinary Step-3 matches is a valid
            # Step 1c outcome, especially for short dual-guide reads with no
            # observable iBAR. Install a complete empty product instead of
            # turning a successful decontamination run into a pipeline error.
            dedup_columns = list(dict.fromkeys(
                group_cols + LEDGER_COUNT_COLUMNS + [
                    'exact_umi_count_gex', 'umi_count_gex',
                    'read_count_gex', 'exact_umi_count_overlap',
                    'umi_count_both_sources', 'umi_count_gex_only', 'source',
                ]
            ))
            assignment_columns = list(dict.fromkeys(
                ['bc_wells', 'grna_name', 'target_gene', 'umi_count']
            ))
            print(
                "  WARNING: no GEX-derived reads passed ordinary Step 3; "
                "writing a complete empty Step 1c identity product"
            )
            empty = pd.DataFrame(columns=dedup_columns)
            mode = _guide_mode(empty, ga)
            min_reads = _min_reads_per_umi(ga)
            return dict(base, **{
                'deduped': empty,
                'assignment': pd.DataFrame(columns=assignment_columns),
                'guide_table': pd.DataFrame(columns=guide_calls.GUIDE_COLUMNS + (
                    list(guide_calls.IBAR_COUNT_COLUMNS) if ibar_reference is not None else [])),
                'construct_table': pd.DataFrame(columns=guide_calls.CONSTRUCT_COLUMNS),
                'detection': {'mode': mode, 'rule': guide_calls.DETECTION_RULES[mode],
                              'min_umi_threshold': ga.get('min_umi_threshold'),
                              'min_reads_per_umi': min_reads,
                              'detection_count': guide_calls.detection_count_column(min_reads),
                              'infer_missing_partner': None},
                'matrix': sparse.csr_matrix((0, 0), dtype=np.int64),
                'matrix_r2': sparse.csr_matrix((0, 0), dtype=np.int64),
                'barcodes': [],
                'guides': [],
            })
        raise ValueError(
            f"No eligible {source_mode} guide evidence remained after filtering"
        )
    deduped_df = pd.concat(nonempty, ignore_index=True)
    deduped_df = deduped_df.sort_values(group_cols, kind='mergesort').reset_index(drop=True)
    if enabled(cfg) and set(deduped_df['guide_design_fingerprint']) != effective_fingerprints:
        raise ValueError('Match evidence does not match its resolved guide design')
    # The iBAR counts go to the guide table only: the ledger, the assignment
    # table and the matrices stay as without them.
    ibar_counts = None
    if ibar_reference is not None:
        ibar_columns = list(guide_calls.IBAR_COUNT_COLUMNS)
        ibar_counts = deduped_df[['bc_wells', 'grna_name'] + ibar_columns].copy()
        deduped_df = deduped_df.drop(columns=ibar_columns)
    deduped_df, assignment_df = _annotate_and_assign(
        deduped_df, ref_df, available_cols, group_cols, ga
    )
    guides_table, constructs_table, detection = guide_records(deduped_df, assignment_df, group_cols, ga)
    if ibar_counts is not None:
        guides_table = guide_calls.add_ibar_counts(guides_table, ibar_counts)
    matrix, barcodes, guides = build_guide_umi_matrix(deduped_df)
    matrix_r2 = _matrix_on_axes(deduped_df, 'umi_count_r2', barcodes, guides)
    return dict(base, **{
        'deduped': deduped_df,
        'assignment': assignment_df,
        'guide_table': guides_table,
        'construct_table': constructs_table,
        'detection': detection,
        'matrix': matrix,
        'matrix_r2': matrix_r2,
        'barcodes': barcodes,
        'guides': guides,
    })


# ---------------------------------------------------------------------------
# Outputs
# ---------------------------------------------------------------------------

# File names per source (B2C 4.5). The GEX-derived product prefixes `gex_` in
# its own directory; the combined product adds `_combined` before the
# extension, as its assignment table and matrix already did.
PRODUCT_FILE_NAMES = {
    'dedicated': {
        'assignment': 'grna_cell_assignment.csv',
        'counts': 'grna_umi_counts.csv.gz',
        'matrix': 'grna_umi_matrix.mtx',
        'matrix_r2': 'grna_umi_matrix_r2.mtx',
        'barcodes': 'grna_matrix_barcodes.txt',
        'guides': 'grna_matrix_guides.txt',
        'cell_guides': 'grna_cell_guides.tsv.gz',
        'cell_constructs': 'grna_cell_constructs.tsv.gz',
        'record': 'grna_dedicated.record.json',
    },
    'gex': {
        'assignment': 'gex_grna_assignments.csv.gz',
        'counts': 'gex_grna_umi_counts.csv.gz',
        'matrix': 'gex_grna_umi_matrix.mtx',
        'matrix_r2': 'gex_grna_umi_matrix_r2.mtx',
        'barcodes': 'gex_grna_matrix_barcodes.txt',
        'guides': 'gex_grna_matrix_guides.txt',
        'cell_guides': 'gex_grna_cell_guides.tsv.gz',
        'cell_constructs': 'gex_grna_cell_constructs.tsv.gz',
        'record': 'grna_gex.record.json',
    },
    'combined': {
        'assignment': 'grna_cell_assignment_combined.csv',
        'counts': 'grna_umi_counts_by_source.csv.gz',
        'matrix': 'grna_umi_matrix_combined.mtx',
        'matrix_r2': 'grna_umi_matrix_r2_combined.mtx',
        'barcodes': 'grna_matrix_combined_barcodes.txt',
        'guides': 'grna_matrix_combined_guides.txt',
        'cell_guides': 'grna_cell_guides_combined.tsv.gz',
        'cell_constructs': 'grna_cell_constructs_combined.tsv.gz',
        'record': 'grna_combined.record.json',
    },
}


def product_directory(output_dir, mode, gex_namespace):
    if mode == 'gex':
        return os.path.join(output_dir, gex_namespace, 'grna_assignment')
    return os.path.join(output_dir, 'grna_assignment')


def step4_record_path(output_dir, mode, gex_namespace):
    """The Step 4 step record of one product (`grna_<source>.record.json`)."""
    return Path(product_directory(output_dir, mode, gex_namespace)) / PRODUCT_FILE_NAMES[mode]['record']


def _write_csv(path, frame, *, index=False):
    """Deterministic CSV: gzip through `grna_io` for `.gz`, else an atomic text file."""
    frame = frame.reset_index() if index else frame
    if str(path).endswith('.gz'):
        grna_io.write_dataframe_gz(path, frame, sep=',', columns=list(frame.columns))
    else:
        with grna_io.atomic_text(path) as handle:
            frame.to_csv(handle, index=False, lineterminator='\n')


def _write_lines(path, values):
    with grna_io.atomic_text(path) as handle:
        pd.Series(list(values), dtype=object).to_csv(handle, index=False, header=False,
                                                     lineterminator='\n')


def _write_mtx(path, matrix):
    from scipy.io import mmwrite
    buffer = io.BytesIO()
    mmwrite(buffer, matrix)
    with grna_io.atomic_text(path) as handle:
        handle.write(buffer.getvalue().decode('ascii'))


def _write_assignment_product(product, output_dir, gex_namespace):
    """Write a product using the documented source-specific filenames.

    Every file is written to a temporary name and renamed; gzip files carry
    no file name and time 0 (`grna_io`). The names written are stored in
    `product['outputs']` for the step record.
    """
    mode = product['mode']
    names = PRODUCT_FILE_NAMES[mode]
    assign_dir = product_directory(output_dir, mode, gex_namespace)
    os.makedirs(assign_dir, exist_ok=True)
    outputs = {}

    def target(key):
        path = os.path.join(assign_dir, names[key])
        outputs[key] = path
        return path

    _write_csv(target('assignment'), product['assignment'])
    _write_csv(target('counts'), product['deduped'])
    if product.get('guide_table') is not None:
        grna_io.write_dataframe_gz(target('cell_guides'), product['guide_table'], sep='\t',
                                   columns=list(product['guide_table'].columns))
    if product.get('construct_table') is not None:
        grna_io.write_dataframe_gz(target('cell_constructs'), product['construct_table'], sep='\t',
                                   columns=list(product['construct_table'].columns))
    correction_counts = product['deduped']
    if 'structure_correction' in correction_counts:
        correction_counts = pd.DataFrame([json.loads(value) for value in correction_counts.structure_correction])
        correction_counts['bc_wells'] = product['deduped']['bc_wells'].to_numpy()
    recovery_cols = [c for c in correction_counts if c.startswith('recovery_umi_')]
    cell_summary = Path(assign_dir, f'grna_recovery_cells_{mode}.csv.gz')
    if recovery_cols:
        _write_csv(cell_summary, correction_counts.groupby('bc_wells')[recovery_cols].sum(), index=True)
        outputs['recovery_cells'] = str(cell_summary)
    elif cell_summary.exists():
        # Rebuilding counts without recovery must not retain an older summary.
        _write_csv(cell_summary, pd.DataFrame(columns=['bc_wells']))
        outputs['recovery_cells'] = str(cell_summary)
    _write_mtx(target('matrix'), product['matrix'])
    if product.get('matrix_r2') is not None:
        _write_mtx(target('matrix_r2'), product['matrix_r2'])
    _write_lines(target('barcodes'), product['barcodes'])
    _write_lines(target('guides'), product['guides'])

    summary = {
        'source_mode': mode,
        'combined_used_for_final_calls': mode == 'combined',
        'total_input_reads': int(sum(
            stats.get('total_reads', 0)
            for stats in product['lib_stats'].values()
        )),
        'total_umi_clusters': int(product['deduped']['umi_count'].sum()),
        'barcodes_with_evidence': int(product['deduped']['bc_wells'].nunique()),
        'barcodes_with_assignment': int(
            product['assignment']['bc_wells'].nunique()
            if 'bc_wells' in product['assignment'] else 0
        ),
        'libraries': product['lib_stats'],
    }
    if product.get('guide_table') is not None:
        summary['barcodes_with_detected_guide'] = int(product['guide_table']['bc_wells'].nunique())
        if guide_calls.IBAR_COUNT_COLUMNS[0] in product['guide_table']:
            summary['ibar_umis'] = guide_calls.ibar_count_totals(product['guide_table'])
    if mode in ('gex', 'combined'):
        source_names = ('gex',) if mode == 'gex' else ('dedicated', 'gex')
        summary['source_counts'] = {}
        for source in source_names:
            summary['source_counts'][source] = {
                'reads_in_retained_union_umis': int(
                    product['deduped'].get(
                        f'read_count_{source}', pd.Series(dtype=int)
                    ).sum()
                ),
                'exact_umis_of_source': int(
                    product['deduped'].get(
                        f'exact_umi_count_{source}', pd.Series(dtype=int)
                    ).sum()
                ),
                'collapsed_umis_of_source': int(
                    product['deduped'].get(
                        f'umi_count_{source}', pd.Series(dtype=int)
                    ).sum()
                ),
                'union_clusters_from_source_only': int(
                    product['deduped'].get(
                        f'umi_count_{source}_only', pd.Series(dtype=int)
                    ).sum()
                ),
            }
        summary['overlap'] = {
            'exact_umis_observed_in_multiple_sources': int(
                product['deduped'].get(
                    'exact_umi_count_overlap', pd.Series(dtype=int)
                ).sum()
            ),
            'union_clusters_with_multiple_sources': int(
                product['deduped'].get(
                    'umi_count_both_sources', pd.Series(dtype=int)
                ).sum()
            ),
        }
        if mode == 'combined':
            summary['incremental_gex_union_clusters'] = int(
                product['deduped'].get(
                    'umi_count_gex_only', pd.Series(dtype=int)
                ).sum()
            )
        summary_path = os.path.join(assign_dir, 'step1c_summary.yaml' if mode == 'gex'
                                    else 'grna_gex_merge_summary.yaml')
        with grna_io.atomic_text(summary_path) as handle:
            yaml.safe_dump(_plain(summary), handle, sort_keys=False)
        outputs['summary'] = summary_path
    if product.get('completion') is not None:
        try:
            from scripts.relaxed_structure import write_assignment_completion
        except ModuleNotFoundError:
            from relaxed_structure import write_assignment_completion
        artifacts = [Path(outputs[key]) for key in
                     ('assignment', 'counts', 'matrix', 'barcodes', 'guides',
                      'cell_guides', 'cell_constructs', 'matrix_r2') if key in outputs]
        if 'recovery_cells' in outputs:
            artifacts.append(Path(outputs['recovery_cells']))
        write_assignment_completion(assign_dir, mode, product['completion'], artifacts)
        outputs['relaxed_completion'] = os.path.join(assign_dir, f'grna_{mode}.complete.json')
    product['outputs'] = outputs
    print(f"  Saved {mode} assignment products under: {assign_dir}")
    return assign_dir


def _plain(value):
    """Plain Python values (no numpy scalars) for YAML and JSON."""
    if isinstance(value, dict):
        return {str(key): _plain(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_plain(item) for item in value]
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.floating):
        return float(value)
    if isinstance(value, np.bool_):
        return bool(value)
    return value


def write_dedicated_qc(product, assign_dir, ga, ref_df, available_cols,
                       min_reads_per_umi, compute_saturation=True):
    """QC files of the dedicated product; returns `{name: path}` for the record."""
    outputs = {}
    deduped_df = product['deduped']
    assignment_df = product['assignment']
    lib_stats_all = product['lib_stats']
    dual_guide_counting_mode = ga.get('dual_guide_counting_mode', False)

    total_reads = sum(s['total_reads'] for s in lib_stats_all.values())
    total_umis_raw = sum(s.get('total_umis_raw', 0) for s in lib_stats_all.values())
    total_umis_after = sum(s.get('total_umis_after_collapse', 0) for s in lib_stats_all.values())
    overall_saturation = 1.0 - total_umis_after / total_reads if total_reads > 0 else 0.0
    print(f"\n  UMI dedup summary:")
    print(f"    Total reads streamed: {total_reads:>12,}")
    print(f"    Total UMIs (raw):     {total_umis_raw:>12,}")
    print(f"    UMIs after collapse:  {total_umis_after:>12,}")
    print(f"    UMIs with >= 2 reads: {sum(s.get('total_umis_r2', 0) for s in lib_stats_all.values()):>12,}")
    print(f"    Sequencing saturation:{overall_saturation:>11.1%}")
    print(f"    Ledger groups:        {len(deduped_df):>12,}")
    print(f"    Barcodes with reads:  {deduped_df['bc_wells'].nunique():>12,}")
    print(f"    Unique guides:        {deduped_df['grna_name'].nunique():>12,}")

    qc_stats = compute_qc_stats(
        lib_stats_all, deduped_df, assignment_df,
        product['matrix'], product['barcodes'], product['guides'],
        dual_guide_counting_mode=dual_guide_counting_mode,
        guides=product.get('guide_table'), constructs=product.get('construct_table'),
    )
    qc_stats['min_reads_per_umi'] = int(min_reads_per_umi)
    qc_stats['grna_matching_compat'] = (product.get('step3') or {}).get('compat')
    guides_table = product.get('guide_table')
    if guides_table is not None and guide_calls.IBAR_COUNT_COLUMNS[0] in guides_table:
        # Information only: UMIs of the detected guides by iBAR class, per library.
        qc_stats['ibar_umis'] = guide_calls.ibar_count_totals(guides_table)

    if ref_df is not None:
        annot_path = os.path.join(assign_dir, 'guide_annotations.csv')
        _write_csv(annot_path, ref_df[available_cols].drop_duplicates())
        outputs['guide_annotations'] = annot_path
        print(f"  Saved guide annotations: {annot_path}")

    plots = {
        'plot_umi_threshold_sensitivity': os.path.join(assign_dir, 'umi_threshold_sensitivity.png'),
        'plot_reads_per_umi_distribution': os.path.join(assign_dir, 'reads_per_umi_distribution.png'),
        'plot_median_reads_per_umi_per_cell': os.path.join(assign_dir, 'median_reads_per_umi_per_cell.png'),
    }
    plot_umi_threshold_sensitivity(deduped_df, save_path=plots['plot_umi_threshold_sensitivity'])
    plot_reads_per_umi_distribution(lib_stats_all, min_reads_per_umi=min_reads_per_umi,
                                    save_path=plots['plot_reads_per_umi_distribution'])
    plot_median_reads_per_umi_per_cell(deduped_df, save_path=plots['plot_median_reads_per_umi_per_cell'])

    if compute_saturation:
        print(f"\n  Computing sequencing saturation curve (closed form)...")
        curve_data = _compute_saturation_curve(lib_stats_all)
        plots['plot_saturation_curve'] = os.path.join(assign_dir, 'saturation_curve.png')
        plot_saturation_curve(curve_data, save_path=plots['plot_saturation_curve'])
        qc_stats['saturation_curve_method'] = SATURATION_METHOD
        qc_stats['saturation_curve'] = curve_data
    for name, path in plots.items():
        if os.path.exists(path):
            outputs[name] = path

    qc_path = os.path.join(assign_dir, 'grna_qc_stats.yaml')
    with grna_io.atomic_text(qc_path) as handle:
        yaml.dump(_plain(qc_stats), handle, default_flow_style=False)
    outputs['qc_stats'] = qc_path
    print(f"  Saved QC stats: {qc_path}")

    print(f"\n  QC Summary:")
    print(f"    Total matched reads:    {qc_stats['total_matched_reads']:>12,}")
    print(f"    Barcodes with reads:    {qc_stats['barcodes_with_reads']:>12,}")
    print(f"    Barcodes with assignment:{qc_stats['barcodes_with_assignment']:>11,}")
    print(f"    Barcodes with guide:    {qc_stats.get('barcodes_with_detected_guide', 0):>12,}")
    print(f"    Sequencing saturation:  {qc_stats.get('sequencing_saturation', 0):>11.1%}")
    if dual_guide_counting_mode and len(assignment_df) > 0:
        both_pos = (assignment_df['detection_status'] == 'complete').sum()
        inferred = (assignment_df['detection_status'] == 'inferred').sum()
        print(f"    Complete pairs:         {both_pos:>12,}")
        print(f"    Inferred pairs:         {inferred:>12,}")
        print(f"    Unique pair_ids:        {assignment_df['pair_id'].nunique():>12,}")
    return outputs


def write_step4_record(record_path, product, cfg, *, config_path, max_umi_edits, dedup_ibar,
                       outputs, allow_missing_library=False):
    """Write the Step 4 step record of one product, last (B2C 4.2, 6.1, 6.3)."""
    step3 = product.get('step3') or {}
    reference_path = (cfg.get('paths') or {}).get('grna_reference')
    reference = None
    if reference_path and os.path.isfile(reference_path):
        reference = {'path': os.path.abspath(reference_path),
                     'content_sha256': grna_io.content_sha256(reference_path)}
    tasks = product.get('tasks') or []
    settings = {
        'source_mode': product['mode'],
        'compat': step3.get('compat'),
        'detection': product.get('detection'),
        'collapse': {'rule': COLLAPSE_RULE, 'max_umi_edits': int(max_umi_edits),
                     'umi_dedup_ibar': bool(dedup_ibar),
                     'group_columns': list(product['group_cols'])},
        'guide_assignment': cfg.get('guide_assignment'),
        'grna_matching': cfg.get('grna_matching'),
        'reference': reference,
    }
    extra = {
        'sublibrary_positions': [[int(position), library] for _, library, _, position in tasks],
        'skipped_sublibraries': product.get('skipped') or [],
        'legacy_step3': bool(step3.get('legacy_step3')),
        'step3_record_absent': step3.get('record_absent') or [],
        'allow_missing_library': bool(allow_missing_library),
        'config_compat': pipeline_config.guide_options(cfg)['grna_matching_compat'],
        'config': os.path.abspath(config_path) if config_path else None,
        'tables': {'guides': PRODUCT_FILE_NAMES[product['mode']]['cell_guides'],
                   'constructs': PRODUCT_FILE_NAMES[product['mode']]['cell_constructs']},
        'renamed_qc_statistics': RENAMED_QC_STATISTICS,
    }
    return grna_io.write_step_record(
        record_path, step='step4', library=None, settings=_plain(settings),
        inputs={'match_files': _plain(step3.get('inputs') or [])},
        outputs={name: path for name, path in outputs.items() if os.path.exists(path)},
        extra=_plain(extra))


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Assign gRNAs to cells via UMI deduplication"
    )
    parser.add_argument("--config", required=True, help="Path to config.yaml")
    parser.add_argument("--ncpus", type=int, default=1,
                        help="Number of CPUs for parallel library processing")
    parser.add_argument(
        "--source-mode", "--source_mode",
        choices=('auto', 'dedicated', 'gex', 'combined'),
        default='auto',
        help=(
            "Evidence product to build. auto preserves the dedicated-only "
            "workflow unless gex_decontamination Step1c/merge is enabled."
        ),
    )
    parser.add_argument(
        "--output-namespace", default=None,
        help="Override gex_decontamination.step1c.output_namespace",
    )
    parser.add_argument(
        "--legacy-step3", action="store_true",
        help=("Accept match files made before step records existed. They are taken as "
              "matched under the v2.1 rules (grna_matching.compat: v2_1); the Step 4 "
              "record says so and lists the libraries without a record."),
    )
    parser.add_argument(
        "--allow-missing-library", action="store_true",
        help=("Skip a library whose match file is missing instead of stopping; the skip "
              "is written to the Step 4 record."),
    )
    args = parser.parse_args(argv)

    cfg = load_config(args.config)
    output_dir = cfg['paths']['output_dir']
    ga = cfg['guide_assignment']
    options = pipeline_config.guide_options(cfg)
    dedup_ibar = ga.get('umi_dedup_ibar', True)
    max_umi_edits = ga.get('max_umi_edits', 1)
    min_reads_per_umi = options['min_reads_per_umi']
    compute_saturation = ga.get('compute_saturation_curve', True)
    decontam = cfg.get('gex_decontamination', {})
    step1c_cfg = decontam.get('step1c', {})
    combine_cfg = decontam.get('combine_with_grna_arm', {})
    gex_namespace = (
        args.output_namespace
        or step1c_cfg.get('output_namespace', 'gex_grna_identity')
    )

    # Auto-override: disable iBAR dedup when ibar_length == 0
    ibar_length = cfg.get('grna_structure', {}).get('ibar_length', 7)
    if ibar_length == 0 and dedup_ibar and not enabled(cfg):
        print("  NOTE: ibar_length=0 in config → overriding umi_dedup_ibar to False")
        dedup_ibar = False

    print(f"\n{'='*60}")
    print(f"  Step 4: Cell-Level gRNA Assignment")
    print(f"  iBAR length:             {ibar_length}")
    print(f"  UMI dedup iBAR grouping: {dedup_ibar}")
    print(f"  UMI max edits:           {max_umi_edits}")
    print(f"  Detection count:         {guide_calls.detection_count_column(min_reads_per_umi)} "
          f"(guide_assignment.min_reads_per_umi: {min_reads_per_umi})")
    print(f"  Saturation curve:        {compute_saturation}")
    print(f"  Parallel CPUs:           {args.ncpus}")
    print(f"  Requested source mode:   {args.source_mode}")
    print(f"  Legacy Step 3 inputs:    {args.legacy_step3}")
    print(f"{'='*60}")

    # Remove first, write last (B2C 4.2): every requested product's Step 4
    # record goes before any input is checked, so a failed check or a failure
    # in an earlier product never leaves a record certifying an old product.
    try:
        modes = resolve_modes(args.source_mode, decontam)
    except ValueError:
        for mode in PRODUCT_FILE_NAMES:
            grna_io.remove_step_record(step4_record_path(output_dir, mode, gex_namespace))
        raise
    for mode in modes:
        grna_io.remove_step_record(step4_record_path(output_dir, mode, gex_namespace))

    # Load reference table for design annotations
    ref_path = cfg['paths']['grna_reference']
    ref_df = None
    available_cols = []
    annotation_cols = ['grna_name', 'position', 'stem_variant', 'pair_id',
                       'target_combo', 'target_version', 'gi_pair', 'gi_version', 'guide_unit_id']
    if os.path.exists(ref_path):
        if enabled(cfg):
            ref_df = read_reference(ref_path)
            ref_df = pd.DataFrame(compile_design(ref_df, cfg)['rows'])
        else:
            ref_df = read_reference(ref_path, numeric_position=True,
                                    dual_mode=bool(ga.get('dual_guide_counting_mode', False)))
        available_cols = [c for c in annotation_cols if c in ref_df.columns]
        if available_cols:
            print(f"\n  Loaded reference annotations: {available_cols}")
        else:
            ref_df = None
            available_cols = []

    # Resolve inputs and verify every match file's step record before any
    # product is rewritten.
    plans = {}
    verified = {}
    for mode in modes:
        skipped = []
        tasks = _source_mode_tasks(cfg, output_dir, mode, gex_namespace,
                                   allow_missing_library=args.allow_missing_library,
                                   skipped=skipped)
        step3 = check_match_records(tasks, ref_path, legacy_step3=args.legacy_step3, cache=verified)
        plans[mode] = (tasks, skipped, step3)
    compats = {plan[2]['compat'] for plan in plans.values()}
    if len(compats) > 1:
        raise ValueError("the products' match files were made under different grna_matching.compat "
                         f"values {sorted(map(str, compats))}; rerun Step 3 and Step 1c under one value")
    compat = next(iter(compats))
    print(f"  grna_matching.compat of the match files: {compat or 'current rules'}"
          + (" (--legacy-step3: match files without a record taken as v2_1)" if args.legacy_step3 else ""))
    check_config_compat(options['grna_matching_compat'], plans)

    libraries = sorted({library for tasks, _, _ in plans.values() for _, library, _, _ in tasks})
    resolvers = sample_resolvers(cfg, args.config, libraries)

    for mode in modes:
        tasks, skipped, step3 = plans[mode]
        # This product's record was removed at the start of main().
        record_path = step4_record_path(output_dir, mode, gex_namespace)
        print(f"\n  Streaming {mode} UMI evidence across libraries...")
        product = _stream_assignment_product(
            cfg,
            output_dir,
            mode,
            gex_namespace,
            dedup_ibar,
            max_umi_edits,
            min_reads_per_umi,
            args.ncpus,
            ref_df,
            available_cols if ref_df is not None else [],
            tasks=tasks,
            sample_resolvers_by_library=resolvers,
            config_path=args.config,
            skipped=skipped,
            step3=step3,
        )
        assign_dir = _write_assignment_product(product, output_dir, gex_namespace)
        outputs = dict(product['outputs'])
        if mode == 'dedicated':
            outputs.update(write_dedicated_qc(product, assign_dir, ga, ref_df,
                                              available_cols, min_reads_per_umi,
                                              compute_saturation=compute_saturation))
        write_step4_record(record_path, product, cfg, config_path=args.config,
                           max_umi_edits=max_umi_edits, dedup_ibar=dedup_ibar,
                           outputs=outputs, allow_missing_library=args.allow_missing_library)
        print(f"  Step record: {record_path}")

    print(f"\n{'='*60}")
    print(f"  Step 4 complete!")
    print(f"{'='*60}")


def cli(argv=None):
    """Command-line entry: a stop (ValueError, including config errors, or OSError
    such as a missing match file) prints one ERROR line (DESIGN 18.5 item 7) and
    exits 1; internal-check failures keep their traceback."""
    try:
        main(argv)
    except (ValueError, OSError) as error:
        print(f"[04_assign_grna_to_cells] ERROR: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(cli())
