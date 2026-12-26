"""Translate the Step 4 evidence and calls into a versioned AnnData interface.

Two layers of guide fields live in the final object (B2C section 6.1 of
`.agents/dev/native_gex_v3/cell_calling/BARCODE_TO_CELL_DESIGN.md`):

* the versioned contract of `uns['grna_schema']` (version 1, unchanged keys,
  plus `cache_content_sha256`), `obsm['gRNA_counts']`,
  `obsm['gRNA_assignment']`, `uns['gRNA_names']`, `uns['grna_features']`,
  `obs['grna_observed_*']`, `obs['grna_primary_*']` (`attach_contract`);
* the guide-first record of decision D14 (`attach_guide_record`):
  `obsm['gRNA_counts_r2']`, `obs['grna_n_guides_detected']` (distinct guide
  names detected), `obs['grna_n_constructs']` (distinct resolved constructs:
  status `complete` or `one_arm`), `obs['grna_construct_class']` (`none` for a
  cell with no detected guide), `obs['grna_observed_umis_r2']`,
  `uns['grna_cell_constructs']` (Step 4's construct table restricted to the
  cells, key column `cell_id`, sorted by cell then construct) and
  `uns['grna_calls']` (version 1, filled from Step 4's record);
* in single-guide iBAR runs, when the guide table carries the iBAR UMI counts
  (`umi_count_ibar_own`, `umi_count_ibar_other`, `umi_count_ibar_unmatched`):
  `obs['grna_ibar_own_umis']`, `obs['grna_ibar_other_umis']`,
  `obs['grna_ibar_unmatched_umis']` (sums over the cell's detected guides) and
  `uns['grna_calls']['ibar_umis']` (totals and shares per library). These are
  information only: no call, threshold, class or label reads them.

`uns` tables are not subset when the object is subset. The per-guide table
stays a Step 4 file bound by path and hash (`uns['grna_calls']`).
"""

import hashlib
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

try:
    import scripts.guide_calls as guide_calls
except ModuleNotFoundError as _error:
    if _error.name not in ("scripts", "scripts.guide_calls"):
        raise
    import guide_calls


SCHEMA = 1
CALLS_VERSION = 1

# Step 4 file names per source (B2C 4.5); equal to
# scripts/04_assign_grna_to_cells.py PRODUCT_FILE_NAMES (pinned by a test).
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

RESOLVED_CONSTRUCT_STATUSES = ('complete', 'one_arm')
NO_GUIDE_CLASS = 'none'

# obs columns stored as categoricals (B2C 6.1, "Stored form"): the 24 that are
# categorical in the pilot object plus grna_construct_class. a6 reads
# target_combo, sample and sublibrary as categorical groups with h5py.
DECLARED_CATEGORICALS = (
    'sample', 'species', 'bc1_well', 'bc2_well', 'bc3_well', 'sublibrary', 'combo_type',
    'detection_status', 'pair_id', 'target_combo', 'gi_pair', 'pos1_grna', 'pos2_grna',
    'pos1_ibar', 'pos2_ibar', 'pos1_target', 'pos2_target', 'inferred_pos1_grna',
    'inferred_pos2_grna', 'inferred_pos1_target', 'inferred_pos2_target', 'target_gene',
    'grna_primary_guides', 'grna_primary_targets', 'grna_construct_class',
)
# The nine legacy single-guide obs columns (written only in single-guide mode)
# stay categorical as in v2.1.
LEGACY_SINGLE_GUIDE_CATEGORICALS = (
    'grna_names', 'target_genes', 'target_combos', 'pair_ids', 'positions', 'gi_pairs',
    'gi_versions', 'target_versions', 'ibar_seqs',
)
DECLARED_CATEGORICALS = DECLARED_CATEGORICALS + LEGACY_SINGLE_GUIDE_CATEGORICALS


def product_paths(output_dir, source, gex_namespace='gex_grna_identity'):
    """Every Step 4 file of one source, by role (`PRODUCT_FILE_NAMES`)."""
    if source not in PRODUCT_FILE_NAMES:
        raise ValueError(f"Unknown guide evidence source: {source}")
    base = Path(output_dir) / (gex_namespace if source == 'gex' else '') / 'grna_assignment'
    return {role: base / name for role, name in PRODUCT_FILE_NAMES[source].items()}


def digest(path):
    with Path(path).open('rb') as stream:
        result = hashlib.sha256()
        for chunk in iter(lambda: stream.read(1024**2), b''):
            result.update(chunk)
        return result.hexdigest()


def guide_table(names, evidence, reference):
    """One record per count-matrix column; ambiguous names stay visible but cannot be rescued."""
    reference = reference.fillna('')
    ref_groups = {str(name): group for name, group in reference.groupby('grna_name')}

    def values(table, column):
        return {str(value) for value in table[column] if str(value)} if column in table else set()

    def unique_by_guide(column):
        if column not in evidence:
            return {}
        compact = evidence[['grna_name',column]].drop_duplicates().fillna('')
        return {name: values(group,column) for name,group in compact.groupby('grna_name')}

    observed_targets = unique_by_guide('target_gene')
    observed_positions = unique_by_guide('position')

    rows = []
    for name in names:
        ref = ref_groups.get(name, pd.DataFrame())
        sequences = values(ref, 'grna_seq')
        targets = values(ref, 'target_gene') | observed_targets.get(name,set())
        positions = {int(float(value.removeprefix('pos'))) for value in
                     (values(ref, 'position') or observed_positions.get(name,set()))}
        positions.discard(0)
        barcodes = sorted(values(ref, 'ibar_seq'))
        status = 'not_in_reference' if ref.empty else 'ambiguous' if (
            len(sequences) != 1 or len(targets) != 1 or len(positions) > 1) else 'resolved'
        barcode_design = ('unknown' if 'ibar_seq' not in ref else
                          'none' if not barcodes else 'mixed' if ref.ibar_seq.eq('').any() else 'present')
        rows.append(dict(guide_id=name, target_gene=next(iter(targets)) if len(targets) == 1 else '',
                         spacer=next(iter(sequences)) if len(sequences) == 1 else '',
                         position=next(iter(positions)) if len(positions) == 1 else 0,
                         identity_status=status, ibar_design=barcode_design))
    result = pd.DataFrame(rows, columns=['guide_id','target_gene','spacer','position','identity_status','ibar_design'])
    result.index = pd.Index(names, dtype=str, name='guide_key')
    return result


def assignment_matrix(rows, counts, cells, guides, dual):
    """Use accepted Step 4 rows, never a second threshold on aggregate counts."""
    if rows.empty:
        return sparse.csr_matrix(counts.shape, dtype=np.uint8)
    rows = rows.loc[rows.bc_wells.isin(cells)].fillna('')
    if dual:
        rows = rows.loc[rows.pair_id.ne('')]
        if 'detection_status' in rows:
            rows = rows.loc[rows.detection_status.isin(['complete','inferred'])]
        hits = pd.concat([rows.loc[pd.to_numeric(rows[f'pos{arm}_umi']).gt(0),
                                   ['bc_wells',f'pos{arm}_grna']].rename(columns={f'pos{arm}_grna':'grna_name'})
                          for arm in (1, 2)], ignore_index=True)
    else:
        hits = rows.loc[pd.to_numeric(rows.umi_count).gt(0), ['bc_wells','grna_name']]
    hits = hits.drop_duplicates()
    rr = pd.Index(cells).get_indexer(hits.bc_wells)
    cc = pd.Index(guides).get_indexer(hits.grna_name)
    if len(hits) and ((cc < 0).any() or (np.asarray(counts[rr, cc]).ravel() <= 0).any()):
        raise ValueError('Step 4 call is missing from the cached UMI matrix')
    return sparse.csr_matrix((np.ones(len(hits), dtype=np.uint8), (rr, cc)), shape=counts.shape)


def describe_assignments(adata, calls, features, tier='primary'):
    calls = calls.tocsr()
    targets = features.target_gene.to_numpy()
    ids = features.guide_id.to_numpy()
    indices = (calls.indices[start:stop] for start,stop in zip(calls.indptr[:-1],calls.indptr[1:]))
    values = [(json.dumps(sorted(ids[cols])), json.dumps(sorted(set(targets[cols]) - {''}))) for cols in indices]
    adata.obs[f'grna_{tier}_n_guides'] = np.diff(calls.indptr)
    adata.obs[f'grna_{tier}_guides'] = [entry[0] for entry in values]
    adata.obs[f'grna_{tier}_targets'] = [entry[1] for entry in values]


def evidence_totals(evidence, cells, names):
    retained = evidence.loc[evidence.bc_wells.isin(cells)]
    totals = retained.groupby('bc_wells').umi_count.sum().reindex(cells,fill_value=0).to_numpy(dtype=np.int64)
    unknown = retained.loc[~retained.grna_name.isin(names)]
    unresolved = unknown.groupby('bc_wells').umi_count.sum().reindex(cells,fill_value=0).to_numpy(dtype=np.int64)
    return totals, unresolved


def content_digest(path):
    """SHA-256 of the decompressed content of a gzip file (else of its bytes)."""
    with Path(path).open('rb') as stream:
        gz = stream.read(2) == b'\x1f\x8b'
    if not gz:
        return digest(path)
    import gzip
    result = hashlib.sha256()
    with gzip.open(path, 'rb') as stream:
        for chunk in iter(lambda: stream.read(1024**2), b''):
            result.update(chunk)
    return result.hexdigest()


def attach_contract(adata, counts, calls, evidence, assignment, reference, cache, options, source, source_keys,
                    cache_relative, cache_totals=None):
    """`uns['grna_schema']` and the fields it describes.

    `options` holds `min_umi_threshold`, `dual_guide_counting_mode` and
    `multiplet_strategy`; Step 5 fills them from Step 4's record (B2C 6.1),
    so the schema and `uns['grna_calls']` cannot disagree.
    """
    names = list(adata.uns['gRNA_names'])
    features = guide_table(names, evidence, reference)
    if 'pair_id' in reference:
        constructs = reference.loc[reference.pair_id.ne('')].groupby('pair_id').target_gene.agg(
            lambda values: sorted(set(values)-{''}))
        adata.uns['grna_construct_targets'] = {str(key): value for key,value in constructs.items()}
    total, omitted = (evidence_totals(evidence, adata.obs_names, names) if cache_totals is None else cache_totals)
    if not np.array_equal(np.asarray(counts.sum(axis=1)).ravel(), total - omitted):
        raise ValueError('Step 4 guide matrix and UMI ledger totals do not match')
    adata.uns['grna_features'] = features
    adata.obs['grna_observed_umis'] = total
    adata.obs['grna_observed_n_guides'] = counts.getnnz(axis=1)
    adata.obs['grna_unindexed_umis'] = omitted
    ambiguous = features.identity_status.ne('resolved').to_numpy()
    adata.obs['grna_unresolved_identity_umis'] = np.asarray(counts[:,ambiguous].sum(axis=1)).ravel() + omitted
    describe_assignments(adata, calls, features)
    if options.get('dual_guide_counting_mode',False):
        if 'pair_id' in assignment:
            compatible = assignment.loc[assignment.pair_id.fillna('').ne('')].copy()
        else:
            compatible = assignment.iloc[:0].copy()
        linked = compatible.groupby('bc_wells').pair_id.nunique() if 'pair_id' in compatible else pd.Series(dtype=int)
        adata.obs['grna_primary_n_resolved_constructs'] = linked.reindex(adata.obs_names,fill_value=0).astype(int)
        partners = []
        for arm in (1, 2):
            col = f'inferred_pos{arm}_grna'
            if col in compatible:
                kept = compatible.loc[compatible[col].fillna('').ne(''), ['bc_wells','pair_id',col]].copy()
                kept.columns = ['bc_wells','construct_id','guide_id']
                kept['position'] = arm
                partners.append(kept)
        inferred = pd.concat(partners,ignore_index=True).drop_duplicates() if partners else pd.DataFrame()
        if not inferred.empty:
            inferred = inferred.loc[inferred.bc_wells.isin(adata.obs_names)].reset_index(drop=True)
            inferred.index = inferred.index.astype(str)
            adata.uns['grna_inferred_partners'] = inferred.rename(columns={'bc_wells':'cell_id'})
    adata.uns['grna_schema'] = dict(
        version=SCHEMA, source=source, count_key='gRNA_counts', primary_key='gRNA_assignment',
        feature_key='grna_features', source_suffixes=source_keys,
        assignment_mode='pair_sum' if options.get('dual_guide_counting_mode',False) else 'single',
        primary_umi_threshold=int(options['min_umi_threshold']),
        multiplet_strategy=options.get('multiplet_strategy','all'),
        cache_path=cache_relative, cache_sha256=digest(cache),
        cache_content_sha256=content_digest(cache),
    )


def summarize_cache(path, cells, names, *, r2=False):
    """Stream the ledger instead of keeping reads for all non-GEX barcodes in memory.

    Returns `(metadata, (total, omitted))`; with `r2=True` a third value, the
    per-cell sum of `umi_count_r2` (None when the ledger has no such column).
    """
    keys = {'bc_wells','grna_name','target_gene','position','umi_count'}
    if r2:
        keys.add('umi_count_r2')
    indexed = set(names)
    cell_index = pd.Index(cells)
    total = np.zeros(len(cells),dtype=np.int64)
    omitted = total.copy()
    total_r2 = None
    metadata = None
    for frame in pd.read_csv(path,usecols=lambda col:col in keys,keep_default_na=False,
                             dtype={'bc_wells':str,'grna_name':str},chunksize=300_000):
        rows = cell_index.get_indexer(frame.bc_wells)
        use = rows>=0
        valid = frame.loc[use]
        unknown = ~valid.grna_name.isin(indexed).to_numpy()
        np.add.at(total,rows[use],valid.umi_count.to_numpy(dtype=np.int64))
        np.add.at(omitted,rows[use][unknown],valid.umi_count.to_numpy(dtype=np.int64)[unknown])
        if 'umi_count_r2' in valid:
            total_r2 = np.zeros(len(cells), dtype=np.int64) if total_r2 is None else total_r2
            np.add.at(total_r2, rows[use], valid.umi_count_r2.to_numpy(dtype=np.int64))
        observed = valid.drop(columns=['bc_wells','umi_count','umi_count_r2'],errors='ignore').drop_duplicates()
        metadata = observed if metadata is None else pd.concat([metadata,observed]).drop_duplicates()
    result = metadata if metadata is not None else pd.DataFrame(columns=['grna_name']), (total, omitted)
    if r2:
        return result + (total_r2,)
    return result


# ---------------------------------------------------------------------------
# Guide-first record (B2C 6.1, decision D14)
# ---------------------------------------------------------------------------


def read_guide_table(path):
    """Step 4's guide table (`grna_cell_guides*.tsv.gz`); names such as `NA` stay names."""
    table = pd.read_csv(path, sep='\t', keep_default_na=False, dtype=str)
    for column in ('umi_count', 'umi_count_r2', 'umi_count_raw', 'read_count', 'detection_count',
                   *guide_calls.IBAR_COUNT_COLUMNS):
        if column in table:
            table[column] = pd.to_numeric(table[column]).astype(np.int64)
    return table


def read_construct_table(path):
    """Step 4's construct table (`grna_cell_constructs*.tsv.gz`), counts as integers."""
    table = pd.read_csv(path, sep='\t', keep_default_na=False, dtype=str)
    for column in table:
        if column.endswith(('umi_count', 'umi_count_r2', 'umi_count_raw', 'detection_count')):
            table[column] = pd.to_numeric(table[column].replace('', '0')).astype(np.int64)
    return table


def cell_guide_summary(guides, constructs, cells):
    """Per-cell summaries of the guide-first record, in the order of `cells`.

    `grna_n_guides_detected`: distinct guide names in the guide table;
    `grna_n_constructs`: distinct constructs of status `complete` or
    `one_arm` in the construct table; `grna_construct_class`: Step 4's class
    of the barcode, `none` when no guide is detected. Counts are 64-bit.
    """
    index = pd.Index(np.asarray(list(cells), dtype=object), dtype=object)
    frame = pd.DataFrame(index=index)
    kept = guides.loc[guides['bc_wells'].isin(index)] if len(guides) else guides
    n_guides = kept.groupby('bc_wells')['grna_name'].nunique() if len(kept) else pd.Series(dtype=np.int64)
    frame['grna_n_guides_detected'] = n_guides.reindex(index, fill_value=0).to_numpy(dtype=np.int64)
    resolved = constructs.loc[constructs['bc_wells'].isin(index)
                              & constructs['status'].isin(RESOLVED_CONSTRUCT_STATUSES)
                              & constructs['construct'].ne('')] if len(constructs) else constructs
    n_constructs = (resolved.groupby('bc_wells')['construct'].nunique() if len(resolved)
                    else pd.Series(dtype=np.int64))
    frame['grna_n_constructs'] = n_constructs.reindex(index, fill_value=0).to_numpy(dtype=np.int64)
    if len(kept) and 'grna_construct_class' in kept:
        classes = kept.groupby('bc_wells')['grna_construct_class'].agg(lambda values: sorted(set(values)))
        mixed = classes[classes.map(len) > 1]
        if len(mixed):
            raise ValueError(f"Step 4 guide table gives barcode {mixed.index[0]} more than one "
                             f"grna_construct_class: {mixed.iloc[0]}")
        cls = classes.map(lambda values: values[0])
    else:
        cls = pd.Series(dtype=object)
    frame['grna_construct_class'] = np.asarray(cls.reindex(index).fillna(NO_GUIDE_CLASS).astype(object),
                                               dtype=object)
    return frame


IBAR_OBS_COLUMNS = tuple(f'grna_ibar_{name}_umis' for name in guide_calls.IBAR_CLASSES)


def cell_ibar_summary(guides, cells):
    """Per-cell sums of the guide table's iBAR UMI counts, or None without them.

    Columns `IBAR_OBS_COLUMNS` (64-bit, 0 for a cell with no detected guide),
    in the order of `cells`. Information only.
    """
    columns = list(guide_calls.IBAR_COUNT_COLUMNS)
    if guides is None or not set(columns) <= set(guides.columns):
        return None
    index = pd.Index(np.asarray(list(cells), dtype=object), dtype=object)
    kept = guides.loc[guides['bc_wells'].isin(index)]
    sums = kept.groupby('bc_wells')[columns].sum() if len(kept) else pd.DataFrame(columns=columns)
    frame = pd.DataFrame(index=index)
    for obs_column, column in zip(IBAR_OBS_COLUMNS, columns):
        frame[obs_column] = sums[column].reindex(index, fill_value=0).to_numpy(dtype=np.int64)
    return frame


def ibar_umis_record(guides, cells):
    """`uns['grna_calls']['ibar_umis']`: totals and shares per library over the cells.

    Basis: the detected guides of the cells in the object. A share with no
    UMI is stored as an empty string (HDF5 has no null). None without the
    counts.
    """
    if guides is None or not set(guide_calls.IBAR_COUNT_COLUMNS) <= set(guides.columns):
        return None
    kept = guides.loc[guides['bc_wells'].isin(set(cells))]
    totals = guide_calls.ibar_count_totals(kept)

    def plain(entry):
        return {key: ('' if value is None else value) for key, value in entry.items()}

    return {'basis': 'detected guides of the cells in the object (guide table rows)',
            'libraries': {name: plain(entry) for name, entry in totals['libraries'].items()},
            'all': plain(totals['all'])}


def ibar_umis_json(record):
    """`ibar_umis_record` for a JSON record: the empty-string shares (the HDF5
    workaround) become null. None stays None."""
    if record is None:
        return None

    def null(entry):
        return {key: (None if key.endswith('_share') and value == '' else value) for key, value in entry.items()}

    return dict(record, libraries={name: null(entry) for name, entry in record['libraries'].items()},
                all=null(record['all']))


def cell_construct_table(constructs, cells):
    """`uns['grna_cell_constructs']`: the construct table of the cells.

    Key column `cell_id` (the row name of the cell) replaces `bc_wells`;
    rows sorted by cell, then construct; string index `0..n-1`.
    """
    cells = set(cells)
    table = constructs.loc[constructs['bc_wells'].isin(cells)].copy() if len(constructs) else constructs.copy()
    table = table.rename(columns={'bc_wells': 'cell_id'})
    if 'cell_id' not in table:
        table.insert(0, 'cell_id', pd.Series(dtype=object))
    table = table.sort_values(['cell_id', 'construct'] if 'construct' in table else ['cell_id'],
                              kind='mergesort').reset_index(drop=True)
    table.index = pd.Index([str(i) for i in range(len(table))], dtype=object)
    return table


def calls_record(record, *, legacy_step4, guides_path, constructs_path, base_dir, record_path,
                 deprecated_columns, config_options=None, r2_layer_present=True):
    """`uns['grna_calls']` (version 1), filled from Step 4's record.

    With `legacy_step4` (a Step 4 product without a record) the values come
    from `config_options` (the config's `guide_assignment` and
    `grna_matching.compat`) and the record fields are empty strings.
    Missing values are stored as empty strings (HDF5 has no null); so is
    `r2_count_key` when the object has no `obsm['gRNA_counts_r2']`
    (`r2_layer_present` False, DESIGN 18.5 item 7).
    """
    def stamp(path):
        if path is None or not Path(path).is_file():
            return '', '', ''
        return (os.path.relpath(Path(path).resolve(), Path(base_dir).resolve()), digest(path),
                content_digest(path))

    guides_rel, guides_sha, guides_content = stamp(guides_path)
    constructs_rel, constructs_sha, constructs_content = stamp(constructs_path)
    if record is not None:
        settings = record['body']['settings']
        detection = settings.get('detection') or {}
        collapse = settings.get('collapse') or {}
        compat = settings.get('compat')
        record_rel, record_sha = stamp(record_path)[:2]
    else:
        options = config_options or {}
        detection = {'mode': '', 'rule': '', 'min_umi_threshold': options.get('min_umi_threshold'),
                     'min_reads_per_umi': options.get('min_reads_per_umi', 1), 'detection_count': '',
                     'infer_missing_partner': None}
        collapse = {'rule': '', 'max_umi_edits': options.get('max_umi_edits', 1)}
        compat = options.get('compat')
        record_rel, record_sha = '', ''
    infer = detection.get('infer_missing_partner')
    return {
        'version': CALLS_VERSION,
        'detection_mode': str(detection.get('mode') or ''),
        'detection_rule': str(detection.get('rule') or ''),
        'min_umi_threshold': int(detection.get('min_umi_threshold') or 0),
        'min_reads_per_umi': int(detection.get('min_reads_per_umi') or 1),
        'detection_count': str(detection.get('detection_count') or ''),
        'infer_missing_partner': '' if infer is None else bool(infer),
        'collapse_rule': str(collapse.get('rule') or ''),
        'max_umi_edits': int(collapse.get('max_umi_edits') if collapse.get('max_umi_edits') is not None else 1),
        'compat': '' if compat is None else str(compat),
        'guides_path': guides_rel, 'guides_sha256': guides_sha, 'guides_content_sha256': guides_content,
        'constructs_path': constructs_rel, 'constructs_sha256': constructs_sha,
        'constructs_content_sha256': constructs_content,
        'r2_count_key': 'gRNA_counts_r2' if r2_layer_present else '',
        'step4_record_path': record_rel, 'step4_record_sha256': record_sha,
        'legacy_step4': bool(legacy_step4),
        'deprecated_columns': list(deprecated_columns),
    }


def schema_options(record, config_guide_assignment):
    """Options for `attach_contract` from Step 4's record (else the config)."""
    if record is None:
        source = dict(config_guide_assignment or {})
        threshold = source.get('min_umi_threshold')
    else:
        settings = record['body']['settings']
        source = dict(settings.get('guide_assignment') or {})
        threshold = (settings.get('detection') or {}).get('min_umi_threshold', source.get('min_umi_threshold'))
    if threshold is None:
        raise ValueError('guide_assignment.min_umi_threshold is not recorded by Step 4 nor set in the config')
    return {'min_umi_threshold': int(threshold),
            'dual_guide_counting_mode': bool(source.get('dual_guide_counting_mode', False)),
            'multiplet_strategy': source.get('multiplet_strategy', 'all') or 'all'}


# ---------------------------------------------------------------------------
# Stored form
# ---------------------------------------------------------------------------


def _is_text(values):
    if isinstance(values.dtype, pd.StringDtype):
        return True
    if values.dtype != object or not len(values):
        return values.dtype == object and not len(values)
    return values.map(lambda v: isinstance(v, str) or v is None
                      or (isinstance(v, float) and np.isnan(v))).all()


def plain_frame(frame, categorical=()):
    """Object strings in one DataFrame; `categorical` columns as categoricals.

    The index and every text column (pandas string dtype, or object holding
    only strings and missing values) become object strings; a text column
    with missing values becomes categorical, because an object string column
    cannot hold a missing value on disk. Columns named in `categorical` are
    stored as categoricals with object categories in sorted order.
    """
    frame.index = pd.Index(np.asarray([str(value) for value in frame.index], dtype=object), dtype=object,
                           name=frame.index.name)
    for column in list(frame.columns):
        values = frame[column]
        if column in categorical:
            if isinstance(values.dtype, pd.CategoricalDtype):
                values = values.astype(object).where(values.notna(), None)
            text = values.map(lambda v: v if v is None or (isinstance(v, float) and np.isnan(v)) else str(v))
            categories = pd.Index(sorted({v for v in text if isinstance(v, str)}), dtype=object)
            frame[column] = pd.Categorical(text, categories=categories)
            continue
        if isinstance(values.dtype, pd.CategoricalDtype):
            categories = values.cat.categories
            if isinstance(categories.dtype, pd.StringDtype) or categories.dtype == object:
                frame[column] = values.cat.set_categories(
                    pd.Index(np.asarray(categories.astype(str), dtype=object), dtype=object))
            continue
        if _is_text(values):
            if values.isna().any():
                text = values.astype(object).where(values.notna(), None)
                categories = pd.Index(sorted({v for v in text if isinstance(v, str)}), dtype=object)
                frame[column] = pd.Categorical(text, categories=categories)
            else:
                frame[column] = pd.Series(np.asarray(values.astype(str), dtype=object), index=frame.index,
                                          dtype=object)
    return frame


def _plain_uns(value):
    if isinstance(value, pd.DataFrame):
        return plain_frame(value.copy())
    if isinstance(value, dict):
        return {str(key): _plain_uns(item) for key, item in value.items()}
    return value


def plain_strings(adata, categorical=DECLARED_CATEGORICALS):
    """The one helper run before writing the final object (B2C 6.3).

    Every index and text column of `obs`, `var` and the `uns` tables becomes
    object strings, and the declared categorical list is applied to `obs`, so
    the file writes under anndata 0.12 (which cannot write pandas string
    arrays) and 0.13 alike. The row index stays unnamed.
    """
    adata.obs = plain_frame(adata.obs.copy(), categorical)
    adata.obs.index.name = None
    adata.var = plain_frame(adata.var.copy())
    for key in list(adata.uns.keys()):
        adata.uns[key] = _plain_uns(adata.uns[key])
    return adata
