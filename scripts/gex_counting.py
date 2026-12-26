"""Shared molecule counting, native cell calls and sparse products of GEX Step 1a.

STAR (unique and fractional) and kallisto adapters supply compatibility
evidence; assignment and UMI policies are independent of the aligner. The run
context (`gex_run_context.GexRunContext`) supplies sample masks, well labels,
thresholds and the cell call; no vendor code is imported.

Product contract (DESIGN.md section 7.6): `process/tscp_assignment.csv.gz`
(deterministic gzip), the `aw_uf_*` process tables, `agg_sample_summary.csv`
with one row per sample, and per sample `DGE_unfiltered` (always) and
`DGE_filtered` (when the sample called). Gene names follow decision D7: the
bare symbol made unique (`unique_gene_names`); `var` carries `gene_id`,
`gene_name` and `genome`. Every H5AD goes through `legacy_string_frames`.
"""
from __future__ import annotations

import shutil
import time
from array import array
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import io as sio, sparse

try:
    from scripts.gex_alignment import atomic_json, gene_cap
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.gex_alignment"):
        raise
    from gex_alignment import atomic_json, gene_cap
try:
    from scripts.kallisto_count_parallel import barcode_shards, count_shards
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.kallisto_count_parallel"):
        raise
    from kallisto_count_parallel import barcode_shards, count_shards
try:
    import scripts.gex_stats as gex_stats
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.gex_stats"):
        raise
    import gex_stats


TSCP_ASSIGNMENT_NAME = "tscp_assignment.csv.gz"
LEGACY_TSCP_ASSIGNMENT_NAME = "tscp_assignment.csv"
SAMPLE_SUMMARY_NAME = "agg_sample_summary.csv"
GENE_NAME_STYLES = ("symbol", "symbol_genome")

# dtype of every column of cell_metadata.csv and the assignment tables that a
# reader must not leave to inference (DESIGN.md section 7.6).
CELL_METADATA_DTYPES = {
    "bc_wells": str, "bc1_wind": "int64", "bc2_wind": "int64", "bc3_wind": "int64",
    "bc1_well": str, "bc2_well": str, "bc3_well": str, "bc1_set": str,
    "sublibrary": str, "sample": str,
}


class CellCallingFailed(RuntimeError):
    """At least one sample could not be called; products are written, nothing is sealed."""


def cell_metadata_dtypes(columns) -> dict:
    """``CELL_METADATA_DTYPES`` restricted to ``columns`` (for ``pandas.read_csv``)."""
    columns = set(columns)
    return {name: dtype for name, dtype in CELL_METADATA_DTYPES.items() if name in columns}


def read_cell_metadata(path) -> pd.DataFrame:
    """Read a ``cell_metadata.csv`` with the explicit dtype map; index ``bc_wells``."""
    header = pd.read_csv(path, nrows=0).columns
    obs = pd.read_csv(path, dtype=cell_metadata_dtypes(header), keep_default_na=False,
                      na_values={"tscp_exonic": ["", "nan", "NaN"]})
    obs = obs.set_index("bc_wells")
    obs.index = pd.Index(np.asarray(obs.index, dtype=object), dtype=object, name="bc_wells")
    for column in obs:
        if pd.api.types.is_string_dtype(obs[column].dtype) and not isinstance(
                obs[column].dtype, pd.CategoricalDtype):
            obs[column] = obs[column].astype(object)
    return obs


def read_features(reference, transcript_names):
    features = pd.read_csv(reference / "features.tsv", sep="\t", dtype=str).fillna("")
    required = {"transcript_id", "gene_id", "gene_name", "genome", "feature_type"}
    if not required <= set(features) or features["transcript_id"].duplicated().any():
        raise ValueError("Invalid kallisto features.tsv")
    if features[list(required)].eq("").any().any():
        raise ValueError("Empty reference feature identifier/annotation")
    if not features["feature_type"].isin(["transcript", "nascent"]).all():
        raise ValueError("Unknown reference feature_type")
    names = Path(transcript_names).read_text().splitlines()
    if len(names) != len(set(names)) or set(names) != set(features["transcript_id"]):
        raise ValueError("Kallisto target order/list disagrees with reference features")
    return features.set_index("transcript_id").loc[names].reset_index()


_INT32_MAX = int(np.iinfo(np.int32).max)
# Entries checked per step when confirming CSR order (bounds the temporary arrays).
_ORDER_CHECK_BLOCK = 1 << 24


def _csr_index_dtype(n_rows, n_columns, n_entries):
    """Index dtype that ``csr_matrix((data, (rows, columns)), shape)`` ends with.

    scipy (1.17 source: ``_coo.py`` COO constructor and ``_coo_to_compressed``)
    keeps int32 unless max(rows, columns) or max(entries, columns) exceeds
    2**31 - 1; then indices and indptr are int64.
    """
    return sparse.get_index_dtype(maxval=max(n_rows, n_columns, n_entries))


def _in_csr_order(row, column, n_columns):
    """Rows nondecreasing, columns strictly increasing within a row and in range."""
    if not len(row):
        return True
    if int(column.min()) < 0 or int(column.max()) >= n_columns:
        return False
    for start in range(0, len(row) - 1, _ORDER_CHECK_BLOCK):
        stop = min(start + _ORDER_CHECK_BLOCK, len(row) - 1)
        r0, r1 = row[start:stop], row[start + 1:stop + 1]
        c0, c1 = column[start:stop], column[start + 1:stop + 1]
        if not np.all((r1 > r0) | ((r1 == r0) & (c1 > c0))):
            return False
    return True


def matrix_from_database(connection, table, cells, n_features, integer=False):
    """(cells x features) CSR matrix of ``SUM(n)`` per (well, feature).

    The rows are read into typed buffers (8 B value, 4 B column, 4 B row per
    entry) instead of Python lists of boxed numbers, and, because the query
    returns them ordered by (well, feature) with ``cells`` sorted, the CSR
    arrays are built directly, without a COO step. The result equals the former
    ``csr_matrix((values, (rows, columns)), shape)`` in data, indices, indptr,
    dtypes (including the switch to int64 indices) and shape; rows that are not
    in CSR order go through that construction unchanged.
    """
    cell_index = {name: index for index, name in enumerate(cells)}
    shape = (len(cells), n_features)
    rows = array("i" if shape[0] <= _INT32_MAX else "q")
    columns = array("i" if n_features <= _INT32_MAX else "q")
    values = array("d")
    for well, feature, count in connection.execute(
        f"SELECT well,feature,SUM(n) FROM {table} GROUP BY well,feature ORDER BY well,feature"
    ):
        rows.append(cell_index[well])
        columns.append(feature)
        values.append(count)
    if integer and any(float(value) != int(value) for value in values):
        raise ValueError("Fractional counts must not be cast to integers")
    data = np.frombuffer(values, dtype=np.float64)
    if integer:
        data = data.astype(np.int64)
    del values
    row = np.frombuffer(rows, dtype=rows.typecode)
    column = np.frombuffer(columns, dtype=columns.typecode)
    if not _in_csr_order(row, column, n_features):
        return sparse.csr_matrix((data, (row, column)), shape=shape)
    index_dtype = _csr_index_dtype(shape[0], shape[1], len(data))
    indptr = np.zeros(shape[0] + 1, dtype=index_dtype)
    np.cumsum(np.bincount(row, minlength=shape[0]), out=indptr[1:])
    del row, rows
    indices = column.astype(index_dtype, copy=False)
    del column, columns
    matrix = sparse.csr_matrix((data, indices, indptr), shape=shape, copy=False)
    if matrix.indices.dtype != index_dtype:
        # scipy narrows int64 index arrays whose values fit in int32; keep its COO-path choice.
        matrix.indices = matrix.indices.astype(index_dtype)
        matrix.indptr = matrix.indptr.astype(index_dtype)
    return matrix


def whole_molecule_totals(matrix):
    """Gene weights conserve whole UMIs; keep float roundoff out of cell calls."""
    values = np.asarray(matrix.sum(axis=1)).ravel()
    rounded = np.rint(values)
    if not np.isfinite(values).all() or not np.allclose(values, rounded, rtol=0, atol=1e-6):
        raise ValueError("Gene weights do not conserve whole-molecule totals")
    return rounded.astype(np.int64)


def count_evidence(connection, classes, tx_features, gene_features, lookup, database,
                   assignment_path, options, *, aligned_reads, min_reads=1, kernel=None,
                   mutation_function=None, threads=1, diagnostics=None,
                   reference_seconds=0.0, spool_seconds=0.0, release_inputs=False):
    """Count backend-neutral compatibility evidence from a disk-backed read spool.

    ``release_inputs=True`` hands ``classes`` and ``lookup`` over: both are
    emptied in place once the barcode shards are counted, before the matrix is
    built (nothing after the shards reads them). The caller must not use them
    afterwards.
    """
    try:
        return _count_evidence(
            connection, classes, tx_features, gene_features, lookup, database,
            assignment_path, options, aligned_reads=aligned_reads, min_reads=min_reads,
            kernel=kernel, mutation_function=mutation_function, threads=threads,
            diagnostics=diagnostics, reference_seconds=reference_seconds,
            spool_seconds=spool_seconds, release_inputs=release_inputs)
    finally:
        # Validation can fail before the spool is closed for worker handoff.
        # Release the handle on that path too, including on shared filesystems.
        connection.close()


def _count_evidence(connection, classes, tx_features, gene_features, lookup, database,
                    assignment_path, options, *, aligned_reads, min_reads, kernel,
                    mutation_function, threads, diagnostics, reference_seconds, spool_seconds,
                    release_inputs=False):
    if isinstance(threads, bool) or not isinstance(threads, int) or threads < 1:
        raise ValueError("Counting threads must be a positive integer")
    gene_features = gene_features.reset_index(drop=True).copy()
    gene_features = gene_features.loc[:, ["gene_id", "gene_name", "genome"]].copy()
    gene_features["gene_name"] = gene_features["gene_name"].fillna(gene_features["gene_id"])
    gene_features = gene_features.astype(str).astype(object)
    # Gene tables of Parse-made references quote symbols; products carry bare names.
    gene_features["gene_name"] = gene_features["gene_name"].str.strip('"').astype(object)
    if gene_features["gene_id"].duplicated().any():
        raise ValueError("Reference gene IDs must be unique (paths.genome_dir all_genes.csv)")
    gene_index = {gene: index for index, gene in enumerate(gene_features["gene_id"])}
    unknown = set(tx_features["gene_id"]) - set(gene_index)
    if unknown:
        raise ValueError(f"Assigned genes absent from the GEX reference gene table: {sorted(unknown)[:10]}")
    native_annotation = {row.gene_id: (row.genome, row.gene_name)
                         for row in gene_features.itertuples()}
    for row in tx_features.itertuples():
        if native_annotation[row.gene_id][0] != row.genome:
            raise ValueError(f"Reference genome label mismatch for {row.gene_id}")
    phase_started = time.perf_counter()
    stats = Counter(pseudoaligned_reads=aligned_reads, molecules=0,
                    transcript_unresolved_molecules=0, multigene_molecules=0,
                    discarded_multigene_reads=0, assigned_read_support=0,
                    molecules_below_read_threshold=0)
    tx_genes = list(tx_features["gene_id"])
    if options["gene_assignment"] == "unique":
        multigene_ecs = {ec for ec, targets in classes.items()
                         if len({tx_genes[target] for target in targets}) > 1}
        stats["discarded_multigene_reads"] = sum(
            int(count) for ec, count in connection.execute("SELECT ec,SUM(n) FROM reads GROUP BY ec")
            if ec in multigene_ecs
        )
    include_transcripts = options["output_level"] in ("both", "transcript")
    # Gene cap (DESIGN.md D22 ruling): kallisto fractional only; 0 = off.
    cap = gene_cap(options)
    class_evidence = {ec: (frozenset(tx_genes[target] for target in targets), frozenset(targets))
                      for ec, targets in classes.items()}
    ranges = barcode_shards(connection, threads)
    workers = min(threads, len(ranges)) if ranges else 1
    connection.commit()
    connection.close()
    context = dict(lookup=lookup, classes=classes, tx_genes=tx_genes, options=options,
                   annotation=native_annotation, gene_index=gene_index, min_reads=min_reads,
                   include_transcripts=include_transcripts, kernel=kernel,
                   mutation_function=mutation_function, class_evidence=class_evidence,
                   max_genes_per_molecule=cap)
    connection, counters = count_shards(database, assignment_path, ranges, workers, context)
    stats.update(counters)
    if "max_genes_per_molecule" in options:
        # Recorded on the kallisto route only (STAR options carry no cap).
        stats["max_genes_per_molecule"] = cap
    if cap:
        stats.setdefault("capped_molecules", 0)
        stats.setdefault("assignment_rows", 0)
    if release_inputs:
        # The workers have exited and count_shards has cleared its module reference;
        # from here on only the result database is read. Free the evidence
        # structures before the matrix build (remedy R3, reports/kallisto_memory.md).
        del context
        class_evidence.clear()
        classes.clear()
        lookup.clear()
    correction_seconds = time.perf_counter() - phase_started
    phase_started = time.perf_counter()
    try:
        cells = [row[0] for row in connection.execute("SELECT DISTINCT well FROM gene_counts ORDER BY well")]
        if not cells:
            all_capped = (connection.execute("SELECT COALESCE(SUM(n),0) FROM capped").fetchone()[0]
                          if cap else 0)
            if all_capped:
                # Every counted molecule was capped: name the cap, not the reference.
                raise ValueError(
                    f"No gene-resolved molecules: all {all_capped} counted molecules have more than "
                    f"{cap} candidate genes and were capped (gex_alignment.kallisto.max_genes_per_molecule"
                    f" = {cap}); inspect reference/strand settings, or raise the cap (0 = off)")
            raise ValueError("No gene-resolved molecules; inspect reference/strand/assignment settings")
        capped = {}
        if cap:
            # A barcode whose counted molecules were all capped keeps its row (empty
            # in the matrix), so the barcode set and the cell call stay as uncapped.
            cells = [row[0] for row in connection.execute(
                "SELECT well FROM gene_counts UNION SELECT well FROM capped ORDER BY well")]
            capped = dict(connection.execute("SELECT well,SUM(n) FROM capped GROUP BY well"))
        gene_matrix = matrix_from_database(connection, "gene_counts", cells, len(gene_features),
                                           integer=options["gene_assignment"] == "unique")
        tx_matrix = (matrix_from_database(connection, "tx_counts", cells, len(tx_features),
                                          integer=options["transcript_assignment"] == "unique")
                     if include_transcripts else None)
        support = dict(connection.execute("SELECT well,SUM(n) FROM support GROUP BY well"))
    finally:
        connection.close()
    gene_features["feature_type"] = "gene"
    gene_features["feature_id"] = gene_features["gene_id"]
    tx_features["feature_id"] = tx_features["transcript_id"]
    obs = pd.DataFrame(index=pd.Index(np.asarray(cells, dtype=object), dtype=object, name="bc_wells"))
    if cap:
        # tscp_count describes the barcode: gene-assigned molecules (matrix row sum)
        # plus capped ones. tscp_capped is the capped part (DESIGN.md D22 ruling, item 2).
        capped_counts = np.asarray([capped.get(cell, 0) for cell in cells], dtype=np.int64)
        obs["tscp_count"] = whole_molecule_totals(gene_matrix) + capped_counts
        obs["tscp_capped"] = capped_counts
        stats["capped_molecules_in_tscp"] = int(capped_counts.sum())
        stats["capped_molecule_share"] = (stats["capped_molecules"] / stats["molecules"]
                                          if stats["molecules"] else 0.0)
    else:
        obs["tscp_count"] = whole_molecule_totals(gene_matrix)
    obs["gene_count"] = np.asarray((gene_matrix > 0).sum(axis=1)).ravel()
    obs["mread_count"] = np.asarray([support.get(cell, 0) for cell in cells], dtype=np.int64)
    # The precise genomic exonic fraction is not reported by the native counter.
    obs["tscp_exonic"] = np.nan
    if diagnostics is not None:
        diagnostics.update(reference_seconds=reference_seconds, spool_seconds=spool_seconds,
                           correction_merge_seconds=correction_seconds,
                           matrix_seconds=time.perf_counter() - phase_started,
                           workers=workers, shards=len(ranges), ordering="barcode_lexical_v1")
    return gene_matrix, gene_features, tx_matrix, tx_features, obs, dict(stats)


# --------------------------------------------------------------------------
# Gene names (DESIGN.md section 7.6, decision D7)
# --------------------------------------------------------------------------


def unique_gene_names(names, join="-"):
    """Make names unique like ``anndata.utils.make_index_unique``.

    The first occurrence stays bare; later ones get ``-1``, ``-2``, ...,
    skipping any name already present.
    """
    names = [str(name) for name in names]
    taken = set(names)
    seen, counter, result = set(), Counter(), []
    for name in names:
        if name not in seen:
            seen.add(name)
            result.append(name)
            continue
        while True:
            counter[name] += 1
            candidate = f"{name}{join}{counter[name]}"
            if candidate not in taken:
                taken.add(candidate)
                result.append(candidate)
                break
    return result


def gene_var_names(features: pd.DataFrame, style: str = "symbol") -> list[str]:
    """Var names of a gene-level product, in the row order of ``features``.

    name = ``gene_name``, or ``gene_id`` when the name is empty; ``symbol``
    keeps it bare, ``symbol_genome`` appends ``_<genome>`` (duplicates then
    read ``X_<genome>-<n>``). With more than one genome, ``symbol`` requires
    the symbols to be unique across genomes.
    """
    if style not in GENE_NAME_STYLES:
        raise ValueError(f"config key gex_output.gene_names must be one of {', '.join(GENE_NAME_STYLES)}; "
                         f"got {style!r}")
    names = features["gene_name"].astype(object).where(features["gene_name"].notna(), "")
    names = [str(name).strip('"') or str(gene) for name, gene in zip(names, features["gene_id"])]
    genomes = [str(genome) for genome in features["genome"]]
    if style == "symbol_genome":
        return unique_gene_names([f"{name}_{genome}" for name, genome in zip(names, genomes)])
    if len(set(genomes)) > 1:
        owners: dict[str, set] = {}
        for name, genome in zip(names, genomes):
            owners.setdefault(name, set()).add(genome)
        shared = sorted(name for name, found in owners.items() if len(found) > 1)
        if shared:
            raise ValueError(
                f"gex_output.gene_names is symbol, but {len(shared)} symbol(s) occur in more than one "
                f"genome ({', '.join(shared[:5])}); set gex_output.gene_names: symbol_genome")
    return unique_gene_names(names)


def legacy_string_frames(adata):
    """Plain object strings in ``obs`` and ``var`` so older readers open the file.

    Indexes and pandas string-dtype columns become ``object``; a string column
    with missing values becomes categorical (a missing value cannot be stored in
    an object string column); categoricals stay categorical.
    """
    for frame in (adata.obs, adata.var):
        frame.index = pd.Index(np.asarray(frame.index, dtype=object), dtype=object, name=frame.index.name)
        for column in list(frame.columns):
            values = frame[column]
            if isinstance(values.dtype, pd.CategoricalDtype):
                continue
            if isinstance(values.dtype, pd.StringDtype) or (
                    values.dtype == object and values.map(lambda v: isinstance(v, str) or v is None
                                                          or (isinstance(v, float) and np.isnan(v))).all()
                    and len(values)):
                if values.isna().any():
                    categories = pd.Index(values.dropna().astype(str).unique().astype(object), dtype=object)
                    frame[column] = pd.Categorical(values, categories=categories)
                else:
                    frame[column] = pd.Series(np.asarray(values.astype(str), dtype=object),
                                              index=frame.index, dtype=object)
    return adata


def write_product(directory, matrix, features, obs, provenance, level="gene", gene_names="symbol"):
    import anndata as ad

    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    matrix = matrix.tocsr()
    if matrix.shape != (len(obs), len(features)):
        raise ValueError("Matrix dimensions disagree with ordered feature/cell metadata")
    if "tscp_capped" in obs.columns:
        # Gene cap in force: molecules of this product's barcodes written to no gene.
        provenance = dict(provenance, capped_molecules=int(obs["tscp_capped"].sum()))
    obs = obs.copy()
    obs["matrix_count"] = np.asarray(matrix.sum(axis=1)).ravel()
    obs["matrix_feature_count"] = np.asarray((matrix > 0).sum(axis=1)).ravel()
    (directory / ("all_transcripts.csv" if level == "gene" else "all_genes.csv")).unlink(missing_ok=True)
    sio.mmwrite(directory / "count_matrix.mtx", matrix)
    obs.to_csv(directory / "cell_metadata.csv")
    features.to_csv(directory / "features.csv", index=False)
    features.to_csv(directory / ("all_genes.csv" if level == "gene" else "all_transcripts.csv"),
                    index=(level == "gene"))
    var = features.copy()
    if level == "gene":
        var.index = pd.Index(np.asarray(gene_var_names(features, gene_names), dtype=object),
                             dtype=object, name="gene")
    else:
        var.index = pd.Index(np.asarray(var["transcript_id"], dtype=object), dtype=object, name="transcript")
    adata = ad.AnnData(X=matrix, obs=obs.copy(), var=var)
    before = list(adata.var_names)
    adata.var_names_make_unique()
    if list(adata.var_names) != before:
        raise ValueError(f"{directory}: var names were not unique after gene naming")
    legacy_string_frames(adata)
    # The same matrix, not a copy: written bytes are identical and one CSR copy less is held.
    adata.layers["counts"] = matrix
    adata.uns["gex_quantification"] = provenance
    adata.write_h5ad(directory / "anndata.h5ad", convert_strings_to_categoricals=False)


# --------------------------------------------------------------------------
# Per-sample products (DESIGN.md sections 7.5 and 7.6)
# --------------------------------------------------------------------------


def _fraction(numerator, denominator):
    if numerator is None or not denominator:
        return np.nan
    return float(numerator) / float(denominator)


def sample_summary(context, obs, qc, stats_rows, assigned_read_support) -> pd.DataFrame:
    """``agg_sample_summary.csv``: one row per sample, with the loading record.

    ``valid_barcode_fraction = reads_valid_barcode / number_of_reads``,
    ``transcriptome_map_fraction = reads_map_transcriptome / reads_valid_barcode``
    (library level), ``sequencing_saturation = 1 - sum(tscp_count) /
    sum(mread_count)`` over the sample's barcodes.
    """
    valid = stats_rows.get("reads_valid_barcode")
    records = {record["sample"]: record for record in qc["cell_calling"]}
    sublibrary = qc["loading"]["sublibrary"]
    rows = []
    for sample in context.sample_names():
        sample_obs = obs.loc[context.sample_mask(obs, sample)]
        record = records[sample]
        loading = record["loading"]
        mreads = float(sample_obs["mread_count"].sum())
        rows.append({
            "sample": sample,
            "sublibrary": context.library,
            "sample_well_count": record["n_sample_wells"],
            "number_of_cells": record["cells"] if record["ok"] else np.nan,
            "cell_tscp_cutoff": record["threshold"] if record["ok"] else np.nan,
            "number_of_tscp": int(sample_obs["tscp_count"].sum()),
            "number_of_mreads": int(mreads),
            "sequencing_saturation": (1 - float(sample_obs["tscp_count"].sum()) / mreads) if mreads else np.nan,
            "valid_barcode_fraction": _fraction(valid, stats_rows.get("number_of_reads")),
            "transcriptome_map_fraction": _fraction(assigned_read_support, valid),
            "cell_calling_status": record["status"],
            "cell_bound": record["cell_bound"],
            "cell_bound_source": record["cell_bound_source"],
            "loaded_cells": sublibrary["loaded_cells"],
            "loaded_cells_sample": loading["loaded_cells_sample"],
            "called_over_loaded": loading["called_over_loaded"],
            "barcode_space": sublibrary["barcode_space"],
            "combinations_per_loaded_cell": sublibrary["combinations_per_loaded_cell"],
            "occupancy": sublibrary["occupancy"],
            "expected_fraction_cells_sharing_barcode": sublibrary["expected_fraction_cells_sharing_barcode"],
            "expected_doublets_among_called_barcodes": sublibrary["expected_doublets_among_called_barcodes"],
        })
    frame = pd.DataFrame(rows)
    for column in ("sample", "sublibrary", "cell_calling_status", "cell_bound_source"):
        frame[column] = frame[column].astype(object)
    return frame


def _genome_sums(gene_matrix, mask):
    """Row sums over the columns in ``mask``.

    When every column is selected (one genome) the full matrix is summed: the
    column slice would be a full copy holding the same entries in the same order,
    so the sums are bit-identical.
    """
    selected = gene_matrix if mask.all() else gene_matrix[:, mask]
    return np.asarray(selected.sum(axis=1)).ravel()


def _species(gene_matrix, genes, obs, purity):
    genomes = sorted(genes["genome"].unique())
    species_counts = np.column_stack([
        _genome_sums(gene_matrix, genes["genome"].eq(genome).to_numpy())
        for genome in genomes
    ])
    # Shares of the gene-assigned molecules: capped molecules have no genome.
    assigned = obs["tscp_count"].to_numpy()
    if "tscp_capped" in obs.columns:
        assigned = assigned - obs["tscp_capped"].to_numpy()
    fractions = species_counts / np.maximum(assigned[:, None], 1)
    # Strict: a cell belongs to one genome when its share is above the purity.
    return [genomes[int(np.argmax(row))] if len(genomes) == 1 or max(row) > purity
            else "multiplet" for row in fractions]


def publish_samples(context, root, matrices, options, provenance):
    """Write process tables, per-sample DGE products, the QC record and the summary.

    Every sample gets ``DGE_unfiltered``; a sample whose call succeeded gets
    ``DGE_filtered``. Failures (a failed call, a pinned bound under
    ``auto_detect.on_cell_bound: error``, more cells than loaded) are recorded
    in ``process/cell_calling_qc.json`` and raise ``CellCallingFailed`` after
    every product is written, so the library is not sealed.
    """
    gene_matrix, genes, tx_matrix, transcripts, obs, stats = matrices
    root = Path(root)
    thresholds = context.thresholds
    obs = obs.copy()
    annotations = context.cell_annotations(obs.index)
    for column in annotations:
        obs[column] = annotations[column]
    obs["in_mat"] = (obs["tscp_count"] >= thresholds.unfiltered_matrix_min_tscp).astype(int)
    obs["species"] = pd.Series(_species(gene_matrix, genes, obs, thresholds.species_purity),
                               index=obs.index, dtype=object)
    process = root / "process"
    process.mkdir(parents=True, exist_ok=True)
    obs.to_csv(process / "aw_uf_bc_counts.csv")
    genes.to_csv(process / "all_genes.csv")
    awuf = obs["in_mat"].to_numpy().astype(bool)
    sio.mmwrite(process / "aw_uf_count_matrix.mtx", gene_matrix[awuf])
    obs.loc[awuf].to_csv(process / "aw_uf_cell_metadata.csv")

    calls = {}
    primary_level = "transcript" if options["output_level"] == "transcript" else "gene"
    primary = tx_matrix if primary_level == "transcript" else gene_matrix
    features = transcripts if primary_level == "transcript" else genes
    for sample in context.sample_names():
        if options["output_level"] != "both":
            for suffix in ("filtered", "unfiltered"):
                stale = root / sample / f"DGE_transcript_{suffix}"
                if stale.is_dir():
                    shutil.rmtree(stale)
        sample_obs = obs.loc[context.sample_mask(obs, sample)]
        counts = sample_obs["tscp_count"].to_numpy()
        call = context.call_cells(sample, counts)
        calls[sample] = (counts, call)
        cutoffs = [("unfiltered", thresholds.unfiltered_product_min_tscp)]
        if call.ok:
            cutoffs.append(("filtered", call.threshold))
        else:
            stale = root / sample / "DGE_filtered"
            if stale.is_dir():
                shutil.rmtree(stale)
        for suffix, cutoff in cutoffs:
            selected = sample_obs[sample_obs["tscp_count"] >= cutoff].copy()
            rows = obs.index.get_indexer(selected.index)
            write_product(root / sample / f"DGE_{suffix}", primary[rows], features,
                          selected, dict(provenance, feature_level=primary_level), primary_level,
                          gene_names=context.gene_names)
            if options["output_level"] == "both":
                write_product(root / sample / f"DGE_transcript_{suffix}",
                              tx_matrix[rows], transcripts, selected,
                              dict(provenance, feature_level="transcript"), "transcript")
    qc = context.cell_calling_qc(calls)
    context.write_cell_calling_qc(qc)
    stats_rows = gex_stats.read_pre_align_stats(str(process))
    summary = sample_summary(context, obs, qc, stats_rows, stats.get("assigned_read_support"))
    summary.to_csv(root / SAMPLE_SUMMARY_NAME, index=False)
    backend = options.get("backend", "kallisto")
    atomic_json(process / f"{backend}_qc.json",
                dict(stats, samples={record["sample"]: record for record in qc["cell_calling"]},
                     cell_calling_status=qc["status"],
                     exonic_fraction="not_reported_by_the_native_counter"))
    if qc["failures"]:
        lines = [f"{failure['sublibrary']}/{failure['sample']} (wells {','.join(failure['sample_wells'])}): "
                 + "; ".join(failure["errors"]) for failure in qc["failures"]]
        raise CellCallingFailed(
            "GEX cell calling failed; products are written but the library is not sealed. "
            + " | ".join(lines)
            + ". A changed cell_calling key (cell_umi_threshold, loaded cells, bounds) changes the "
              "settings identity recorded by preprocessing, so the rerun needs a new paths.output_dir")
    return qc
