"""Native counting driver and completion contract of GEX Step 1a (DESIGN.md 7.4, 7.7).

`run_counting(config, config_path, library, threads, callback)` builds the run
context, checks the output directory and the settings identity, removes any
previous completion, calls ``callback(context, config, config_path, library,
threads)`` (the STAR or kallisto counting adapter, which writes
``process/{backend}.pending.json``) and seals the library with `seal`. A
failing callback, including a failed cell call, leaves the library unsealed and
propagates, so the step exits non-zero.
"""
from __future__ import annotations

import json
from pathlib import Path

try:
    from scripts.gex_alignment import (PREPROCESSING_FILES, atomic_json, backend_options,
                                       check_counting_settings, check_output_backend,
                                       completion_name, library_output_dir, resolve_path,
                                       sha256_file)
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.gex_alignment"):
        raise
    from gex_alignment import (PREPROCESSING_FILES, atomic_json, backend_options,
                               check_counting_settings, check_output_backend,
                               completion_name, library_output_dir, resolve_path,
                               sha256_file)
try:
    import scripts.barcode_layout as barcode_layout
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.barcode_layout"):
        raise
    import barcode_layout
try:
    from scripts.gex_run_context import CELL_CALLING_QC_NAME, build_run_context
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.gex_run_context"):
        raise
    from gex_run_context import CELL_CALLING_QC_NAME, build_run_context
try:
    from scripts.gex_counting import SAMPLE_SUMMARY_NAME, TSCP_ASSIGNMENT_NAME
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.gex_counting"):
        raise
    from gex_counting import SAMPLE_SUMMARY_NAME, TSCP_ASSIGNMENT_NAME
try:
    import scripts.grna_io as grna_io
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.grna_io"):
        raise
    import grna_io
try:
    import scripts.pipeline_config as pipeline_config
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.pipeline_config"):
        raise
    import pipeline_config


DGE_FILES = ("count_matrix.mtx", "cell_metadata.csv", "features.csv", "anndata.h5ad")
OPTIONAL_DGE_FILES = ("all_genes.csv", "all_transcripts.csv")


def preprocessing_hashes(process):
    """SHA-256 of ``barcode_data.csv`` and ``run_definition.json``."""
    return {name: sha256_file(Path(process) / name) for name in PREPROCESSING_FILES}


def seal(config, config_path, library):
    """Turn ``process/{backend}.pending.json`` into the sealed completion.

    Checks that the preprocessing contract did not change during counting and
    hashes every product: the process tables, the QC records, the statistics,
    ``agg_sample_summary.csv`` and every sample's DGE folders.
    """
    options = backend_options(config)
    backend = options["backend"]
    root = resolve_path(config["paths"]["output_dir"], config_path)
    library_root = library_output_dir(config, config_path, library)
    process = library_root / "process"
    pending = process / f"{backend}.pending.json"
    payload = json.loads(pending.read_text())
    before = payload.pop("preprocessing_before")
    payload["preprocessing"] = preprocessing_hashes(process)
    if payload["preprocessing"] != before:
        raise ValueError("GEX preprocessing contract (barcode_data.csv or run_definition.json) "
                         "changed during counting")
    if (config.get("gex_decontamination", {}) or {}).get("enabled", False):
        payload["filter_manifest_sha256"] = sha256_file(
            root / "gex_grna_filter" / library / "rejected_pairs.complete.json")
    names = [TSCP_ASSIGNMENT_NAME, "aw_uf_count_matrix.mtx", "aw_uf_cell_metadata.csv",
             "aw_uf_bc_counts.csv", "all_genes.csv", f"{backend}_qc.json", CELL_CALLING_QC_NAME,
             "pre_align_stats.csv"]
    if backend == "kallisto":
        names.append("kallisto/input.json")
    artifacts = [process / name for name in names] + [library_root / SAMPLE_SUMMARY_NAME]
    for sample in barcode_layout.layout_from_run_definition(process).samples:
        for directory in sorted((library_root / sample).glob("DGE_*")):
            artifacts.extend(directory / name for name in DGE_FILES)
            artifacts.extend(directory / name for name in OPTIONAL_DGE_FILES if (directory / name).is_file())
    payload["artifacts"] = {path.relative_to(library_root).as_posix(): sha256_file(path) for path in artifacts}
    payload["complete"] = True
    # Thresholds in force and code identity (DESIGN.md 18.2 items 6, 7): recorded only, never compared.
    payload["auto_detect_overrides"] = pipeline_config.auto_detect_overrides(config)
    payload["code_sha256"] = grna_io.code_sha256()
    # Peak memory of the counting job (DESIGN.md 18.4 item 11): recorded only, never compared.
    payload["peak_rss_bytes"] = grna_io.peak_rss_bytes()
    atomic_json(process / completion_name(options), payload)
    pending.unlink()
    return payload


def run_counting(config, config_path, library, threads, callback):
    """Build the run context, count through ``callback`` and seal (DESIGN.md 7.4)."""
    if isinstance(threads, bool) or not isinstance(threads, int) or threads < 1:
        raise ValueError("threads must be a positive integer")
    options = backend_options(config)
    context = build_run_context(config, config_path, library)
    process = context.process_dir
    check_output_backend(options, process)
    check_counting_settings(config, config_path, library, process)
    (process / completion_name(options)).unlink(missing_ok=True)
    (process / f'{options["backend"]}.pending.json').unlink(missing_ok=True)
    result = callback(context, config, config_path, library, threads)
    if result is not True:
        raise RuntimeError(f"GEX counting callback for {library} did not complete")
    return seal(config, config_path, library)
