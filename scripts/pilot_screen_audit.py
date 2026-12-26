#!/usr/bin/env python3
"""Reproducible technical audit for the C1/C2/T1/T2 pilot screen.

The default ``summarize`` command uses compact production outputs.  The
``downsample`` and ``count-fastq`` commands are intended for UGER jobs because
they stream large molecule/read files.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import math
import os
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Iterable, Mapping, Sequence

import numpy as np
import pandas as pd
import yaml

try:
    from scripts.pilot_cell_guide_diagnostic import (
        build_cell_diagnostic,
        build_typical_run_flow,
        cause_evidence_matrix,
        load_qc_evidence,
        make_diagnostic_plots,
        write_diagnostic_products,
    )
except ImportError:  # Direct execution as ``python scripts/<name>.py``.
    from pilot_cell_guide_diagnostic import (
        build_cell_diagnostic,
        build_typical_run_flow,
        cause_evidence_matrix,
        load_qc_evidence,
        make_diagnostic_plots,
        write_diagnostic_products,
    )
# Sibling imports (DESIGN.md section 14, rule 10).
try:
    import scripts.guide_umi as guide_umi
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.guide_umi"):
        raise
    import guide_umi
try:
    import scripts.barcode_layout as barcode_layout
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.barcode_layout"):
        raise
    import barcode_layout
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
try:
    import scripts.fastq_inputs as fastq_inputs
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.fastq_inputs"):
        raise
    import fastq_inputs


DEFAULT_LOADED ={"C1": 16250, "C2": 16250, "T1": 18750, "T2": 18750}
DEFAULT_THRESHOLDS = (1, 3, 5, 10)
DEFAULT_CELL_TARGETS = (10_000, 25_000, 50_000, 100_000)
DEFAULT_INPUT_CELL_SCENARIOS = (10_000, 16_250, 18_750, 22_118, 88_473)
DEFAULT_GEX_UMI_TARGETS = (3_000, 5_000, 7_500, 10_000)
DEFAULT_GRNA_UMI_TARGETS = (5, 10, 20, 40)
DEFAULT_FRACTIONS = tuple(i / 10 for i in range(1, 11))
PRIMARY_THRESHOLD = 5
REPORT_NAME = "PILOT_4_SUBLIB_TECHNICAL_AUDIT.md"
T_CRITICAL_95_DF3 = 3.182446305284263


def load_yaml(path: Path) -> dict:
    with path.open() as handle:
        payload = yaml.safe_load(handle)
    return payload or {}


def resolve_output_dir(config_path: Path, cfg: dict, override: str | None) -> Path:
    if override:
        return Path(override).resolve()
    configured = Path(cfg["paths"]["output_dir"])
    if configured.exists():
        return configured.resolve()
    portable = config_path.resolve().parent / "output"
    if portable.exists():
        return portable
    raise FileNotFoundError(
        f"Neither configured output {configured} nor portable output {portable} exists"
    )


def parse_named_ints(value: str | Mapping[str, int]) -> dict[str, int]:
    if isinstance(value, Mapping):
        return {str(k): int(v) for k, v in value.items()}
    result: dict[str, int] = {}
    for item in value.split(","):
        name, sep, raw = item.strip().partition("=")
        if not sep or not name or not raw:
            raise ValueError(f"Expected NAME=INTEGER, got {item!r}")
        result[name] = int(raw.replace("_", ""))
    return result


def parse_ints(value: str | Sequence[int]) -> tuple[int, ...]:
    if not isinstance(value, str):
        return tuple(int(v) for v in value)
    return tuple(int(v.strip().replace("_", "")) for v in value.split(",") if v.strip())


def parse_fractions(value: str | Sequence[float]) -> tuple[float, ...]:
    if not isinstance(value, str):
        fractions = tuple(float(v) for v in value)
    else:
        fractions = tuple(float(v.strip()) for v in value.split(",") if v.strip())
    if not fractions or any(v <= 0 or v > 1 for v in fractions):
        raise ValueError("Downsampling fractions must be in (0, 1]")
    if tuple(sorted(set(fractions))) != fractions:
        raise ValueError("Downsampling fractions must be unique and increasing")
    if fractions[-1] != 1.0:
        raise ValueError("Downsampling fractions must end at 1.0")
    return fractions


def file_identity(
    path: Path,
    hash_limit: int = 10_000_000,
    display_root: Path | None = None,
) -> dict:
    stat = path.stat()
    display_path = path
    if display_root is not None:
        try:
            display_path = path.resolve().relative_to(display_root.resolve())
        except ValueError:
            display_path = path
    result = {
        "path": str(display_path),
        "size_bytes": stat.st_size,
        "mtime_ns": stat.st_mtime_ns,
    }
    if stat.st_size <= hash_limit:
        digest = hashlib.sha256()
        with path.open("rb") as handle:
            for block in iter(lambda: handle.read(1024 * 1024), b""):
                digest.update(block)
        result["sha256"] = digest.hexdigest()
    return result


def library_layout(cfg: dict, config_path: Path | str | None = None) -> list[dict]:
    """Add global and within-sample indices used by Step 5 barcode mapping.

    Samples come from ``pipeline_config.library_samples`` (DESIGN.md section
    9): ``barcode_layout.samples`` / ``libraries[].samples``, or the legacy
    ``libraries[].sample_name``. ``sample_indices`` maps each sample of a
    library to ``k``, the library's 1-based ordinal among the config-ordered
    libraries carrying that sample (the ``__s<k>`` suffix of
    ``gex_combined/<sample>``). A one-sample library also gets ``sample_name``
    and ``sample_sublib_index``.
    """
    names = [str(library["sublibrary_name"]) for library in cfg["libraries"]]
    if len(names) != len(set(names)):
        raise ValueError(f"Duplicate sublibrary names (libraries[].sublibrary_name): {names}")
    translated = pipeline_config.translate_legacy(cfg, config_path)
    sample_seen: Counter[str] = Counter()
    layout = []
    for global_index, library in enumerate(cfg["libraries"]):
        name = str(library["sublibrary_name"])
        indices = {}
        for sample in pipeline_config.library_samples(translated, name):
            sample_seen[sample] += 1
            indices[sample] = sample_seen[sample]
        entry = dict(library)
        entry["global_index"] = global_index
        entry["sample_indices"] = indices
        if len(indices) == 1:
            ((sample, index),) = indices.items()
            entry["sample_name"] = sample
            entry["sample_sublib_index"] = index
        else:
            entry.pop("sample_name", None)
            entry.pop("sample_sublib_index", None)
        layout.append(entry)
    return layout


def global_barcode(base_barcode: str, global_index: int) -> str:
    return f"{global_index}_{base_barcode}"


def split_combined_barcode(value: str, suffix_index: int) -> str | None:
    suffix = f"__s{suffix_index}"
    return value[: -len(suffix)] if value.endswith(suffix) else None


def load_gex_good_cells(output_dir: Path, layout: Sequence[dict]) -> pd.DataFrame:
    frames = []
    cache: dict[str, pd.DataFrame] = {}
    for entry in layout:
        for sample, suffix_index in entry["sample_indices"].items():
            if sample not in cache:
                path = output_dir / "gex_combined" / sample / "DGE_filtered" / "cell_metadata.csv"
                cache[sample] = pd.read_csv(path)
            metadata = cache[sample]
            required = {"bc_wells", "species", "tscp_count", "mread_count"}
            missing = sorted(required - set(metadata.columns))
            if missing:
                raise ValueError(f"{sample} cell metadata is missing columns: {missing}")
            base = metadata["bc_wells"].map(lambda value: split_combined_barcode(str(value), suffix_index))
            frame = metadata.loc[base.notna()].copy()
            frame["base_barcode"] = base.loc[base.notna()].values
            frame = frame[frame["species"].astype(str) == "hg38"].copy()
            frame["bc_wells"] = frame["base_barcode"].map(
                lambda value: global_barcode(value, entry["global_index"])
            )
            frame["sublibrary"] = entry["sublibrary_name"]
            frame["sample_name"] = sample
            frames.append(frame)
    result = pd.concat(frames, ignore_index=True)
    if result["bc_wells"].duplicated().any():
        duplicated = result.loc[result["bc_wells"].duplicated(), "bc_wells"].head().tolist()
        raise ValueError(f"Duplicated global GEX barcodes: {duplicated}")
    return result


def read_stat_csv(path: Path) -> dict[str, float]:
    frame = pd.read_csv(path)
    if not {"statistic", "value"}.issubset(frame.columns):
        raise ValueError(f"Unexpected statistic table: {path}")
    return dict(zip(frame["statistic"], frame["value"]))


def unwrap_library_yaml(path: Path, library: str) -> dict:
    payload = load_yaml(path)
    if library in payload and isinstance(payload[library], dict):
        return payload[library]
    return payload


SAMPLE_SUMMARY_COLUMNS = (
    "valid_barcode_fraction",
    "sequencing_saturation",
    "transcriptome_map_fraction",
)


def _run_sample_names(process_dir: Path, entry: Mapping) -> tuple[str, list[str]]:
    """Vintage of a GEX process directory and the sample names its run recorded.

    Native (``run_definition.json``): the samples of the run definition.
    Parse-made (``run_proc_def.json``): each recorded sample name and its
    combine spelling ``<name>_<k>``, ``k`` being the library's 1-based position
    among the libraries of that sample (``sample_sublib_index``).
    """
    vintage = barcode_layout.process_vintage(process_dir)
    if vintage == "native":
        definition = barcode_layout.read_run_definition(process_dir)
        return vintage, [str(name) for name in definition["samples"]]
    run_path = process_dir / barcode_layout.LEGACY_RUN_DEFINITION_NAME
    try:
        recorded = json.loads(run_path.read_text())["sample"]["samples"]
        names = [str(sample["name"]) for sample in recorded if not sample.get("meta")]
    except (ValueError, KeyError, TypeError) as error:
        raise ValueError(f"{run_path}: cannot read sample.samples[].name ({error!r})") from None
    index = entry.get("sample_sublib_index")
    spelled = list(names)
    if index is not None:
        spelled += [f"{name}_{int(index)}" for name in names]
    return vintage, spelled


def load_sample_summary(library_dir: Path, entry: Mapping) -> dict[str, float]:
    """Library-level QC fractions from ``gex_<lib>/agg_sample_summary.csv``.

    Rows are selected by the ``sample`` column, never by position: the file
    also carries the loading record, and a native library has one row per
    sample. With one selected row its values are returned. With several,
    ``valid_barcode_fraction`` and ``transcriptome_map_fraction`` (library
    level) must agree across the rows, and ``sequencing_saturation`` is
    recomputed over the samples as ``1 - sum(number_of_tscp) /
    sum(number_of_mreads)``.
    """
    path = library_dir / "agg_sample_summary.csv"
    frame = pd.read_csv(path, dtype={"sample": object}, keep_default_na=False,
                        na_values={column: ["", "nan", "NaN"] for column in SAMPLE_SUMMARY_COLUMNS})
    missing = [column for column in ("sample",) + SAMPLE_SUMMARY_COLUMNS if column not in frame]
    if missing:
        raise ValueError(f"{path} lacks the columns {missing}")
    vintage, names = _run_sample_names(library_dir / "process", entry)
    selected = frame[frame["sample"].astype(str).isin(names)]
    if selected.empty:
        raise ValueError(
            f"{path}: no row for the samples of this run ({', '.join(names)}); "
            f"rows hold {sorted(frame['sample'].astype(str))}"
        )
    if vintage == "legacy" and len(selected) != 1:
        raise ValueError(
            f"{path}: {len(selected)} rows match the Parse-made run's sample "
            f"({', '.join(names)}); expected exactly one"
        )
    if len(selected) == 1:
        row = selected.iloc[0]
        return {column: float(row[column]) for column in SAMPLE_SUMMARY_COLUMNS}
    result = {}
    for column in ("valid_barcode_fraction", "transcriptome_map_fraction"):
        values = selected[column].astype(float).unique()
        if len(values) != 1:
            raise ValueError(
                f"{path}: library-level column {column} differs between samples: "
                f"{sorted(values.tolist())}"
            )
        result[column] = float(values[0])
    for column in ("number_of_tscp", "number_of_mreads"):
        if column not in selected:
            raise ValueError(
                f"{path} lacks {column}, needed to combine sequencing_saturation over samples"
            )
    mreads = float(selected["number_of_mreads"].astype(float).sum())
    tscp = float(selected["number_of_tscp"].astype(float).sum())
    result["sequencing_saturation"] = (1.0 - tscp / mreads) if mreads else math.nan
    return result


def load_raw_and_stage_stats(output_dir: Path, layout: Sequence[dict]) -> pd.DataFrame:
    rows = []
    for entry in layout:
        library = entry["sublibrary_name"]
        gex_stats = read_stat_csv(
            output_dir / f"gex_{library}" / "process" / "pre_align_stats.csv"
        )
        gex_summary = load_sample_summary(output_dir / f"gex_{library}", entry)
        extraction = unwrap_library_yaml(
            output_dir / "grna_barcodes" / f"{library}_extraction_stats.yaml", library
        )
        matching = unwrap_library_yaml(
            output_dir / "grna_matches" / f"{library}_matching_stats.yaml", library
        )
        rows.append(
            {
                "sublibrary": library,
                "gex_raw_read_pairs": int(float(gex_stats["number_of_reads"])),
                "gex_star_input_read_pairs": int(float(gex_stats["reads_align_input"])),
                "gex_valid_barcode_reads": int(
                    float(gex_stats["reads_valid_barcode"])
                ),
                "gex_invalid_barcode_reads": int(
                    float(gex_stats["number_of_reads"])
                    - float(gex_stats["reads_valid_barcode"])
                ),
                "gex_ambiguous_barcode_reads": int(
                    float(gex_stats.get("reads_ambig_bc", 0))
                ),
                "gex_too_short_reads": int(
                    float(gex_stats.get("reads_too_short", 0))
                ),
                "gex_bc_edit_dist_0": int(float(gex_stats["bc_edit_dist_0"])),
                "gex_bc_edit_dist_1": int(float(gex_stats["bc_edit_dist_1"])),
                "gex_bc_edit_dist_2": int(float(gex_stats["bc_edit_dist_2"])),
                "gex_bc_edit_dist_NA": int(float(gex_stats["bc_edit_dist_NA"])),
                "gex_bc1_perfect_fraction": float(gex_stats["bc1_perfrac"]),
                "gex_bc2_perfect_fraction": float(gex_stats["bc2_perfrac"]),
                "gex_bc3_perfect_fraction": float(gex_stats["bc3_perfrac"]),
                "gex_bc1_q30": float(gex_stats["bc1_Q30"]),
                "gex_bc2_q30": float(gex_stats["bc2_Q30"]),
                "gex_bc3_q30": float(gex_stats["bc3_Q30"]),
                "gex_total_umis_all_barcodes": int(float(gex_stats["number_of_tscp"])),
                "gex_valid_barcode_fraction": float(gex_summary["valid_barcode_fraction"]),
                "gex_pipeline_saturation": float(gex_summary["sequencing_saturation"]),
                "gex_transcriptome_map_fraction": float(gex_summary["transcriptome_map_fraction"]),
                "grna_raw_read_pairs": int(extraction["total_reads"]),
                "grna_valid_barcode_reads": int(extraction["reads_valid_barcode"]),
                "grna_invalid_barcode_reads": int(extraction["total_reads"])
                - int(extraction["reads_valid_barcode"]),
                "grna_ambiguous_barcode_reads": int(
                    extraction.get("reads_ambig_bc", 0)
                ),
                "grna_too_short_reads": int(extraction.get("reads_too_short", 0)),
                "grna_no_barcode_reads": int(extraction.get("reads_no_bc", 0)),
                "grna_bc_edit_dist_0": int(extraction.get("bc_edit_dist_0", 0)),
                "grna_bc_edit_dist_1": int(extraction.get("bc_edit_dist_1", 0)),
                "grna_bc_edit_dist_2": (
                    int(extraction["bc_edit_dist_2"])
                    if "bc_edit_dist_2" in extraction
                    else math.nan
                ),
                "grna_bc_edit_dist_NA": int(
                    extraction.get("bc_edit_dist_NA", 0)
                ),
                "grna_valid_barcode_fraction": (
                    int(extraction["reads_valid_barcode"]) / int(extraction["total_reads"])
                ),
                "grna_structure_extracted_reads": int(matching["extracted"]),
                "grna_exact_match_reads": int(matching["exact_match"]),
                "grna_fuzzy_match_reads": int(matching["fuzzy_match"]),
            }
        )
    return pd.DataFrame(rows)


def barcode_validity_diagnostic(raw_stats: pd.DataFrame) -> pd.DataFrame:
    """Put GEX and gRNA barcode outcomes on the same raw-read denominator."""
    rows = []
    for raw in raw_stats.itertuples(index=False):
        for arm in ("GEX", "gRNA"):
            prefix = arm.lower()
            total = float(getattr(raw, f"{prefix}_raw_read_pairs"))
            valid = float(getattr(raw, f"{prefix}_valid_barcode_reads"))
            edit2 = getattr(raw, f"{prefix}_bc_edit_dist_2")
            row = {
                "sublibrary": raw.sublibrary,
                "arm": arm,
                "raw_read_pairs": int(total),
                "valid_barcode_pairs": int(valid),
                "valid_barcode_fraction": valid / total,
                "invalid_barcode_pairs": int(total - valid),
                "invalid_barcode_fraction": (total - valid) / total,
                "ambiguous_barcode_fraction": float(
                    getattr(raw, f"{prefix}_ambiguous_barcode_reads")
                )
                / total,
                "too_short_fraction": float(
                    getattr(raw, f"{prefix}_too_short_reads")
                )
                / total,
                "barcode_edit_dist_0_fraction": float(
                    getattr(raw, f"{prefix}_bc_edit_dist_0")
                )
                / total,
                "barcode_edit_dist_1_fraction": float(
                    getattr(raw, f"{prefix}_bc_edit_dist_1")
                )
                / total,
                "barcode_edit_dist_2_fraction": (
                    float(edit2) / total if pd.notna(edit2) else math.nan
                ),
                "barcode_edit_dist_na_fraction": float(
                    getattr(raw, f"{prefix}_bc_edit_dist_NA")
                )
                / total,
                "configured_max_edit_distance": 2 if arm == "GEX" else 1,
                "barcode_q30_mean": (
                    np.mean(
                        [
                            raw.gex_bc1_q30,
                            raw.gex_bc2_q30,
                            raw.gex_bc3_q30,
                        ]
                    )
                    if arm == "GEX"
                    else math.nan
                ),
                "bc1_perfect_fraction": (
                    raw.gex_bc1_perfect_fraction if arm == "GEX" else math.nan
                ),
                "bc2_perfect_fraction": (
                    raw.gex_bc2_perfect_fraction if arm == "GEX" else math.nan
                ),
                "bc3_perfect_fraction": (
                    raw.gex_bc3_perfect_fraction if arm == "GEX" else math.nan
                ),
                "quality_source": (
                    "GEX Step 1a pre_align_stats"
                    if arm == "GEX"
                    else "not_recorded_by_step2"
                ),
            }
            rows.append(row)
    return pd.DataFrame(rows)


def load_guide_umi_counts(output_dir: Path) -> pd.DataFrame:
    path = output_dir / "grna_assignment" / "grna_umi_counts.csv.gz"
    required = [
        "bc_wells",
        "grna_name",
        "target_gene",
        "ibar_seq_corrected",
        "ibar_seq_unresolved",
        "umi_count",
        "umi_count_raw",
        "read_count",
        "sublibrary",
        "position",
        "pair_id",
    ]
    frame = pd.read_csv(path, usecols=required)
    frame["position"] = pd.to_numeric(frame["position"], errors="coerce")
    return frame


def build_pair_calls(guide_counts: pd.DataFrame, threshold: int) -> pd.DataFrame:
    """Vectorized equivalent of ``assign_dual_guide_pairs`` call generation."""
    keys = ["bc_wells", "sublibrary", "pair_id"]
    source = guide_counts.dropna(subset=["pair_id"]).copy()
    source["position"] = pd.to_numeric(source["position"], errors="coerce")
    source = source.dropna(subset=["position"]).copy()
    source["position"] = source["position"].astype(int)
    pos1 = source[source["position"] == 1][keys + ["umi_count"]].rename(
        columns={"umi_count": "pos1_umi"}
    )
    pos2 = source[source["position"] == 2][keys + ["umi_count"]].rename(
        columns={"umi_count": "pos2_umi"}
    )
    key1 = pos1[keys].drop_duplicates()
    key2 = pos2[keys].drop_duplicates()

    complete = pos1.merge(pos2, on=keys, how="inner")
    complete["pair_umi_total"] = complete["pos1_umi"] + complete["pos2_umi"]
    complete = complete[complete["pair_umi_total"] >= threshold].copy()
    complete["detection_status"] = "complete"

    only1 = pos1.merge(key2.assign(_pos2=True), on=keys, how="left")
    only1 = only1[only1["_pos2"].isna() & (only1["pos1_umi"] >= threshold)].copy()
    only1["pos2_umi"] = 0
    only1["pair_umi_total"] = only1["pos1_umi"]
    only1["detection_status"] = "inferred"

    only2 = pos2.merge(key1.assign(_pos1=True), on=keys, how="left")
    only2 = only2[only2["_pos1"].isna() & (only2["pos2_umi"] >= threshold)].copy()
    only2["pos1_umi"] = 0
    only2["pair_umi_total"] = only2["pos2_umi"]
    only2["detection_status"] = "inferred"

    columns = keys + [
        "detection_status",
        "pos1_umi",
        "pos2_umi",
        "pair_umi_total",
    ]
    calls = pd.concat(
        [complete[columns], only1[columns], only2[columns]], ignore_index=True
    )
    if calls.empty:
        calls["n_combos"] = pd.Series(dtype=int)
        calls["combo_type"] = pd.Series(dtype=str)
        return calls
    n_combos = calls.groupby("bc_wells").size()
    calls["n_combos"] = calls["bc_wells"].map(n_combos).astype(int)
    calls["combo_type"] = np.where(calls["n_combos"] == 1, "singlet", "multiplet")
    return calls


def validate_primary_calls(output_dir: Path, calls: pd.DataFrame) -> dict:
    path = output_dir / "grna_assignment" / "grna_cell_assignment.csv"
    existing = pd.read_csv(
        path, usecols=["bc_wells", "pair_id", "detection_status", "pair_umi_total"]
    )
    columns = ["bc_wells", "pair_id", "detection_status", "pair_umi_total"]
    left = calls[columns].value_counts(sort=False).sort_index()
    right = existing[columns].value_counts(sort=False).sort_index()
    if not left.equals(right):
        raise AssertionError("Recomputed threshold-5 calls do not match persisted assignments")
    return {
        "assignment_rows": len(existing),
        "assignment_cells_all_barcodes": existing["bc_wells"].nunique(),
        "exact_multiset_match": True,
    }


def call_cell_summary(calls: pd.DataFrame) -> pd.DataFrame:
    if calls.empty:
        return pd.DataFrame(
            columns=[
                "bc_wells",
                "sublibrary",
                "n_pair_calls",
                "pair_support_umi",
                "call_class",
                "combo_type",
            ]
        )
    summary = calls.groupby(["bc_wells", "sublibrary"], as_index=False).agg(
        n_pair_calls=("pair_id", "size"),
        pair_support_umi=("pair_umi_total", "sum"),
        complete_calls=("detection_status", lambda values: int((values == "complete").sum())),
        inferred_calls=("detection_status", lambda values: int((values == "inferred").sum())),
    )
    summary["combo_type"] = np.where(summary["n_pair_calls"] == 1, "singlet", "multiplet")
    summary["call_class"] = np.select(
        [
            (summary["complete_calls"] > 0) & (summary["inferred_calls"] == 0),
            (summary["complete_calls"] == 0) & (summary["inferred_calls"] > 0),
        ],
        ["complete_only", "inferred_only"],
        default="mixed",
    )
    return summary


def cohort_stat(values: pd.Series) -> tuple[int, float, float]:
    numeric = pd.to_numeric(values, errors="coerce").fillna(0)
    if len(numeric) == 0:
        return 0, math.nan, math.nan
    return int(numeric.sum()), float(numeric.mean()), float(numeric.median())


def threshold_table(
    gex: pd.DataFrame,
    calls_by_threshold: Mapping[int, pd.DataFrame],
    layout: Sequence[dict],
) -> pd.DataFrame:
    rows = []
    names = [entry["sublibrary_name"] for entry in layout]
    for threshold, calls in calls_by_threshold.items():
        cell_calls = call_cell_summary(calls)
        overlap = cell_calls[cell_calls["bc_wells"].isin(set(gex["bc_wells"]))].copy()
        for library in names + ["Combined"]:
            gex_n = len(gex) if library == "Combined" else int((gex["sublibrary"] == library).sum())
            subset = overlap if library == "Combined" else overlap[overlap["sublibrary"] == library]
            rows.append(
                {
                    "threshold": threshold,
                    "sublibrary": library,
                    "gex_good_cells": gex_n,
                    "gex_grna_good_cells": subset["bc_wells"].nunique(),
                    "fraction_of_gex_good": len(subset) / gex_n if gex_n else math.nan,
                    "singlet_cells": int((subset["combo_type"] == "singlet").sum()),
                    "multiplet_cells": int((subset["combo_type"] == "multiplet").sum()),
                    "complete_only_cells": int((subset["call_class"] == "complete_only").sum()),
                    "inferred_only_cells": int((subset["call_class"] == "inferred_only").sum()),
                    "mixed_status_cells": int((subset["call_class"] == "mixed").sum()),
                }
            )
    result = pd.DataFrame(rows)
    order = {name: index for index, name in enumerate(names + ["Combined"])}
    result["_library_order"] = result["sublibrary"].map(order)
    return (
        result.sort_values(["threshold", "_library_order"])
        .drop(columns="_library_order")
        .reset_index(drop=True)
    )


def library_metrics(
    gex: pd.DataFrame,
    guide_counts: pd.DataFrame,
    primary_calls: pd.DataFrame,
    raw_stats: pd.DataFrame,
    layout: Sequence[dict],
    loaded: Mapping[str, int],
) -> pd.DataFrame:
    guide_cell = guide_counts.groupby(["bc_wells", "sublibrary"], as_index=False).agg(
        grna_umi_collapsed=("umi_count", "sum"),
        grna_umi_pre_collapse=("umi_count_raw", "sum"),
        grna_matched_reads=("read_count", "sum"),
    )
    call_cell = call_cell_summary(primary_calls)
    merged = (
        gex.merge(guide_cell, on=["bc_wells", "sublibrary"], how="left")
        .merge(
            call_cell[
                [
                    "bc_wells",
                    "sublibrary",
                    "pair_support_umi",
                    "n_pair_calls",
                    "combo_type",
                    "call_class",
                ]
            ],
            on=["bc_wells", "sublibrary"],
            how="left",
        )
    )
    numeric = [
        "grna_umi_collapsed",
        "grna_umi_pre_collapse",
        "grna_matched_reads",
        "pair_support_umi",
    ]
    merged[numeric] = merged[numeric].fillna(0)
    raw_lookup = raw_stats.set_index("sublibrary").to_dict("index")
    rows = []
    names = [entry["sublibrary_name"] for entry in layout]
    for library in names + ["Combined"]:
        cohort = merged if library == "Combined" else merged[merged["sublibrary"] == library]
        good = cohort[cohort["n_pair_calls"].notna()]
        load = sum(loaded[name] for name in names) if library == "Combined" else loaded[library]
        raw_frame = (
            raw_stats
            if library == "Combined"
            else raw_stats[raw_stats["sublibrary"] == library]
        )
        raw = (
            raw_stats.drop(columns="sublibrary").sum(numeric_only=True).to_dict()
            if library == "Combined"
            else raw_lookup[library]
        )
        gex_raw_pairs = float(raw["gex_raw_read_pairs"])
        grna_raw_pairs = float(raw["grna_raw_read_pairs"])
        gex_pipeline_saturation = np.average(
            raw_frame["gex_pipeline_saturation"],
            weights=raw_frame["gex_raw_read_pairs"],
        )
        gex_transcriptome_map_fraction = np.average(
            raw_frame["gex_transcriptome_map_fraction"],
            weights=raw_frame["gex_raw_read_pairs"],
        )
        gex_good_umis = float(cohort["tscp_count"].sum())
        final_grna_umis = float(good["grna_umi_collapsed"].sum())
        row = {
            "sublibrary": library,
            "loaded_cells": int(load),
            "gex_good_cells": len(cohort),
            "gex_grna_good_cells_t5": len(good),
            "gex_recovery_from_loaded": len(cohort) / load,
            "final_recovery_from_loaded": len(good) / load,
            "guide_positive_fraction_of_gex": len(good) / len(cohort),
            "gex_raw_read_pairs": int(raw["gex_raw_read_pairs"]),
            "grna_raw_read_pairs": int(raw["grna_raw_read_pairs"]),
            "gex_individual_reads": 2 * int(raw["gex_raw_read_pairs"]),
            "grna_individual_reads": 2 * int(raw["grna_raw_read_pairs"]),
            "gex_raw_pairs_per_loaded_cell": raw["gex_raw_read_pairs"] / load,
            "grna_raw_pairs_per_loaded_cell": raw["grna_raw_read_pairs"] / load,
            "gex_raw_pairs_per_gex_good_cell": raw["gex_raw_read_pairs"] / len(cohort),
            "gex_raw_pairs_per_final_good_cell": raw["gex_raw_read_pairs"] / len(good),
            "grna_raw_pairs_per_final_good_cell": raw["grna_raw_read_pairs"] / len(good),
            "grna_valid_barcode_fraction": (
                raw["grna_valid_barcode_reads"] / raw["grna_raw_read_pairs"]
            ),
            "gex_valid_barcode_fraction": (
                raw["gex_star_input_read_pairs"] / raw["gex_raw_read_pairs"]
            ),
            "gex_transcriptome_map_fraction": gex_transcriptome_map_fraction,
            "gex_pipeline_saturation": gex_pipeline_saturation,
            "gex_good_umi_fraction_of_all_barcode_umis": (
                gex_good_umis / raw["gex_total_umis_all_barcodes"]
            ),
            "gex_raw_pairs_per_gex_good_umi": gex_raw_pairs / max(1, gex_good_umis),
            "grna_structure_fraction_of_raw": (
                raw["grna_structure_extracted_reads"] / raw["grna_raw_read_pairs"]
            ),
            "grna_construct_match_fraction_of_raw": (
                (raw["grna_exact_match_reads"] + raw["grna_fuzzy_match_reads"])
                / raw["grna_raw_read_pairs"]
            ),
            "grna_match_fraction_of_raw": (
                cohort["grna_matched_reads"].sum() / raw["grna_raw_read_pairs"]
            ),
            "grna_raw_pairs_per_final_good_umi": (
                grna_raw_pairs / max(1, final_grna_umis)
            ),
            "grna_saturation_in_gex_cells": (
                1
                - cohort["grna_umi_collapsed"].sum()
                / max(1, cohort["grna_matched_reads"].sum())
            ),
        }
        for prefix, values in (
            ("gex_umi_gex_good", cohort["tscp_count"]),
            ("gex_umi_final_good", good["tscp_count"]),
            ("grna_umi_gex_good", cohort["grna_umi_collapsed"]),
            ("grna_umi_final_good", good["grna_umi_collapsed"]),
            ("grna_pre_collapse_umi_gex_good", cohort["grna_umi_pre_collapse"]),
            ("grna_pre_collapse_umi_final_good", good["grna_umi_pre_collapse"]),
            ("grna_assignment_support_umi_final_good", good["pair_support_umi"]),
        ):
            total, mean, median = cohort_stat(values)
            row[f"{prefix}_total"] = total
            row[f"{prefix}_mean"] = mean
            row[f"{prefix}_median"] = median
        rows.append(row)
    return pd.DataFrame(rows), merged


def barcode_space(first_round_wells: int) -> int:
    return int(first_round_wells) * 96 * 96


def loaded_cell_collision_fraction(n_loaded: int, n_barcodes: int) -> float:
    """Fraction of loaded cells expected to share a barcode with another cell."""
    if n_loaded <= 1:
        return 0.0
    return 1.0 - ((n_barcodes - 1) / n_barcodes) ** (n_loaded - 1)


def occupied_barcode_multiplet_fraction(n_loaded: int, n_barcodes: int) -> float:
    """Poisson occupancy estimate among non-empty barcode combinations."""
    if n_loaded <= 0:
        return 0.0
    lam = n_loaded / n_barcodes
    occupied = 1.0 - math.exp(-lam)
    singleton = lam * math.exp(-lam)
    return 1.0 - singleton / occupied


def build_capacity_tables(
    metrics: pd.DataFrame,
    cell_targets: Sequence[int],
    first_round_wells: Sequence[int],
    min_barcode_ratio: float,
    reserve_fraction: float,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    per_library = metrics[metrics["sublibrary"] != "Combined"].copy()
    capacities = []
    for wells in first_round_wells:
        space = barcode_space(wells)
        operational_cap = math.floor(space / min_barcode_ratio)
        for row in per_library.itertuples(index=False):
            yield_fraction = row.final_recovery_from_loaded
            literal_final_good_cap = math.floor(space / min_barcode_ratio)
            literal_loaded_cap = math.floor(literal_final_good_cap / yield_fraction)
            capacities.append(
                {
                    "sublibrary": row.sublibrary,
                    "first_round_wells": wells,
                    "barcode_space": space,
                    "min_barcode_ratio": min_barcode_ratio,
                    "operational_max_loaded_cells": operational_cap,
                    "expected_final_good_at_operational_cap": math.floor(
                        operational_cap * yield_fraction
                    ),
                    "literal_final_good_cap": literal_final_good_cap,
                    "literal_yield_adjusted_max_loaded_cells": literal_loaded_cap,
                    "collision_fraction_at_operational_cap": loaded_cell_collision_fraction(
                        operational_cap, space
                    ),
                    "occupied_barcode_multiplet_fraction_at_cap": (
                        occupied_barcode_multiplet_fraction(operational_cap, space)
                    ),
                }
            )
    capacity = pd.DataFrame(capacities)

    scenarios = []
    for row in per_library.itertuples(index=False):
        yield_fraction = row.final_recovery_from_loaded
        for target in cell_targets:
            required = math.ceil(target / yield_fraction)
            buffered = math.ceil(required * (1 + reserve_fraction))
            for wells in first_round_wells:
                space = barcode_space(wells)
                cap = math.floor(space / min_barcode_ratio)
                scenarios.append(
                    {
                        "sublibrary": row.sublibrary,
                        "target_final_good_cells": target,
                        "required_loaded_cells_point": required,
                        "required_loaded_cells_with_reserve": buffered,
                        "reserve_fraction": reserve_fraction,
                        "first_round_wells": wells,
                        "barcode_space": space,
                        "operational_max_loaded_cells": cap,
                        "namespaces_point": math.ceil(required / cap),
                        "namespaces_with_reserve": math.ceil(buffered / cap),
                        "barcodes_per_loaded_cell_point": space / required,
                        "projected_collision_fraction_point": loaded_cell_collision_fraction(
                            required, space
                        ),
                        "full_depth_gex_read_pairs_point": math.ceil(
                            row.gex_raw_pairs_per_loaded_cell * required
                        ),
                        "full_depth_grna_read_pairs_point": math.ceil(
                            row.grna_raw_pairs_per_loaded_cell * required
                        ),
                    }
                )
    return capacity, pd.DataFrame(scenarios)


def validate_matrix_total(h5ad_path: Path, expected_total: int) -> dict:
    try:
        import h5py
    except ImportError:
        return {
            "status": "not_run",
            "reason": "h5py unavailable; run summarize in splitpipe on UGER",
            "expected_metadata_total": int(expected_total),
        }
    total = 0
    with h5py.File(h5ad_path, "r") as handle:
        data = handle["X/data"]
        block = 5_000_000
        for start in range(0, len(data), block):
            total += int(np.asarray(data[start : start + block], dtype=np.int64).sum())
    if total != int(expected_total):
        raise AssertionError(
            f"AnnData X total {total:,} != metadata tscp_count total {expected_total:,}"
        )
    return {
        "status": "passed",
        "matrix_total": total,
        "expected_metadata_total": int(expected_total),
    }


def stable_uniform(frame: pd.DataFrame, columns: Sequence[str]) -> np.ndarray:
    hashed = pd.util.hash_pandas_object(
        frame[list(columns)].fillna("").astype(str), index=False
    ).to_numpy(dtype=np.uint64)
    return (hashed.astype(np.float64) + 0.5) / float(2**64)


def write_cohort_manifest(
    path: Path,
    gex: pd.DataFrame,
    primary_call_cells: pd.DataFrame,
    layout: Sequence[dict],
) -> None:
    good_set = set(primary_call_cells["bc_wells"])
    payload = {"schema_version": 1, "libraries": {}}
    for entry in layout:
        library = entry["sublibrary_name"]
        subset = gex[gex["sublibrary"] == library]
        t5_subset = subset[subset["bc_wells"].isin(good_set)]
        payload["libraries"][library] = {
            "global_index": entry["global_index"],
            "gex_good_base_barcodes": sorted(subset["base_barcode"].astype(str)),
            "t5_good_base_barcodes": sorted(
                t5_subset["base_barcode"].astype(str)
            ),
            "expected_gex_good_umi_total": int(subset["tscp_count"].sum()),
            "expected_t5_good_cells": len(t5_subset),
        }
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")


def directional_umi_collapse(umi_counts: Mapping[str, int], max_edits: int = 1) -> int:
    """Collapsed UMI count of one guide group: the shared rule of ``guide_umi``.

    One-hop collapse with ties in read count broken by UMI sequence
    (B2C section 4.1), so the count does not depend on input order.
    ``max_edits`` is ``guide_assignment.max_umi_edits``.
    """
    return guide_umi.count_umis(
        {str(umi): int(reads) for umi, reads in umi_counts.items()}, max_edits
    ).umi_count


def downsample_gex(
    output_dir: Path,
    work_dir: Path,
    report_dir: Path,
    library: str,
    fractions: Sequence[float],
    chunk_size: int,
) -> Path:
    manifest = json.loads((work_dir / "cohort_manifest.json").read_text())
    cohort = manifest["libraries"][library]
    gex_good = set(cohort["gex_good_base_barcodes"])
    t5_good = set(cohort["t5_good_base_barcodes"])
    gex_counts = {
        fraction: Counter({barcode: 0 for barcode in gex_good})
        for fraction in fractions
    }
    all_barcode_counts = Counter({fraction: 0 for fraction in fractions})
    path = output_dir / f"gex_{library}" / "process" / "tscp_assignment.csv.gz"
    usecols = ["bc_wells", "genome", "gene", "count", "polyN"]
    rows_seen = 0
    molecules_in_gex_good = 0
    for chunk in pd.read_csv(path, usecols=usecols, chunksize=chunk_size):
        rows_seen += len(chunk)
        chunk = chunk[chunk["genome"].astype(str) == "hg38"].copy()
        if chunk.empty:
            continue
        uniforms = stable_uniform(chunk, ["bc_wells", "gene", "polyN"])
        family_size = pd.to_numeric(chunk["count"], errors="coerce").fillna(1).to_numpy()
        for fraction in fractions:
            retention_probability = 1.0 - np.power(1.0 - fraction, family_size)
            retained_mask = uniforms < retention_probability
            retained = chunk.loc[retained_mask, "bc_wells"].astype(str)
            all_barcode_counts[fraction] += int(retained_mask.sum())
            gex_counts[fraction].update(retained[retained.isin(gex_good)])
        molecules_in_gex_good += int(
            chunk["bc_wells"].astype(str).isin(gex_good).sum()
        )
        if rows_seen % (10 * chunk_size) == 0:
            print(f"{library} GEX: streamed {rows_seen:,} molecule rows", flush=True)

    rows = []
    full_total = sum(gex_counts[1.0].values())
    for fraction in fractions:
        values = pd.Series(gex_counts[fraction], dtype=float)
        t5_values = values.reindex(sorted(t5_good), fill_value=0)
        rows.append(
            {
                "arm": "GEX",
                "sublibrary": library,
                "fraction": fraction,
                "molecules_retained_all_barcodes": int(
                    all_barcode_counts[fraction]
                ),
                "molecules_retained": int(values.sum()),
                "molecules_retained_t5_good": int(t5_values.sum()),
                "molecule_retention": values.sum() / full_total,
                "gex_good_cells_fixed": len(values),
                "t5_good_cells_fixed": len(t5_values),
                "median_umi_gex_good": float(values.median()),
                "mean_umi_gex_good": float(values.mean()),
                "median_umi_t5_good": float(t5_values.median()),
                "mean_umi_t5_good": float(t5_values.mean()),
            }
        )
    destination = report_dir / "downsampling" / f"gex_{library}.csv"
    destination.parent.mkdir(parents=True, exist_ok=True)
    frame = pd.DataFrame(rows)
    if not (
        (frame["molecules_retained_all_barcodes"] >= frame["molecules_retained"])
        & (frame["molecules_retained"] >= frame["molecules_retained_t5_good"])
    ).all():
        raise AssertionError("GEX rarefaction cohort UMI ordering failed")
    for column in (
        "molecules_retained_all_barcodes",
        "molecules_retained",
        "molecules_retained_t5_good",
    ):
        if not frame[column].is_monotonic_increasing:
            raise AssertionError(f"GEX rarefaction is not monotonic for {column}")
    frame.to_csv(destination, index=False)
    if sum(gex_counts[1.0].values()) != molecules_in_gex_good:
        raise AssertionError("Full-depth GEX rarefaction did not retain every molecule")
    if full_total != int(cohort["expected_gex_good_umi_total"]):
        raise AssertionError(
            f"{library}: full-depth transcript assignments contain {full_total:,} "
            f"GEX-good UMIs, expected {int(cohort['expected_gex_good_umi_total']):,}"
        )
    return destination


def _guide_group_columns() -> list[str]:
    return [
        "bc_wells",
        "grna_name",
        "target_gene",
        "ibar_seq_corrected",
        "ibar_seq_unresolved",
    ]


def _collapse_fraction_groups(
    molecule_bins: pd.DataFrame,
    fraction_index: int,
    group_columns: Sequence[str],
    max_umi_edits: int,
) -> pd.DataFrame:
    eligible = molecule_bins[molecule_bins["bin"] <= fraction_index]
    umi_counts = (
        eligible.groupby(list(group_columns) + ["umi"], dropna=False)
        .agg(reads=("reads", "sum"), first_order=("first_order", "min"))
        .reset_index()
    )
    records = []
    for key, group in umi_counts.groupby(list(group_columns), dropna=False, sort=False):
        key_tuple = key if isinstance(key, tuple) else (key,)
        row = dict(zip(group_columns, key_tuple))
        group = group.sort_values("first_order")
        row["umi_count"] = directional_umi_collapse(
            dict(zip(group["umi"].astype(str), group["reads"].astype(int))),
            max_edits=max_umi_edits,
        )
        row["umi_count_raw"] = len(group)
        records.append(row)
    return pd.DataFrame(records)


def downsample_grna(
    output_dir: Path,
    work_dir: Path,
    report_dir: Path,
    library: str,
    fractions: Sequence[float],
    chunk_size: int,
    max_umi_edits: int,
) -> Path:
    manifest = json.loads((work_dir / "cohort_manifest.json").read_text())
    cohort = manifest["libraries"][library]
    global_index = int(cohort["global_index"])
    gex_good = set(cohort["gex_good_base_barcodes"])
    group_columns = _guide_group_columns()
    read_columns = [
        "read_id",
        "bc_wells",
        "grna_name",
        "target_gene",
        "ibar_seq_corrected",
        "ibar_seq",
        "umi",
    ]
    parts = []
    path = output_dir / "grna_matches" / f"{library}_grna_matches.tsv.gz"
    rows_seen = 0
    kept_reads = 0
    for chunk in pd.read_csv(
        path,
        sep="\t",
        usecols=read_columns,
        chunksize=chunk_size,
        keep_default_na=False,
    ):
        chunk_start = rows_seen
        rows_seen += len(chunk)
        chunk["_read_order"] = np.arange(
            chunk_start, chunk_start + len(chunk), dtype=np.int64
        )
        kept_reads += len(chunk)
        chunk["ibar_seq_corrected"] = chunk["ibar_seq_corrected"].fillna("")
        chunk["ibar_seq"] = chunk["ibar_seq"].fillna("")
        unresolved = chunk["ibar_seq_corrected"] == ""
        chunk["ibar_seq_unresolved"] = ""
        chunk.loc[unresolved, "ibar_seq_unresolved"] = chunk.loc[unresolved, "ibar_seq"]
        hashed = pd.util.hash_pandas_object(
            chunk["read_id"].astype(str), index=False
        ).to_numpy(dtype=np.uint64)
        uniforms = (hashed.astype(np.float64) + 0.5) / float(2**64)
        chunk["bin"] = np.searchsorted(
            np.asarray(fractions, dtype=float), uniforms, side="left"
        ) + 1
        grouped = (
            chunk.groupby(group_columns + ["umi", "bin"], dropna=False)
            .agg(reads=("read_id", "size"), first_order=("_read_order", "min"))
            .reset_index()
        )
        parts.append(grouped)
        if rows_seen % (10 * chunk_size) == 0:
            print(f"{library} gRNA: streamed {rows_seen:,} matched reads", flush=True)
    molecule_bins = (
        pd.concat(parts, ignore_index=True)
        .groupby(group_columns + ["umi", "bin"], dropna=False)
        .agg(reads=("reads", "sum"), first_order=("first_order", "min"))
        .reset_index()
    )
    del parts

    count_path = output_dir / "grna_assignment" / "grna_umi_counts.csv.gz"
    available_count_columns = set(pd.read_csv(count_path, nrows=0).columns)
    production_columns = [
        column
        for column in ("umi_count", "umi_count_raw", "read_count")
        if column in available_count_columns
    ]
    full_annotations = pd.read_csv(
        count_path,
        usecols=group_columns
        + ["sublibrary", "position", "pair_id"]
        + production_columns,
        keep_default_na=False,
    )
    full_annotations = full_annotations[full_annotations["sublibrary"] == library]
    annotations = full_annotations[
        group_columns + ["sublibrary", "position", "pair_id"]
    ].drop_duplicates(group_columns).copy()
    for column in group_columns:
        annotations[column] = annotations[column].astype(str)
    if annotations.duplicated(group_columns).any():
        raise AssertionError(f"{library}: guide groups do not map uniquely to pair annotations")

    rows = []
    full_good_cells = None
    for fraction_index, fraction in enumerate(fractions, start=1):
        deduped = _collapse_fraction_groups(
            molecule_bins, fraction_index, group_columns, max_umi_edits
        )
        deduped["bc_wells"] = (
            str(global_index) + "_" + deduped["bc_wells"].astype(str)
        )
        annotated = deduped.merge(annotations, on=group_columns, how="left")
        global_gex_good = {str(global_index) + "_" + value for value in gex_good}
        global_t5_good = {
            str(global_index) + "_" + value
            for value in cohort["t5_good_base_barcodes"]
        }
        gex_annotated = annotated[
            annotated["bc_wells"].astype(str).isin(global_gex_good)
        ]
        calls = build_pair_calls(annotated, PRIMARY_THRESHOLD)
        cell_calls = call_cell_summary(calls)
        cell_calls = cell_calls[
            cell_calls["bc_wells"].astype(str).isin(global_gex_good)
        ]
        total_guide = annotated.groupby("bc_wells")["umi_count"].sum()
        support = cell_calls.set_index("bc_wells")["pair_support_umi"]
        good_cells = set(cell_calls["bc_wells"])
        eligible = molecule_bins[molecule_bins["bin"] <= fraction_index]
        if fraction == 1.0:
            full_good_cells = len(good_cells)
        rows.append(
            {
                "arm": "gRNA",
                "sublibrary": library,
                "fraction": fraction,
                "matched_reads_retained": int(
                    eligible["reads"].sum()
                ),
                "matched_read_retention": (
                    eligible["reads"].sum() / kept_reads
                ),
                "matched_reads_gex_good": int(
                    eligible.loc[
                        eligible["bc_wells"].astype(str).isin(gex_good), "reads"
                    ].sum()
                ),
                "precollapse_umis_all_barcodes": int(
                    annotated["umi_count_raw"].sum()
                ),
                "collapsed_umis_all_barcodes": int(annotated["umi_count"].sum()),
                "precollapse_umis_gex_good": int(
                    gex_annotated["umi_count_raw"].sum()
                ),
                "collapsed_umis_gex_good": int(
                    gex_annotated["umi_count"].sum()
                ),
                "collapsed_umis_t5_full_cohort": int(
                    total_guide.reindex(sorted(global_t5_good), fill_value=0).sum()
                ),
                "assignment_support_umis": int(support.sum()),
                "gex_grna_good_cells_t5": len(good_cells),
                "median_all_grna_umi_in_t5_good": float(
                    total_guide.reindex(sorted(good_cells), fill_value=0).median()
                )
                if good_cells
                else 0.0,
                "median_assignment_support_umi": float(support.median())
                if len(support)
                else 0.0,
            }
        )
    frame = pd.DataFrame(rows)
    frame["t5_cell_retention"] = frame["gex_grna_good_cells_t5"] / int(full_good_cells)
    ordered_columns = (
        "matched_reads_retained",
        "matched_reads_gex_good",
        "precollapse_umis_all_barcodes",
        "collapsed_umis_all_barcodes",
        "precollapse_umis_gex_good",
        "collapsed_umis_gex_good",
        "collapsed_umis_t5_full_cohort",
        "assignment_support_umis",
        "gex_grna_good_cells_t5",
    )
    for column in ordered_columns:
        if not frame[column].is_monotonic_increasing:
            raise AssertionError(f"gRNA rarefaction is not monotonic for {column}")
    if not (
        (frame["precollapse_umis_all_barcodes"] >= frame["collapsed_umis_all_barcodes"])
        & (frame["collapsed_umis_all_barcodes"] >= frame["collapsed_umis_gex_good"])
        & (
            frame["collapsed_umis_gex_good"]
            >= frame["collapsed_umis_t5_full_cohort"]
        )
    ).all():
        raise AssertionError("gRNA rarefaction cohort UMI ordering failed")
    full = frame.loc[frame["fraction"] == 1.0].iloc[0]
    production = full_annotations
    # The pre-collapse UMI count does not depend on the collapse tie rule.
    if "umi_count_raw" in production and int(
        full["precollapse_umis_all_barcodes"]
    ) != int(production["umi_count_raw"].sum()):
        raise AssertionError(f"{library}: full-depth pre-collapse UMI total changed")
    vintage = grna_ledger_vintage(output_dir)
    parity = {
        "sublibrary": library,
        "ledger": str(Path("grna_assignment") / "grna_umi_counts.csv.gz"),
        "ledger_vintage": vintage,
        "downsample_collapsed_umis_all_barcodes": int(full["collapsed_umis_all_barcodes"]),
        "ledger_collapsed_umis_all_barcodes": (
            int(production["umi_count"].sum()) if "umi_count" in production else None
        ),
        "downsample_t5_good_cells": int(full_good_cells),
        "cohort_manifest_t5_good_cells": int(cohort["expected_t5_good_cells"]),
    }
    mismatches = []
    if int(full_good_cells) != int(cohort["expected_t5_good_cells"]):
        mismatches.append(
            f"full-depth downsample has {int(full_good_cells):,} threshold-5 cells, "
            f"the cohort manifest {int(cohort['expected_t5_good_cells']):,}"
        )
    if (
        parity["ledger_collapsed_umis_all_barcodes"] is not None
        and parity["downsample_collapsed_umis_all_barcodes"]
        != parity["ledger_collapsed_umis_all_barcodes"]
    ):
        mismatches.append(
            "full-depth collapsed UMI total "
            f"{parity['downsample_collapsed_umis_all_barcodes']:,} differs from the "
            f"Step 4 ledger total {parity['ledger_collapsed_umis_all_barcodes']:,}"
        )
    parity["mismatches"] = mismatches
    destination = report_dir / "downsampling" / f"grna_{library}.csv"
    destination.parent.mkdir(parents=True, exist_ok=True)
    if mismatches and vintage == GRNA_LEDGER_V3:
        raise AssertionError(f"{library}: " + "; ".join(mismatches))
    if mismatches:
        # A ledger without the Step 4 record was made by the pre-v3 Step 4,
        # whose UMI collapse broke read-count ties by first appearance; this
        # audit uses guide_umi (ties by UMI sequence), so totals may differ.
        print(
            f"WARNING {library}: {'; '.join(mismatches)}. The ledger "
            f"output/grna_assignment/grna_umi_counts.csv.gz has no Step 4 record "
            f"({GRNA_STEP4_RECORD_NAME}): it was made by the pre-v3 Step 4, whose "
            "UMI collapse broke read-count ties by first appearance, while this "
            "audit breaks them by UMI sequence (guide_umi). Re-run Step 4 for "
            "exact parity. Differences are recorded in "
            f"downsampling/grna_{library}_ledger_parity.json.",
            file=sys.stderr,
        )
    (destination.parent / f"grna_{library}_ledger_parity.json").write_text(
        json.dumps(parity, indent=2, sort_keys=True) + "\n"
    )
    frame.to_csv(destination, index=False)
    return destination


GRNA_STEP4_RECORD_NAME = "grna_dedicated.record.json"
GRNA_LEDGER_V3 = "v3_step4_record"
GRNA_LEDGER_PRE_V3 = "pre_v3_no_step4_record"


def grna_ledger_vintage(output_dir: Path) -> str:
    """Vintage of ``grna_assignment/grna_umi_counts.csv.gz``.

    A ledger written by the v3 Step 4 sits beside its step record
    (``grna_dedicated.record.json``, schema ``csm-grna-step-record``); its
    collapse is the ``guide_umi`` rule this audit uses, so parity is exact. A
    ledger without the record is from the pre-v3 Step 4 (ties broken by first
    appearance). A record that is present but unreadable is an error.
    """
    path = output_dir / "grna_assignment" / GRNA_STEP4_RECORD_NAME
    record = grna_io.read_step_record(path)
    if record is None:
        return GRNA_LEDGER_PRE_V3
    step = (record.get("body") or {}).get("step")
    if step != "step4":
        raise ValueError(f"{path}: step record of step {step!r}, expected 'step4'")
    return GRNA_LEDGER_V3


def resolve_fastqs(
    cfg: dict, library: str, arm: str, config_path: Path | str | None = None
) -> tuple[list[Path], list[Path]]:
    """R1 and R2 FASTQs of one library and arm, in pipeline order.

    Resolved through ``fastq_inputs.resolve_fastq_pairs`` (DESIGN.md section 2
    rule 8): ``libraries[].gex_fastqs`` / ``grna_fastqs`` when given, else
    discovery of ``gex_prefix`` / ``grna_prefix`` under ``paths.fastq_dir``.
    """
    arm_key = {"GEX": "gex", "gRNA": "grna"}.get(arm)
    if arm_key is None:
        raise ValueError(f"arm must be GEX or gRNA, got {arm!r}")
    pairs = fastq_inputs.resolve_fastq_pairs(
        cfg, library, arm_key,
        config_path=None if config_path is None else str(config_path),
    )
    if not pairs:
        raise FileNotFoundError(
            f"{library} {arm}: no FASTQ pairs resolved (libraries[].{arm_key}_fastqs "
            f"or libraries[].{arm_key}_prefix under paths.fastq_dir)"
        )
    return [Path(pair.r1) for pair in pairs], [Path(pair.r2) for pair in pairs]


def count_fastq_records(path: Path, threads: int) -> int:
    """Count FASTQ records with pigz/gzip and awk, preserving pipeline failures."""
    import subprocess

    decompressor = ["pigz", "-p", str(max(1, threads)), "-dc", str(path)]
    if not shutil_which("pigz"):
        decompressor = ["gzip", "-cd", str(path)]
    producer = subprocess.Popen(decompressor, stdout=subprocess.PIPE)
    consumer = subprocess.run(
        ["awk", 'END { if (NR % 4 != 0) exit 42; print NR / 4 }'],
        stdin=producer.stdout,
        text=True,
        capture_output=True,
    )
    if producer.stdout is not None:
        producer.stdout.close()
    producer_code = producer.wait()
    if producer_code or consumer.returncode:
        raise RuntimeError(
            f"FASTQ validation failed for {path}: "
            f"decompress={producer_code}, count={consumer.returncode}, {consumer.stderr}"
        )
    return int(float(consumer.stdout.strip()))


def shutil_which(command: str) -> str | None:
    import shutil

    return shutil.which(command)


def fastq_count_command(
    cfg: dict,
    report_dir: Path,
    library: str,
    arm: str,
    threads: int,
    config_path: Path | str | None = None,
) -> Path:
    r1_files, r2_files = resolve_fastqs(cfg, library, arm, config_path)
    rows = []
    for r1, r2 in zip(r1_files, r2_files):
        r1_count = count_fastq_records(r1, threads)
        r2_count = count_fastq_records(r2, threads)
        if r1_count != r2_count:
            raise AssertionError(f"FASTQ pair count mismatch: {r1}={r1_count}, {r2}={r2_count}")
        rows.append(
            {
                "sublibrary": library,
                "arm": arm,
                "r1_path": str(r1.resolve()),
                "r2_path": str(r2.resolve()),
                "r1_records": r1_count,
                "r2_records": r2_count,
                "paired_records": r1_count,
                "r1_size_bytes": r1.stat().st_size,
                "r2_size_bytes": r2.stat().st_size,
                "pair_parity": True,
            }
        )
    destination = report_dir / "fastq_counts" / f"{arm.lower()}_{library}.csv"
    destination.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(destination, index=False)
    return destination


def combine_optional_tables(report_dir: Path, stem: str) -> pd.DataFrame:
    paths = sorted((report_dir / stem).glob("*.csv"))
    return pd.concat([pd.read_csv(path) for path in paths], ignore_index=True) if paths else pd.DataFrame()


def load_barcode_rejection_products(
    diagnostic_dir: Path,
) -> dict[str, pd.DataFrame]:
    names = (
        "barcode_contract_parity.csv",
        "barcode_rejection_summary.csv",
        "barcode_failure_by_round.csv",
        "barcode_quality_by_status.csv",
        "barcode_policy_grid.csv",
        "barcode_calibration_transfer.csv",
        "barcode_well_balance.csv",
        "barcode_error_spectrum.csv",
    )
    products = {}
    for name in names:
        path = diagnostic_dir / name
        if path.exists():
            products[name] = pd.read_csv(path)
    return products


def load_barcode_crossover_products(
    diagnostic_dir: Path,
) -> dict[str, pd.DataFrame]:
    names = (
        "decoder_summary.csv",
        "decoder_round_summary.csv",
        "decoder_concordance.csv",
        "round_mapping_summary.csv",
        "failure_mask_summary.csv",
        "bc1_reference_summary.csv",
        "quality_by_round_outcome.csv",
        "linker_quality_by_status.csv",
        "cycle_quality.csv",
        "error_spectrum.csv",
        "linker_summary.csv",
        "linker_offset_summary.csv",
        "linker_rescue_summary.csv",
        "policy_grid.csv",
    )
    products = {}
    for name in names:
        path = diagnostic_dir / name
        if path.exists():
            products[name] = pd.read_csv(path)
    return products


def choose_depth_recommendations(
    downsampling: pd.DataFrame,
    metrics: pd.DataFrame,
) -> pd.DataFrame:
    if downsampling.empty:
        return pd.DataFrame()
    rows = []
    for library in metrics.loc[metrics["sublibrary"] != "Combined", "sublibrary"]:
        gex = downsampling[
            (downsampling["sublibrary"] == library) & (downsampling["arm"] == "GEX")
        ].copy()
        grna = downsampling[
            (downsampling["sublibrary"] == library) & (downsampling["arm"] == "gRNA")
        ].copy()
        if gex.empty or grna.empty:
            continue
        full_gex_median = float(gex.loc[gex["fraction"] == 1, "median_umi_t5_good"].iloc[0])
        gex["umi_retention"] = gex["median_umi_t5_good"] / full_gex_median
        gex_ok = gex[gex["umi_retention"] >= 0.9]
        grna_ok = grna[
            (grna["t5_cell_retention"] >= 0.9)
            & (
                grna["median_assignment_support_umi"]
                >= 0.9
                * float(
                    grna.loc[
                        grna["fraction"] == 1, "median_assignment_support_umi"
                    ].iloc[0]
                )
            )
        ]
        gex_fraction = float(gex_ok["fraction"].min())
        grna_fraction = float(grna_ok["fraction"].min())
        metric = metrics.set_index("sublibrary").loc[library]
        rows.append(
            {
                "sublibrary": library,
                "recommended_gex_fraction": gex_fraction,
                "recommended_grna_fraction": grna_fraction,
                "target_gex_median_umi": 0.9 * full_gex_median,
                "target_grna_assignment_support_median_umi": 0.9
                * float(
                    grna.loc[
                        grna["fraction"] == 1, "median_assignment_support_umi"
                    ].iloc[0]
                ),
                "recommended_gex_read_pairs_per_loaded_cell": (
                    metric["gex_raw_pairs_per_loaded_cell"] * gex_fraction
                ),
                "recommended_grna_read_pairs_per_loaded_cell": (
                    metric["grna_raw_pairs_per_loaded_cell"] * grna_fraction
                ),
            }
        )
    return pd.DataFrame(rows)


def target_depth_grid(
    downsampling: pd.DataFrame,
    metrics: pd.DataFrame,
    gex_targets: Sequence[int],
    grna_targets: Sequence[int],
) -> pd.DataFrame:
    if downsampling.empty:
        return pd.DataFrame()
    metric_lookup = metrics.set_index("sublibrary")
    rows = []
    for library in metric_lookup.index:
        if library == "Combined":
            continue
        for arm, targets, field, raw_field in (
            ("GEX", gex_targets, "median_umi_t5_good", "gex_raw_pairs_per_loaded_cell"),
            (
                "gRNA",
                grna_targets,
                "median_assignment_support_umi",
                "grna_raw_pairs_per_loaded_cell",
            ),
        ):
            curve_arm = "GEX" if arm == "GEX" else "gRNA"
            curve = downsampling[
                (downsampling["sublibrary"] == library)
                & (downsampling["arm"] == curve_arm)
            ].sort_values("fraction")
            if curve.empty:
                continue
            for target in targets:
                feasible = curve[curve[field] >= target]
                if feasible.empty:
                    rows.append(
                        {
                            "sublibrary": library,
                            "arm": arm,
                            "target_median_umi": target,
                            "status": "above_pilot_supported_range",
                            "minimum_observed_fraction": math.nan,
                            "read_pairs_per_loaded_cell": math.nan,
                        }
                    )
                else:
                    fraction = float(feasible["fraction"].min())
                    rows.append(
                        {
                            "sublibrary": library,
                            "arm": arm,
                            "target_median_umi": target,
                            "status": "supported",
                            "minimum_observed_fraction": fraction,
                            "read_pairs_per_loaded_cell": (
                                metric_lookup.loc[library, raw_field] * fraction
                            ),
                        }
                    )
    return pd.DataFrame(rows)


def four_library_mean_ci(
    values: Iterable[float],
    lower_bound: float | None = None,
    upper_bound: float | None = None,
) -> dict[str, float | int]:
    """Return a two-sided 95% Student-t CI for the mean of four libraries."""
    sample = pd.Series(list(values), dtype=float).dropna().to_numpy()
    if len(sample) != 4:
        raise ValueError(f"Pilot CI requires exactly four libraries, received {len(sample)}")
    mean = float(np.mean(sample))
    sd = float(np.std(sample, ddof=1))
    half_width = T_CRITICAL_95_DF3 * sd / math.sqrt(len(sample))
    raw_lower = mean - half_width
    raw_upper = mean + half_width
    lower = max(lower_bound, raw_lower) if lower_bound is not None else raw_lower
    upper = min(upper_bound, raw_upper) if upper_bound is not None else raw_upper
    return {
        "n_libraries": len(sample),
        "mean": mean,
        "sd": sd,
        "ci95_lower_unbounded": raw_lower,
        "ci95_upper_unbounded": raw_upper,
        "ci95_lower": lower,
        "ci95_upper": upper,
        "minimum": float(np.min(sample)),
        "maximum": float(np.max(sample)),
    }


def cross_library_target_summary(target_grid: pd.DataFrame) -> pd.DataFrame:
    """Summarize whether each UMI target is supported across all four libraries."""
    rows = []
    for (arm, target), subset in target_grid.groupby(
        ["arm", "target_median_umi"], sort=False
    ):
        supported = subset[subset["status"] == "supported"].copy()
        supported_names = sorted(supported["sublibrary"].astype(str))
        unsupported_names = sorted(
            subset.loc[subset["status"] != "supported", "sublibrary"].astype(str)
        )
        row = {
            "arm": arm,
            "target_median_umi": int(target),
            "supported_libraries": len(supported),
            "total_libraries": len(subset),
            "supported_sublibraries": ",".join(supported_names),
            "unsupported_sublibraries": ",".join(unsupported_names),
            "all_four_supported": len(supported) == 4 and len(subset) == 4,
            "maximum_observed_read_pairs_per_loaded_cell": (
                float(supported["read_pairs_per_loaded_cell"].max())
                if not supported.empty
                else math.nan
            ),
        }
        if row["all_four_supported"]:
            summary = four_library_mean_ci(
                supported["read_pairs_per_loaded_cell"], lower_bound=0
            )
            row.update(
                {
                    "mean_read_pairs_per_loaded_cell": summary["mean"],
                    "mean_ci95_lower": summary["ci95_lower"],
                    "mean_ci95_upper": summary["ci95_upper"],
                }
            )
        else:
            row.update(
                {
                    "mean_read_pairs_per_loaded_cell": math.nan,
                    "mean_ci95_lower": math.nan,
                    "mean_ci95_upper": math.nan,
                }
            )
        rows.append(row)
    return pd.DataFrame(rows)


def build_sequencing_depth_analysis(
    metrics: pd.DataFrame,
    depth_recommendations: pd.DataFrame,
    input_cell_scenarios: Sequence[int],
    final_cell_targets: Sequence[int],
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Build observed depth, four-library CI, and future planning tables."""
    libraries = metrics[metrics["sublibrary"] != "Combined"].copy()
    if set(libraries["sublibrary"]) != {"C1", "C2", "T1", "T2"}:
        raise ValueError("Sequencing-depth CI requires C1, C2, T1, and T2")
    if len(depth_recommendations) != 4:
        raise ValueError("Sequencing-depth planning requires four depth recommendations")
    depth = libraries.merge(
        depth_recommendations, on="sublibrary", how="left", validate="one_to_one"
    )

    for arm in ("gex", "grna"):
        raw = depth[f"{arm}_raw_read_pairs"]
        depth[f"{arm}_raw_pairs_per_gex_good_cell"] = raw / depth["gex_good_cells"]
        depth[f"{arm}_raw_pairs_per_final_good_cell"] = (
            raw / depth["gex_grna_good_cells_t5"]
        )
    depth["gex_raw_pairs_per_final_good_umi"] = (
        depth["gex_raw_read_pairs"] / depth["gex_umi_final_good_total"]
    )
    depth["grna_raw_pairs_per_final_good_umi"] = (
        depth["grna_raw_read_pairs"] / depth["grna_umi_final_good_total"]
    )
    for arm in ("gex", "grna"):
        fraction = depth[f"recommended_{arm}_fraction"]
        depth[f"recommended_{arm}_read_pairs_total"] = (
            depth[f"{arm}_raw_read_pairs"] * fraction
        )
        depth[f"recommended_{arm}_individual_reads_total"] = (
            2 * depth[f"recommended_{arm}_read_pairs_total"]
        )
        for denominator, count_column in (
            ("loaded_cell", "loaded_cells"),
            ("gex_good_cell", "gex_good_cells"),
            ("final_good_cell", "gex_grna_good_cells_t5"),
        ):
            depth[f"recommended_{arm}_pairs_per_{denominator}"] = (
                depth[f"recommended_{arm}_read_pairs_total"] / depth[count_column]
            )
    depth["loaded_cells_per_final_good_cell"] = (
        depth["loaded_cells"] / depth["gex_grna_good_cells_t5"]
    )

    ci_specs = [
        (
            "Cell recovery",
            "GEX-good fraction of loaded cells",
            "gex_recovery_from_loaded",
            "fraction",
            1.0,
            0.0,
            1.0,
        ),
        (
            "Cell recovery",
            "GEX-gRNA-good fraction of loaded cells",
            "final_recovery_from_loaded",
            "fraction",
            1.0,
            0.0,
            1.0,
        ),
        (
            "Cell recovery",
            "Threshold-5 guide-positive fraction of GEX-good cells",
            "guide_positive_fraction_of_gex",
            "fraction",
            1.0,
            0.0,
            1.0,
        ),
        (
            "Cell recovery",
            "GEX-good cells expected per 10k loaded",
            "gex_recovery_from_loaded",
            "cells",
            10_000.0,
            0.0,
            10_000.0,
        ),
        (
            "Cell recovery",
            "GEX-gRNA-good cells expected per 10k loaded",
            "final_recovery_from_loaded",
            "cells",
            10_000.0,
            0.0,
            10_000.0,
        ),
        (
            "Observed sequencing",
            "GEX raw read pairs per sublibrary",
            "gex_raw_read_pairs",
            "read_pairs",
            1.0,
            0.0,
            None,
        ),
        (
            "Observed sequencing",
            "gRNA raw read pairs per sublibrary",
            "grna_raw_read_pairs",
            "read_pairs",
            1.0,
            0.0,
            None,
        ),
        (
            "Observed sequencing",
            "GEX raw read pairs per loaded cell",
            "gex_raw_pairs_per_loaded_cell",
            "read_pairs_per_cell",
            1.0,
            0.0,
            None,
        ),
        (
            "Observed sequencing",
            "gRNA raw read pairs per loaded cell",
            "grna_raw_pairs_per_loaded_cell",
            "read_pairs_per_cell",
            1.0,
            0.0,
            None,
        ),
        (
            "Observed sequencing",
            "GEX raw read pairs per GEX-good cell",
            "gex_raw_pairs_per_gex_good_cell",
            "read_pairs_per_cell",
            1.0,
            0.0,
            None,
        ),
        (
            "Observed sequencing",
            "gRNA raw read pairs per GEX-good cell",
            "grna_raw_pairs_per_gex_good_cell",
            "read_pairs_per_cell",
            1.0,
            0.0,
            None,
        ),
        (
            "Observed sequencing",
            "GEX raw read pairs per GEX-gRNA-good cell",
            "gex_raw_pairs_per_final_good_cell",
            "read_pairs_per_cell",
            1.0,
            0.0,
            None,
        ),
        (
            "Observed sequencing",
            "gRNA raw read pairs per GEX-gRNA-good cell",
            "grna_raw_pairs_per_final_good_cell",
            "read_pairs_per_cell",
            1.0,
            0.0,
            None,
        ),
        (
            "Saturation",
            "GEX pipeline sequencing saturation",
            "gex_pipeline_saturation",
            "fraction",
            1.0,
            0.0,
            1.0,
        ),
        (
            "Saturation",
            "gRNA saturation in GEX-good cells",
            "grna_saturation_in_gex_cells",
            "fraction",
            1.0,
            0.0,
            1.0,
        ),
        (
            "Recovered UMIs",
            "Mean GEX UMIs per GEX-gRNA-good cell",
            "gex_umi_final_good_mean",
            "umis_per_cell",
            1.0,
            0.0,
            None,
        ),
        (
            "Recovered UMIs",
            "Median GEX UMIs per GEX-gRNA-good cell",
            "gex_umi_final_good_median",
            "umis_per_cell",
            1.0,
            0.0,
            None,
        ),
        (
            "Recovered UMIs",
            "Mean collapsed gRNA UMIs per GEX-gRNA-good cell",
            "grna_umi_final_good_mean",
            "umis_per_cell",
            1.0,
            0.0,
            None,
        ),
        (
            "Recovered UMIs",
            "Median collapsed gRNA UMIs per GEX-gRNA-good cell",
            "grna_umi_final_good_median",
            "umis_per_cell",
            1.0,
            0.0,
            None,
        ),
        (
            "Recovered UMIs",
            "Median assignment-supporting gRNA UMIs per good cell",
            "grna_assignment_support_umi_final_good_median",
            "umis_per_cell",
            1.0,
            0.0,
            None,
        ),
        (
            "Observed sequencing",
            "GEX raw read pairs per recovered final-cohort UMI",
            "gex_raw_pairs_per_final_good_umi",
            "read_pairs_per_umi",
            1.0,
            0.0,
            None,
        ),
        (
            "Observed sequencing",
            "gRNA raw read pairs per recovered final-cohort UMI",
            "grna_raw_pairs_per_final_good_umi",
            "read_pairs_per_umi",
            1.0,
            0.0,
            None,
        ),
        (
            "Recommended sequencing",
            "Recommended GEX fraction of pilot reads",
            "recommended_gex_fraction",
            "fraction",
            1.0,
            0.0,
            1.0,
        ),
        (
            "Recommended sequencing",
            "Recommended gRNA fraction of pilot reads",
            "recommended_grna_fraction",
            "fraction",
            1.0,
            0.0,
            1.0,
        ),
        (
            "Recommended sequencing",
            "Recommended GEX read pairs per loaded cell",
            "recommended_gex_pairs_per_loaded_cell",
            "read_pairs_per_cell",
            1.0,
            0.0,
            None,
        ),
        (
            "Recommended sequencing",
            "Recommended gRNA read pairs per loaded cell",
            "recommended_grna_pairs_per_loaded_cell",
            "read_pairs_per_cell",
            1.0,
            0.0,
            None,
        ),
        (
            "Recommended sequencing",
            "Recommended GEX read pairs per GEX-gRNA-good cell",
            "recommended_gex_pairs_per_final_good_cell",
            "read_pairs_per_cell",
            1.0,
            0.0,
            None,
        ),
        (
            "Recommended sequencing",
            "Recommended gRNA read pairs per GEX-gRNA-good cell",
            "recommended_grna_pairs_per_final_good_cell",
            "read_pairs_per_cell",
            1.0,
            0.0,
            None,
        ),
        (
            "Cell recovery",
            "Loaded cells required per GEX-gRNA-good cell",
            "loaded_cells_per_final_good_cell",
            "loaded_cells_per_cell",
            1.0,
            0.0,
            None,
        ),
    ]
    ci_rows = []
    for section, metric, column, unit, scale, lower, upper in ci_specs:
        summary = four_library_mean_ci(
            depth[column] * scale,
            lower_bound=None if lower is None else lower * scale,
            upper_bound=None if upper is None else upper * scale,
        )
        ci_rows.append(
            {
                "section": section,
                "metric": metric,
                "unit": unit,
                **summary,
            }
        )
    ci_summary = pd.DataFrame(ci_rows)
    ci_lookup = ci_summary.set_index("metric")

    def estimate(metric: str, scale: float) -> tuple[float, float, float]:
        row = ci_lookup.loc[metric]
        return (
            float(row["mean"]) * scale,
            float(row["ci95_lower"]) * scale,
            float(row["ci95_upper"]) * scale,
        )

    input_rows = []
    for loaded_cells in input_cell_scenarios:
        row = {"loaded_cells": int(loaded_cells)}
        for prefix, metric in (
            ("expected_gex_good_cells", "GEX-good fraction of loaded cells"),
            (
                "expected_gex_grna_good_cells",
                "GEX-gRNA-good fraction of loaded cells",
            ),
            (
                "recommended_gex_read_pairs",
                "Recommended GEX read pairs per loaded cell",
            ),
            (
                "recommended_grna_read_pairs",
                "Recommended gRNA read pairs per loaded cell",
            ),
        ):
            mean, lower, upper = estimate(metric, loaded_cells)
            row[prefix] = mean
            row[f"{prefix}_ci95_lower"] = lower
            row[f"{prefix}_ci95_upper"] = upper
        row["recommended_gex_individual_reads"] = 2 * row[
            "recommended_gex_read_pairs"
        ]
        row["recommended_grna_individual_reads"] = 2 * row[
            "recommended_grna_read_pairs"
        ]
        input_rows.append(row)
    input_projection = pd.DataFrame(input_rows)

    final_rows = []
    for final_cells in final_cell_targets:
        row = {"target_gex_grna_good_cells": int(final_cells)}
        for prefix, metric in (
            (
                "expected_loaded_cells",
                "Loaded cells required per GEX-gRNA-good cell",
            ),
            (
                "recommended_gex_read_pairs",
                "Recommended GEX read pairs per GEX-gRNA-good cell",
            ),
            (
                "recommended_grna_read_pairs",
                "Recommended gRNA read pairs per GEX-gRNA-good cell",
            ),
        ):
            mean, lower, upper = estimate(metric, final_cells)
            row[prefix] = mean
            row[f"{prefix}_ci95_lower"] = lower
            row[f"{prefix}_ci95_upper"] = upper
        row["recommended_gex_individual_reads"] = 2 * row[
            "recommended_gex_read_pairs"
        ]
        row["recommended_grna_individual_reads"] = 2 * row[
            "recommended_grna_read_pairs"
        ]
        final_rows.append(row)
    final_projection = pd.DataFrame(final_rows)
    return depth, ci_summary, input_projection, final_projection


def fmt_int(value) -> str:
    if pd.isna(value):
        return "NA"
    return f"{int(round(float(value))):,}"


def fmt_float(value, digits: int = 1) -> str:
    if pd.isna(value):
        return "NA"
    return f"{float(value):,.{digits}f}"


def markdown_table(frame: pd.DataFrame, formats: Mapping[str, callable] | None = None) -> str:
    formats = formats or {}
    rendered = frame.copy()
    for column in rendered.columns:
        formatter = formats.get(column, lambda value: str(value))
        rendered[column] = rendered[column].map(formatter)
    headers = [str(column) for column in rendered.columns]
    lines = [
        "| " + " | ".join(headers) + " |",
        "| " + " | ".join(["---"] * len(headers)) + " |",
    ]
    for row in rendered.itertuples(index=False, name=None):
        lines.append("| " + " | ".join(str(value) for value in row) + " |")
    return "\n".join(lines)


def build_barcode_crossover_report(
    products: Mapping[str, pd.DataFrame],
    reconciliation: Mapping,
) -> str:
    """Render the paired decoder-crossover and linker diagnostic section."""
    if not products:
        return (
            "### Paired decoder-crossover and linker audit\n\n"
            "The paired 500,000-read-per-arm crossover audit has not yet been run."
        )

    decoder = products["decoder_summary.csv"].copy()
    decoder_order = (
        "step1a_native",
        "step2_historical",
        "step2_future_contract_aligned",
    )
    # Products made before v3 have no barcode_source column: their
    # step2_historical profile decoded the Parse runtime collection (a
    # Round-1 superset of the Step-1a contract). Since v3 it decodes the
    # config's barcode layout, the same whitelist as Step 1a.
    v3_step2 = "barcode_source" in decoder.columns and set(
        decoder.loc[decoder["decoder"] == "step2_historical", "barcode_source"].astype(str)
    ) == {"config_barcode_layout"}
    step2_label = "Step 2 (config layout)" if v3_step2 else "Historical Step 2"
    decoder_labels = {
        "step1a_native": "Step 1a native",
        "step2_historical": step2_label,
        "step2_future_contract_aligned": "Future Step 2",
    }
    if v3_step2:
        reference_sentence = (
            "BC1 reference evidence—separating intended sample wells from the\n"
            "other canonical Round-1 sequences of the barcode layout—is:"
        )
        collection_sentence = (
            "The Step 2 profile on the config layout (whose Round-1 whitelist equals\n"
            "the Step-1a contract) and the future contract-aligned profile differed by only"
        )
        gate_sentence = "Step-2 50-nt"
    else:
        reference_sentence = (
            "BC1 reference evidence—separating intended A1–B12 wells from canonical\n"
            "C1–D12 sequences and the historical runtime-only auxiliary collection—is:"
        )
        collection_sentence = (
            "The 141-sequence\nhistorical collection and the future contract-aligned profile differed by only"
        )
        gate_sentence = "historical Step-2 50-nt"

    library_rows = []
    for (library, arm), subset in decoder.groupby(
        ["sublibrary", "input_arm"], sort=True
    ):
        row = {"Library": library, "Input R2": arm}
        lookup = subset.set_index("decoder")
        for profile in decoder_order:
            value = lookup.loc[profile]
            row[decoder_labels[profile]] = (
                f"{100 * value['accepted_fraction']:.2f}% "
                f"[{100 * value['accepted_wilson_lower']:.2f}, "
                f"{100 * value['accepted_wilson_upper']:.2f}]"
            )
        library_rows.append(row)
    library_display = pd.DataFrame(library_rows)

    mean_rows = []
    for (arm, profile), subset in decoder.groupby(
        ["input_arm", "decoder"], sort=True
    ):
        stats = four_library_mean_ci(
            subset["accepted_fraction"], lower_bound=0, upper_bound=1
        )
        mean_rows.append(
            {
                "Input R2": arm,
                "Decoder": decoder_labels[profile],
                "Four-library mean": stats["mean"],
                "95% t CI lower": stats["ci95_lower"],
                "95% t CI upper": stats["ci95_upper"],
                "Library minimum": stats["minimum"],
                "Library maximum": stats["maximum"],
            }
        )
    mean_display = pd.DataFrame(mean_rows)

    rate_lookup = decoder.set_index(
        ["sublibrary", "input_arm", "decoder"]
    )["accepted_fraction"]
    concordance = products["decoder_concordance.csv"]
    paired_rows = []
    for (arm, left, right), subset in concordance.groupby(
        ["input_arm", "left_decoder", "right_decoder"], sort=True
    ):
        differences = []
        for library in sorted(decoder["sublibrary"].unique()):
            differences.append(
                rate_lookup.loc[(library, arm, right)]
                - rate_lookup.loc[(library, arm, left)]
            )
        stats = four_library_mean_ci(differences, lower_bound=-1, upper_bound=1)
        state_counts = subset.groupby("concordance_state")["read_count"].sum()
        paired_rows.append(
            {
                "Input R2": arm,
                "Comparison": (
                    f"{decoder_labels[right]} minus {decoder_labels[left]}"
                ),
                "Mean change": stats["mean"],
                "95% t CI lower": stats["ci95_lower"],
                "95% t CI upper": stats["ci95_upper"],
                "Left-only reads": int(state_counts.get("left_only", 0)),
                "Right-only reads": int(state_counts.get("right_only", 0)),
                "Both valid, different call": int(
                    state_counts.get("both_different_call", 0)
                ),
            }
        )
    paired_display = pd.DataFrame(paired_rows)

    decoder_round = products["decoder_round_summary.csv"].copy()
    decoder_round["is_unique"] = decoder_round["mapping_category"].str.startswith(
        "unique_"
    )
    decoder_round_library = (
        decoder_round.assign(
            unique_reads=np.where(
                decoder_round["is_unique"],
                decoder_round["read_count"],
                0,
            )
        )
        .groupby(
            ["sublibrary", "input_arm", "decoder", "bc_round"],
            as_index=False,
        )
        .agg(
            sampled_reads=("read_count", "sum"),
            unique_reads=("unique_reads", "sum"),
        )
    )
    decoder_round_library["unique_fraction"] = (
        decoder_round_library["unique_reads"]
        / decoder_round_library["sampled_reads"]
    )
    decoder_round_rows = []
    for (arm, profile, round_number), subset in decoder_round_library.groupby(
        ["input_arm", "decoder", "bc_round"], sort=True
    ):
        stats = four_library_mean_ci(
            subset["unique_fraction"], lower_bound=0, upper_bound=1
        )
        decoder_round_rows.append(
            {
                "Input R2": arm,
                "Decoder": decoder_labels[profile],
                "Round": f"BC{round_number}",
                "Unique nearest mean": stats["mean"],
                "95% t CI lower": stats["ci95_lower"],
                "95% t CI upper": stats["ci95_upper"],
            }
        )
    decoder_round_display = pd.DataFrame(decoder_round_rows)

    round_summary = products["round_mapping_summary.csv"].copy()
    category_rates = (
        round_summary.pivot_table(
            index=["sublibrary", "input_arm", "bc_round"],
            columns="mapping_category",
            values="fraction",
            aggfunc="sum",
            fill_value=0,
        )
        .reset_index()
    )
    round_rows = []
    for (arm, round_number), subset in category_rates.groupby(
        ["input_arm", "bc_round"], sort=True
    ):
        row = {"Input R2": arm, "Round": f"BC{round_number}"}
        for label, categories in (
            ("Exact", ("unique_d0",)),
            ("Corrected d1/d2", ("unique_d1", "unique_d2")),
            ("No neighbor ≤2", ("no_neighbor_d2",)),
            ("Ambiguous", ("ambiguous_nearest",)),
            ("Contains N", ("n_containing",)),
            ("Too short", ("too_short",)),
        ):
            values = sum(
                (
                    subset[category]
                    if category in subset
                    else pd.Series(0.0, index=subset.index)
                )
                for category in categories
            )
            row[label] = four_library_mean_ci(
                values, lower_bound=0, upper_bound=1
            )["mean"]
        round_rows.append(row)
    round_display = pd.DataFrame(round_rows)

    reference = products["bc1_reference_summary.csv"].copy()

    def collapse_reference(value: str) -> str:
        if value == "intended_a1_b12_d0":
            return "Intended A1-B12 exact"
        if value.startswith("intended_a1_b12_"):
            return "Intended A1-B12 corrected d1/d2"
        if value == "normal_c1_d12_d0":
            return "Canonical C1-D12 exact"
        if value == "runtime_only_auxiliary_d0":
            return "Runtime-only auxiliary exact"
        if value.startswith(("normal_c1_d12_", "runtime_only_auxiliary_")):
            return "Outside-reference proximity d1/d2"
        for prefix, label in (
            ("ambiguous_nearest", "Ambiguous nearest"),
            ("no_neighbor_d2", "No neighbor ≤2"),
            ("n_containing", "Contains N"),
            ("too_short", "Too short"),
        ):
            if value.startswith(prefix):
                return label
        return "Reference-incompatible"

    reference["Cause"] = reference["reference_category"].map(collapse_reference)
    reference_library = reference.groupby(
        ["sublibrary", "input_arm", "Cause"], as_index=False
    )["fraction"].sum()
    reference_index = pd.MultiIndex.from_product(
        [
            sorted(reference["sublibrary"].unique()),
            ("GEX", "gRNA"),
            sorted(reference["Cause"].unique()),
        ],
        names=["sublibrary", "input_arm", "Cause"],
    )
    reference_library = (
        reference_library.set_index(["sublibrary", "input_arm", "Cause"])
        .reindex(reference_index, fill_value=0)
        .reset_index()
    )
    reference_rows = []
    for (arm, cause), subset in reference_library.groupby(
        ["input_arm", "Cause"], sort=True
    ):
        stats = four_library_mean_ci(
            subset["fraction"], lower_bound=0, upper_bound=1
        )
        reference_rows.append(
            {
                "Input R2": arm,
                "Fixed-slice BC1 evidence": cause,
                "Four-library mean": stats["mean"],
                "95% t CI lower": stats["ci95_lower"],
                "95% t CI upper": stats["ci95_upper"],
            }
        )
    reference_display = pd.DataFrame(reference_rows)

    linker = products["linker_summary.csv"].copy()
    linker_library_rows = []
    for (library, arm), frame in linker.groupby(
        ["sublibrary", "input_arm"], sort=True
    ):
        linker_library_rows.append(
            {
                "sublibrary": library,
                "input_arm": arm,
                "primary_unique_pair": frame.loc[
                    frame["linker_status"] == "unique_pair", "fraction"
                ].sum(),
                "shifted_primary_pair": frame.loc[
                    (frame["linker_status"] == "unique_pair")
                    & ~frame["offset_pattern"].isin(
                        ("intact_position", "intact_position_linker_damage")
                    ),
                    "fraction",
                ].sum(),
                "intact_position_damage": frame.loc[
                    frame["offset_pattern"]
                    == "intact_position_linker_damage",
                    "fraction",
                ].sum(),
                "d3_sensitivity_only": frame.loc[
                    frame["linker_status"] == "d3_sensitivity_only",
                    "fraction",
                ].sum(),
            }
        )
    linker_library = pd.DataFrame(linker_library_rows)
    rescue = products["linker_rescue_summary.csv"].copy()
    rescue["fixed_failure"] = rescue["rescue_state"] != "fixed_intended"
    rescue_library = pd.DataFrame(
        [
            {
                "sublibrary": library,
                "input_arm": arm,
                "fixed_bc1_failures": frame.loc[
                    frame["fixed_failure"], "read_count"
                ].sum(),
                "rescued_to_intended": frame.loc[
                    frame["rescue_state"] == "rescued_to_intended",
                    "read_count",
                ].sum(),
                "sampled_reads": frame["read_count"].sum(),
            }
            for (library, arm), frame in rescue.groupby(
                ["sublibrary", "input_arm"], sort=True
            )
        ]
    )
    rescue_library["rescue_fraction_of_fixed_failures"] = (
        rescue_library["rescued_to_intended"]
        / rescue_library["fixed_bc1_failures"].replace(0, np.nan)
    )
    rescue_library["rescue_fraction_of_all_reads"] = (
        rescue_library["rescued_to_intended"]
        / rescue_library["sampled_reads"]
    )
    linker_library = linker_library.merge(
        rescue_library, on=["sublibrary", "input_arm"], how="left"
    )
    linker_rows = []
    for arm, subset in linker_library.groupby("input_arm", sort=True):
        row = {"Input R2": arm}
        for field, label in (
            ("primary_unique_pair", "Primary unique linker pair"),
            ("shifted_primary_pair", "Position-shift signature"),
            ("intact_position_damage", "Intact-position linker damage"),
            ("d3_sensitivity_only", "Distance-3-only linker pair"),
            (
                "rescue_fraction_of_fixed_failures",
                "Fixed BC1 failures rescued",
            ),
            (
                "rescue_fraction_of_all_reads",
                "All reads rescued",
            ),
        ):
            row[label] = four_library_mean_ci(
                subset[field], lower_bound=0, upper_bound=1
            )["mean"]
        linker_rows.append(row)
    linker_display = pd.DataFrame(linker_rows)

    policy = products["policy_grid.csv"].copy()
    policy["namespace_enforced"] = (
        policy["namespace_enforced"].astype(str).str.lower() == "true"
    )
    policy = policy[policy["namespace_enforced"]]
    calibration_wide = policy.pivot_table(
        index=["sublibrary", "input_arm", "maximum_edit_distance"],
        columns="calibration_arm",
        values="accepted_fraction",
        aggfunc="first",
    ).reset_index()
    calibration_wide["calibration_effect"] = (
        calibration_wide["gRNA"] - calibration_wide["GEX"]
    )
    calibration_by_arm = calibration_wide.groupby(
        ["input_arm", "maximum_edit_distance"]
    )["calibration_effect"].mean().unstack("input_arm")
    calibration_gap_effect = float(
        (calibration_by_arm["gRNA"] - calibration_by_arm["GEX"]).abs().max()
    )
    decoder_pivot = decoder.pivot_table(
        index=["sublibrary", "input_arm"],
        columns="decoder",
        values="accepted_fraction",
        aggfunc="first",
    ).reset_index()
    decoder_pivot["historical_minus_step1a"] = (
        decoder_pivot["step2_historical"]
        - decoder_pivot["step1a_native"]
    )
    strictness_by_arm = decoder_pivot.groupby("input_arm")[
        "historical_minus_step1a"
    ].mean()
    strictness_gap_effect = float(
        abs(strictness_by_arm["gRNA"] - strictness_by_arm["GEX"])
    )
    same_decoder_arm = decoder[
        decoder["decoder"] == "step1a_native"
    ].pivot(index="sublibrary", columns="input_arm", values="accepted_fraction")
    persistent_arm_gap = float(
        (same_decoder_arm["gRNA"] - same_decoder_arm["GEX"]).mean()
    )
    wrong_reference_exact = reference_library[
        reference_library["Cause"].isin(
            ("Canonical C1-D12 exact", "Runtime-only auxiliary exact")
        )
    ].groupby(["sublibrary", "input_arm"])["fraction"].sum()
    maximum_wrong_reference_exact = (
        float(wrong_reference_exact.max())
        if len(wrong_reference_exact)
        else 0.0
    )
    wrong_reference_exact_by_arm = wrong_reference_exact.groupby(
        "input_arm"
    ).mean()
    n_reference = reference_library[
        reference_library["Cause"] == "Contains N"
    ].groupby(["sublibrary", "input_arm"])["fraction"].sum()
    maximum_n = float(n_reference.max()) if len(n_reference) else 0.0
    linker_by_arm = linker_library.groupby("input_arm").mean(numeric_only=True)
    recognizable_linker_deficit = float(
        linker_by_arm.loc["gRNA", "primary_unique_pair"]
        - linker_by_arm.loc["GEX", "primary_unique_pair"]
    )
    shift_gap_effect = float(
        abs(
            linker_by_arm.loc["gRNA", "shifted_primary_pair"]
            - linker_by_arm.loc["GEX", "shifted_primary_pair"]
        )
    )
    quality = products["quality_by_round_outcome.csv"].copy()
    quality = quality[quality["segment"] == "BC1"].copy()
    quality["q30_bases"] = quality["q30_fraction"] * quality["bases"]
    quality_library = quality.groupby(
        ["sublibrary", "input_arm"], as_index=False
    ).agg(bases=("bases", "sum"), q30_bases=("q30_bases", "sum"))
    quality_library["q30_fraction"] = (
        quality_library["q30_bases"] / quality_library["bases"]
    )
    quality_by_arm = quality_library.groupby("input_arm")[
        "q30_fraction"
    ].mean()
    bc1_q30_gap = float(quality_by_arm["gRNA"] - quality_by_arm["GEX"])
    gex_no_neighbor = quality[
        (quality["input_arm"] == "GEX")
        & (quality["category"] == "no_neighbor_d2")
    ]
    gex_no_neighbor_q30 = float(
        (gex_no_neighbor["q30_fraction"] * gex_no_neighbor["bases"]).sum()
        / gex_no_neighbor["bases"].sum()
    )

    def assessment(value: float, suggestive: float, supported: float) -> str:
        if value >= supported:
            return "supported"
        if value >= suggestive:
            return "suggestive"
        return "unsupported as a major explanation"

    cause_display = pd.DataFrame(
        [
            {
                "Potential explanation": "Decoder strictness causes arm gap",
                "Assessment": assessment(strictness_gap_effect, 0.005, 0.02),
                "Observed diagnostic": (
                    f"differential profile effect "
                    f"{100 * strictness_gap_effect:.2f} pp"
                ),
            },
            {
                "Potential explanation": "Combination calibration contributes",
                "Assessment": assessment(
                    calibration_gap_effect, 0.01, 0.05
                ),
                "Observed diagnostic": (
                    f"largest differential arm-gap effect "
                    f"{100 * calibration_gap_effect:.2f} pp"
                ),
            },
            {
                "Potential explanation": "True wrong-well/auxiliary BC1",
                "Assessment": assessment(
                    maximum_wrong_reference_exact, 0.005, 0.02
                ),
                "Observed diagnostic": (
                    f"largest exact-match library/arm fraction "
                    f"{100 * maximum_wrong_reference_exact:.3f}%"
                ),
            },
            {
                "Potential explanation": "N-containing BC1",
                "Assessment": assessment(maximum_n, 0.01, 0.05),
                "Observed diagnostic": (
                    f"largest library/arm fraction {100 * maximum_n:.2f}%"
                ),
            },
            {
                "Potential explanation": "Lower recognizable linker structure",
                "Assessment": assessment(
                    max(0.0, recognizable_linker_deficit), 0.05, 0.10
                ),
                "Observed diagnostic": (
                    f"GEX primary-pair deficit vs gRNA "
                    f"{100 * recognizable_linker_deficit:.2f} pp"
                ),
            },
            {
                "Potential explanation": "Position shift causes GEX gap",
                "Assessment": assessment(shift_gap_effect, 0.01, 0.05),
                "Observed diagnostic": (
                    f"absolute GEX/gRNA shifted-pair difference "
                    f"{100 * shift_gap_effect:.2f} pp"
                ),
            },
            {
                "Potential explanation": "Lower BC1 sequencing quality",
                "Assessment": assessment(bc1_q30_gap, 0.01, 0.05),
                "Observed diagnostic": (
                    f"GEX BC1 Q30 deficit {100 * bc1_q30_gap:.2f} pp; "
                    f"GEX no-neighbor BC1 still {100 * gex_no_neighbor_q30:.2f}% Q30"
                ),
            },
            {
                "Potential explanation": "Persistent input-arm composition",
                "Assessment": assessment(
                    abs(persistent_arm_gap), 0.05, 0.10
                ),
                "Observed diagnostic": (
                    f"same-decoder gRNA-minus-GEX gap "
                    f"{100 * persistent_arm_gap:+.2f} pp"
                ),
            },
        ]
    )
    status = reconciliation.get("status", "missing")
    replay_warnings = int(
        decoder["replay_warning_over_3pp"]
        .astype(str)
        .str.lower()
        .map({"true": True, "false": False})
        .fillna(False)
        .sum()
    )
    percent_formats = {
        column: lambda value: f"{100 * float(value):.2f}%"
        for column in (
            "Four-library mean",
            "95% t CI lower",
            "95% t CI upper",
            "Library minimum",
            "Library maximum",
            "Exact",
            "Corrected d1/d2",
            "No neighbor ≤2",
            "Ambiguous",
            "Contains N",
            "Too short",
            "Primary unique linker pair",
            "Position-shift signature",
            "Intact-position linker damage",
            "Distance-3-only linker pair",
            "Fixed BC1 failures rescued",
            "All reads rescued",
            "Unique nearest mean",
        )
    }
    paired_formats = {
        "Mean change": lambda value: f"{100 * float(value):+.2f} pp",
        "95% t CI lower": lambda value: f"{100 * float(value):+.2f} pp",
        "95% t CI upper": lambda value: f"{100 * float(value):+.2f} pp",
        "Left-only reads": fmt_int,
        "Right-only reads": fmt_int,
        "Both valid, different call": fmt_int,
    }
    decoder_means = decoder.groupby(["input_arm", "decoder"])[
        "accepted_fraction"
    ].mean()
    round_lookup = round_display.set_index(["Input R2", "Round"])
    outside_proximity = reference_library[
        reference_library["Cause"] == "Outside-reference proximity d1/d2"
    ].groupby("input_arm")["fraction"].mean()

    return f"""### Paired decoder-crossover and linker audit

For each sublibrary, the audit streamed GEX and gRNA R2 through record six
million, built the native calibration products, and selected exactly 500,000
records per arm from the disjoint 4–6M interval with a stable seeded reservoir.
Every decoder below processed the identical sampled records. Brackets are
binomial 95% Wilson intervals for each 500,000-read sample.

{markdown_table(library_display)}

The unweighted four-library means and 95% Student-t CIs are:

{markdown_table(mean_display, percent_formats)}

Because calls are paired read by read, the decoder changes can also be stated
as percentage-point changes and exact discordant-read counts:

{markdown_table(paired_display, paired_formats)}

Decoder-specific independent per-round mapping rates (before the empirical
three-round combination-support gate) are:

{markdown_table(decoder_round_display, percent_formats)}

Independent fixed-slice mapping by barcode round gives:

{markdown_table(round_display, percent_formats)}

{reference_sentence}

{markdown_table(reference_display, percent_formats)}

Only exact (`d0`) matches are evidence that a read actually carries a
non-A1–B12 or auxiliary sequence. Their mean combined rate was
**{100 * wrong_reference_exact_by_arm.get('GEX', 0):.3f}% in GEX** and
**{100 * wrong_reference_exact_by_arm.get('gRNA', 0):.3f}% in gRNA**.
The larger distance-1/2 outside-reference proximity
({100 * outside_proximity.get('GEX', 0):.2f}% GEX;
{100 * outside_proximity.get('gRNA', 0):.2f}% gRNA) is a nearest-neighbor
classification of erroneous fixed slices, not evidence that those physical
wells were used.

The semiglobal linker diagnostic required a unique jointly consistent L23/L12
pair at edit distance ≤2 and treated distance 3 as sensitivity-only. Rescue was
credited only when that primary pair re-anchored a fixed-slice BC1 failure to a
unique intended A1–B12 barcode:

{markdown_table(linker_display, percent_formats)}

{markdown_table(cause_display)}

**Integrated interpretation.** Applying the same Step-1a decoder to both arms
left a **{100 * persistent_arm_gap:.2f}-point** gRNA-minus-GEX gap
({100 * decoder_means.loc[('GEX', 'step1a_native')]:.2f}% versus
{100 * decoder_means.loc[('gRNA', 'step1a_native')]:.2f}%). {step2_label}
changed acceptance by
{100 * strictness_by_arm['GEX']:.2f} points on GEX input and
{100 * strictness_by_arm['gRNA']:.2f} points on gRNA input, so its stricter
profile slightly **narrows**, rather than creates, the arm gap. {collection_sentence}
{100 * abs(
    decoder_means.loc[('GEX', 'step2_historical')]
    - decoder_means.loc[('GEX', 'step2_future_contract_aligned')]
):.3f} points on GEX input and
{100 * abs(
    decoder_means.loc[('gRNA', 'step2_historical')]
    - decoder_means.loc[('gRNA', 'step2_future_contract_aligned')]
):.3f} points on gRNA input.

The discrepancy localizes most strongly to BC1: under the distance-2 Step-1a
profile, independently mappable BC1 was 76.92% in GEX versus 95.06% in gRNA,
whereas the fixed-slice exact rates were
{100 * round_lookup.loc[('GEX', 'BC1'), 'Exact']:.2f}% and
{100 * round_lookup.loc[('gRNA', 'BC1'), 'Exact']:.2f}%. GEX BC1 quality was
lower ({100 * quality_by_arm['GEX']:.2f}% versus
{100 * quality_by_arm['gRNA']:.2f}% Q30), so base quality contributes, but the
GEX no-neighbor class still averaged {100 * gex_no_neighbor_q30:.2f}% Q30.

Recognizable primary linker pairs were
{100 * linker_by_arm.loc['GEX', 'primary_unique_pair']:.2f}% in GEX versus
{100 * linker_by_arm.loc['gRNA', 'primary_unique_pair']:.2f}% in gRNA, which
supports a genuine arm-specific R2-structure difference. In contrast, primary
position-shift signatures were similar
({100 * linker_by_arm.loc['GEX', 'shifted_primary_pair']:.2f}% versus
{100 * linker_by_arm.loc['gRNA', 'shifted_primary_pair']:.2f}%), and
linker anchoring rescued only
{100 * linker_by_arm.loc['GEX', 'rescue_fraction_of_all_reads']:.2f}% of all
GEX reads versus
{100 * linker_by_arm.loc['gRNA', 'rescue_fraction_of_all_reads']:.2f}% of all
gRNA reads. Thus simple positional displacement is not the main GEX failure
mode; loss/degradation of recognizable linker/BC1 structure or another
arm-specific molecule-composition effect is more consistent with the data.

**Paired-read follow-up.** A second bounded scan retained complete, identifier-free
150-nt R1/R2 sequences for representative reads having exact BC2/BC3 but
invalid BC1. L12 is composite: `TCCAAC` is coupled to BC2, whereas `CACCTC`
is supplied by the Round-1 probe before BC1. All eight top-frequency examples
retained `TCCAAC` but lacked the following `CACCTC`. Five of nine selected
examples had supported mate overlap; four ordinary examples reconstructed
242–264-nt inserts without a ≥12-nt TSO or Illumina-adapter match. In
particular, example 2 had a perfect 36-nt mate overlap and a 264-nt reconstructed
insert, demonstrating that its sequence after `TCCAAC` continues into the
physical insert rather than adapter. The apparent intact-linker control was a
different short-fragment artifact: both mates reached adapter at base 79, the
insert reconstructed to 79 nt, and it contained exact reverse-complement Split
TSO plus Illumina Read-2 adapter. These observations support loss of the
BC1-side Round-1 structure in the dominant examples, not a missing barcode
reference.

This experiment attributes effects to decoder behavior versus input-read
composition; a linker-associated rescue supports positional displacement but
does not by itself distinguish molecular damage, PCR artifacts, or sequencing
indels. The Step-1a 58-nt and {gate_sentence} R2 gates were evaluated
separately; the paired-read follow-up above evaluates R1 overlap and TSO/adapter
read-through independently.

Detailed aggregate tables and run manifests are stored only under
[`output/pilot_4_sublib_audit/barcode_crossover/`](../output/pilot_4_sublib_audit/barcode_crossover/).
Complete representative sequences, reconstructed inserts, and BLAST-ready
FASTA are under
[`output/pilot_4_sublib_audit/bc1_examples/`](../output/pilot_4_sublib_audit/bc1_examples/).
The documentation asset directory contains only the three report-facing plots.
Independent reconciliation status: **{status}**.
{f' {replay_warnings} native library/arm comparisons differed from their full-run summaries by more than 3 percentage points and remain explicitly flagged.' if replay_warnings else ' All native sampled rates were within 3 percentage points of their full-run summaries.'}

![Decoder crossover](assets/pilot_4_sublib_audit/plots/barcode_crossover_decoders.png)

![BC1 reference outcomes](assets/pilot_4_sublib_audit/plots/barcode_crossover_bc1_causes.png)

![Linker-anchored BC1 rescue](assets/pilot_4_sublib_audit/plots/barcode_crossover_linker_rescue.png)"""


def make_plots(
    report_dir: Path,
    metrics: pd.DataFrame,
    thresholds: pd.DataFrame,
    downsampling: pd.DataFrame,
) -> None:
    mpl_cache = Path(
        os.environ.setdefault("MPLCONFIGDIR", "/tmp/csm_pilot_screen_audit_mplcache")
    )
    mpl_cache.mkdir(parents=True, exist_ok=True)
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plot_dir = report_dir / "plots"
    plot_dir.mkdir(parents=True, exist_ok=True)
    libs = metrics[metrics["sublibrary"] != "Combined"]
    x = np.arange(len(libs))
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.bar(x - 0.22, libs["loaded_cells"], width=0.22, label="Loaded")
    ax.bar(x, libs["gex_good_cells"], width=0.22, label="GEX-good")
    ax.bar(x + 0.22, libs["gex_grna_good_cells_t5"], width=0.22, label="GEX-gRNA-good (T=5)")
    ax.set_xticks(x, libs["sublibrary"])
    ax.set_ylabel("Cells")
    ax.set_title("Pilot cell recovery")
    ax.legend()
    fig.tight_layout()
    fig.savefig(plot_dir / "cell_recovery.png", dpi=180)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(8, 5))
    for library, subset in thresholds[thresholds["sublibrary"] != "Combined"].groupby(
        "sublibrary"
    ):
        ax.plot(
            subset["threshold"],
            subset["gex_grna_good_cells"],
            marker="o",
            label=library,
        )
    ax.set_xlabel("Pair-level UMI threshold")
    ax.set_ylabel("GEX-gRNA-good cells")
    ax.set_xticks(sorted(thresholds["threshold"].unique()))
    ax.set_title("Exact dual-guide threshold sensitivity")
    ax.legend()
    fig.tight_layout()
    fig.savefig(plot_dir / "threshold_sensitivity.png", dpi=180)
    plt.close(fig)

    if not downsampling.empty:
        fig, axes = plt.subplots(1, 3, figsize=(16, 4.5))
        for library, subset in downsampling[downsampling["arm"] == "GEX"].groupby(
            "sublibrary"
        ):
            axes[0].plot(
                100 * subset["fraction"],
                subset["median_umi_t5_good"],
                marker="o",
                label=library,
            )
        grna_curves = downsampling[downsampling["arm"] == "gRNA"]
        for library, subset in grna_curves.groupby("sublibrary"):
            subset = subset.sort_values("fraction")
            axes[1].plot(
                100 * subset["fraction"],
                100 * subset["t5_cell_retention"],
                marker="o",
                label=library,
            )
            full_support = float(
                subset.loc[
                    subset["fraction"] == 1, "median_assignment_support_umi"
                ].iloc[0]
            )
            axes[2].plot(
                100 * subset["fraction"],
                100 * subset["median_assignment_support_umi"] / full_support,
                marker="o",
                label=library,
            )
        axes[0].set(xlabel="Read-pair depth (%)", ylabel="Median GEX UMIs", title="GEX rarefaction")
        axes[1].set(
            xlabel="Read-pair depth (%)",
            ylabel="Threshold-5 cell retention (%)",
            title="gRNA call retention",
        )
        axes[2].set(
            xlabel="Read-pair depth (%)",
            ylabel="Median support-UMI retention (%)",
            title="gRNA assignment-support recovery",
        )
        for axis in axes[1:]:
            axis.axhline(90, color="black", linestyle="--", linewidth=1)
        axes[0].legend()
        if not grna_curves.empty:
            axes[1].legend()
        fig.tight_layout()
        fig.savefig(plot_dir / "downsampling_curves.png", dpi=180)
        plt.close(fig)


def write_report(
    report_path: Path,
    metrics: pd.DataFrame,
    thresholds: pd.DataFrame,
    capacity: pd.DataFrame,
    scenarios: pd.DataFrame,
    depth_recommendations: pd.DataFrame,
    target_grid: pd.DataFrame,
    target_summary: pd.DataFrame,
    sequencing_depth: pd.DataFrame,
    four_library_ci: pd.DataFrame,
    input_projection: pd.DataFrame,
    final_projection: pd.DataFrame,
    validations: dict,
    fastq_counts: pd.DataFrame,
    typical_flow: pd.DataFrame,
    diagnostic_products: Mapping[str, pd.DataFrame],
    raw_diagnostic: pd.DataFrame,
    qc_evidence: pd.DataFrame,
    cause_matrix: pd.DataFrame,
    example_loaded_cells: int,
    example_gex_read_pairs: int,
    example_grna_read_pairs: int,
    barcode_diagnostic: pd.DataFrame,
    barcode_rejection_products: Mapping[str, pd.DataFrame],
    barcode_crossover_products: Mapping[str, pd.DataFrame],
) -> None:
    primary_threshold = thresholds[thresholds["threshold"] == PRIMARY_THRESHOLD]
    metric_display = metrics[
        [
            "sublibrary",
            "loaded_cells",
            "gex_good_cells",
            "gex_grna_good_cells_t5",
            "gex_recovery_from_loaded",
            "final_recovery_from_loaded",
            "gex_raw_read_pairs",
            "grna_raw_read_pairs",
            "gex_individual_reads",
            "grna_individual_reads",
        ]
    ].copy()
    metric_display.columns = [
        "Library",
        "Loaded",
        "GEX-good",
        "GEX-gRNA-good T=5",
        "GEX/load",
        "Final/load",
        "Raw GEX pairs",
        "Raw gRNA pairs",
        "GEX R1+R2 reads",
        "gRNA R1+R2 reads",
    ]
    metric_formats = {
        "Loaded": fmt_int,
        "GEX-good": fmt_int,
        "GEX-gRNA-good T=5": fmt_int,
        "GEX/load": lambda value: f"{100 * value:.1f}%",
        "Final/load": lambda value: f"{100 * value:.1f}%",
        "Raw GEX pairs": fmt_int,
        "Raw gRNA pairs": fmt_int,
        "GEX R1+R2 reads": fmt_int,
        "gRNA R1+R2 reads": fmt_int,
    }

    umi_display = metrics[
        [
            "sublibrary",
            "gex_umi_gex_good_total",
            "gex_umi_gex_good_mean",
            "gex_umi_gex_good_median",
            "gex_umi_final_good_total",
            "gex_umi_final_good_mean",
            "gex_umi_final_good_median",
            "grna_umi_gex_good_total",
            "grna_umi_gex_good_mean",
            "grna_umi_gex_good_median",
            "grna_umi_final_good_total",
            "grna_umi_final_good_mean",
            "grna_umi_final_good_median",
            "grna_assignment_support_umi_final_good_total",
            "grna_assignment_support_umi_final_good_median",
        ]
    ].copy()
    umi_display.columns = [
        "Library",
        "GEX UMI total: GEX-good",
        "GEX mean",
        "GEX median",
        "GEX UMI total: final-good",
        "Final GEX mean",
        "Final GEX median",
        "gRNA UMI total: GEX-good",
        "GEX-good gRNA mean",
        "GEX-good gRNA median",
        "gRNA UMI total: final-good",
        "gRNA mean",
        "gRNA median",
        "Assignment-support UMI total",
        "Assignment-support median",
    ]

    grna_collapse_display = metrics[
        [
            "sublibrary",
            "grna_pre_collapse_umi_gex_good_total",
            "grna_umi_gex_good_total",
            "grna_pre_collapse_umi_final_good_total",
            "grna_umi_final_good_total",
            "grna_assignment_support_umi_final_good_total",
        ]
    ].copy()
    grna_collapse_display.columns = [
        "Library",
        "Pre-collapse UMIs: GEX-good",
        "Collapsed UMIs: GEX-good",
        "Pre-collapse UMIs: final-good",
        "Collapsed UMIs: final-good",
        "Assignment-support UMIs",
    ]

    efficiency_display = metrics[
        [
            "sublibrary",
            "gex_raw_pairs_per_gex_good_cell",
            "gex_raw_pairs_per_gex_good_umi",
            "gex_valid_barcode_fraction",
            "gex_transcriptome_map_fraction",
            "gex_pipeline_saturation",
            "gex_good_umi_fraction_of_all_barcode_umis",
            "grna_raw_pairs_per_final_good_cell",
            "grna_raw_pairs_per_final_good_umi",
            "grna_valid_barcode_fraction",
            "grna_structure_fraction_of_raw",
            "grna_construct_match_fraction_of_raw",
            "grna_saturation_in_gex_cells",
            "guide_positive_fraction_of_gex",
        ]
    ].copy()
    efficiency_display.columns = [
        "Library",
        "GEX pairs/GEX-good cell",
        "GEX pairs/GEX-good UMI",
        "GEX barcode pass",
        "GEX transcriptome map",
        "GEX pipeline saturation",
        "GEX-good UMI retention",
        "gRNA pairs/final-good cell",
        "gRNA pairs/final-good UMI",
        "gRNA barcode pass",
        "gRNA structure extracted",
        "gRNA construct matched",
        "gRNA saturation in GEX cells",
        "T5 guide-called/GEX-good",
    ]

    threshold_display = primary_threshold[
        [
            "sublibrary",
            "gex_grna_good_cells",
            "singlet_cells",
            "multiplet_cells",
            "complete_only_cells",
            "inferred_only_cells",
            "mixed_status_cells",
        ]
    ].copy()
    threshold_display.columns = [
        "Library",
        "Good cells",
        "Singlet",
        "Multiplet",
        "Complete only",
        "Inferred only",
        "Mixed",
    ]

    capacity_display = capacity[
        [
            "sublibrary",
            "first_round_wells",
            "barcode_space",
            "operational_max_loaded_cells",
            "expected_final_good_at_operational_cap",
            "literal_yield_adjusted_max_loaded_cells",
            "collision_fraction_at_operational_cap",
        ]
    ].copy()
    capacity_display.columns = [
        "Library",
        "R1 wells",
        "Barcode space",
        "Operational max load",
        "Expected final-good at max",
        "Literal final-good-ratio max load",
        "Loaded-cell collision fraction",
    ]

    scenario_display = scenarios[
        (scenarios["first_round_wells"].isin([24, 96]))
        & (scenarios["target_final_good_cells"].isin(DEFAULT_CELL_TARGETS))
    ][
        [
            "sublibrary",
            "target_final_good_cells",
            "required_loaded_cells_point",
            "required_loaded_cells_with_reserve",
            "first_round_wells",
            "namespaces_point",
            "namespaces_with_reserve",
        ]
    ].copy()
    scenario_display.columns = [
        "Library",
        "Final-good target",
        "Load point",
        "Load +20%",
        "R1 wells",
        "Namespaces point",
        "Namespaces +20%",
    ]

    fastq_note = (
        "Independent FASTQ validation is complete; every R1/R2 pair had matching record counts."
        if not fastq_counts.empty and fastq_counts["pair_parity"].all()
        else "Independent FASTQ record validation is pending the UGER array; pipeline-streamed exact counts are used below."
    )
    matrix_validation = validations["matrix_validation"]
    matrix_note = (
        f"AnnData matrix total matched metadata exactly ({fmt_int(matrix_validation['matrix_total'])} UMIs)."
        if matrix_validation["status"] == "passed"
        else matrix_validation["reason"]
    )

    depth_section = ""
    if depth_recommendations.empty:
        depth_section = (
            "The exact UGER rarefaction array has not yet produced all eight per-library "
            "curve files. Full-depth empirical budgets are therefore reported in the CSV "
            "artifacts, but no reduced-depth recommendation is asserted."
        )
    else:
        display = depth_recommendations.copy()
        display.columns = [
            "Library",
            "GEX fraction",
            "gRNA fraction",
            "GEX target median UMI",
            "gRNA target support median",
            "GEX pairs/loaded cell",
            "gRNA pairs/loaded cell",
        ]
        depth_section = markdown_table(
            display,
            {
                "GEX fraction": lambda value: f"{100 * value:.0f}%",
                "gRNA fraction": lambda value: f"{100 * value:.0f}%",
                "GEX target median UMI": fmt_float,
                "gRNA target support median": fmt_float,
                "GEX pairs/loaded cell": fmt_int,
                "gRNA pairs/loaded cell": fmt_int,
            },
        )

    sequencing_detail_section = ""
    ci_section = ""
    planning_section = ""
    depth_interpretation = ""
    target_interpretation_section = ""
    if not sequencing_depth.empty:
        gex_depth_display = sequencing_depth[
            [
                "sublibrary",
                "gex_raw_read_pairs",
                "gex_individual_reads",
                "gex_raw_pairs_per_loaded_cell",
                "gex_raw_pairs_per_gex_good_cell",
                "gex_raw_pairs_per_final_good_cell",
                "gex_raw_pairs_per_final_good_umi",
                "gex_umi_final_good_total",
                "gex_umi_final_good_mean",
                "gex_umi_final_good_median",
            ]
        ].copy()
        gex_depth_display.columns = [
            "Library",
            "Raw read pairs",
            "R1+R2 reads",
            "Pairs/loaded",
            "Pairs/GEX-good",
            "Pairs/final-good",
            "Pairs/final GEX UMI",
            "Final-cohort GEX UMIs",
            "Mean UMIs/final-good",
            "Median UMIs/final-good",
        ]
        grna_depth_display = sequencing_depth[
            [
                "sublibrary",
                "grna_raw_read_pairs",
                "grna_individual_reads",
                "grna_raw_pairs_per_loaded_cell",
                "grna_raw_pairs_per_gex_good_cell",
                "grna_raw_pairs_per_final_good_cell",
                "grna_raw_pairs_per_final_good_umi",
                "grna_umi_final_good_total",
                "grna_umi_final_good_mean",
                "grna_umi_final_good_median",
                "grna_assignment_support_umi_final_good_median",
            ]
        ].copy()
        grna_depth_display.columns = [
            "Library",
            "Raw read pairs",
            "R1+R2 reads",
            "Pairs/loaded",
            "Pairs/GEX-good",
            "Pairs/final-good",
            "Pairs/final gRNA UMI",
            "Final-cohort collapsed UMIs",
            "Mean UMIs/final-good",
            "Median UMIs/final-good",
            "Median assignment support",
        ]
        gex_formats = {
            column: (
                (lambda value: f"{float(value):.2f}")
                if "Pairs/final GEX UMI" == column
                else (fmt_float if "UMIs/final-good" in column else fmt_int)
            )
            for column in gex_depth_display.columns
            if column != "Library"
        }
        grna_formats = {
            column: (
                (lambda value: f"{float(value):.2f}")
                if "Pairs/final gRNA UMI" == column
                else (
                    fmt_float
                    if "UMIs/final-good" in column
                    or column == "Median assignment support"
                    else fmt_int
                )
            )
            for column in grna_depth_display.columns
            if column != "Library"
        }
        sequencing_detail_section = f"""### Observed GEX depth

{markdown_table(gex_depth_display, gex_formats)}

### Observed gRNA depth

{markdown_table(grna_depth_display, grna_formats)}"""

    if not four_library_ci.empty:
        selected_metrics = [
            "GEX-good cells expected per 10k loaded",
            "GEX-gRNA-good cells expected per 10k loaded",
            "GEX raw read pairs per loaded cell",
            "gRNA raw read pairs per loaded cell",
            "GEX raw read pairs per GEX-good cell",
            "gRNA raw read pairs per GEX-good cell",
            "GEX raw read pairs per GEX-gRNA-good cell",
            "gRNA raw read pairs per GEX-gRNA-good cell",
            "GEX pipeline sequencing saturation",
            "gRNA saturation in GEX-good cells",
            "Mean GEX UMIs per GEX-gRNA-good cell",
            "Mean collapsed gRNA UMIs per GEX-gRNA-good cell",
            "Recommended GEX read pairs per loaded cell",
            "Recommended gRNA read pairs per loaded cell",
            "Recommended GEX read pairs per GEX-gRNA-good cell",
            "Recommended gRNA read pairs per GEX-gRNA-good cell",
        ]
        ci_display = (
            four_library_ci.set_index("metric").loc[selected_metrics].reset_index()
        )

        def ci_value_text(row) -> str:
            if row["unit"] == "fraction":
                return (
                    f"{100 * row['mean']:.1f}% "
                    f"({100 * row['ci95_lower']:.1f}–{100 * row['ci95_upper']:.1f}%)"
                )
            return (
                f"{fmt_int(row['mean'])} "
                f"({fmt_int(row['ci95_lower'])}–{fmt_int(row['ci95_upper'])})"
            )

        ci_display["Four-library mean (95% CI)"] = ci_display.apply(
            ci_value_text, axis=1
        )
        ci_display["Observed range"] = ci_display.apply(
            lambda row: (
                f"{100 * row['minimum']:.1f}–{100 * row['maximum']:.1f}%"
                if row["unit"] == "fraction"
                else f"{fmt_int(row['minimum'])}–{fmt_int(row['maximum'])}"
            ),
            axis=1,
        )
        ci_display = ci_display[
            ["metric", "Four-library mean (95% CI)", "Observed range"]
        ]
        ci_display.columns = [
            "Metric",
            "Four-library mean (95% CI)",
            "Observed range",
        ]
        ci_section = markdown_table(ci_display)
        ci_lookup = four_library_ci.set_index("metric")
        gex_budget = ci_lookup.loc["Recommended GEX read pairs per loaded cell"]
        grna_budget = ci_lookup.loc["Recommended gRNA read pairs per loaded cell"]
        gex_saturation = ci_lookup.loc["GEX pipeline sequencing saturation"]
        grna_saturation = ci_lookup.loc["gRNA saturation in GEX-good cells"]
        common_gex = float(
            sequencing_depth["recommended_gex_pairs_per_loaded_cell"].max()
        )
        common_grna = float(
            sequencing_depth["recommended_grna_pairs_per_loaded_cell"].max()
        )
        depth_interpretation = f"""Across the four sublibraries, the saturation-adjusted
point estimate is **{fmt_int(gex_budget['mean'])} GEX read pairs per loaded
cell** (95% CI {fmt_int(gex_budget['ci95_lower'])}–{fmt_int(gex_budget['ci95_upper'])})
and **{fmt_int(grna_budget['mean'])} gRNA read pairs per loaded cell** (bounded
95% CI {fmt_int(grna_budget['ci95_lower'])}–{fmt_int(grna_budget['ci95_upper'])}).
GEX saturation averaged {100 * gex_saturation['mean']:.1f}%, whereas guide
saturation averaged {100 * grna_saturation['mean']:.1f}%; the guide libraries
were therefore much more deeply sequenced relative to their recoverable
molecule complexity.

For one common depth specification that covers the most demanding observed
sublibrary, use approximately **{fmt_int(common_gex)} GEX** and
**{fmt_int(common_grna)} gRNA read pairs per physically loaded cell**. A
separate 20% operational reserve raises these to approximately
**{fmt_int(math.ceil(1.2 * common_gex))} GEX** and
**{fmt_int(math.ceil(1.2 * common_grna))} gRNA read pairs per loaded cell**.
The corresponding R1+R2 individual-read counts are twice these values."""

    if not input_projection.empty and not final_projection.empty:
        def estimate_interval(frame: pd.DataFrame, prefix: str) -> pd.Series:
            return frame.apply(
                lambda row: (
                    f"{fmt_int(row[prefix])} "
                    f"({fmt_int(row[f'{prefix}_ci95_lower'])}–"
                    f"{fmt_int(row[f'{prefix}_ci95_upper'])})"
                ),
                axis=1,
            )

        input_display = input_projection[
            input_projection["loaded_cells"].isin([10_000, 22_118, 88_473])
        ][["loaded_cells"]].copy()
        input_subset = input_projection.loc[input_display.index]
        input_display["Expected GEX-good (95% CI)"] = estimate_interval(
            input_subset, "expected_gex_good_cells"
        )
        input_display["Expected final-good (95% CI)"] = estimate_interval(
            input_subset, "expected_gex_grna_good_cells"
        )
        input_display["Recommended GEX pairs (95% CI)"] = estimate_interval(
            input_subset, "recommended_gex_read_pairs"
        )
        input_display["Recommended gRNA pairs (95% CI)"] = estimate_interval(
            input_subset, "recommended_grna_read_pairs"
        )
        input_display.columns = [
            "Loaded cells",
            "Expected GEX-good (95% CI)",
            "Expected final-good (95% CI)",
            "Recommended GEX pairs (95% CI)",
            "Recommended gRNA pairs (95% CI)",
        ]
        input_display["Loaded cells"] = input_display["Loaded cells"].map(fmt_int)

        final_display = final_projection[
            [
                "target_gex_grna_good_cells",
            ]
        ].copy()
        final_display["Expected loaded cells (95% CI)"] = estimate_interval(
            final_projection, "expected_loaded_cells"
        )
        final_display["Recommended GEX pairs (95% CI)"] = estimate_interval(
            final_projection, "recommended_gex_read_pairs"
        )
        final_display["Recommended gRNA pairs (95% CI)"] = estimate_interval(
            final_projection, "recommended_grna_read_pairs"
        )
        final_display.columns = [
            "Target final-good",
            "Expected loaded cells (95% CI)",
            "Recommended GEX pairs (95% CI)",
            "Recommended gRNA pairs (95% CI)",
        ]
        final_display["Target final-good"] = final_display["Target final-good"].map(
            fmt_int
        )
        planning_section = f"""### Projection from a known input-cell load

{markdown_table(input_display)}

### Projection from a desired final-good-cell target

{markdown_table(final_display)}"""

    if not target_summary.empty:
        target_display = target_summary.copy()
        target_display["Support"] = target_display.apply(
            lambda row: (
                f"{int(row['supported_libraries'])}/{int(row['total_libraries'])}"
            ),
            axis=1,
        )
        target_display["Mean pairs/loaded (95% CI)"] = target_display.apply(
            lambda row: (
                "NA"
                if pd.isna(row["mean_read_pairs_per_loaded_cell"])
                else (
                    f"{fmt_int(row['mean_read_pairs_per_loaded_cell'])} "
                    f"({fmt_int(row['mean_ci95_lower'])}–"
                    f"{fmt_int(row['mean_ci95_upper'])})"
                )
            ),
            axis=1,
        )
        target_display["Unsupported"] = target_display[
            "unsupported_sublibraries"
        ].replace("", "none")
        target_display = target_display[
            [
                "arm",
                "target_median_umi",
                "Support",
                "Mean pairs/loaded (95% CI)",
                "maximum_observed_read_pairs_per_loaded_cell",
                "Unsupported",
            ]
        ]
        target_display.columns = [
            "Arm",
            "Median UMI target",
            "Libraries supported",
            "Mean pairs/loaded (95% CI)",
            "Maximum observed pairs/loaded",
            "Unsupported libraries",
        ]
        target_interpretation_section = markdown_table(
            target_display,
            {
                "Median UMI target": fmt_int,
                "Maximum observed pairs/loaded": fmt_int,
            },
        )

    threshold_markdown = markdown_table(
        threshold_display,
        {
            column: fmt_int
            for column in threshold_display.columns
            if column != "Library"
        },
    )
    umi_markdown = markdown_table(
        umi_display,
        {
            column: (fmt_int if "total" in column.lower() else fmt_float)
            for column in umi_display.columns
            if column != "Library"
        },
    )
    grna_collapse_markdown = markdown_table(
        grna_collapse_display,
        {
            column: fmt_int
            for column in grna_collapse_display.columns
            if column != "Library"
        },
    )
    efficiency_markdown = markdown_table(
        efficiency_display,
        {
            "GEX pairs/GEX-good cell": fmt_int,
            "GEX pairs/GEX-good UMI": lambda value: f"{value:.2f}",
            "GEX barcode pass": lambda value: f"{100 * value:.1f}%",
            "GEX transcriptome map": lambda value: f"{100 * value:.1f}%",
            "GEX pipeline saturation": lambda value: f"{100 * value:.1f}%",
            "GEX-good UMI retention": lambda value: f"{100 * value:.1f}%",
            "gRNA pairs/final-good cell": fmt_int,
            "gRNA pairs/final-good UMI": lambda value: f"{value:.2f}",
            "gRNA barcode pass": lambda value: f"{100 * value:.1f}%",
            "gRNA structure extracted": lambda value: f"{100 * value:.1f}%",
            "gRNA construct matched": lambda value: f"{100 * value:.1f}%",
            "gRNA saturation in GEX cells": lambda value: f"{100 * value:.1f}%",
            "T5 guide-called/GEX-good": lambda value: f"{100 * value:.1f}%",
        },
    )
    capacity_markdown = markdown_table(
        capacity_display,
        {
            "Barcode space": fmt_int,
            "Operational max load": fmt_int,
            "Expected final-good at max": fmt_int,
            "Literal final-good-ratio max load": fmt_int,
            "Loaded-cell collision fraction": lambda value: f"{100 * value:.1f}%",
        },
    )
    scenario_markdown = markdown_table(
        scenario_display,
        {
            "Final-good target": fmt_int,
            "Load point": fmt_int,
            "Load +20%": fmt_int,
            "Namespaces point": fmt_int,
            "Namespaces +20%": fmt_int,
        },
    )

    typical_flow_section = (
        "The extended rarefaction products are not available."
        if typical_flow.empty
        else ""
    )
    c1_cap_note = ""
    if not typical_flow.empty:
        flow_summary = typical_flow.drop_duplicates(["arm", "stage"]).copy()
        flow_summary["Estimate, mean (95% CI)"] = flow_summary.apply(
            lambda row: (
                f"{fmt_int(row['four_library_mean'])} "
                f"({fmt_int(row['four_library_ci95_lower'])}–"
                f"{fmt_int(row['four_library_ci95_upper'])})"
            ),
            axis=1,
        )
        status_by_stage = (
            typical_flow.groupby(["arm", "stage"])["interpolation_status"]
            .apply(lambda values: ", ".join(sorted(set(values))))
            .rename("Status")
            .reset_index()
        )
        flow_summary = flow_summary.merge(status_by_stage, on=["arm", "stage"])
        flow_summary = flow_summary[
            ["arm", "stage", "unit", "Estimate, mean (95% CI)", "Status"]
        ]
        flow_summary.columns = [
            "Arm",
            "Stage",
            "Unit",
            "Four-library estimate, mean (95% CI)",
            "Interpolation status",
        ]
        flow_summary["Stage"] = flow_summary["Stage"].str.replace("_", " ")
        typical_flow_section = markdown_table(flow_summary)
        c1_effective = typical_flow[
            (typical_flow["arm"] == "gRNA")
            & (typical_flow["stage"] == "pilot_supported_raw_read_pairs_used")
            & (typical_flow["sublibrary"] == "C1")
        ]
        if not c1_effective.empty:
            c1_cap_note = (
                f"For C1, {fmt_int(example_grna_read_pairs)} requested gRNA pairs "
                f"for {fmt_int(example_loaded_cells)} loaded cells exceeds the "
                f"scaled pilot depth. Its downstream estimate is capped at "
                f"{fmt_int(c1_effective.iloc[0]['library_estimate'])} pairs and "
                "marked `capped_at_full_depth`; this conservative value is "
                "right-censored, not extrapolated."
            )

    evidence = diagnostic_products["cell_guide_evidence_summary.csv"]
    evidence_display = evidence[evidence["sublibrary"] == "Combined"][
        [
            "category",
            "cells",
            "fraction_of_gex_good",
            "gex_mapped_reads_q1",
            "gex_mapped_reads_median",
            "gex_mapped_reads_q3",
            "gex_umis_q1",
            "gex_umis_median",
            "gex_umis_q3",
        ]
    ].copy()
    evidence_display["Mapped GEX reads, median (IQR)"] = evidence_display.apply(
        lambda row: (
            f"{fmt_int(row['gex_mapped_reads_median'])} "
            f"({fmt_int(row['gex_mapped_reads_q1'])}–"
            f"{fmt_int(row['gex_mapped_reads_q3'])})"
        ),
        axis=1,
    )
    evidence_display["GEX UMIs, median (IQR)"] = evidence_display.apply(
        lambda row: (
            f"{fmt_int(row['gex_umis_median'])} "
            f"({fmt_int(row['gex_umis_q1'])}–{fmt_int(row['gex_umis_q3'])})"
        ),
        axis=1,
    )
    evidence_display = evidence_display[
        [
            "category",
            "cells",
            "fraction_of_gex_good",
            "Mapped GEX reads, median (IQR)",
            "GEX UMIs, median (IQR)",
        ]
    ]
    evidence_display.columns = [
        "Guide evidence",
        "Cells",
        "Fraction",
        "Mapped GEX reads, median (IQR)",
        "GEX UMIs, median (IQR)",
    ]
    evidence_markdown = markdown_table(
        evidence_display,
        {
            "Cells": fmt_int,
            "Fraction": lambda value: f"{100 * value:.2f}%",
        },
    )

    production = diagnostic_products["cell_guide_t5_summary.csv"]
    production_display = production[production["sublibrary"] == "Combined"][
        ["category", "cells", "fraction_of_gex_good", "gex_mapped_reads_median"]
    ].copy()
    production_display.columns = [
        "Production category",
        "Cells",
        "Fraction",
        "Median mapped GEX reads",
    ]
    production_markdown = markdown_table(
        production_display,
        {
            "Cells": fmt_int,
            "Fraction": lambda value: f"{100 * value:.2f}%",
            "Median mapped GEX reads": fmt_int,
        },
    )

    effects = diagnostic_products["cell_guide_gex_effects.csv"]
    effect_display = effects[effects["measure"] == "GEX mapped reads"][
        [
            "sublibrary",
            "missing_category",
            "n_missing",
            "within_library_median_ratio",
            "rank_biserial_effect",
            "p_value_bh",
        ]
    ].copy()
    effect_display.columns = [
        "Library",
        "Missing evidence",
        "N",
        "Median ratio vs both",
        "Rank-biserial effect",
        "BH-adjusted P",
    ]
    effect_markdown = markdown_table(
        effect_display,
        {
            "N": fmt_int,
            "Median ratio vs both": lambda value: f"{value:.3f}",
            "Rank-biserial effect": lambda value: f"{value:.3f}",
            "BH-adjusted P": lambda value: f"{value:.3g}",
        },
    )

    raw_diagnostic_markdown = "Raw-read diagnostic products are pending."
    if not raw_diagnostic.empty:
        raw_pass = (
            raw_diagnostic.assign(
                pass_reads=np.where(
                    raw_diagnostic["failure_class"] == "extraction_pass",
                    raw_diagnostic["read_count"],
                    0,
                )
            )
            .groupby(["sublibrary", "cell_category"], as_index=False)
            .agg(
                selected_cells=("selected_cells", "max"),
                diagnostic_reads=("read_count", "sum"),
                extraction_pass_reads=("pass_reads", "sum"),
            )
        )
        raw_pass["extraction_pass_rate"] = (
            raw_pass["extraction_pass_reads"] / raw_pass["diagnostic_reads"]
        )
        raw_pass.columns = [
            "Library",
            "Cell category",
            "Selected cells",
            "Diagnostic reads",
            "Extraction-pass reads",
            "Extraction-pass rate",
        ]
        raw_diagnostic_markdown = markdown_table(
            raw_pass,
            {
                "Selected cells": fmt_int,
                "Diagnostic reads": fmt_int,
                "Extraction-pass reads": fmt_int,
                "Extraction-pass rate": lambda value: f"{100 * value:.1f}%",
            },
        )

    qc_markdown = (
        "Existing Q1/Q2 aggregate products were unavailable."
        if qc_evidence.empty
        else markdown_table(
            qc_evidence.assign(
                value=qc_evidence.apply(
                    lambda row: (
                        f"{100 * row['value']:.2f}%"
                        if row["unit"] == "fraction"
                        else fmt_float(row["value"])
                    ),
                    axis=1,
                )
            )[["evidence", "value"]].rename(
                columns={"evidence": "Existing QC evidence", "value": "Estimate"}
            )
        )
    )
    cause_markdown = markdown_table(
        cause_matrix.rename(
            columns={
                "candidate_cause": "Candidate cause",
                "assessment": "Assessment",
                "evidence": "Evidence",
            }
        )
    )

    def percent_or_na(value) -> str:
        return "NA" if pd.isna(value) else f"{100 * float(value):.1f}%"

    barcode_display = barcode_diagnostic[
        [
            "sublibrary",
            "arm",
            "valid_barcode_fraction",
            "barcode_edit_dist_0_fraction",
            "barcode_edit_dist_1_fraction",
            "barcode_edit_dist_2_fraction",
            "barcode_edit_dist_na_fraction",
            "ambiguous_barcode_fraction",
            "too_short_fraction",
            "barcode_q30_mean",
            "bc1_perfect_fraction",
            "bc2_perfect_fraction",
            "bc3_perfect_fraction",
        ]
    ].copy()
    barcode_display.columns = [
        "Library",
        "Arm",
        "Valid",
        "Distance 0",
        "Distance 1",
        "Distance 2",
        "No correction",
        "Ambiguous",
        "Too short",
        "Mean barcode Q30",
        "BC1 perfect",
        "BC2 perfect",
        "BC3 perfect",
    ]
    barcode_markdown = markdown_table(
        barcode_display,
        {
            column: percent_or_na
            for column in barcode_display.columns
            if column not in {"Library", "Arm"}
        },
    )
    gex_barcode = barcode_diagnostic[barcode_diagnostic["arm"] == "GEX"]
    grna_barcode = barcode_diagnostic[barcode_diagnostic["arm"] == "gRNA"]
    barcode_design = pd.DataFrame(
        [
            (
                "Generic sequencing/base-call quality",
                "Per-cycle R2 Q30, N fraction, and mean quality in UMI/BC3/BC2/BC1 segments.",
                "Supported if GEX-only quality loss co-localizes with the failing barcode segment.",
            ),
            (
                "Strict correction policy",
                "Apply one harmonized exact/distance-1/distance-2 whitelist and identical combination-support rule to both arms.",
                "Supported if the GEX–gRNA valid-rate gap largely closes under the same rule.",
            ),
            (
                "High-quality off-whitelist molecules",
                "Among invalid reads, separate N/low-quality, no whitelist neighbor through distance 2, ambiguous neighbor, and unsupported corrected combination.",
                "Supported if GEX failures remain high quality but have no unique whitelist-compatible barcode.",
            ),
            (
                "Round-specific chemistry/capture",
                "Compare exact/perfect and correction-failure rates independently for BC1, BC2, and BC3.",
                "Supported if loss is concentrated in one round, especially BC1, rather than distributed by cycle quality.",
            ),
            (
                "Wrong first-round namespace",
                "Repeat calls with the intended 24-well BC1 namespace and the full 48-well kit namespace.",
                "Supported if full-kit acceptance materially inflates gRNA validity; current guide-UMI groups outside wells 1–24 are <0.1%.",
            ),
        ],
        columns=["Hypothesis", "Diagnostic", "Decision rule"],
    )
    barcode_design_markdown = markdown_table(barcode_design)
    barcode_conclusion = f"""Across the four libraries, mean valid-barcode
retention was **{100 * gex_barcode['valid_barcode_fraction'].mean():.1f}% for
GEX** versus **{100 * grna_barcode['valid_barcode_fraction'].mean():.1f}% for
gRNA**. This is unlikely to be explained by generally poor GEX base calls:
the three GEX barcode segments averaged
**{100 * gex_barcode['barcode_q30_mean'].mean():.1f}% Q30**, ambiguous calls
were below 0.01%, and no reads were reported too short. It is also not simply
that gRNA uses a looser correction threshold: the dedicated gRNA Step-2
configuration allows distance 1, while the split-pipe-equivalent GEX decoder
evaluates distance 2 with empirical combination support.

The stronger clue is barcode identity. GEX placed
**{100 * gex_barcode['barcode_edit_dist_na_fraction'].mean():.1f}%** of reads
in the no-correction bin and
**{100 * gex_barcode['barcode_edit_dist_2_fraction'].mean():.1f}%** in the
distance-2 bin. Its pipeline-reported perfect fraction was lowest for BC1
({100 * gex_barcode['bc1_perfect_fraction'].mean():.1f}%) compared with BC2
({100 * gex_barcode['bc2_perfect_fraction'].mean():.1f}%) and BC3
({100 * gex_barcode['bc3_perfect_fraction'].mean():.1f}%). The leading
hypothesis is therefore round-1 barcode/library-structure or molecule-
composition loss, not global read quality. High Q scores do not by themselves
prove whitelist identity, so
{"the completed harmonized raw-R2 replay below provides the decisive test."
 if barcode_rejection_products else
 "a harmonized raw-R2 replay is still required for a definitive attribution."}"""

    barcode_replay_section = (
        "The bounded raw-R2 replay has not yet been run."
    )
    if barcode_rejection_products:
        parity = barcode_rejection_products["barcode_contract_parity.csv"]
        parity_columns = [
            "sequence_set_match",
            "sequence_mapping_match",
            "kit_match",
            "chemistry_match",
            "amplicon_coordinate_match",
        ]
        parity_ok = bool(parity[parity_columns].all(axis=None))
        subset_ok = bool(
            parity[
                [
                    "canonical_subset_match",
                    "kit_match",
                    "chemistry_match",
                    "amplicon_coordinate_match",
                ]
            ].all(axis=None)
        )
        parity_display = parity[
            [
                "sublibrary",
                "contract_stage",
                "bc_round",
                "canonical_sequences",
                "runtime_sequences",
                "runtime_only_sequences",
                *parity_columns,
                "canonical_subset_match",
                "allowed_bc1_winds",
            ]
        ].copy()
        parity_display.columns = [
            "Library",
            "Runtime stage",
            "Round",
            "Step-1a sequences",
            "Step-2 sequences",
            "Step-2-only sequences",
            "Sequence sets",
            "Mappings",
            "Kit",
            "Chemistry",
            "Coordinates",
            "Canonical subset",
            "Allowed BC1 winds",
        ]
        for column in (
            "Sequence sets",
            "Mappings",
            "Kit",
            "Chemistry",
            "Coordinates",
            "Canonical subset",
        ):
            parity_display[column] = parity_display[column].map(
                lambda value: "pass" if bool(value) else "FAIL"
            )

        rejection = barcode_rejection_products["barcode_rejection_summary.csv"]
        rejection_combined = (
            rejection.groupby(["arm", "category"], as_index=False)["read_count"].sum()
        )
        rejection_combined["fraction"] = rejection_combined["read_count"] / (
            rejection_combined.groupby("arm")["read_count"].transform("sum")
        )
        rejection_display = rejection_combined[
            ["arm", "category", "read_count", "fraction"]
        ].copy()
        rejection_display.columns = ["Arm", "Native outcome", "Reads", "Fraction"]

        quality = barcode_rejection_products["barcode_quality_by_status.csv"].copy()
        quality["status"] = np.where(
            quality["category"] == "valid_native", "valid", "rejected"
        )
        quality_weighted = (
            quality.assign(
                q30_count=quality["q30_fraction"] * quality["bases"],
                quality_total=quality["mean_phred"] * quality["bases"],
            )
            .groupby(["arm", "segment", "status"], as_index=False)
            .agg(
                bases=("bases", "sum"),
                q30_count=("q30_count", "sum"),
                quality_total=("quality_total", "sum"),
            )
        )
        quality_weighted["q30_fraction"] = (
            quality_weighted["q30_count"] / quality_weighted["bases"]
        )
        arm_quality = (
            quality.assign(q30_count=quality["q30_fraction"] * quality["bases"])
            .groupby("arm", as_index=False)
            .agg(bases=("bases", "sum"), q30_count=("q30_count", "sum"))
        )
        arm_quality["q30_fraction"] = (
            arm_quality["q30_count"] / arm_quality["bases"]
        )
        category_quality = (
            quality.assign(q30_count=quality["q30_fraction"] * quality["bases"])
            .groupby(["arm", "category"], as_index=False)
            .agg(bases=("bases", "sum"), q30_count=("q30_count", "sum"))
        )
        category_quality["q30_fraction"] = (
            category_quality["q30_count"] / category_quality["bases"]
        )
        quality_pivot = quality_weighted.pivot(
            index=["arm", "segment"], columns="status", values="q30_fraction"
        ).reset_index()
        quality_pivot["Rejected minus valid Q30"] = (
            quality_pivot["rejected"] - quality_pivot["valid"]
        )
        quality_pivot.columns.name = None
        quality_pivot = quality_pivot.rename(
            columns={
                "arm": "Arm",
                "segment": "Segment",
                "valid": "Valid-read Q30",
                "rejected": "Rejected-read Q30",
            }
        )

        policy = barcode_rejection_products["barcode_policy_grid.csv"]

        def policy_rate(
            input_arm,
            whitelist_source,
            calibration_arm,
            maximum,
            namespace=True,
        ):
            subset = policy[
                (policy["input_arm"] == input_arm)
                & (policy["whitelist_source"] == whitelist_source)
                & (policy["calibration_arm"] == calibration_arm)
                & (policy["maximum_edit_distance"] == maximum)
                & (policy["namespace_enforced"].astype(str).str.lower() == str(namespace).lower())
            ]
            return subset["accepted_reads"].sum() / subset["sampled_reads"].sum()

        counterfactuals = [
            (
                "Native arm-specific",
                "Step1a", "GEX", 2,
                "Step2_runtime", "gRNA", 1,
            ),
            (
                "Step-1a whitelist, GEX calibration, distance 2",
                "Step1a", "GEX", 2,
                "Step1a", "GEX", 2,
            ),
            (
                "Step-1a whitelist, gRNA calibration, distance 1",
                "Step1a", "gRNA", 1,
                "Step1a", "gRNA", 1,
            ),
            (
                "Step-1a whitelist, exact only",
                "Step1a", "GEX", 0,
                "Step1a", "GEX", 0,
            ),
        ]
        counter_rows = []
        for (
            label,
            gex_whitelist,
            gex_cal,
            gex_max,
            grna_whitelist,
            grna_cal,
            grna_max,
        ) in counterfactuals:
            gex_rate = policy_rate(
                "GEX", gex_whitelist, gex_cal, gex_max
            )
            grna_rate = policy_rate(
                "gRNA", grna_whitelist, grna_cal, grna_max
            )
            gap = grna_rate - gex_rate
            counter_rows.append(
                {
                    "Policy": label,
                    "GEX accepted": gex_rate,
                    "gRNA accepted": grna_rate,
                    "gRNA minus GEX": gap,
                }
            )
        counter_display = pd.DataFrame(counter_rows)
        native_gap = float(counter_display.iloc[0]["gRNA minus GEX"])
        counter_display["Gap change vs native (pp)"] = (
            counter_display["gRNA minus GEX"] - native_gap
        )

        well = barcode_rejection_products["barcode_well_balance.csv"]
        in_namespace = (
            well["in_allowed_namespace"].astype(str).str.lower() == "true"
        )
        outside = int(
            well.loc[~in_namespace, "read_count"].sum()
        )
        well_total = int(well["read_count"].sum())
        outside_fraction = outside / well_total if well_total else 0.0
        warning_values = (
            rejection["replay_warning_over_3pp"].astype(str).str.lower() == "true"
        )
        replay_warnings = int(
            rejection.assign(_warning=warning_values)
            .groupby(["sublibrary", "arm", "window"])["_warning"]
            .max()
            .sum()
        )
        gex_rejections = rejection_combined[
            (rejection_combined["arm"] == "GEX")
            & (rejection_combined["category"] != "valid_native")
        ].sort_values("fraction", ascending=False)
        leading_rejection = (
            str(gex_rejections.iloc[0]["category"]) if len(gex_rejections) else "none"
        )
        harmonized_gap = float(
            counter_display.loc[
                counter_display["Policy"]
                == "Step-1a whitelist, GEX calibration, distance 2",
                "gRNA minus GEX",
            ].iloc[0]
        )
        quality_delta = float(
            quality_pivot.loc[
                quality_pivot["Arm"] == "GEX", "Rejected minus valid Q30"
            ].mean()
        )
        overall_gex_q30 = float(
            arm_quality.loc[
                arm_quality["arm"] == "GEX", "q30_fraction"
            ].iloc[0]
        )
        overall_grna_q30 = float(
            arm_quality.loc[
                arm_quality["arm"] == "gRNA", "q30_fraction"
            ].iloc[0]
        )
        gex_no_neighbor_q30 = float(
            category_quality.loc[
                (category_quality["arm"] == "GEX")
                & (
                    category_quality["category"]
                    == "no_whitelist_neighbor_d2"
                ),
                "q30_fraction",
            ].iloc[0]
        )
        failures = barcode_rejection_products["barcode_failure_by_round.csv"]
        gex_no_neighbor = failures[
            (failures["arm"] == "GEX")
            & (failures["category"] == "no_whitelist_neighbor_d2")
        ]
        gex_no_neighbor_round1 = float(
            gex_no_neighbor.loc[
                gex_no_neighbor["failed_round"] == 1, "read_count"
            ].sum()
            / gex_no_neighbor["read_count"].sum()
        )
        native_grna_step1a_rate = policy_rate(
            "gRNA", "Step1a", "gRNA", 1
        )
        native_grna_runtime_rate = policy_rate(
            "gRNA", "Step2_runtime", "gRNA", 1
        )
        whitelist_effect = native_grna_step1a_rate - native_grna_runtime_rate
        native_gex_before_namespace = policy_rate(
            "GEX", "Step1a", "GEX", 2, namespace=False
        )
        native_grna_before_namespace = policy_rate(
            "gRNA", "Step2_runtime", "gRNA", 1, namespace=False
        )
        namespace_effect = max(
            native_gex_before_namespace
            - policy_rate("GEX", "Step1a", "GEX", 2),
            native_grna_before_namespace
            - native_grna_runtime_rate,
        )
        minimum_harmonized_gap = float(
            counter_display.loc[
                counter_display["Policy"] != "Native arm-specific",
                "gRNA minus GEX",
            ].min()
        )
        configured_extras = int(
            parity.loc[
                parity["bc_round"] == 1, "runtime_only_sequences"
            ].max()
        )
        if configured_extras > 0:
            extras_paragraph = f"""The configured Step-2 collection contains **{configured_extras} additional
round-1 sequences per library**. They are auxiliary primer barcodes absent from
the persisted normal-use-case Step-1a contract. These products predate the
native (v3) pipeline: Step 2 now decodes with the barcode layout of the config,
which is checked for exact parity with the Step-1a contract before any FASTQ
is read, so no superset of Round-1 barcodes is decoded."""
        else:
            extras_paragraph = """The Step-2 whitelist is the barcode layout of the config, and it equals the
Step-1a whitelist: no Round-1 sequence is decoded by Step 2 that the Step-1a
contract lacks."""
        reconciliation = validations.get(
            "barcode_rejection_diagnostic", {}
        ).get("independent_reconciliation", {})
        reconciliation_status = reconciliation.get("status", "missing")
        barcode_replay_section = f"""### Observed bounded raw-R2 replay

The configured Step-1a/Step-2 exact contract check
**{'passed' if parity_ok else 'FAILED'}**, while the canonical Step-1a mappings
are **{'a valid subset' if subset_ok else 'not a valid subset'}** of the
configured runtime:

{markdown_table(parity_display)}

{extras_paragraph}

Native rejection outcomes across the two deterministic windows are:

{markdown_table(rejection_display, {'Reads': fmt_int, 'Fraction': lambda value: f'{100 * value:.2f}%'})}

Barcode-segment quality was:

{markdown_table(quality_pivot, {'Valid-read Q30': percent_or_na, 'Rejected-read Q30': percent_or_na, 'Rejected minus valid Q30': lambda value: f'{100 * value:+.1f} pp'})}

The harmonized correction-policy comparison is:

{markdown_table(counter_display, {
    **{
        column: percent_or_na
        for column in counter_display.columns
        if column not in ('Policy', 'Gap change vs native (pp)')
    },
    'Gap change vs native (pp)': lambda value: f'{100 * value:+.1f} pp',
})}

The dominant GEX rejection category was `{leading_rejection}`. Rejected GEX
barcode segments differed from valid reads by an average of
**{100 * quality_delta:+.1f} Q30 percentage points**. Under the same GEX
calibration and distance-2 rule, the remaining gRNA-minus-GEX acceptance gap
was **{100 * harmonized_gap:.1f} percentage points**. Only
**{100 * outside_fraction:.3f}%** of native accepted reads used a BC1 wind
outside the Step-1a 24-well namespace. These counterfactual changes are
non-additive because edit distance, empirical support, and raw-arm composition
interact.

The native validity gap was **{100 * native_gap:.1f} percentage points**.
No harmonized policy reduced it: the smallest harmonized gap was
**{100 * minimum_harmonized_gap:.1f} points**. Switching gRNA from the
configured Step-2 superset to the Step-1a whitelist changed acceptance by only
**{100 * whitelist_effect:+.3f} points**, and namespace enforcement changed
either arm by at most **{100 * namespace_effect:.3f} points**. Thus the
observed gap attributable to stricter GEX edit-distance, calibration,
whitelist, or namespace policy is effectively zero in this replay.

Read quality is contributory but insufficient as a full explanation. Overall
barcode/UMI-segment Q30 was **{100 * overall_gex_q30:.1f}% in GEX** and
**{100 * overall_grna_q30:.1f}% in gRNA**. Yet the GEX reads with no whitelist
neighbor through distance 2 still averaged **{100 * gex_no_neighbor_q30:.1f}%
Q30**, and **{100 * gex_no_neighbor_round1:.1f}%** of those failures first
occurred at BC1. The evidence therefore points most strongly to an arm-specific
BC1 identity/library-structure or molecule-composition problem, with lower
base quality increasing rejection at the margin.

**Interpretation:** exact configured whitelist parity is
**{'supported' if parity_ok else 'unsupported'}**, while canonical mapping
compatibility is **{'supported' if subset_ok else 'unsupported'}**; namespace inflation is
**{'unsupported' if outside_fraction < 0.01 else 'suggestive'}**; generic
base-quality loss is **contributory but not primary**; strict correction and
calibration policy is **unsupported** as the cause of the arm gap;
and an arm-specific barcode/molecule-composition effect is
**{'supported' if harmonized_gap > 0.10 else 'suggestive'}**.
{f'{replay_warnings} library/arm/window comparisons differed from the full-run native rate by more than 3 percentage points and are flagged in the CSV.' if replay_warnings else 'All sampled native rates were within 3 percentage points of their full-run summaries.'}

Detailed aggregate tables are stored under
[`output/pilot_4_sublib_audit/barcode_rejection/`](../output/pilot_4_sublib_audit/barcode_rejection/);
the documentation asset directory contains only the two report-facing plots
below. Independent product reconciliation status: **{reconciliation_status}**.

![Native barcode outcomes](assets/pilot_4_sublib_audit/plots/barcode_rejection_causes.png)

![Barcode policy sensitivity](assets/pilot_4_sublib_audit/plots/barcode_policy_sensitivity.png)"""

    barcode_crossover_section = build_barcode_crossover_report(
        barcode_crossover_products,
        validations.get("barcode_crossover_diagnostic", {}).get(
            "independent_reconciliation", {}
        ),
    )

    report = f"""# Pilot Four-Sublibrary Technical Audit

> **Operating instructions:** This report describes the inputs and methods
> recorded below. Use the [v2.0 quick start](QUICKSTART.md) and
> [UGER resource guide](UGER_RESOURCES.md) for current setup/submission.
> Dataset-specific raw-read metrics and STAR/BAM evidence do not establish
> equivalence to the kallisto expression backend.

## Executive summary

The finalized pilot contains **37,086 GEX-good human cells** and **31,246
GEX-gRNA-good cells** at the production pair-level threshold of 5 deduplicated
gRNA UMIs. The latter is the intersection with GEX calls; the guide-only product
contains 38,325 threshold-positive barcodes and must not be used as the final
screen-cell denominator.

The current 24-well barcode namespace contains 221,184 combinations. Requiring
at least 10 barcodes per physically loaded cell limits one sublibrary to
**22,118 loaded cells**. A 96-well first round contains 884,736 combinations and
raises the corresponding limit to **88,473 loaded cells**. At either limit,
uniform occupancy still predicts about 9.5% of loaded cells in a barcode shared
with at least one other cell; “10 barcodes per cell” is a minimum, not a
zero-doublet regime.

## Definitions and provenance

- **GEX-good**: `hg38` cells in the finalized `DGE_filtered` cell metadata.
- **GEX-gRNA-good**: a GEX-good cell with at least one complete or inferred
  dual-guide pair passing the stated pair-level threshold.
- Complete pairs pass when `pos1_umi + pos2_umi >= threshold`; half-detected
  pairs pass when the observed arm alone meets the threshold.
- gRNA UMIs are directionally collapsed at Hamming distance 1 with
  `min_reads_per_umi=1`; pre-collapse counts are retained separately.
- Raw sequencing depth is reported as paired-end read pairs. Individual
  R1+R2 reads equal twice the pair count.

{fastq_note} {matrix_note}

## Cell recovery and raw sequencing

{markdown_table(metric_display, metric_formats)}

At threshold 5, call composition is:

{threshold_markdown}

The complete threshold table for 1, 3, 5, and 10 UMIs is in
`assets/pilot_4_sublib_audit/threshold_counts.csv`.

![Cell recovery](assets/pilot_4_sublib_audit/plots/cell_recovery.png)

## Stage efficiency and loss

{efficiency_markdown}

Barcode-pass, transcriptome-map, structure-extraction, and construct-match
percentages use raw read pairs as their denominator. GEX-good UMI retention is
the fraction of all pipeline UMIs assigned to the finalized human-cell cohort.
The last column quantifies loss at threshold-5 guide calling after GEX calling.

## Why is GEX valid-barcode retention lower than gRNA?

{barcode_markdown}

{barcode_conclusion}

The distance bins above are the native pipeline summaries, not interchangeable
counterfactual rescue counts. In particular, a distance-2 read can still fail
because its nearest barcode is ambiguous or its corrected three-round
combination lacks empirical support. `barcode_validity_diagnostic.csv` retains
the exact counts and denominators.

{barcode_replay_section}

{barcode_crossover_section}

### Diagnostic design and decision rules

The lightweight audit uses four bound UGER tasks, one per sublibrary, and
examines both arms within each task. It reuses the barcode decoder and
calibration logic in `qc_gex_grna_contamination.py` and evaluates:

{barcode_design_markdown}

Use deterministic read windows and publish only cycle/segment summaries,
failure counts, and correction-policy grids. Never publish read sequences or
identifiers. The primary comparison must apply the same whitelist, intended
first-round namespace, empirical-combination calibration, and maximum edit
distance to GEX and gRNA; otherwise “valid barcode” remains an arm-specific
pipeline statistic rather than a chemistry comparison.

## UMI recovery

{umi_markdown}

“gRNA UMI total” includes every construct-matched, collapsed guide UMI in the
cohort. “Assignment-support” sums the passing pair rows and can count evidence
more than once in multiplet cells; it is therefore a call-support metric rather
than a unique-molecule total.

Pre-collapse and directionally collapsed guide totals are:

{grna_collapse_markdown}

## Barcode capacity and cell-loading limits

{capacity_markdown}

The operational maximum uses barcode space divided by physically loaded cells
and is the collision-safe planning constraint. The larger “literal” maximum
instead divides barcode space by projected final-good cells and is shown only
to answer that alternative interpretation; cells lost during QC still occupied
barcodes and contributed collision risk.

Required loading and independent barcode namespaces:

{scenario_markdown}

## Sequencing-depth analysis for future screens

The sequencing unit used for planning is a paired-end read pair (one cluster
with one R1 and one R2 record). “R1+R2 reads” counts the two records
individually and is exactly twice the number of read pairs. UMIs are recovered
molecules, not sequencing reads; they cannot be known before sequencing, so
future orders should be specified from input-cell counts and the empirical
read-pair-per-loaded-cell rates below.

{sequencing_detail_section}

### Four-library means and uncertainty

{ci_section}

These are unweighted means across C1, C2, T1, and T2. Parentheses show a
two-sided 95% Student-t confidence interval for the mean with 3 degrees of
freedom; physically impossible negative lower limits are bounded at zero.
With only four sublibraries, these intervals describe uncertainty in the pilot
mean and are not prediction intervals guaranteeing the performance of a new
library.

### Saturation-calibrated recommendation

{depth_section}

![GEX and gRNA downsampling curves](assets/pilot_4_sublib_audit/plots/downsampling_curves.png)

{depth_interpretation}

### Expected cells and sequencing orders

{planning_section}

All projections scale the four-library mean rates. The 24- and 96-well rows
correspond to the collision-safe caps of 22,118 and 88,473 physically loaded
cells. Values in parentheses are 95% CIs for the mean rate; they do not include
the separate 20% operational reserve.

### Explicit median-UMI targets

{target_interpretation_section}

A confidence interval is reported only when all four libraries reached the
target within the measured rarefaction range. The conservative empirical
budget for an all-four-supported target is the maximum observed pairs per
loaded cell, not the upper confidence limit for the mean. In this pilot, a
3,000-median-GEX-UMI target and guide assignment-support targets through 20
median UMIs were supported in all four libraries. A 5,000-median-GEX-UMI target
was not reached by T2 even at full depth, so additional sequencing alone is not
pilot-supported as a universal solution.

Targets of 3k/5k/7.5k/10k median GEX UMIs and 5/10/20/40 median
assignment-supporting gRNA UMIs are evaluated in
`assets/pilot_4_sublib_audit/target_depth_grid.csv`. Targets above the observed
pilot curve are marked unsupported rather than extrapolated. Scenario-specific
read budgets are in `sequencing_scenarios.csv`; the CI source values and future
projections are in `four_library_ci_summary.csv`,
`future_input_cell_projection.csv`, and `future_final_cell_projection.csv`.

## From Raw Reads to Final Cells: Typical-Run Flow and Missing-Guide Diagnosis

### Worked example: {fmt_int(example_loaded_cells)} loaded cells

The example begins with **{fmt_int(example_gex_read_pairs)} GEX read pairs**
and **{fmt_int(example_grna_read_pairs)} gRNA read pairs** in one sublibrary.
Each stage is first estimated independently from C1, C2, T1, and T2 after
normalizing absolute measured depth by the number of physically loaded cells.
The table reports their unweighted mean and 95% Student-t CI. Cell calling is
fixed to the full-depth pilot cohort: these calculations do not claim that
split-pipe cell calling was rerun at the hypothetical depth.

{typical_flow_section}

{c1_cap_note}

![Typical-run two-arm flow](assets/pilot_4_sublib_audit/plots/typical_run_read_flow.png)

The detailed four-library values and interpolation status are in
`assets/pilot_4_sublib_audit/typical_run_read_flow.csv`. Read stages count
paired records until a stage explicitly says reads; UMI stages count recovered
molecules. Because library UMIs are unknown before sequencing, this flow should
be used in the forward direction: choose an input-cell count, order reads from
the empirical pairs-per-loaded-cell budget, and use the saturation/rarefaction
curves to estimate recoverable UMIs.

### Integrated missing-guide cell diagnostic

At the ≥1 collapsed-UMI evidence level, all 37,086 GEX-good cells partition as:

{evidence_markdown}

At the production threshold of 5 pair-supporting UMIs, the mutually exclusive
cell categories are:

{production_markdown}

“Position 1 only” means position 2 is missing, while “position 2 only” means
position 1 is missing. Missing-guide cells have less GEX material on average,
including within each sublibrary:

{effect_markdown}

The Mann–Whitney tests compare each missing-evidence category with cells where
both positions were detected. Negative rank-biserial effects mean lower values
in the missing category; P values are Benjamini–Hochberg corrected across the
reported within-library tests. This is evidence of correlation, not proof that
low starting material caused guide dropout. A low-material cell can reduce GEX
and guide capture together, but guide-specific expression, cassette integrity,
matching, and recombination can produce the same observed pattern.

![GEX depth by guide category](assets/pilot_4_sublib_audit/plots/gex_depth_by_guide_category.png)

Guide-level expected-position dropout, restricted to guides with at least 20
evaluable complete/inferred singlets and accompanied by Wilson intervals, is in
`guide_position_dropout.csv`.

![Guide-level position dropout](assets/pilot_4_sublib_audit/plots/guide_position_dropout.png)

### Targeted raw-read replay and existing QC

The raw diagnostic deterministically selected at most 500 GEX-good cells per
production category and sublibrary, streamed each Step-2 barcode TSV once, and
reused the production Step-3 extraction decision and failure classifier.
Published outputs contain only aggregate counts and rates—no barcode, read ID,
or sequence.

{raw_diagnostic_markdown}

Existing construct and assignment QC contributes the following independent
evidence:

{qc_markdown}

### Cause-evidence matrix

{cause_markdown}

Antibiotic survival does **not** prove that both guide cassettes remained
intact, expressed, captured, and matchable. The data support a low-cell-material
association and position/guide-specific effects, while direct separation of
silencing from capture failure or antibiotic escape requires an orthogonal
cassette-expression or construct-integrity assay.

## Technical limitations

- Barcode occupancy assumes uniform and independent use of all combinations;
  barcode imbalance raises collision risk.
- Loading recovery is based on one pilot realization per sublibrary. The 20%
  reserve is an operational margin, not a statistical confidence interval.
- GEX rarefaction fixes the full-depth GEX-good cohort and measures UMI
  coverage; it does not rerun split-pipe cell calling at each depth.
- Read-depth recommendations preserve pilot library quality and chemistry.
  Changes in viability, library complexity, guide design, or sequencing cycle
  configuration require a new pilot calibration.
"""
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text(report)


def summarize(args) -> None:
    config_path = Path(args.config).resolve()
    cfg = load_yaml(config_path)
    output_dir = resolve_output_dir(config_path, cfg, args.output_dir)
    report_dir = Path(args.report_dir).resolve()
    work_dir = Path(args.work_dir).resolve()
    report_dir.mkdir(parents=True, exist_ok=True)
    work_dir.mkdir(parents=True, exist_ok=True)
    layout = library_layout(cfg, config_path)
    names = [entry["sublibrary_name"] for entry in layout]
    loaded = parse_named_ints(args.loaded_cells)
    if set(loaded) != set(names):
        raise ValueError(f"Loaded-cell keys {sorted(loaded)} != libraries {sorted(names)}")
    thresholds = parse_ints(args.thresholds)
    if PRIMARY_THRESHOLD not in thresholds:
        raise ValueError(f"Threshold list must include {PRIMARY_THRESHOLD}")

    gex = load_gex_good_cells(output_dir, layout)
    guide_counts = load_guide_umi_counts(output_dir)
    assignments = pd.read_csv(
        output_dir / "grna_assignment" / "grna_cell_assignment.csv"
    )
    calls_by_threshold = {
        threshold: build_pair_calls(guide_counts, threshold) for threshold in thresholds
    }
    assignment_validation = validate_primary_calls(
        output_dir, calls_by_threshold[PRIMARY_THRESHOLD]
    )
    primary_cells = call_cell_summary(calls_by_threshold[PRIMARY_THRESHOLD])
    raw_stats = load_raw_and_stage_stats(output_dir, layout)
    barcode_diagnostic = barcode_validity_diagnostic(raw_stats)
    threshold_counts = threshold_table(gex, calls_by_threshold, layout)
    metrics, merged_cells = library_metrics(
        gex,
        guide_counts,
        calls_by_threshold[PRIMARY_THRESHOLD],
        raw_stats,
        layout,
        loaded,
    )
    diagnostic_cells = build_cell_diagnostic(gex, guide_counts, assignments)
    diagnostic_products = write_diagnostic_products(
        diagnostic_cells,
        assignments,
        work_dir,
        report_dir,
        maximum_raw_cells=args.raw_diagnostic_cells_per_category,
    )

    combined = metrics.set_index("sublibrary").loc["Combined"]
    if int(combined["gex_good_cells"]) != args.expected_gex_good:
        raise AssertionError(
            f"GEX-good anchor changed: {combined['gex_good_cells']} != {args.expected_gex_good}"
        )
    if int(combined["gex_grna_good_cells_t5"]) != args.expected_final_good:
        raise AssertionError(
            "Threshold-5 GEX/gRNA anchor changed: "
            f"{combined['gex_grna_good_cells_t5']} != {args.expected_final_good}"
        )
    if len(diagnostic_cells) != args.expected_gex_good:
        raise AssertionError("Diagnostic categories do not partition all GEX-good cells")
    if int(diagnostic_cells["is_t5_final_good"].sum()) != args.expected_final_good:
        raise AssertionError("Diagnostic T5 categories do not reproduce final-good cells")

    matrix_validation = validate_matrix_total(
        output_dir / "combined_adata.h5ad",
        int(gex["tscp_count"].sum()),
    )
    if args.require_matrix_validation and matrix_validation["status"] != "passed":
        raise RuntimeError(matrix_validation["reason"])

    capacity, scenarios = build_capacity_tables(
        metrics,
        parse_ints(args.cell_targets),
        parse_ints(args.first_round_wells),
        args.min_barcode_ratio,
        args.reserve_fraction,
    )
    write_cohort_manifest(work_dir / "cohort_manifest.json", gex, primary_cells, layout)

    downsampling = combine_optional_tables(report_dir, "downsampling")
    fastq_counts = combine_optional_tables(report_dir, "fastq_counts")
    raw_diagnostic = combine_optional_tables(report_dir, "raw_diagnostic")
    barcode_diagnostic_dir = Path(args.barcode_diagnostic_dir).resolve()
    barcode_rejection_products = load_barcode_rejection_products(
        barcode_diagnostic_dir
    )
    barcode_validation_path = barcode_diagnostic_dir / "validation.json"
    barcode_validation = (
        json.loads(barcode_validation_path.read_text())
        if barcode_validation_path.exists()
        else {}
    )
    barcode_crossover_dir = Path(args.barcode_crossover_dir).resolve()
    barcode_crossover_products = load_barcode_crossover_products(
        barcode_crossover_dir
    )
    barcode_crossover_validation_path = (
        barcode_crossover_dir / "validation.json"
    )
    barcode_crossover_validation = (
        json.loads(barcode_crossover_validation_path.read_text())
        if barcode_crossover_validation_path.exists()
        else {}
    )
    if args.require_downsampling:
        observed_curves = (
            set(zip(downsampling["sublibrary"], downsampling["arm"]))
            if not downsampling.empty
            else set()
        )
        expected_curves = {
            (library, arm) for library in names for arm in ("GEX", "gRNA")
        }
        if observed_curves != expected_curves:
            missing = sorted(expected_curves - observed_curves)
            extra = sorted(observed_curves - expected_curves)
            raise RuntimeError(
                f"Incomplete downsampling products; missing={missing}, extra={extra}"
            )
    if args.require_raw_diagnostic:
        observed_raw = (
            set(raw_diagnostic["sublibrary"]) if not raw_diagnostic.empty else set()
        )
        expected_raw = set(names)
        if observed_raw != expected_raw:
            raise RuntimeError(
                "Incomplete raw diagnostic products; "
                f"missing={sorted(expected_raw - observed_raw)}, "
                f"extra={sorted(observed_raw - expected_raw)}"
            )
    if args.require_barcode_diagnostic:
        required_barcode_products = {
            "barcode_contract_parity.csv",
            "barcode_rejection_summary.csv",
            "barcode_failure_by_round.csv",
            "barcode_quality_by_status.csv",
            "barcode_policy_grid.csv",
            "barcode_calibration_transfer.csv",
            "barcode_well_balance.csv",
            "barcode_error_spectrum.csv",
        }
        if set(barcode_rejection_products) != required_barcode_products:
            raise RuntimeError(
                "Incomplete barcode-rejection products; "
                f"missing={sorted(required_barcode_products - set(barcode_rejection_products))}"
            )
        observed_barcode_libraries = set(
            barcode_rejection_products["barcode_contract_parity.csv"][
                "sublibrary"
            ]
        )
        if observed_barcode_libraries != set(names):
            raise RuntimeError(
                "Barcode contract products do not cover all sublibraries"
            )
        if barcode_validation.get("status") != "passed":
            raise RuntimeError(
                "Independent barcode-rejection reconciliation is missing or failed"
            )
    if args.require_barcode_crossover:
        required_crossover_products = {
            "decoder_summary.csv",
            "decoder_round_summary.csv",
            "decoder_concordance.csv",
            "round_mapping_summary.csv",
            "failure_mask_summary.csv",
            "bc1_reference_summary.csv",
            "quality_by_round_outcome.csv",
            "linker_quality_by_status.csv",
            "cycle_quality.csv",
            "error_spectrum.csv",
            "linker_summary.csv",
            "linker_offset_summary.csv",
            "linker_rescue_summary.csv",
            "policy_grid.csv",
        }
        if set(barcode_crossover_products) != required_crossover_products:
            raise RuntimeError(
                "Incomplete barcode-crossover products; "
                f"missing={sorted(required_crossover_products - set(barcode_crossover_products))}"
            )
        observed_crossover_libraries = set(
            barcode_crossover_products["decoder_summary.csv"]["sublibrary"]
        )
        if observed_crossover_libraries != set(names):
            raise RuntimeError(
                "Barcode-crossover products do not cover all sublibraries"
            )
        if barcode_crossover_validation.get("status") != "passed":
            raise RuntimeError(
                "Independent barcode-crossover reconciliation is missing or failed"
            )
    if not fastq_counts.empty:
        observed = (
            fastq_counts.groupby(["sublibrary", "arm"])["paired_records"].sum().to_dict()
        )
        expected = {}
        for row in raw_stats.itertuples(index=False):
            expected[(row.sublibrary, "GEX")] = row.gex_raw_read_pairs
            expected[(row.sublibrary, "gRNA")] = row.grna_raw_read_pairs
        if observed != expected:
            raise AssertionError(f"Independent FASTQ counts {observed} != pipeline counts {expected}")

    depth_recommendations = choose_depth_recommendations(downsampling, metrics)
    target_grid = target_depth_grid(
        downsampling,
        metrics,
        parse_ints(args.gex_umi_targets),
        parse_ints(args.grna_umi_targets),
    )
    target_summary = (
        cross_library_target_summary(target_grid)
        if not target_grid.empty
        else pd.DataFrame()
    )
    empty = pd.DataFrame()
    sequencing_depth = empty
    four_library_ci = empty
    input_projection = empty
    final_projection = empty
    if len(depth_recommendations) == 4:
        (
            sequencing_depth,
            four_library_ci,
            input_projection,
            final_projection,
        ) = build_sequencing_depth_analysis(
            metrics,
            depth_recommendations,
            parse_ints(args.input_cell_scenarios),
            parse_ints(args.cell_targets),
        )
    typical_flow = pd.DataFrame()
    required_flow_columns = {
        "molecules_retained_all_barcodes",
        "molecules_retained_t5_good",
        "precollapse_umis_all_barcodes",
        "collapsed_umis_all_barcodes",
        "matched_reads_gex_good",
        "precollapse_umis_gex_good",
        "collapsed_umis_gex_good",
        "collapsed_umis_t5_full_cohort",
        "assignment_support_umis",
    }
    if not downsampling.empty and required_flow_columns.issubset(downsampling.columns):
        typical_flow = build_typical_run_flow(
            raw_stats,
            metrics,
            downsampling,
            diagnostic_cells,
            loaded,
            example_loaded_cells=args.example_loaded_cells,
            example_gex_read_pairs=args.example_gex_read_pairs,
            example_grna_read_pairs=args.example_grna_read_pairs,
        )
    elif args.require_downsampling:
        missing = sorted(required_flow_columns - set(downsampling.columns))
        raise RuntimeError(
            f"Downsampling products predate read-flow schema; missing columns={missing}"
        )
    qc_evidence, qc_paths = load_qc_evidence(output_dir)
    cause_matrix = cause_evidence_matrix(
        diagnostic_cells,
        diagnostic_products["cell_guide_gex_effects.csv"],
        diagnostic_products["guide_position_dropout.csv"],
        qc_evidence,
        raw_diagnostic,
    )
    sequencing_scenarios = scenarios.copy()
    if not depth_recommendations.empty:
        recommendation = depth_recommendations.set_index("sublibrary")
        sequencing_scenarios["recommended_gex_fraction"] = sequencing_scenarios[
            "sublibrary"
        ].map(recommendation["recommended_gex_fraction"])
        sequencing_scenarios["recommended_grna_fraction"] = sequencing_scenarios[
            "sublibrary"
        ].map(recommendation["recommended_grna_fraction"])
        sequencing_scenarios["recommended_gex_read_pairs_point"] = np.ceil(
            sequencing_scenarios["full_depth_gex_read_pairs_point"]
            * sequencing_scenarios["recommended_gex_fraction"]
        )
        sequencing_scenarios["recommended_grna_read_pairs_point"] = np.ceil(
            sequencing_scenarios["full_depth_grna_read_pairs_point"]
            * sequencing_scenarios["recommended_grna_fraction"]
        )

    artifacts = {
        "library_metrics.csv": metrics,
        "threshold_counts.csv": threshold_counts,
        "stage_efficiency.csv": raw_stats,
        "barcode_validity_diagnostic.csv": barcode_diagnostic,
        "barcode_capacity.csv": capacity,
        "cell_loading_scenarios.csv": scenarios,
        "sequencing_scenarios.csv": sequencing_scenarios,
        "target_depth_grid.csv": target_grid,
        "target_depth_cross_library.csv": target_summary,
        "depth_recommendations.csv": depth_recommendations,
        "sequencing_depth_by_library.csv": sequencing_depth,
        "four_library_ci_summary.csv": four_library_ci,
        "future_input_cell_projection.csv": input_projection,
        "future_final_cell_projection.csv": final_projection,
        "typical_run_read_flow.csv": typical_flow,
        "raw_failure_by_cell_category.csv": raw_diagnostic,
        "existing_qc_evidence.csv": qc_evidence,
        "missing_guide_cause_evidence.csv": cause_matrix,
    }
    for name, frame in artifacts.items():
        frame.to_csv(report_dir / name, index=False)

    validations = {
        "schema_version": 1,
        "config": file_identity(config_path, display_root=config_path.parent),
        "inputs": [
            file_identity(
                output_dir / "grna_assignment" / "grna_qc_stats.yaml",
                display_root=config_path.parent,
            ),
            file_identity(
                output_dir / "grna_assignment" / "grna_cell_assignment.csv",
                display_root=config_path.parent,
            ),
            file_identity(
                output_dir / "grna_assignment" / "grna_umi_counts.csv.gz",
                display_root=config_path.parent,
            ),
        ]
        + [
            file_identity(path, display_root=config_path.parent)
            for path in qc_paths
        ],
        "assignment_validation": assignment_validation,
        "matrix_validation": matrix_validation,
        "anchors": {
            "gex_good_cells": int(combined["gex_good_cells"]),
            "gex_grna_good_cells_t5": int(combined["gex_grna_good_cells_t5"]),
        },
        "fastq_validation_complete": not fastq_counts.empty,
        "diagnostic": {
            "gex_good_partition_cells": len(diagnostic_cells),
            "t5_final_good_cells": int(
                diagnostic_cells["is_t5_final_good"].sum()
            ),
            "raw_diagnostic_complete": set(raw_diagnostic.get("sublibrary", []))
            == set(names),
            "barcode_level_table": str(
                (work_dir / "cell_guide_diagnostic.csv.gz").relative_to(
                    config_path.parent
                )
            )
            if (work_dir / "cell_guide_diagnostic.csv.gz").is_relative_to(
                config_path.parent
            )
            else str(work_dir / "cell_guide_diagnostic.csv.gz"),
            "published_outputs_contain_identifiers": False,
        },
        "barcode_rejection_diagnostic": {
            "complete": bool(barcode_rejection_products),
            "products": sorted(barcode_rejection_products),
            "aggregate_directory": (
                str(barcode_diagnostic_dir.relative_to(config_path.parent))
                if barcode_diagnostic_dir.is_relative_to(config_path.parent)
                else str(barcode_diagnostic_dir)
            ),
            "independent_reconciliation": barcode_validation,
            "published_outputs_contain_identifiers_or_sequences": False,
        },
        "barcode_crossover_diagnostic": {
            "complete": bool(barcode_crossover_products),
            "products": sorted(barcode_crossover_products),
            "aggregate_directory": (
                str(barcode_crossover_dir.relative_to(config_path.parent))
                if barcode_crossover_dir.is_relative_to(config_path.parent)
                else str(barcode_crossover_dir)
            ),
            "independent_reconciliation": barcode_crossover_validation,
            "published_outputs_contain_identifiers_or_sequences": False,
            "evaluation_interval": [4_000_000, 6_000_000],
            "evaluation_reads_per_library_arm": 500_000,
        },
        "typical_run": {
            "loaded_cells": args.example_loaded_cells,
            "gex_read_pairs": args.example_gex_read_pairs,
            "grna_read_pairs": args.example_grna_read_pairs,
            "cell_calling": "fixed_full_depth_pilot_cohort",
        },
    }
    (report_dir / "audit_manifest.json").write_text(
        json.dumps(validations, indent=2, sort_keys=True) + "\n"
    )
    make_plots(report_dir, metrics, threshold_counts, downsampling)
    make_diagnostic_plots(
        report_dir,
        diagnostic_cells,
        diagnostic_products["guide_position_dropout.csv"],
        typical_flow,
    )
    write_report(
        Path(args.report_path).resolve(),
        metrics,
        threshold_counts,
        capacity,
        scenarios,
        depth_recommendations,
        target_grid,
        target_summary,
        sequencing_depth,
        four_library_ci,
        input_projection,
        final_projection,
        validations,
        fastq_counts,
        typical_flow,
        diagnostic_products,
        raw_diagnostic,
        qc_evidence,
        cause_matrix,
        args.example_loaded_cells,
        args.example_gex_read_pairs,
        args.example_grna_read_pairs,
        barcode_diagnostic,
        barcode_rejection_products,
        barcode_crossover_products,
    )
    rrna_aggregate_dir = Path(args.rrna_diagnostic_dir).resolve() / "aggregate"
    rrna_required = (
        "central_summary.csv",
        "four_library_ci.csv",
        "rrna_family_summary.csv",
        "junction_summary.csv",
        "depletion_scenarios.csv",
    )
    rrna_missing = [
        name for name in rrna_required if not (rrna_aggregate_dir / name).exists()
    ]
    if args.require_rrna_diagnostic and rrna_missing:
        raise FileNotFoundError(
            "Required full-raw rRNA diagnostic products are missing: "
            + ", ".join(rrna_missing)
        )
    if not rrna_missing:
        try:
            from scripts.rrna_barcode_diagnostic import (
                render_report_section,
                update_markdown_report,
            )
        except ImportError:
            from rrna_barcode_diagnostic import (
                render_report_section,
                update_markdown_report,
            )
        rrna_tables = {
            name: pd.read_csv(rrna_aggregate_dir / name)
            for name in rrna_required
        }
        rrna_section = render_report_section(
            rrna_tables["central_summary.csv"],
            rrna_tables["four_library_ci.csv"],
            rrna_tables["rrna_family_summary.csv"],
            rrna_tables["junction_summary.csv"],
            rrna_tables["depletion_scenarios.csv"],
        )
        update_markdown_report(
            Path(args.report_path).resolve(), rrna_section
        )
    print(f"Audit artifacts: {report_dir}")
    print(f"Audit report:    {Path(args.report_path).resolve()}")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command")

    summary = subparsers.add_parser("summarize", help="Build compact audit tables/report")
    summary.add_argument("--config", default="config.yaml")
    summary.add_argument("--output-dir", default=None)
    summary.add_argument(
        "--loaded-cells", default="C1=16250,C2=16250,T1=18750,T2=18750"
    )
    summary.add_argument("--thresholds", default="1,3,5,10")
    summary.add_argument("--cell-targets", default="10000,25000,50000,100000")
    summary.add_argument(
        "--input-cell-scenarios", default="10000,16250,18750,22118,88473"
    )
    summary.add_argument("--first-round-wells", default="24,96")
    summary.add_argument("--min-barcode-ratio", type=float, default=10.0)
    summary.add_argument("--reserve-fraction", type=float, default=0.20)
    summary.add_argument("--gex-umi-targets", default="3000,5000,7500,10000")
    summary.add_argument("--grna-umi-targets", default="5,10,20,40")
    summary.add_argument(
        "--report-dir", default="docs/assets/pilot_4_sublib_audit"
    )
    summary.add_argument("--work-dir", default="output/pilot_4_sublib_audit/work")
    summary.add_argument(
        "--barcode-diagnostic-dir",
        default="output/pilot_4_sublib_audit/barcode_rejection",
        help="Dedicated directory containing detailed barcode diagnostic tables",
    )
    summary.add_argument(
        "--barcode-crossover-dir",
        default="output/pilot_4_sublib_audit/barcode_crossover",
        help="Dedicated directory containing paired barcode-crossover tables",
    )
    summary.add_argument(
        "--rrna-diagnostic-dir",
        default="output/pilot_4_sublib_audit/rrna_barcode_diagnostic",
        help="Dedicated directory containing the full-raw GEX rRNA audit",
    )
    summary.add_argument("--report-path", default=f"docs/{REPORT_NAME}")
    summary.add_argument("--expected-gex-good", type=int, default=37086)
    summary.add_argument("--expected-final-good", type=int, default=31246)
    summary.add_argument("--require-matrix-validation", action="store_true")
    summary.add_argument("--require-downsampling", action="store_true")
    summary.add_argument("--require-raw-diagnostic", action="store_true")
    summary.add_argument("--require-barcode-diagnostic", action="store_true")
    summary.add_argument("--require-barcode-crossover", action="store_true")
    summary.add_argument("--require-rrna-diagnostic", action="store_true")
    summary.add_argument("--example-loaded-cells", type=int, default=1000)
    summary.add_argument("--example-gex-read-pairs", type=int, default=20000000)
    summary.add_argument("--example-grna-read-pairs", type=int, default=1000000)
    summary.add_argument(
        "--raw-diagnostic-cells-per-category", type=int, default=500
    )
    summary.set_defaults(func=summarize)

    prepare = subparsers.add_parser(
        "prepare-diagnostic",
        help="Write private cohort/selection manifests without publishing a report",
    )
    prepare.add_argument("--config", default="config.yaml")
    prepare.add_argument("--output-dir", default=None)
    prepare.add_argument("--work-dir", default="output/pilot_4_sublib_audit/work")
    prepare.add_argument(
        "--report-dir", default="docs/assets/pilot_4_sublib_audit"
    )
    prepare.add_argument(
        "--raw-diagnostic-cells-per-category", type=int, default=500
    )

    def run_prepare(args):
        config_path = Path(args.config).resolve()
        cfg = load_yaml(config_path)
        output_dir = resolve_output_dir(config_path, cfg, args.output_dir)
        layout = library_layout(cfg, config_path)
        gex = load_gex_good_cells(output_dir, layout)
        guide_counts = load_guide_umi_counts(output_dir)
        assignments = pd.read_csv(
            output_dir / "grna_assignment" / "grna_cell_assignment.csv"
        )
        calls = build_pair_calls(guide_counts, PRIMARY_THRESHOLD)
        primary_cells = call_cell_summary(calls)
        work_dir = Path(args.work_dir).resolve()
        report_dir = Path(args.report_dir).resolve()
        write_cohort_manifest(
            work_dir / "cohort_manifest.json", gex, primary_cells, layout
        )
        cells = build_cell_diagnostic(gex, guide_counts, assignments)
        write_diagnostic_products(
            cells,
            assignments,
            work_dir,
            report_dir,
            maximum_raw_cells=args.raw_diagnostic_cells_per_category,
        )
        if len(cells) != 37_086 or int(cells["is_t5_final_good"].sum()) != 31_246:
            raise AssertionError("Prepared diagnostic does not reproduce pilot anchors")
        print(work_dir / "raw_diagnostic_selection.json")

    prepare.set_defaults(func=run_prepare)

    downsample = subparsers.add_parser(
        "downsample", help="Run one heavy per-library rarefaction task"
    )
    downsample.add_argument("--config", default="config.yaml")
    downsample.add_argument("--output-dir", default=None)
    downsample.add_argument("--work-dir", default="output/pilot_4_sublib_audit/work")
    downsample.add_argument(
        "--report-dir", default="docs/assets/pilot_4_sublib_audit"
    )
    downsample.add_argument("--library", required=True)
    downsample.add_argument("--arm", choices=["GEX", "gRNA"], required=True)
    downsample.add_argument("--fractions", default="0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1.0")
    downsample.add_argument("--chunk-size", type=int, default=500_000)
    downsample.add_argument("--max-umi-edits", type=int, default=1)

    def run_downsample(args):
        config_path = Path(args.config).resolve()
        cfg = load_yaml(config_path)
        output_dir = resolve_output_dir(config_path, cfg, args.output_dir)
        fractions = parse_fractions(args.fractions)
        if args.arm == "GEX":
            result = downsample_gex(
                output_dir,
                Path(args.work_dir),
                Path(args.report_dir),
                args.library,
                fractions,
                args.chunk_size,
            )
        else:
            result = downsample_grna(
                output_dir,
                Path(args.work_dir),
                Path(args.report_dir),
                args.library,
                fractions,
                args.chunk_size,
                args.max_umi_edits,
            )
        print(result)

    downsample.set_defaults(func=run_downsample)

    count = subparsers.add_parser(
        "count-fastq", help="Independently count one library/arm FASTQ pair"
    )
    count.add_argument("--config", default="config.yaml")
    count.add_argument(
        "--report-dir", default="docs/assets/pilot_4_sublib_audit"
    )
    count.add_argument("--library", required=True)
    count.add_argument("--arm", choices=["GEX", "gRNA"], required=True)
    count.add_argument("--threads", type=int, default=1)

    def run_count(args):
        result = fastq_count_command(
            load_yaml(Path(args.config)),
            Path(args.report_dir),
            args.library,
            args.arm,
            args.threads,
            config_path=Path(args.config).resolve(),
        )
        print(result)

    count.set_defaults(func=run_count)
    return parser


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()
    if not args.command:
        args = parser.parse_args(["summarize", *sys.argv[1:]])
    args.func(args)


if __name__ == "__main__":
    main()
