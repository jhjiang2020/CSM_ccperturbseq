#!/usr/bin/env python3
"""Integrated cell-level and raw-read diagnostics for the pilot audit.

Barcode-level products are written only to the audit work directory.  Report
assets contain aggregate statistics and never contain cell barcodes, read
identifiers, or sequences.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import math
from collections import Counter, defaultdict
from pathlib import Path
from typing import Mapping, Sequence

import numpy as np
import pandas as pd
import yaml

try:
    from scripts.sc_step3_qc_failures import (
        classify_failed_read,
        replay_extraction_pass,
    )
except ImportError:  # Direct execution as ``python scripts/<name>.py``.
    from sc_step3_qc_failures import classify_failed_read, replay_extraction_pass


T_CRITICAL_95_DF3 = 3.182446305284263
EVIDENCE_ORDER = (
    "both_positions_detected",
    "position_1_only",
    "position_2_only",
    "neither_position",
)
CALL_ORDER = (
    "complete_singlet",
    "inferred_pos1_missing_singlet",
    "inferred_pos2_missing_singlet",
    "multiplet",
    "subthreshold_evidence",
    "no_guide_call",
)
PRIVATE_CELL_TABLE = "cell_guide_diagnostic.csv.gz"
SELECTION_MANIFEST = "raw_diagnostic_selection.json"


def _join_unique(values: pd.Series) -> str:
    result = sorted(
        {
            str(value)
            for value in values
            if pd.notna(value) and str(value) not in {"", "nan"}
        }
    )
    return ";".join(result)


def _position_summary(guide_counts: pd.DataFrame, position: int) -> pd.DataFrame:
    subset = guide_counts[
        pd.to_numeric(guide_counts["position"], errors="coerce") == position
    ].copy()
    if subset.empty:
        return pd.DataFrame(columns=["bc_wells", "sublibrary"])
    summary = subset.groupby(["bc_wells", "sublibrary"], as_index=False).agg(
        read_count=("read_count", "sum"),
        umi_pre_collapse=("umi_count_raw", "sum"),
        umi_collapsed=("umi_count", "sum"),
        guide_identities=("grna_name", _join_unique),
        ibar_identities=("ibar_seq_corrected", _join_unique),
        pair_identities=("pair_id", _join_unique),
    )
    return summary.rename(
        columns={
            column: f"pos{position}_{column}"
            for column in summary.columns
            if column not in {"bc_wells", "sublibrary"}
        }
    )


def _production_call_category(assignments: pd.DataFrame) -> pd.DataFrame:
    if assignments.empty:
        return pd.DataFrame(columns=["bc_wells", "production_call_category"])
    rows = []
    for barcode, group in assignments.groupby("bc_wells", sort=False):
        is_multiplet = (
            len(group) > 1
            or (group["combo_type"].astype(str) == "multiplet").any()
            or pd.to_numeric(group["n_combos"], errors="coerce").max() > 1
        )
        if is_multiplet:
            category = "multiplet"
        else:
            row = group.iloc[0]
            if str(row["detection_status"]) == "complete":
                category = "complete_singlet"
            elif float(row.get("pos1_umi", 0) or 0) == 0:
                category = "inferred_pos1_missing_singlet"
            elif float(row.get("pos2_umi", 0) or 0) == 0:
                category = "inferred_pos2_missing_singlet"
            else:
                category = "multiplet"
        rows.append(
            {
                "bc_wells": barcode,
                "production_call_category": category,
                "production_pair_rows": len(group),
                "assignment_support_umi": pd.to_numeric(
                    group["pair_umi_total"], errors="coerce"
                ).fillna(0).sum(),
                "assigned_pair_ids": _join_unique(group["pair_id"]),
                "expected_pos1_guides": _join_unique(
                    pd.concat(
                        [
                            group.get("pos1_grna", pd.Series(dtype=object)),
                            group.get("inferred_pos1_grna", pd.Series(dtype=object)),
                        ],
                        ignore_index=True,
                    )
                ),
                "expected_pos2_guides": _join_unique(
                    pd.concat(
                        [
                            group.get("pos2_grna", pd.Series(dtype=object)),
                            group.get("inferred_pos2_grna", pd.Series(dtype=object)),
                        ],
                        ignore_index=True,
                    )
                ),
            }
        )
    return pd.DataFrame(rows)


def build_cell_diagnostic(
    gex: pd.DataFrame,
    guide_counts: pd.DataFrame,
    assignments: pd.DataFrame,
) -> pd.DataFrame:
    """Join GEX material, position-specific guide evidence, and T5 calls."""
    required_gex = {
        "bc_wells",
        "base_barcode",
        "sublibrary",
        "mread_count",
        "tscp_count",
        "gene_count",
    }
    missing = sorted(required_gex - set(gex.columns))
    if missing:
        raise ValueError(f"GEX metadata is missing diagnostic columns: {missing}")

    columns = [
        "bc_wells",
        "base_barcode",
        "sublibrary",
        "mread_count",
        "tscp_count",
        "gene_count",
    ]
    result = gex[columns].copy()
    for position in (1, 2):
        result = result.merge(
            _position_summary(guide_counts, position),
            on=["bc_wells", "sublibrary"],
            how="left",
        )
    numeric = [
        f"pos{position}_{measure}"
        for position in (1, 2)
        for measure in ("read_count", "umi_pre_collapse", "umi_collapsed")
    ]
    result[numeric] = result[numeric].fillna(0)
    for column in (
        "pos1_guide_identities",
        "pos2_guide_identities",
        "pos1_ibar_identities",
        "pos2_ibar_identities",
        "pos1_pair_identities",
        "pos2_pair_identities",
    ):
        result[column] = result[column].fillna("")

    has_pos1 = result["pos1_umi_collapsed"] > 0
    has_pos2 = result["pos2_umi_collapsed"] > 0
    result["guide_evidence_category"] = np.select(
        [has_pos1 & has_pos2, has_pos1, has_pos2],
        [
            "both_positions_detected",
            "position_1_only",
            "position_2_only",
        ],
        default="neither_position",
    )
    result["any_position_missing"] = ~(has_pos1 & has_pos2)
    result["guide_read_count"] = (
        result["pos1_read_count"] + result["pos2_read_count"]
    )
    result["guide_umi_pre_collapse"] = (
        result["pos1_umi_pre_collapse"] + result["pos2_umi_pre_collapse"]
    )
    result["guide_umi_collapsed"] = (
        result["pos1_umi_collapsed"] + result["pos2_umi_collapsed"]
    )

    call_summary = _production_call_category(assignments)
    result = result.merge(call_summary, on="bc_wells", how="left")
    has_evidence = result["guide_umi_collapsed"] > 0
    result["production_call_category"] = result["production_call_category"].where(
        result["production_call_category"].notna(),
        np.where(has_evidence, "subthreshold_evidence", "no_guide_call"),
    )
    result["is_t5_final_good"] = result["production_pair_rows"].notna()
    result["production_pair_rows"] = result["production_pair_rows"].fillna(0).astype(int)
    result["assignment_support_umi"] = result["assignment_support_umi"].fillna(0)
    for column in (
        "assigned_pair_ids",
        "expected_pos1_guides",
        "expected_pos2_guides",
    ):
        result[column] = result[column].fillna("")

    if len(result) != len(gex) or result["bc_wells"].duplicated().any():
        raise AssertionError("Cell diagnostic does not form a one-row GEX-good partition")
    return result


def _quartiles(values: pd.Series) -> tuple[float, float, float]:
    numeric = pd.to_numeric(values, errors="coerce").dropna()
    if numeric.empty:
        return math.nan, math.nan, math.nan
    return (
        float(numeric.quantile(0.25)),
        float(numeric.median()),
        float(numeric.quantile(0.75)),
    )


def category_summary(cells: pd.DataFrame, category_column: str) -> pd.DataFrame:
    rows = []
    measures = {
        "gex_mapped_reads": "mread_count",
        "gex_umis": "tscp_count",
        "genes": "gene_count",
        "guide_reads": "guide_read_count",
        "guide_umis": "guide_umi_collapsed",
    }
    cohorts = [(str(library), group) for library, group in cells.groupby("sublibrary")]
    cohorts.append(("Combined", cells))
    for library, cohort in cohorts:
        for category, group in cohort.groupby(category_column, observed=True):
            row = {
                "sublibrary": library,
                "category": category,
                "cells": len(group),
                "fraction_of_gex_good": len(group) / len(cohort),
            }
            for label, column in measures.items():
                q1, median, q3 = _quartiles(group[column])
                row[f"{label}_q1"] = q1
                row[f"{label}_median"] = median
                row[f"{label}_q3"] = q3
            rows.append(row)
    return pd.DataFrame(rows)


def _bh_adjust(p_values: Sequence[float]) -> np.ndarray:
    values = np.asarray(p_values, dtype=float)
    adjusted = np.full(len(values), np.nan)
    finite = np.flatnonzero(np.isfinite(values))
    if not len(finite):
        return adjusted
    order = finite[np.argsort(values[finite])]
    ranked = values[order] * len(finite) / np.arange(1, len(finite) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    adjusted[order] = np.minimum(ranked, 1.0)
    return adjusted


def missing_guide_effects(cells: pd.DataFrame) -> pd.DataFrame:
    """Within-library nonparametric comparisons against both-position cells."""
    try:
        from scipy.stats import mannwhitneyu
    except ImportError:
        mannwhitneyu = None
    measures = {
        "GEX mapped reads": "mread_count",
        "GEX UMIs": "tscp_count",
        "genes": "gene_count",
        "guide reads": "guide_read_count",
        "guide UMIs": "guide_umi_collapsed",
    }
    comparisons = (
        "position_2_only",
        "position_1_only",
        "neither_position",
    )
    rows = []
    for library, lib_cells in cells.groupby("sublibrary"):
        reference = lib_cells[
            lib_cells["guide_evidence_category"] == "both_positions_detected"
        ]
        for category in comparisons:
            test = lib_cells[lib_cells["guide_evidence_category"] == category]
            for label, column in measures.items():
                x = pd.to_numeric(test[column], errors="coerce").dropna().to_numpy()
                y = pd.to_numeric(reference[column], errors="coerce").dropna().to_numpy()
                if len(x) and len(y) and mannwhitneyu is not None:
                    result = mannwhitneyu(x, y, alternative="two-sided")
                    u_stat = float(result.statistic)
                    p_value = float(result.pvalue)
                    effect = 2 * u_stat / (len(x) * len(y)) - 1
                else:
                    u_stat = p_value = effect = math.nan
                reference_median = float(np.median(y)) if len(y) else math.nan
                test_median = float(np.median(x)) if len(x) else math.nan
                rows.append(
                    {
                        "sublibrary": library,
                        "missing_category": category,
                        "measure": label,
                        "n_missing": len(x),
                        "n_both_detected": len(y),
                        "missing_median": test_median,
                        "both_detected_median": reference_median,
                        "within_library_median_ratio": (
                            test_median / reference_median
                            if reference_median
                            else math.nan
                        ),
                        "mann_whitney_u": u_stat,
                        "p_value": p_value,
                        "rank_biserial_effect": effect,
                    }
                )
    frame = pd.DataFrame(rows)
    frame["p_value_bh"] = _bh_adjust(frame["p_value"])
    return frame


def wilson_interval(successes: int, total: int, z: float = 1.959963984540054) -> tuple:
    if total <= 0:
        return math.nan, math.nan
    proportion = successes / total
    denominator = 1 + z * z / total
    center = (proportion + z * z / (2 * total)) / denominator
    half = (
        z
        * math.sqrt(
            proportion * (1 - proportion) / total + z * z / (4 * total * total)
        )
        / denominator
    )
    return max(0.0, center - half), min(1.0, center + half)


def guide_dropout_rates(
    cells: pd.DataFrame,
    assignments: pd.DataFrame,
    minimum_evaluable: int = 20,
) -> pd.DataFrame:
    singlets = assignments[
        (assignments["combo_type"].astype(str) == "singlet")
        & (pd.to_numeric(assignments["n_combos"], errors="coerce") == 1)
    ].copy()
    records = []
    for row in singlets.itertuples(index=False):
        for position in (1, 2):
            observed = getattr(row, f"pos{position}_grna")
            inferred = getattr(row, f"inferred_pos{position}_grna")
            guide = observed if pd.notna(observed) and str(observed) else inferred
            if pd.isna(guide) or not str(guide):
                continue
            records.append(
                {
                    "bc_wells": row.bc_wells,
                    "position": position,
                    "expected_guide": str(guide),
                }
            )
    expected = pd.DataFrame(records)
    if expected.empty:
        return pd.DataFrame()
    evidence = cells[
        ["bc_wells", "sublibrary", "pos1_umi_collapsed", "pos2_umi_collapsed"]
    ]
    expected = expected.merge(evidence, on="bc_wells", how="inner")
    expected["detected"] = np.where(
        expected["position"] == 1,
        expected["pos1_umi_collapsed"] > 0,
        expected["pos2_umi_collapsed"] > 0,
    )
    grouped = expected.groupby(
        ["sublibrary", "position", "expected_guide"], as_index=False
    ).agg(evaluable_cells=("bc_wells", "size"), dropout_cells=("detected", lambda x: int((~x).sum())))
    grouped = grouped[grouped["evaluable_cells"] >= minimum_evaluable].copy()
    grouped["dropout_rate"] = grouped["dropout_cells"] / grouped["evaluable_cells"]
    intervals = grouped.apply(
        lambda row: wilson_interval(
            int(row["dropout_cells"]), int(row["evaluable_cells"])
        ),
        axis=1,
    )
    grouped["wilson95_lower"] = [value[0] for value in intervals]
    grouped["wilson95_upper"] = [value[1] for value in intervals]
    return grouped.sort_values(
        ["position", "dropout_rate"], ascending=[True, False]
    ).reset_index(drop=True)


def select_raw_diagnostic_cells(
    cells: pd.DataFrame,
    maximum_per_category: int = 500,
) -> dict:
    payload = {"schema_version": 1, "maximum_per_category": maximum_per_category, "libraries": {}}
    for library, lib_cells in cells.groupby("sublibrary"):
        categories = {}
        for category, group in lib_cells.groupby("production_call_category"):
            ranked = group.assign(
                _stable_key=group["bc_wells"].map(
                    lambda value: hashlib.sha256(str(value).encode()).hexdigest()
                )
            ).sort_values("_stable_key")
            categories[str(category)] = sorted(
                ranked.head(maximum_per_category)["base_barcode"].astype(str).tolist()
            )
        payload["libraries"][str(library)] = categories
    return payload


def write_diagnostic_products(
    cells: pd.DataFrame,
    assignments: pd.DataFrame,
    work_dir: Path,
    report_dir: Path,
    maximum_raw_cells: int = 500,
) -> dict[str, pd.DataFrame]:
    work_dir.mkdir(parents=True, exist_ok=True)
    report_dir.mkdir(parents=True, exist_ok=True)
    cells.to_csv(work_dir / PRIVATE_CELL_TABLE, index=False)
    selection = select_raw_diagnostic_cells(cells, maximum_raw_cells)
    (work_dir / SELECTION_MANIFEST).write_text(
        json.dumps(selection, indent=2, sort_keys=True) + "\n"
    )
    products = {
        "cell_guide_evidence_summary.csv": category_summary(
            cells, "guide_evidence_category"
        ),
        "cell_guide_t5_summary.csv": category_summary(
            cells, "production_call_category"
        ),
        "cell_guide_gex_effects.csv": missing_guide_effects(cells),
        "guide_position_dropout.csv": guide_dropout_rates(cells, assignments),
    }
    for name, frame in products.items():
        frame.to_csv(report_dir / name, index=False)
    return products


def _mean_ci(values: Sequence[float]) -> dict:
    array = np.asarray(values, dtype=float)
    mean = float(array.mean())
    sd = float(array.std(ddof=1)) if len(array) > 1 else 0.0
    half = T_CRITICAL_95_DF3 * sd / math.sqrt(len(array)) if len(array) > 1 else 0.0
    return {
        "mean": mean,
        "sd": sd,
        "ci95_lower": max(0.0, mean - half),
        "ci95_upper": mean + half,
    }


def _interpolate_curve(
    curve: pd.DataFrame,
    value_column: str,
    full_read_pairs: float,
    pilot_loaded_cells: int,
    requested_pairs_per_loaded_cell: float,
) -> tuple[float, str, float]:
    requested = float(requested_pairs_per_loaded_cell)
    full_per_loaded = full_read_pairs / pilot_loaded_cells
    if requested > full_per_loaded:
        evaluated = full_per_loaded
        status = "capped_at_full_depth"
    else:
        evaluated = requested
        status = "interpolated_within_measured_depth"
    x = np.r_[0.0, curve["fraction"].to_numpy(dtype=float) * full_per_loaded]
    y = np.r_[0.0, curve[value_column].to_numpy(dtype=float) / pilot_loaded_cells]
    return float(np.interp(evaluated, x, y)), status, evaluated


def build_typical_run_flow(
    raw_stats: pd.DataFrame,
    metrics: pd.DataFrame,
    downsampling: pd.DataFrame,
    cells: pd.DataFrame,
    loaded: Mapping[str, int],
    example_loaded_cells: int = 1_000,
    example_gex_read_pairs: int = 20_000_000,
    example_grna_read_pairs: int = 1_000_000,
) -> pd.DataFrame:
    """Estimate a two-arm flow at fixed absolute budgets without extrapolation."""
    required = {
        ("GEX", "molecules_retained_all_barcodes"),
        ("GEX", "molecules_retained"),
        ("GEX", "molecules_retained_t5_good"),
        ("gRNA", "precollapse_umis_all_barcodes"),
        ("gRNA", "collapsed_umis_all_barcodes"),
        ("gRNA", "matched_reads_gex_good"),
        ("gRNA", "precollapse_umis_gex_good"),
        ("gRNA", "collapsed_umis_gex_good"),
        ("gRNA", "collapsed_umis_t5_full_cohort"),
        ("gRNA", "assignment_support_umis"),
        ("gRNA", "gex_grna_good_cells_t5"),
    }
    for arm, column in required:
        if column not in downsampling.loc[downsampling["arm"] == arm].columns:
            raise ValueError(f"Downsampling products lack required {arm} column {column}")

    raw_lookup = raw_stats.set_index("sublibrary")
    metric_lookup = metrics.set_index("sublibrary")
    rows = []

    def add(arm, stage, unit, library, estimate, status):
        rows.append(
            {
                "arm": arm,
                "stage": stage,
                "unit": unit,
                "sublibrary": library,
                "library_estimate": float(estimate),
                "interpolation_status": status,
            }
        )

    for library in loaded:
        load = int(loaded[library])
        raw = raw_lookup.loc[library]
        metric = metric_lookup.loc[library]
        lib_cells = cells[cells["sublibrary"] == library]

        for arm, requested_pairs in (
            ("GEX", example_gex_read_pairs),
            ("gRNA", example_grna_read_pairs),
        ):
            pilot_pairs = float(raw[f"{arm.lower()}_raw_read_pairs"])
            curve = downsampling[
                (downsampling["arm"] == arm)
                & (downsampling["sublibrary"] == library)
            ].sort_values("fraction")
            requested_per_loaded = requested_pairs / example_loaded_cells
            full_per_loaded = pilot_pairs / load
            evaluated_per_loaded = min(requested_per_loaded, full_per_loaded)
            status = (
                "capped_at_full_depth"
                if requested_per_loaded > full_per_loaded
                else "interpolated_within_measured_depth"
            )
            effective_pairs = evaluated_per_loaded * example_loaded_cells
            add(arm, "requested_raw_read_pairs", "read_pairs", library, requested_pairs, "requested_budget")
            add(
                arm,
                "pilot_supported_raw_read_pairs_used",
                "read_pairs",
                library,
                effective_pairs,
                status,
            )

            if arm == "GEX":
                valid = effective_pairs * float(raw["gex_valid_barcode_fraction"])
                usable = valid * float(raw["gex_transcriptome_map_fraction"])
                full_usable = (
                    pilot_pairs
                    * float(raw["gex_valid_barcode_fraction"])
                    * float(raw["gex_transcriptome_map_fraction"])
                )
                mapped_in_cells = (
                    float(lib_cells["mread_count"].sum())
                    / full_usable
                    * usable
                )
                add(arm, "valid_barcode_pairs", "read_pairs", library, valid, status)
                add(
                    arm,
                    "transcriptome_mapped_usable_pairs",
                    "read_pairs",
                    library,
                    usable,
                    status,
                )
                add(
                    arm,
                    "mapped_reads_in_gex_good_cells",
                    "read_pairs",
                    library,
                    mapped_in_cells,
                    status,
                )
                for stage, column in (
                    ("all_barcode_umis", "molecules_retained_all_barcodes"),
                    ("gex_good_umis", "molecules_retained"),
                    ("final_good_umis", "molecules_retained_t5_good"),
                ):
                    per_loaded, curve_status, _ = _interpolate_curve(
                        curve,
                        column,
                        pilot_pairs,
                        load,
                        requested_per_loaded,
                    )
                    add(
                        arm,
                        stage,
                        "umis",
                        library,
                        per_loaded * example_loaded_cells,
                        curve_status,
                    )
                add(
                    arm,
                    "expected_gex_good_cells_fixed_cohort",
                    "cells",
                    library,
                    float(metric["gex_recovery_from_loaded"]) * example_loaded_cells,
                    "full_depth_cell_yield_fixed",
                )
                add(
                    arm,
                    "expected_final_good_cells_fixed_cohort",
                    "cells",
                    library,
                    float(metric["final_recovery_from_loaded"]) * example_loaded_cells,
                    "full_depth_cell_yield_fixed",
                )
            else:
                add(
                    arm,
                    "valid_barcode_pairs",
                    "read_pairs",
                    library,
                    effective_pairs * float(raw["grna_valid_barcode_fraction"]),
                    status,
                )
                add(
                    arm,
                    "structurally_extracted_reads",
                    "reads",
                    library,
                    effective_pairs
                    * float(raw["grna_structure_extracted_reads"])
                    / pilot_pairs,
                    status,
                )
                add(
                    arm,
                    "construct_matched_reads",
                    "reads",
                    library,
                    effective_pairs
                    * (
                        float(raw["grna_exact_match_reads"])
                        + float(raw["grna_fuzzy_match_reads"])
                    )
                    / pilot_pairs,
                    status,
                )
                for stage, column, unit in (
                    ("matched_reads_in_gex_good_cells", "matched_reads_gex_good", "reads"),
                    ("precollapse_umis_all_barcodes", "precollapse_umis_all_barcodes", "umis"),
                    ("collapsed_umis_all_barcodes", "collapsed_umis_all_barcodes", "umis"),
                    ("precollapse_umis_gex_good", "precollapse_umis_gex_good", "umis"),
                    ("collapsed_umis_gex_good", "collapsed_umis_gex_good", "umis"),
                    ("final_good_umis", "collapsed_umis_t5_full_cohort", "umis"),
                    ("assignment_supporting_umis", "assignment_support_umis", "umis"),
                    ("expected_t5_guide_positive_cells", "gex_grna_good_cells_t5", "cells"),
                ):
                    per_loaded, curve_status, _ = _interpolate_curve(
                        curve,
                        column,
                        pilot_pairs,
                        load,
                        requested_per_loaded,
                    )
                    add(
                        arm,
                        stage,
                        unit,
                        library,
                        per_loaded * example_loaded_cells,
                        curve_status,
                    )

    frame = pd.DataFrame(rows)
    summary = (
        frame.groupby(["arm", "stage", "unit"], sort=False)["library_estimate"]
        .apply(lambda values: pd.Series(_mean_ci(values)))
        .unstack()
        .reset_index()
    )
    return frame.merge(summary, on=["arm", "stage", "unit"], how="left").rename(
        columns={
            "mean": "four_library_mean",
            "sd": "four_library_sd",
            "ci95_lower": "four_library_ci95_lower",
            "ci95_upper": "four_library_ci95_upper",
        }
    )


def load_qc_evidence(output_dir: Path) -> tuple[pd.DataFrame, list[Path]]:
    paths = [
        output_dir / "qc_analysis" / "q1_guideseq" / "q1_guideseq_summary.csv",
        output_dir / "qc_analysis" / "q2_decoupling_qc_summary.csv",
        output_dir / "qc_analysis" / "q2_recombination_params.csv",
    ]
    if not all(path.exists() for path in paths):
        return pd.DataFrame(), [path for path in paths if path.exists()]
    q1 = pd.read_csv(paths[0])
    q2 = pd.read_csv(paths[1])
    model = pd.read_csv(paths[2]).iloc[0]
    construct = q1[q1["source"].astype(str) == "construct"]
    q2_t5 = q2[q2["umi_threshold"] == 5].iloc[0]
    rows = [
        ("Q1 construct intact rate", float(construct["intact_rate"].mean()), "fraction"),
        ("Q1 position-1 deletion rate", float(construct["grna_del1"].mean()), "fraction"),
        ("Q1 position-2 deletion rate", float(construct["grna_del2"].mean()), "fraction"),
        ("Q2 threshold-5 iBAR-decoupled evidence", float(q2_t5["pct_decoupled"]) / 100, "fraction"),
        ("Q2 threshold-5 cells with decoupling evidence", float(q2_t5["cell_decoupling_rate"]), "fraction"),
        ("Q2 fitted dropout parameter d", float(model["d"]), "fraction"),
        ("Q2 fitted silencing parameter s", float(model["s"]), "fraction"),
        ("Q2 fitted recombination parameter r", float(model["r"]), "fraction"),
    ]
    return pd.DataFrame(rows, columns=["evidence", "value", "unit"]), paths


def cause_evidence_matrix(
    cells: pd.DataFrame,
    effects: pd.DataFrame,
    dropout: pd.DataFrame,
    qc_evidence: pd.DataFrame,
    raw_failures: pd.DataFrame,
) -> pd.DataFrame:
    evidence_rows = []
    mapped = effects[effects["measure"] == "GEX mapped reads"]
    low_material_supported = bool(
        len(mapped)
        and (mapped["p_value_bh"] < 0.05).all()
        and (mapped["rank_biserial_effect"] < 0).all()
    )
    pos_counts = cells["guide_evidence_category"].value_counts()
    pos1_missing = int(pos_counts.get("position_2_only", 0))
    pos2_missing = int(pos_counts.get("position_1_only", 0))
    q2_decoupled = (
        float(
            qc_evidence.loc[
                qc_evidence["evidence"] == "Q2 threshold-5 iBAR-decoupled evidence",
                "value",
            ].iloc[0]
        )
        if not qc_evidence.empty
        else math.nan
    )
    intact = (
        float(
            qc_evidence.loc[
                qc_evidence["evidence"] == "Q1 construct intact rate", "value"
            ].iloc[0]
        )
        if not qc_evidence.empty
        else math.nan
    )

    evidence_rows.extend(
        [
            (
                "Low cell material",
                "supported" if low_material_supported else "suggestive",
                "Missing-position cells have lower within-library GEX mapped-read distributions; this is an association, not a causal test.",
            ),
            (
                "Insufficient guide sequencing depth",
                "unsupported",
                "Pilot gRNA saturation and rarefaction retain most threshold-5 calls at substantially reduced depth; deeper reads cannot restore absent molecules.",
            ),
            (
                "Position-specific expression or capture",
                "supported" if pos1_missing > 2 * max(1, pos2_missing) else "suggestive",
                f"Position 1 was missing in {pos1_missing:,} evidence-level cells versus position 2 in {pos2_missing:,}.",
            ),
            (
                "Guide-specific performance",
                "supported" if len(dropout) and dropout["dropout_rate"].max() > 0.10 else "suggestive",
                "Expected-guide dropout rates vary across guide identities after requiring at least 20 evaluable singlets.",
            ),
            (
                "Extraction or construct matching failure",
                "suggestive" if len(raw_failures) else "not distinguishable",
                "Targeted raw-read replay compares structural pass/failure signatures by cell category; global Step-3 losses establish opportunity but not causality.",
            ),
            (
                "iBAR decoupling",
                "unsupported" if np.isfinite(q2_decoupled) and q2_decoupled < 0.02 else "suggestive",
                f"Q2 threshold-5 decoupled evidence was {100*q2_decoupled:.2f}%." if np.isfinite(q2_decoupled) else "Q2 evidence was unavailable.",
            ),
            (
                "Construct deletion or recombination",
                "supported" if np.isfinite(intact) and intact < 0.90 else "suggestive",
                f"Q1 construct-intact rate averaged {100*intact:.1f}%; Q1/Q2 also observed deletion/recombination signatures." if np.isfinite(intact) else "Construct QC evidence was unavailable.",
            ),
            (
                "Transcriptional silencing",
                "not distinguishable",
                "The pilot has no direct cassette-expression assay independent of capture and sequencing.",
            ),
            (
                "Antibiotic escape",
                "not distinguishable",
                "Selection survival was observed, but survival does not prove that both guide cassettes remained intact, expressed, captured, and matchable.",
            ),
            (
                "Barcode collision",
                "suggestive",
                "Barcode occupancy predicts a non-zero shared-barcode fraction, but this audit cannot link individual missing-guide cells to physical collisions.",
            ),
        ]
    )
    return pd.DataFrame(evidence_rows, columns=["candidate_cause", "assessment", "evidence"])


def make_diagnostic_plots(
    report_dir: Path,
    cells: pd.DataFrame,
    dropout: pd.DataFrame,
    flow: pd.DataFrame,
) -> None:
    import os

    mpl_cache = Path(
        os.environ.setdefault(
            "MPLCONFIGDIR", "/tmp/csm_pilot_cell_guide_diagnostic_mplcache"
        )
    )
    mpl_cache.mkdir(parents=True, exist_ok=True)
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plot_dir = report_dir / "plots"
    plot_dir.mkdir(parents=True, exist_ok=True)

    fig, axes = plt.subplots(1, 2, figsize=(14, 5))
    for axis, column, order, title in (
        (
            axes[0],
            "guide_evidence_category",
            EVIDENCE_ORDER,
            "GEX depth by guide evidence",
        ),
        (
            axes[1],
            "production_call_category",
            CALL_ORDER,
            "GEX depth by threshold-5 call",
        ),
    ):
        data = [
            np.log10(
                pd.to_numeric(
                    cells.loc[cells[column] == category, "mread_count"],
                    errors="coerce",
                ).dropna()
                + 1
            )
            for category in order
        ]
        axis.boxplot(data, labels=[value.replace("_", "\n") for value in order], showfliers=False)
        axis.set_ylabel("log10(mapped GEX reads + 1)")
        axis.set_title(title)
        axis.tick_params(axis="x", labelsize=8)
    fig.tight_layout()
    fig.savefig(plot_dir / "gex_depth_by_guide_category.png", dpi=180)
    plt.close(fig)

    if not dropout.empty:
        fig, ax = plt.subplots(figsize=(10, 5.5))
        for position, subset in dropout.groupby("position"):
            subset = subset.sort_values("dropout_rate", ascending=False).reset_index(drop=True)
            ax.scatter(
                np.arange(len(subset)),
                100 * subset["dropout_rate"],
                s=14,
                alpha=0.7,
                label=f"Position {position}",
            )
        ax.set(
            xlabel="Guide rank within position",
            ylabel="Expected-guide dropout (%)",
            title="Guide-level position dropout (≥20 evaluable singlets)",
        )
        ax.legend()
        fig.tight_layout()
        fig.savefig(plot_dir / "guide_position_dropout.png", dpi=180)
        plt.close(fig)

    if not flow.empty:
        stages = {
            "GEX": [
                "requested_raw_read_pairs",
                "valid_barcode_pairs",
                "transcriptome_mapped_usable_pairs",
                "mapped_reads_in_gex_good_cells",
                "all_barcode_umis",
                "gex_good_umis",
                "final_good_umis",
            ],
            "gRNA": [
                "requested_raw_read_pairs",
                "valid_barcode_pairs",
                "structurally_extracted_reads",
                "construct_matched_reads",
                "matched_reads_in_gex_good_cells",
                "precollapse_umis_all_barcodes",
                "collapsed_umis_gex_good",
                "final_good_umis",
                "assignment_supporting_umis",
            ],
        }
        fig, axes = plt.subplots(2, 1, figsize=(13, 7.5))
        for axis, (arm, order) in zip(axes, stages.items()):
            arm_flow = (
                flow[flow["arm"] == arm]
                .drop_duplicates(["stage"])
                .set_index("stage")
            )
            available = [stage for stage in order if stage in arm_flow.index]
            x = np.arange(len(available))
            y = [float(arm_flow.loc[stage, "four_library_mean"]) for stage in available]
            axis.plot(x, y, marker="o", linewidth=2)
            for xpos, value in zip(x, y):
                axis.annotate(
                    f"{value:,.0f}",
                    (xpos, value),
                    xytext=(0, 7),
                    textcoords="offset points",
                    ha="center",
                    fontsize=8,
                )
            axis.set_xticks(x, [stage.replace("_", "\n") for stage in available])
            axis.set_yscale("log")
            axis.set_ylabel("Four-library mean (log scale)")
            axis.set_title(f"{arm} typical-run flow")
            axis.grid(axis="y", alpha=0.25)
        fig.tight_layout()
        fig.savefig(plot_dir / "typical_run_read_flow.png", dpi=180)
        plt.close(fig)


def scan_raw_diagnostic(
    config_path: Path,
    output_dir: Path,
    work_dir: Path,
    report_dir: Path,
    library: str,
    chunk_size: int = 250_000,
) -> Path:
    """Stream a Step-2 barcode TSV once and emit category-level counts only."""
    cfg = yaml.safe_load(config_path.read_text())
    structure = cfg["grna_structure"]
    tso_seq = structure["fixed_seq_1"]
    stem1 = structure["fixed_seq_2"]
    stem2 = structure["fixed_seq_3"]
    grna_lengths = structure["grna_lengths"]
    ibar_length = structure["ibar_length"]
    tso_threshold = structure.get("tso_max_edit_dist", 3)
    anchor_max_mm = structure.get("fixed_seq_max_mismatches", 2)
    reference_path = Path(cfg["paths"]["grna_reference"])
    if not reference_path.exists():
        reference_path = config_path.parent / "references" / reference_path.name
    grna_seqs = (
        pd.read_csv(reference_path, comment="#")["grna_seq"].dropna().unique().tolist()
    )

    selection = json.loads((work_dir / SELECTION_MANIFEST).read_text())
    categories = selection["libraries"][library]
    barcode_category = {
        barcode: category
        for category, barcodes in categories.items()
        for barcode in barcodes
    }
    selected = set(barcode_category)
    source = output_dir / "grna_barcodes" / f"{library}_barcodes.tsv.gz"
    if not source.exists():
        source = output_dir / "grna_barcodes" / f"{library}_barcodes.tsv"
    counts = Counter()
    total_by_category = Counter()
    for chunk in pd.read_csv(
        source,
        sep="\t",
        usecols=["bc_wells", "r1_seq"],
        chunksize=chunk_size,
        keep_default_na=False,
    ):
        chunk = chunk[chunk["bc_wells"].astype(str).isin(selected)]
        for row in chunk.itertuples(index=False):
            category = barcode_category[str(row.bc_wells)]
            total_by_category[category] += 1
            replay = replay_extraction_pass(
                row.r1_seq,
                tso_seq,
                stem1,
                stem2,
                grna_lengths,
                ibar_length,
                anchor_max_mm=anchor_max_mm,
                tso_threshold=tso_threshold,
            )
            if replay["passed"]:
                failure_class = "extraction_pass"
            else:
                failure_class = classify_failed_read(
                    row.r1_seq,
                    tso_seq,
                    stem1,
                    stem2,
                    grna_lengths,
                    ibar_length,
                    grna_seqs,
                    anchor_max_mm,
                    tso_threshold,
                )["failure_class"]
            counts[(category, failure_class)] += 1

    rows = []
    for (category, failure_class), count in sorted(counts.items()):
        total = total_by_category[category]
        rows.append(
            {
                "sublibrary": library,
                "cell_category": category,
                "failure_class": failure_class,
                "read_count": count,
                "category_read_count": total,
                "rate": count / total if total else math.nan,
                "selected_cells": len(categories[category]),
            }
        )
    destination = report_dir / "raw_diagnostic" / f"{library}.csv"
    destination.parent.mkdir(parents=True, exist_ok=True)
    result = pd.DataFrame(rows)
    forbidden = {"bc_wells", "base_barcode", "read_id", "r1_seq", "sequence"}
    if forbidden.intersection(result.columns):
        raise AssertionError("Aggregate raw diagnostic contains a forbidden identifier")
    result.to_csv(destination, index=False)
    return destination


def _resolve_output(config_path: Path, cfg: dict, override: str | None) -> Path:
    if override:
        return Path(override).resolve()
    configured = Path(cfg["paths"]["output_dir"])
    if configured.exists():
        return configured
    portable = config_path.parent / "output"
    if portable.exists():
        return portable
    raise FileNotFoundError("Cannot resolve pipeline output directory")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)
    raw = subparsers.add_parser("scan-raw")
    raw.add_argument("--config", default="config.yaml")
    raw.add_argument("--output-dir", default=None)
    raw.add_argument("--work-dir", default="output/pilot_4_sublib_audit/work")
    raw.add_argument("--report-dir", default="docs/assets/pilot_4_sublib_audit")
    raw.add_argument("--library", required=True)
    raw.add_argument("--chunk-size", type=int, default=250_000)
    return parser


def main() -> None:
    args = build_parser().parse_args()
    config_path = Path(args.config).resolve()
    cfg = yaml.safe_load(config_path.read_text())
    output_dir = _resolve_output(config_path, cfg, args.output_dir)
    destination = scan_raw_diagnostic(
        config_path,
        output_dir,
        Path(args.work_dir).resolve(),
        Path(args.report_dir).resolve(),
        args.library,
        args.chunk_size,
    )
    print(destination)


if __name__ == "__main__":
    main()
