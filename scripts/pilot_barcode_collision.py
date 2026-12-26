#!/usr/bin/env python3
"""Audit cross-sublibrary cell-barcode collisions in the four-library pilot.

The combined AnnData object makes cell IDs globally unique by prepending the
zero-based sublibrary index:

    {sublibrary_index}_{round1}_{round2}_{round3}

This audit removes only that first field to model what would happen if count
data from multiple sublibraries were pooled without retaining a library
namespace. It does not estimate doublets already present within an individual
sublibrary.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import itertools
import json
import re
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable

import h5py
import numpy as np


CELL_ID_RE = re.compile(
    r"^(?P<sublib_index>\d+)_(?P<round1>\d+)_(?P<round2>\d+)_(?P<round3>\d+)$"
)
EXPECTED_LIBRARIES = ("C1", "C2", "T1", "T2")
EXPECTED_TREATMENTS = {"C1": "Control", "C2": "Control", "T1": "Treatment", "T2": "Treatment"}


def _decode_strings(values: np.ndarray) -> np.ndarray:
    """Return an HDF5 string array as an object array of Python strings."""
    array = np.asarray(values)
    if array.dtype.kind in {"S", "O", "U"}:
        return np.asarray(
            [
                value.decode("utf-8") if isinstance(value, (bytes, np.bytes_)) else str(value)
                for value in array
            ],
            dtype=object,
        )
    return array.astype(str)


def read_obs_column(obs: h5py.Group, name: str) -> np.ndarray:
    """Read an AnnData obs dataset or categorical group."""
    node = obs[name]
    if isinstance(node, h5py.Dataset):
        values = np.asarray(node)
        if values.dtype.kind in {"S", "O", "U"}:
            return _decode_strings(values)
        return values

    categories = _decode_strings(np.asarray(node["categories"]))
    codes = np.asarray(node["codes"], dtype=np.int64)
    values = np.empty(len(codes), dtype=object)
    missing = codes < 0
    values[missing] = ""
    values[~missing] = categories[codes[~missing]]
    return values


def _format_rate(numerator: int, denominator: int) -> float:
    return float(numerator / denominator) if denominator else 0.0


def _write_csv(path: Path, fieldnames: list[str], rows: Iterable[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    opener = gzip.open if path.suffix == ".gz" else open
    kwargs: dict[str, Any] = {"mode": "wt", "newline": "", "encoding": "utf-8"}
    with opener(path, **kwargs) as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def load_cells(h5ad_path: Path) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Extract the barcode-relevant cell metadata without reading the count matrix."""
    with h5py.File(h5ad_path, "r") as handle:
        obs = handle["obs"]
        required = (
            "_index",
            "sublib_index",
            "sublibrary",
            "sample",
            "bc1_well",
            "bc2_well",
            "bc3_well",
        )
        missing = [column for column in required if column not in obs]
        if missing:
            raise ValueError(f"Missing required obs columns: {', '.join(missing)}")

        columns = {column: read_obs_column(obs, column) for column in required}
        optional = ("has_grna", "pair_id", "combo_type", "detection_status")
        for column in optional:
            if column in obs:
                columns[column] = read_obs_column(obs, column)

    lengths = {column: len(values) for column, values in columns.items()}
    if len(set(lengths.values())) != 1:
        raise ValueError(f"obs columns have inconsistent lengths: {lengths}")

    cells: list[dict[str, Any]] = []
    errors: list[str] = []
    for row_number in range(lengths["_index"]):
        cell_id = str(columns["_index"][row_number])
        match = CELL_ID_RE.fullmatch(cell_id)
        if match is None:
            errors.append(cell_id)
            continue

        sublibrary = str(columns["sublibrary"][row_number])
        treatment_group = str(columns["sample"][row_number])
        sublib_index = int(columns["sublib_index"][row_number])
        index_from_id = int(match.group("sublib_index"))
        if sublib_index != index_from_id:
            raise ValueError(
                f"sublib_index mismatch for {cell_id}: obs={sublib_index}, ID={index_from_id}"
            )
        expected_group = EXPECTED_TREATMENTS.get(sublibrary)
        if expected_group is not None and treatment_group != expected_group:
            raise ValueError(
                f"Treatment mismatch for {cell_id}/{sublibrary}: "
                f"obs={treatment_group}, expected={expected_group}"
            )

        record: dict[str, Any] = {
            "cell_id": cell_id,
            "pooled_barcode": "_".join(
                (match.group("round1"), match.group("round2"), match.group("round3"))
            ),
            "sublib_index": sublib_index,
            "sublibrary": sublibrary,
            "treatment_group": treatment_group,
            "barcode_round1": int(match.group("round1")),
            "barcode_round2": int(match.group("round2")),
            "barcode_round3": int(match.group("round3")),
            "bc1_well": str(columns["bc1_well"][row_number]),
            "bc2_well": str(columns["bc2_well"][row_number]),
            "bc3_well": str(columns["bc3_well"][row_number]),
        }
        for column in optional:
            if column in columns:
                value = columns[column][row_number]
                if isinstance(value, (np.bool_, bool)):
                    value = bool(value)
                elif isinstance(value, np.generic):
                    value = value.item()
                record[column] = value
        cells.append(record)

    if errors:
        examples = ", ".join(errors[:5])
        raise ValueError(f"{len(errors)} cell IDs do not match the expected format; examples: {examples}")
    if len({cell["cell_id"] for cell in cells}) != len(cells):
        raise ValueError("Full cell IDs are not unique")

    index_to_library: dict[int, set[str]] = defaultdict(set)
    for cell in cells:
        index_to_library[cell["sublib_index"]].add(cell["sublibrary"])
    non_unique_mappings = {
        index: sorted(libraries)
        for index, libraries in index_to_library.items()
        if len(libraries) != 1
    }
    if non_unique_mappings:
        raise ValueError(f"Sublibrary indices do not map one-to-one to libraries: {non_unique_mappings}")

    metadata = {
        "n_obs": len(cells),
        "sublibrary_index_mapping": {
            str(index): next(iter(libraries))
            for index, libraries in sorted(index_to_library.items())
        },
        "barcode_format": "{sublibrary_index}_{round1}_{round2}_{round3}",
        "pooled_barcode_format": "{round1}_{round2}_{round3}",
    }
    return cells, metadata


def pairwise_summary(cells: list[dict[str, Any]]) -> list[dict[str, Any]]:
    by_library: dict[str, set[str]] = defaultdict(set)
    for cell in cells:
        by_library[cell["sublibrary"]].add(cell["pooled_barcode"])

    rows: list[dict[str, Any]] = []
    libraries = [library for library in EXPECTED_LIBRARIES if library in by_library]
    for library_a, library_b in itertools.combinations(libraries, 2):
        barcodes_a = by_library[library_a]
        barcodes_b = by_library[library_b]
        collisions = len(barcodes_a & barcodes_b)
        physical_cells = len(barcodes_a) + len(barcodes_b)
        output_records = physical_cells - collisions
        rows.append(
            {
                "library_a": library_a,
                "library_b": library_b,
                "treatment_a": EXPECTED_TREATMENTS[library_a],
                "treatment_b": EXPECTED_TREATMENTS[library_b],
                "same_treatment_group": EXPECTED_TREATMENTS[library_a]
                == EXPECTED_TREATMENTS[library_b],
                "cells_a": len(barcodes_a),
                "cells_b": len(barcodes_b),
                "collision_barcodes": collisions,
                "physical_cells_in_collisions": 2 * collisions,
                "output_barcode_records_after_collapse": output_records,
                "excess_cells_collapsed": collisions,
                "multiplet_record_rate": _format_rate(collisions, output_records),
                "physical_cell_involvement_rate": _format_rate(2 * collisions, physical_cells),
                "cell_record_loss_rate": _format_rate(collisions, physical_cells),
                "jaccard_overlap": _format_rate(collisions, output_records),
                "overlap_fraction_of_smaller_library": _format_rate(
                    collisions, min(len(barcodes_a), len(barcodes_b))
                ),
            }
        )
    return rows


def _pool_records(
    cells: list[dict[str, Any]],
    libraries: set[str],
    separate_by_treatment: bool,
) -> dict[tuple[str, str], list[dict[str, Any]]]:
    records: dict[tuple[str, str], list[dict[str, Any]]] = defaultdict(list)
    for cell in cells:
        if cell["sublibrary"] not in libraries:
            continue
        namespace = cell["treatment_group"] if separate_by_treatment else "pooled"
        records[(namespace, cell["pooled_barcode"])].append(cell)
    return records


def summarize_pool(
    scenario: str,
    records: dict[tuple[str, str], list[dict[str, Any]]],
) -> dict[str, Any]:
    occupancies = Counter(len(members) for members in records.values())
    physical_cells = sum(size * count for size, count in occupancies.items())
    multiplets = {key: members for key, members in records.items() if len(members) >= 2}
    cells_in_multiplets = sum(len(members) for members in multiplets.values())
    excess_cells = sum(len(members) - 1 for members in multiplets.values())
    mixed = {
        key: members
        for key, members in multiplets.items()
        if len({member["treatment_group"] for member in members}) > 1
    }

    records_with_two_assigned = 0
    records_with_discordant_assignment = 0
    for members in multiplets.values():
        assigned = [
            str(member.get("pair_id", ""))
            for member in members
            if bool(member.get("has_grna", False)) and str(member.get("pair_id", ""))
        ]
        if len(assigned) >= 2:
            records_with_two_assigned += 1
            if len(set(assigned)) >= 2:
                records_with_discordant_assignment += 1

    output_records = len(records)
    multiplet_records = len(multiplets)
    exact_doublets = occupancies.get(2, 0)
    triplets = occupancies.get(3, 0)
    quadruplets = occupancies.get(4, 0)
    higher_order = sum(count for size, count in occupancies.items() if size >= 3)
    return {
        "scenario": scenario,
        "physical_cells": physical_cells,
        "output_barcode_records_after_collapse": output_records,
        "singlet_records": occupancies.get(1, 0),
        "multiplet_records": multiplet_records,
        "exact_doublet_records": exact_doublets,
        "triplet_records": triplets,
        "quadruplet_records": quadruplets,
        "higher_order_records": higher_order,
        "physical_cells_in_multiplet_records": cells_in_multiplets,
        "excess_cells_collapsed": excess_cells,
        "mixed_treatment_multiplet_records": len(mixed),
        "physical_cells_in_mixed_treatment_records": sum(len(members) for members in mixed.values()),
        "multiplet_record_rate": _format_rate(multiplet_records, output_records),
        "exact_doublet_record_rate": _format_rate(exact_doublets, output_records),
        "higher_order_record_rate": _format_rate(higher_order, output_records),
        "physical_cell_involvement_rate": _format_rate(cells_in_multiplets, physical_cells),
        "cell_record_loss_rate": _format_rate(excess_cells, physical_cells),
        "mixed_treatment_record_rate": _format_rate(len(mixed), output_records),
        "multiplet_records_with_two_assigned_cells": records_with_two_assigned,
        "multiplet_records_with_discordant_pair_id": records_with_discordant_assignment,
        "discordant_pair_id_rate_among_two_assigned": _format_rate(
            records_with_discordant_assignment, records_with_two_assigned
        ),
    }


def collision_detail_rows(
    scenario: str,
    records: dict[tuple[str, str], list[dict[str, Any]]],
) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for (namespace, pooled_barcode), members in sorted(records.items()):
        if len(members) < 2:
            continue
        libraries = sorted({member["sublibrary"] for member in members})
        treatments = sorted({member["treatment_group"] for member in members})
        assigned_pair_ids = sorted(
            {
                str(member.get("pair_id", ""))
                for member in members
                if bool(member.get("has_grna", False)) and str(member.get("pair_id", ""))
            }
        )
        n_assigned = sum(bool(member.get("has_grna", False)) for member in members)
        rows.append(
            {
                "scenario": scenario,
                "namespace": namespace,
                "pooled_barcode": pooled_barcode,
                "occupancy": len(members),
                "collision_type": "mixed_treatment" if len(treatments) > 1 else "same_treatment",
                "sublibraries": ";".join(libraries),
                "treatment_groups": ";".join(treatments),
                "cell_ids": ";".join(sorted(member["cell_id"] for member in members)),
                "n_cells_with_grna": n_assigned,
                "n_distinct_assigned_pair_ids": len(assigned_pair_ids),
                "assigned_pair_ids": ";".join(assigned_pair_ids),
                "discordant_pair_id": len(assigned_pair_ids) >= 2,
            }
        )
    return rows


def pattern_summary(
    records: dict[tuple[str, str], list[dict[str, Any]]]
) -> list[dict[str, Any]]:
    patterns: Counter[tuple[str, ...]] = Counter()
    for members in records.values():
        if len(members) >= 2:
            pattern = tuple(
                library
                for library in EXPECTED_LIBRARIES
                if library in {member["sublibrary"] for member in members}
            )
            patterns[pattern] += 1
    return [
        {
            "sublibrary_pattern": "+".join(pattern),
            "occupancy": len(pattern),
            "collision_barcodes": count,
            "treatment_relation": (
                "mixed_treatment"
                if len({EXPECTED_TREATMENTS[library] for library in pattern}) > 1
                else "same_treatment"
            ),
        }
        for pattern, count in sorted(patterns.items(), key=lambda item: (len(item[0]), item[0]))
    ]


def _percent(value: float) -> str:
    return f"{100.0 * value:.3f}%"


def write_report(
    path: Path,
    source: Path,
    library_rows: list[dict[str, Any]],
    pairwise_rows: list[dict[str, Any]],
    scenario_rows: list[dict[str, Any]],
    metadata: dict[str, Any],
) -> None:
    scenario = {row["scenario"]: row for row in scenario_rows}
    control = scenario["control_pool_C1_C2"]
    treatment = scenario["treatment_pool_T1_T2"]
    same_group = scenario["same_treatment_pools_kept_separate"]
    all_four = scenario["all_four_single_pool"]

    lines = [
        "# Four-sublibrary cell-barcode collision audit",
        "",
        f"- Source: `{source}`",
        f"- Cells: {metadata['n_obs']:,}",
        f"- Object barcode format: `{metadata['barcode_format']}`",
        f"- Collision key after removing only the library prefix: `{metadata['pooled_barcode_format']}`",
        "",
        "## Library census",
        "",
        "| Sublibrary | Treatment | Cells | Unique pooled barcodes |",
        "|---|---:|---:|---:|",
    ]
    for row in library_rows:
        lines.append(
            f"| {row['sublibrary']} | {row['treatment_group']} | "
            f"{row['cells']:,} | {row['unique_pooled_barcodes']:,} |"
        )

    lines.extend(
        [
            "",
            "## Pairwise collision census",
            "",
            "| Pair | Same treatment? | Collision barcodes | Multiplet records after collapse | Physical cells involved |",
            "|---|---:|---:|---:|---:|",
        ]
    )
    for row in pairwise_rows:
        lines.append(
            f"| {row['library_a']} + {row['library_b']} | "
            f"{'yes' if row['same_treatment_group'] else 'no'} | "
            f"{row['collision_barcodes']:,} | {_percent(row['multiplet_record_rate'])} | "
            f"{_percent(row['physical_cell_involvement_rate'])} |"
        )

    lines.extend(
        [
            "",
            "## Pooling impact",
            "",
            f"- Pooling C1+C2 produces {control['multiplet_records']:,} collapsed doublet records "
            f"({_percent(control['multiplet_record_rate'])} of output records) and involves "
            f"{control['physical_cells_in_multiplet_records']:,} cells "
            f"({_percent(control['physical_cell_involvement_rate'])} of input cells).",
            f"- Pooling T1+T2 produces {treatment['multiplet_records']:,} collapsed doublet records "
            f"({_percent(treatment['multiplet_record_rate'])} of output records) and involves "
            f"{treatment['physical_cells_in_multiplet_records']:,} cells "
            f"({_percent(treatment['physical_cell_involvement_rate'])} of input cells).",
            f"- Pooling within each treatment but retaining separate Control/Treatment namespaces yields "
            f"{same_group['multiplet_records']:,} collapsed doublet records "
            f"({_percent(same_group['multiplet_record_rate'])} of output records).",
            f"- Of those same-treatment collision records, "
            f"{same_group['multiplet_records_with_two_assigned_cells']:,} contain at least two "
            f"guide-assigned cells; {same_group['multiplet_records_with_discordant_pair_id']:,} "
            f"({_percent(same_group['discordant_pair_id_rate_among_two_assigned'])}) carry "
            "different assigned pair IDs and would therefore merge distinct perturbation calls.",
            f"- Pooling all four into one namespace yields {all_four['multiplet_records']:,} multiplet "
            f"records ({_percent(all_four['multiplet_record_rate'])}): "
            f"{all_four['exact_doublet_records']:,} doublets, {all_four['triplet_records']:,} triplets, "
            f"and {all_four['quadruplet_records']:,} quadruplets.",
            f"- In the all-four pool, {all_four['mixed_treatment_multiplet_records']:,} output records "
            f"({_percent(all_four['mixed_treatment_record_rate'])}) merge at least one Control and one "
            "Treatment cell.",
            f"- The all-four pool hides {all_four['excess_cells_collapsed']:,} excess cells "
            f"({_percent(all_four['cell_record_loss_rate'])} net cell-count loss) and involves "
            f"{all_four['physical_cells_in_multiplet_records']:,} input cells "
            f"({_percent(all_four['physical_cell_involvement_rate'])}).",
            "",
            "Rates called `multiplet_record_rate` use the number of barcode records remaining after "
            "collapse as the denominator. `physical_cell_involvement_rate` uses input cells. "
            "`cell_record_loss_rate` is the number of excess cells hidden by collapse divided by input cells.",
            "",
            "These are exact cross-sublibrary collision counts for the processed cell calls and a lower "
            "bound on total multiplet burden. They exclude pre-existing within-sublibrary doublets and do "
            "not model UMI loss from cross-cell UMI deduplication. The existing AnnData object is protected "
            "because its cell IDs retain the sublibrary prefix.",
            "",
            "Recommendation: retain `(sublibrary, pooled_barcode)` as the cell key (equivalently, keep "
            "the existing numeric prefix) and concatenate only after assigning that namespace. Do not "
            "pool the raw libraries into a barcode-only namespace.",
            "",
        ]
    )
    path.write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="Combined AnnData .h5ad")
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()

    cells, metadata = load_cells(args.input)
    observed_libraries = {cell["sublibrary"] for cell in cells}
    if observed_libraries != set(EXPECTED_LIBRARIES):
        raise ValueError(
            f"Expected libraries {EXPECTED_LIBRARIES}, found {sorted(observed_libraries)}"
        )

    library_rows: list[dict[str, Any]] = []
    for library in EXPECTED_LIBRARIES:
        subset = [cell for cell in cells if cell["sublibrary"] == library]
        unique_barcodes = {cell["pooled_barcode"] for cell in subset}
        if len(unique_barcodes) != len(subset):
            raise ValueError(f"Duplicate pooled barcode exists within sublibrary {library}")
        library_rows.append(
            {
                "sublibrary": library,
                "sublib_index": subset[0]["sublib_index"],
                "treatment_group": subset[0]["treatment_group"],
                "cells": len(subset),
                "unique_pooled_barcodes": len(unique_barcodes),
                "within_sublibrary_duplicate_barcodes": len(subset) - len(unique_barcodes),
            }
        )

    pairwise_rows = pairwise_summary(cells)
    scenario_specs = (
        ("control_pool_C1_C2", {"C1", "C2"}, False),
        ("treatment_pool_T1_T2", {"T1", "T2"}, False),
        ("same_treatment_pools_kept_separate", set(EXPECTED_LIBRARIES), True),
        ("all_four_single_pool", set(EXPECTED_LIBRARIES), False),
    )
    scenario_rows: list[dict[str, Any]] = []
    detail_rows: list[dict[str, Any]] = []
    all_four_records: dict[tuple[str, str], list[dict[str, Any]]] | None = None
    for scenario_name, libraries, separate_by_treatment in scenario_specs:
        records = _pool_records(cells, libraries, separate_by_treatment)
        scenario_rows.append(summarize_pool(scenario_name, records))
        detail_rows.extend(collision_detail_rows(scenario_name, records))
        if scenario_name == "all_four_single_pool":
            all_four_records = records
    assert all_four_records is not None
    pattern_rows = pattern_summary(all_four_records)

    output_dir = args.output_dir
    output_dir.mkdir(parents=True, exist_ok=True)
    cell_fields = [
        "cell_id",
        "pooled_barcode",
        "sublib_index",
        "sublibrary",
        "treatment_group",
        "barcode_round1",
        "barcode_round2",
        "barcode_round3",
        "bc1_well",
        "bc2_well",
        "bc3_well",
        "has_grna",
        "pair_id",
        "combo_type",
        "detection_status",
    ]
    _write_csv(output_dir / "single_cell_barcodes.csv.gz", cell_fields, cells)
    _write_csv(output_dir / "library_summary.csv", list(library_rows[0]), library_rows)
    _write_csv(output_dir / "pairwise_collisions.csv", list(pairwise_rows[0]), pairwise_rows)
    _write_csv(output_dir / "pooling_scenarios.csv", list(scenario_rows[0]), scenario_rows)
    _write_csv(output_dir / "collision_patterns.csv", list(pattern_rows[0]), pattern_rows)
    _write_csv(
        output_dir / "collision_barcodes.csv.gz",
        list(detail_rows[0]),
        detail_rows,
    )

    metadata.update(
        {
            "generated_at_utc": datetime.now(timezone.utc).isoformat(),
            "source_h5ad": str(args.input),
            "source_size_bytes": args.input.stat().st_size,
            "scope": (
                "Cross-sublibrary collisions among processed cell calls after removing "
                "only the sublibrary prefix"
            ),
            "limitations": [
                "Does not estimate within-sublibrary biological or combinatorial doublets.",
                "Does not estimate molecule loss caused by cross-cell UMI deduplication after collapse.",
                "Rates apply to these processed cell calls and observed library sizes.",
            ],
            "library_summary": library_rows,
            "pooling_scenarios": scenario_rows,
        }
    )
    (output_dir / "summary.json").write_text(
        json.dumps(metadata, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    write_report(
        output_dir / "README.md",
        args.input,
        library_rows,
        pairwise_rows,
        scenario_rows,
        metadata,
    )


if __name__ == "__main__":
    main()
