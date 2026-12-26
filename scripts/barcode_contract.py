#!/usr/bin/env python3
"""Canonical Step-1a barcode contract and Step-2 parity enforcement."""

from __future__ import annotations

import hashlib
import json
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Mapping, Sequence

import pandas as pd


REQUIRED_BARCODE_COLUMNS = {
    "bci",
    "sequence",
    "well",
    "wind",
    "bc_round",
}


@dataclass(frozen=True)
class BarcodeContract:
    library: str
    kit: str
    chemistry: int
    barcode_table: pd.DataFrame
    sample_wells: tuple[str, ...]
    allowed_bc1_winds: frozenset[str]
    amplicon_sequence: str
    barcode_spans: tuple[tuple[int, int], ...]
    artifact_sha256: str


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _sha256_bytes(value: bytes) -> str:
    return hashlib.sha256(value).hexdigest()


def _normalize_table(frame: pd.DataFrame) -> pd.DataFrame:
    missing = sorted(REQUIRED_BARCODE_COLUMNS - set(frame.columns))
    if missing:
        raise ValueError(f"Step-1a barcode data is missing columns: {missing}")
    result = frame[
        ["bc_round", "sequence", "bci", "wind", "well"]
    ].copy()
    result["bc_round"] = pd.to_numeric(result["bc_round"], errors="raise").astype(int)
    result["sequence"] = result["sequence"].astype(str).str.upper()
    result["bci"] = pd.to_numeric(result["bci"], errors="raise").astype(int)
    result["wind"] = (
        pd.to_numeric(result["wind"], errors="raise").astype(int).astype(str).str.zfill(2)
    )
    result["well"] = result["well"].astype(str)
    if result.duplicated(["bc_round", "sequence"]).any():
        raise ValueError("Step-1a barcode data contains duplicated round/sequence rows")
    return result.sort_values(["bc_round", "sequence"]).reset_index(drop=True)


def _spans_from_amplicon(amplicon_sequence: str) -> tuple[tuple[int, int], ...]:
    spans = []
    for symbol in ("N", "1", "2", "3"):
        positions = [
            index for index, value in enumerate(str(amplicon_sequence)) if value == symbol
        ]
        if not positions:
            raise ValueError(f"Amplicon has no {symbol!r} segment")
        spans.append((min(positions), max(positions) + 1))
    return tuple(spans)


def resolve_step1a_process_dir(
    cfg: Mapping,
    config_path: Path,
    library: str,
) -> Path:
    configured = Path(str(cfg["paths"]["output_dir"]))
    if not configured.exists():
        configured = config_path.resolve().parent / "output"
    template = (
        cfg.get("barcode_extraction", {}).get(
            "step1a_process_template", "{output_dir}/gex_{library}/process"
        )
    )
    return Path(
        str(template).format(output_dir=str(configured), library=library)
    ).resolve()


def load_step1a_contract(
    cfg: Mapping,
    config_path: Path,
    library: str,
    amplicon_sequence: str,
) -> BarcodeContract:
    process_dir = resolve_step1a_process_dir(cfg, config_path, library)
    barcode_path = process_dir / "barcode_data.csv"
    run_path = process_dir / "run_proc_def.json"
    if not barcode_path.exists() or not run_path.exists():
        raise FileNotFoundError(
            f"{library}: canonical Step-1a artifacts are missing under {process_dir}"
        )
    barcode_table = _normalize_table(pd.read_csv(barcode_path, comment="#"))
    run = json.loads(run_path.read_text())
    samples = run.get("sample", {}).get("samples", [])
    if len(samples) != 1:
        raise ValueError(f"{library}: expected exactly one Step-1a sample definition")
    sample = samples[0]
    well_lists = sample.get("well_list", [])
    sample_wells = tuple(str(value) for values in well_lists for value in values)
    if not sample_wells:
        raise ValueError(f"{library}: Step-1a sample has no allowed wells")
    round1 = barcode_table[barcode_table["bc_round"] == 1]
    allowed_winds = frozenset(
        round1.loc[round1["well"].isin(sample_wells), "wind"].astype(str)
    )
    if not allowed_winds:
        raise ValueError(f"{library}: Step-1a sample wells map to no BC1 winds")
    chemistry = int(run["chemistry"]["name"])
    kit = str(run["kit"]["kit_name"])
    spans = _spans_from_amplicon(amplicon_sequence)
    return BarcodeContract(
        library=library,
        kit=kit,
        chemistry=chemistry,
        barcode_table=barcode_table,
        sample_wells=sample_wells,
        allowed_bc1_winds=allowed_winds,
        amplicon_sequence=str(amplicon_sequence),
        barcode_spans=spans,
        artifact_sha256=_sha256(barcode_path),
    )


def expand_well_range(value: str) -> tuple[str, ...]:
    """Expand a rectangular 96-well range such as ``A1-H12``."""
    match = re.fullmatch(r"([A-H])(1[0-2]|[1-9])-([A-H])(1[0-2]|[1-9])", value)
    if not match:
        raise ValueError(
            f"Well range must be a rectangular 96-well range, got {value!r}"
        )
    start_row, start_column, end_row, end_column = match.groups()
    if start_row > end_row or int(start_column) > int(end_column):
        raise ValueError(f"Well range is reversed: {value!r}")
    return tuple(
        f"{chr(row)}{column}"
        for row in range(ord(start_row), ord(end_row) + 1)
        for column in range(int(start_column), int(end_column) + 1)
    )


def load_runtime_kit_contract(
    bcinfo,
    *,
    library: str,
    kit: str,
    chemistry: int,
    amplicon_sequence: str,
    sample_wells: Sequence[str],
) -> BarcodeContract:
    """Build a canonical contract from the selected Parse runtime barcode sets.

    This is intended for external audits that have no persisted Step-1a output.
    It preserves the complete kit barcode collection while constraining the
    physical Round-1 namespace to the explicitly supplied wells.
    """
    wells = tuple(dict.fromkeys(str(value) for value in sample_wells))
    if not wells:
        raise ValueError("Runtime-kit barcode contract requires sample wells")
    frames = []
    for round_number in (1, 2, 3):
        frame = bcinfo.get_bc_data(round_number).reset_index()
        if "bci" not in frame.columns:
            raise ValueError(f"Runtime barcode round {round_number} has no bci")
        frame = frame.copy()
        frame["bc_round"] = round_number
        frame["wind"] = frame["sequence"].map(
            bcinfo.get_seq_to_windzp(round_number)
        )
        frames.append(frame)
    raw_table = pd.concat(frames, ignore_index=True)
    barcode_table = _normalize_table(raw_table)
    round1 = raw_table[raw_table["bc_round"].astype(int) == 1].copy()
    available_wells = set(round1["well"].astype(str))
    missing_wells = sorted(set(wells) - available_wells)
    if missing_wells:
        raise ValueError(
            f"{library}: runtime Round-1 reference lacks wells {missing_wells}"
        )
    allowed_winds = frozenset(
        str(value).zfill(2)
        for value in round1.loc[
            round1["well"].astype(str).isin(wells), "wind"
        ]
    )
    spans = _spans_from_amplicon(amplicon_sequence)
    hash_payload = {
        "kit": str(kit),
        "chemistry": int(chemistry),
        "amplicon_sequence": str(amplicon_sequence),
        "sample_wells": list(wells),
        "barcode_table": barcode_table.to_dict("records"),
    }
    artifact_sha256 = _sha256_bytes(
        json.dumps(
            hash_payload, sort_keys=True, separators=(",", ":")
        ).encode()
    )
    return BarcodeContract(
        library=library,
        kit=str(kit),
        chemistry=int(chemistry),
        barcode_table=barcode_table,
        sample_wells=wells,
        allowed_bc1_winds=allowed_winds,
        amplicon_sequence=str(amplicon_sequence),
        barcode_spans=spans,
        artifact_sha256=artifact_sha256,
    )


def runtime_barcode_table(bcinfo) -> pd.DataFrame:
    """Return the effective BCInfo mappings without exposing barcode sequences."""
    rows = []
    for round_number in (1, 2, 3):
        seq_to_bci = bcinfo.get_seq_to_bci(round_number)
        seq_to_wind = bcinfo.get_seq_to_windzp(round_number)
        if set(seq_to_bci) != set(seq_to_wind):
            raise ValueError(
                f"Runtime BCInfo round {round_number} has inconsistent mappings"
            )
        for sequence in seq_to_bci:
            rows.append(
                {
                    "bc_round": round_number,
                    "sequence": str(sequence).upper(),
                    "bci": int(seq_to_bci[sequence]),
                    "wind": str(seq_to_wind[sequence]).zfill(2),
                }
            )
    return pd.DataFrame(rows).sort_values(
        ["bc_round", "sequence"]
    ).reset_index(drop=True)


def validate_step2_contract(
    contract: BarcodeContract,
    bcinfo,
    runtime_kit: str,
    runtime_chemistry: int,
    *,
    raise_on_mismatch: bool = True,
    contract_stage: str = "configured_runtime",
) -> pd.DataFrame:
    """Return round-level parity rows or raise before Step-2 FASTQ processing."""
    runtime = runtime_barcode_table(bcinfo)
    canonical = contract.barcode_table[
        ["bc_round", "sequence", "bci", "wind"]
    ].copy()
    runtime_spans = tuple(tuple(value) for value in zip(*bcinfo.get_amp_starts_ends()))
    checks = []
    for round_number in (1, 2, 3):
        expected = (
            canonical[canonical["bc_round"] == round_number]
            .sort_values("sequence")
            .reset_index(drop=True)
        )
        observed = (
            runtime[runtime["bc_round"] == round_number]
            .sort_values("sequence")
            .reset_index(drop=True)
        )
        expected_sequences = set(expected["sequence"])
        observed_sequences = set(observed["sequence"])
        shared_sequences = expected_sequences & observed_sequences
        canonical_only = expected_sequences - observed_sequences
        runtime_only = observed_sequences - expected_sequences
        sequence_match = expected_sequences == observed_sequences
        expected_map = expected.set_index("sequence")[["bci", "wind"]]
        observed_map = observed.set_index("sequence")[["bci", "wind"]]
        shared_expected = expected_map.loc[sorted(shared_sequences)]
        shared_observed = observed_map.loc[sorted(shared_sequences)]
        bci_matches = int(
            (shared_expected["bci"] == shared_observed["bci"]).sum()
        )
        wind_matches = int(
            (shared_expected["wind"] == shared_observed["wind"]).sum()
        )
        shared_mapping_match = (
            bci_matches == len(shared_sequences)
            and wind_matches == len(shared_sequences)
        )
        mapping_match = sequence_match and shared_mapping_match
        checks.append(
            {
                "sublibrary": contract.library,
                "contract_stage": contract_stage,
                "bc_round": round_number,
                "canonical_sequences": len(expected),
                "runtime_sequences": len(observed),
                "shared_sequences": len(shared_sequences),
                "canonical_only_sequences": len(canonical_only),
                "runtime_only_sequences": len(runtime_only),
                "sequence_set_match": sequence_match,
                "canonical_subset_match": (
                    not canonical_only and shared_mapping_match
                ),
                "shared_bci_mapping_matches": bci_matches,
                "shared_wind_mapping_matches": wind_matches,
                "sequence_mapping_match": mapping_match,
                "kit_match": str(runtime_kit) == contract.kit,
                "chemistry_match": int(runtime_chemistry) == contract.chemistry,
                "amplicon_coordinate_match": runtime_spans == contract.barcode_spans,
                "allowed_bc1_wells": len(contract.sample_wells),
                "allowed_bc1_winds": len(contract.allowed_bc1_winds),
                "contract_sha256": contract.artifact_sha256,
            }
        )
    frame = pd.DataFrame(checks)
    boolean_columns = [
        "sequence_set_match",
        "sequence_mapping_match",
        "kit_match",
        "chemistry_match",
        "amplicon_coordinate_match",
    ]
    if raise_on_mismatch and not frame[boolean_columns].all(axis=None):
        failures = frame.loc[
            ~frame[boolean_columns].all(axis=1),
            ["bc_round"] + boolean_columns,
        ].to_dict("records")
        raise RuntimeError(
            f"{contract.library}: Step-2 barcode contract mismatch: {failures}"
        )
    return frame


def apply_step1a_contract_to_bcinfo(
    contract: BarcodeContract,
    bcinfo,
    bcutils,
    runtime_kit: str,
    runtime_chemistry: int,
) -> pd.DataFrame:
    """Restrict BCInfo to the exact persisted Step-1a contract, then validate.

    A configured barcode collection may be a strict superset of the barcodes
    retained by Step 1a (for example, auxiliary immune-primer barcodes). Such a
    runtime is safe to canonicalize only when every Step-1a sequence and its
    mappings are present. Missing or remapped canonical barcodes remain fatal.
    """
    configured = validate_step2_contract(
        contract,
        bcinfo,
        runtime_kit,
        runtime_chemistry,
        raise_on_mismatch=False,
        contract_stage="configured_runtime",
    )
    required_columns = [
        "canonical_subset_match",
        "kit_match",
        "chemistry_match",
        "amplicon_coordinate_match",
    ]
    if not configured[required_columns].all(axis=None):
        failures = configured.loc[
            ~configured[required_columns].all(axis=1),
            ["bc_round"] + required_columns,
        ].to_dict("records")
        raise RuntimeError(
            f"{contract.library}: configured Step-2 runtime cannot be "
            f"canonicalized to Step 1a: {failures}"
        )

    for round_number in (1, 2, 3):
        keep = set(
            contract.barcode_table.loc[
                contract.barcode_table["bc_round"] == round_number,
                "sequence",
            ]
        )
        runtime_frame = bcinfo.get_bc_data(round_number)
        normalized_sequences = runtime_frame["sequence"].astype(str).str.upper()
        retained = runtime_frame.loc[normalized_sequences.isin(keep)].copy()
        retained_dict = bcutils.filter_bc_dict(
            bcinfo.get_bc_dict(round_number), retained
        )
        bcinfo.set_bc_data_dict(round_number, retained, retained_dict)

    effective = validate_step2_contract(
        contract,
        bcinfo,
        runtime_kit,
        runtime_chemistry,
        raise_on_mismatch=True,
        contract_stage="effective_step2",
    )
    return pd.concat([configured, effective], ignore_index=True)


def enforce_bc1_namespace(wind: str, allowed_winds: Sequence[str]) -> bool:
    return str(wind).zfill(2) in {str(value).zfill(2) for value in allowed_winds}
