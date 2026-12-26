#!/usr/bin/env python3
"""Step-1a barcode contract and Step-2 parity enforcement (DESIGN.md section 9).

The contract compares two ``barcode_layout.BarcodeLayout`` objects: the layout
gRNA Step 2 decodes with (from the config) and the layout GEX Step 1a was made
with (from its process directory, native ``run_definition.json`` or Parse-made
``run_proc_def.json`` plus ``barcode_data.csv``). No Parse code is imported.
The Parse-runtime helpers of v2 (``load_step1a_contract``,
``load_runtime_kit_contract``, ``runtime_barcode_table``,
``apply_step1a_contract_to_bcinfo``, ``expand_well_range``,
``enforce_bc1_namespace``) were removed in v3 once their callers were ported.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Mapping

import pandas as pd


def _sha256_bytes(value: bytes) -> str:
    return hashlib.sha256(value).hexdigest()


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


# ---------------------------------------------------------------------------
# Layout-based contract (DESIGN.md section 9; native v3 arm)
# ---------------------------------------------------------------------------

LAYOUT_CONTRACT_STAGE = "effective_step2"
LAYOUT_PARITY_COLUMNS = (
    "sublibrary",
    "contract_stage",
    "bc_round",
    "canonical_sequences",
    "runtime_sequences",
    "shared_sequences",
    "canonical_only_sequences",
    "runtime_only_sequences",
    "sequence_set_match",
    "canonical_subset_match",
    "shared_bci_mapping_matches",
    "shared_wind_mapping_matches",
    "sequence_mapping_match",
    "kit_match",
    "chemistry_match",
    "amplicon_coordinate_match",
    "allowed_bc1_wells",
    "allowed_bc1_winds",
    "contract_sha256",
)
CONTRACT_TABLE_COLUMNS = ("bc_round", "sequence", "bci", "wind", "well")
_LAYOUT_ROUNDS = (1, 2, 3)


class ContractError(ValueError):
    """The Step-1a barcode contract cannot be loaded or is not met."""


def _layout_module():
    """``barcode_layout``, imported on first use (sibling-import convention)."""
    try:
        import scripts.barcode_layout as module
    except ModuleNotFoundError as error:
        if error.name not in ("scripts", "scripts.barcode_layout"):
            raise
        import barcode_layout as module
    return module


def load_layout_contract(cfg: Mapping, config_path, library: str):
    """The barcode layout GEX Step 1a was made with, for ``library``.

    The process directory is ``barcode_extraction.step1a_process_template``
    (default ``{output_dir}/gex_{library}/process``). A native directory
    (``run_definition.json``) and a Parse-made one (``run_proc_def.json`` plus
    ``barcode_data.csv``) are both read, through
    ``barcode_layout.layout_from_run_definition``.
    """
    if not isinstance(cfg.get("paths"), Mapping) or not cfg["paths"].get("output_dir"):
        raise ContractError(
            f"{library}: config key paths.output_dir is required to find the Step-1a "
            "process directory (barcode_extraction.step1a_process_template)"
        )
    extraction = cfg.get("barcode_extraction")
    if extraction is None:
        # A bare ``barcode_extraction:`` key loads as None;
        # resolve_step1a_process_dir expects a mapping.
        cfg = {**cfg, "barcode_extraction": {}}
    elif not isinstance(extraction, Mapping):
        raise ContractError(
            f"{library}: config key barcode_extraction must be a mapping, "
            f"got {type(extraction).__name__}"
        )
    process_dir = resolve_step1a_process_dir(cfg, Path(config_path), library)
    if not process_dir.is_dir():
        raise ContractError(
            f"{library}: the Step-1a process directory {process_dir} does not exist "
            "(barcode_extraction.step1a_process_template). Run GEX Step 1a for this "
            "library first, or set barcode_extraction.require_step1a_contract: false "
            "to decode without the cross-arm check"
        )
    try:
        return _layout_module().layout_from_run_definition(process_dir, cfg)
    except ValueError as error:  # LayoutError and ConfigError are ValueErrors
        raise ContractError(
            f"{library}: cannot read the Step-1a barcode contract from {process_dir} "
            f"(barcode_extraction.step1a_process_template): {error}"
        ) from error


def contract_table(layout) -> pd.DataFrame:
    """The decoding whitelist of a layout as ``bc_round, sequence, bci, wind, well``.

    One row per barcode of ``RoundWhitelist.by_sequence`` (the final decoding
    whitelist); ``bci`` is the effective bci, ``wind`` the well index
    zero-padded to the round width by the layout, ``well`` the layout's well
    label (``A1``, or ``p<P>.A1`` in a round of several plates). Sorted by
    ``(bc_round, sequence)``.
    """
    rounds, sequences, bcis, winds, wells = [], [], [], [], []
    for rnd in _LAYOUT_ROUNDS:
        for sequence, row in layout.rounds[rnd].by_sequence.items():
            rounds.append(rnd)
            sequences.append(sequence)
            bcis.append(int(row.bci))
            winds.append(layout.windzp(rnd, row.wind))
            wells.append(layout.well_label(rnd, row.wind))
    frame = pd.DataFrame(
        {
            "bc_round": pd.Series(rounds, dtype="int64"),
            "sequence": pd.Series(sequences, dtype=str),
            "bci": pd.Series(bcis, dtype="int64"),
            "wind": pd.Series(winds, dtype=str),
            "well": pd.Series(wells, dtype=str),
        },
        columns=list(CONTRACT_TABLE_COLUMNS),
    )
    return frame.sort_values(["bc_round", "sequence"]).reset_index(drop=True)


def round1_winds_sha256(winds) -> str:
    """SHA-256 stamp of a set of Round-1 well indices (DESIGN.md section 7.7).

    Canonical JSON of the sorted integer list, so both arms stamp the same
    namespace with the same value.
    """
    payload = json.dumps(sorted(int(value) for value in winds), separators=(",", ":"))
    return _sha256_bytes(payload.encode("ascii"))


def _structure_spans(layout) -> tuple:
    structure = layout.read_structure
    return (tuple(structure.umi),) + tuple(
        tuple(structure.rounds[rnd]) for rnd in _LAYOUT_ROUNDS
    )


def _structure_decoding_form(layout) -> tuple:
    structure = layout.read_structure
    return _structure_spans(layout) + tuple(
        (tuple(linker.span), linker.sequence) for linker in structure.linkers
    )


def _round_mapping(layout, rnd: int) -> dict[str, tuple[int, int]]:
    return {
        sequence: (int(row.bci), int(row.wind))
        for sequence, row in layout.rounds[rnd].by_sequence.items()
    }


def validate_step2_layout_contract(
    step2_layout,
    step1a_layout,
    *,
    raise_on_mismatch: bool = True,
) -> pd.DataFrame:
    """Parity rows between the Step-2 layout and the GEX Step-1a layout (check A8).

    DESIGN.md section 9 pins this as ``validate_step2_contract(step2_layout,
    step1a_layout)``; that name is an alias of this function. gRNA Step 2
    calls it by this name.

    One row per round with the columns of the Parse-era parity CSV
    (``LAYOUT_PARITY_COLUMNS``). "canonical" is Step 1a, "runtime" is Step 2.
    ``kit_match`` means whitelist-identity match and ``chemistry_match``
    read-structure match (UMI, barcode windows and linkers). For a Parse-made
    (legacy) Step 1a the reduced comparison applies: per-round
    ``{sequence -> (bci, wind)}``, the UMI and barcode spans, and the allowed
    Round-1 wells; ``kit_match`` is then the per-round mapping match.
    ``contract_sha256`` is the Step-1a ``whitelist_identity``.

    With ``raise_on_mismatch`` (the default) a :class:`ContractError` is raised
    when any required column is false or when the allowed Round-1 wells
    (``layout.allowed_round1_winds()``, the union of the sample wells) differ.
    """
    library = step2_layout.library
    legacy = bool(step1a_layout.legacy)
    identity_match = step2_layout.whitelist_identity == step1a_layout.whitelist_identity
    structure_match = _structure_decoding_form(step2_layout) == _structure_decoding_form(
        step1a_layout
    )
    spans_match = _structure_spans(step2_layout) == _structure_spans(step1a_layout)
    allowed_step1a = step1a_layout.allowed_round1_winds()
    allowed_step2 = step2_layout.allowed_round1_winds()
    rows = []
    for rnd in _LAYOUT_ROUNDS:
        expected = _round_mapping(step1a_layout, rnd)
        observed = _round_mapping(step2_layout, rnd)
        shared = expected.keys() & observed.keys()
        canonical_only = expected.keys() - observed.keys()
        runtime_only = observed.keys() - expected.keys()
        bci_matches = sum(expected[s][0] == observed[s][0] for s in shared)
        wind_matches = sum(expected[s][1] == observed[s][1] for s in shared)
        shared_mapping = bci_matches == len(shared) and wind_matches == len(shared)
        sequence_match = not canonical_only and not runtime_only
        rows.append(
            {
                "sublibrary": library,
                "contract_stage": LAYOUT_CONTRACT_STAGE,
                "bc_round": rnd,
                "canonical_sequences": len(expected),
                "runtime_sequences": len(observed),
                "shared_sequences": len(shared),
                "canonical_only_sequences": len(canonical_only),
                "runtime_only_sequences": len(runtime_only),
                "sequence_set_match": sequence_match,
                "canonical_subset_match": not canonical_only and shared_mapping,
                "shared_bci_mapping_matches": int(bci_matches),
                "shared_wind_mapping_matches": int(wind_matches),
                "sequence_mapping_match": sequence_match and shared_mapping,
                "kit_match": identity_match,
                "chemistry_match": structure_match,
                "amplicon_coordinate_match": spans_match,
                "allowed_bc1_wells": len(allowed_step1a),
                "allowed_bc1_winds": len(allowed_step1a),
                "contract_sha256": step1a_layout.whitelist_identity,
            }
        )
    frame = pd.DataFrame(rows, columns=list(LAYOUT_PARITY_COLUMNS))
    for column in (
        "sequence_set_match",
        "canonical_subset_match",
        "sequence_mapping_match",
        "kit_match",
        "chemistry_match",
        "amplicon_coordinate_match",
    ):
        frame[column] = frame[column].astype(bool)
    if legacy:
        # Reduced comparison: the whitelist identity of a Parse-made directory
        # is compared through the per-round maps instead.
        frame["kit_match"] = pd.Series(
            [bool(frame["sequence_mapping_match"].all())] * len(frame), dtype=bool
        )
        required = ["sequence_set_match", "sequence_mapping_match", "amplicon_coordinate_match"]
    else:
        required = [
            "sequence_set_match",
            "sequence_mapping_match",
            "kit_match",
            "chemistry_match",
            "amplicon_coordinate_match",
        ]
    if not raise_on_mismatch:
        return frame
    problems = []
    failing = frame.loc[~frame[required].all(axis=1), ["bc_round"] + required]
    if len(failing):
        problems.append(f"per-round checks failed: {failing.to_dict('records')}")
    if allowed_step1a != allowed_step2:
        only_1a = sorted(allowed_step1a - allowed_step2)
        only_2 = sorted(allowed_step2 - allowed_step1a)
        problems.append(
            "the allowed Round-1 wells differ (sample wells of Step 1a "
            f"{len(allowed_step1a)}, of the Step-2 config {len(allowed_step2)}; "
            f"only in Step 1a: {_well_labels(step1a_layout, only_1a)}; "
            f"only in Step 2: {_well_labels(step2_layout, only_2)})"
        )
    if problems:
        vintage = "Parse-made (legacy)" if legacy else "native"
        raise ContractError(
            f"{library}: Step-2 barcode contract mismatch against the {vintage} GEX "
            f"Step-1a layout (check A8): " + "; ".join(problems) + ". Both arms must "
            "decode with the same barcode_layout (sets, read structure, samples); "
            "fix the config or re-run GEX Step 1a for this library"
        )
    return frame


def _well_labels(layout, winds) -> list[str]:
    labels = []
    for wind in winds:
        try:
            labels.append(layout.well_label(1, wind))
        except ValueError:
            labels.append(str(wind))
    return labels


# The name DESIGN.md section 9 pins. The v2 Parse-runtime function of this name
# was removed in v3; this alias takes two layouts.
validate_step2_contract = validate_step2_layout_contract
