#!/usr/bin/env python3
"""Lightweight Step-1a/Step-2 barcode rejection audit.

The audit reads deterministic R2 windows and writes aggregate counts only.
It never persists read identifiers, sequences, or complete cell barcodes.

Barcode whitelists, read structure and the Round-1 namespace come from the
native barcode layout (``scripts/barcode_layout.py``): the "Step1a" whitelist
is the layout GEX Step 1a was made with (``barcode_contract.load_layout_contract``,
native or Parse-made process directory), the "Step2_runtime" whitelist the
layout of the config (``barcode_layout.load_layout``), which is what gRNA
Step 2 decodes with. No Parse module or Parse barcode directory is read.

The module also holds the layout helpers shared by the other barcode QC
scripts (``AuditWhitelist``, ``audit_whitelist``, ``layout_amplicon``,
``config_layout``, ``layout_labels``).
"""

from __future__ import annotations

import argparse
import gzip
import json
import math
import os
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Mapping, Sequence

import numpy as np
import pandas as pd
import yaml

# Sibling imports (DESIGN.md section 14, rule 10): the package name first, the
# bare name only when the sibling itself is what is missing.
try:
    import scripts.barcode_contract as barcode_contract
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.barcode_contract"):
        raise
    import barcode_contract
try:
    import scripts.barcode_layout as barcode_layout
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.barcode_layout"):
        raise
    import barcode_layout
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
try:
    from scripts.qc_gex_grna_contamination import PilotBarcodeCorrector
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.qc_gex_grna_contamination"):
        raise
    from qc_gex_grna_contamination import PilotBarcodeCorrector


DEFAULT_WINDOWS = ((0, 200_000), (3_000_000, 4_000_000))
FAILURE_ORDER = (
    "valid_native",
    "too_short",
    "ambiguous_bases",
    "no_whitelist_neighbor_d2",
    "ambiguous_nearest_whitelist",
    "unique_only_beyond_native_distance",
    "unsupported_corrected_combination",
    "outside_allowed_bc1_namespace",
    "unclassified_rejection",
)
FORBIDDEN_PUBLISHED_COLUMNS = {
    "read_id",
    "sequence",
    "r2_seq",
    "barcode_sequence",
    "bc_wells",
    "cell_barcode",
}


def parse_windows(value: str | Sequence[Sequence[int]]) -> tuple[tuple[int, int], ...]:
    if not isinstance(value, str):
        windows = tuple((int(start), int(end)) for start, end in value)
    else:
        parsed = []
        for item in value.split(","):
            start, separator, end = item.strip().partition(":")
            if not separator:
                raise ValueError(f"Window must be START:END, got {item!r}")
            parsed.append((int(start.replace("_", "")), int(end.replace("_", ""))))
        windows = tuple(parsed)
    if not windows or any(start < 0 or end <= start for start, end in windows):
        raise ValueError("Windows must satisfy 0 <= START < END")
    if tuple(sorted(windows)) != windows:
        raise ValueError("Windows must be sorted")
    for left, right in zip(windows, windows[1:]):
        if left[1] > right[0]:
            raise ValueError("Windows must not overlap")
    return windows


def resolve_output_dir(config_path: Path, cfg: Mapping, override: str | None) -> Path:
    if override:
        return Path(override).resolve()
    configured = Path(str(cfg["paths"]["output_dir"]))
    if configured.exists():
        return configured.resolve()
    portable = config_path.resolve().parent / "output"
    if portable.exists():
        return portable
    raise FileNotFoundError("Cannot resolve pipeline output directory")


@dataclass(frozen=True)
class AuditWhitelist:
    """The barcode whitelist of one layout, in the form the QC replica decoder uses.

    ``barcode_table`` has the columns of ``barcode_contract.contract_table``
    (``bc_round, sequence, bci, wind, well``) plus ``stype``, one row per
    barcode of the decoding whitelist (``RoundWhitelist.by_sequence``).
    ``amplicon_sequence`` spells the read structure in Parse's amplicon
    notation (``N`` UMI, ``1``/``2``/``3`` barcode rounds, linker sequences),
    which ``PilotBarcodeCorrector`` slices. ``barcode_spans`` is
    ``(umi, bc1, bc2, bc3)`` as 0-based half-open spans on the barcode read.
    ``sample_wells`` are the Round-1 well labels of the samples;
    ``allowed_bc1_winds`` the Round-1 well indices whose reads are kept
    (sample wells plus declared excluded wells, ``layout.kept_round1_winds()``),
    as integers. ``artifact_sha256`` is the layout's ``whitelist_identity``.
    ``kit`` and ``chemistry`` are labels from :func:`layout_labels`.
    """

    library: str
    kit: str
    chemistry: object
    barcode_table: pd.DataFrame
    sample_wells: tuple[str, ...]
    allowed_bc1_winds: frozenset[int]
    amplicon_sequence: str
    barcode_spans: tuple[tuple[int, int], ...]
    artifact_sha256: str


def layout_amplicon(layout) -> str:
    """The read structure of ``layout`` in Parse's amplicon notation.

    ``N`` marks the UMI, ``1``/``2``/``3`` the barcode rounds, linkers carry
    their sequence and any other position is ``.``. For the ``v3`` and ``v2``
    presets this is the amplicon Parse 1.6.4 defines for chemistry 3 and 1/2.
    """
    structure = layout.read_structure
    symbols = ["."] * int(structure.length)
    start, end = structure.umi
    symbols[start:end] = "N" * (end - start)
    for rnd in (1, 2, 3):
        start, end = structure.rounds[rnd]
        symbols[start:end] = str(rnd) * (end - start)
    for linker in structure.linkers:
        start, end = linker.span
        symbols[start:end] = linker.sequence
    return "".join(symbols)


def layout_spans(layout) -> tuple[tuple[int, int], ...]:
    """``(umi, bc1, bc2, bc3)`` spans of the barcode read."""
    structure = layout.read_structure
    return (tuple(structure.umi),) + tuple(
        tuple(structure.rounds[rnd]) for rnd in (1, 2, 3)
    )


def layout_labels(cfg: Mapping, config_path=None, layout=None) -> tuple[str, object]:
    """``(kit, chemistry)`` labels for reports of a config.

    A legacy config (``splitpipe.kit``/``chemistry``/``sample_wells``) gives its
    normalised kit name and chemistry number, as the Parse-era products did. A
    ``barcode_layout`` config has no kit: the labels are ``"barcode_layout"``
    and the read-structure name.
    """
    translated = pipeline_config.translate_legacy(cfg, config_path)
    legacy = translated[pipeline_config.TRANSLATION_KEY]["layout"]
    if legacy is not None:
        return str(legacy["kit"]), int(legacy["chemistry"])
    name = layout.read_structure.name if layout is not None else None
    return "barcode_layout", name


def legacy_sample_well_spec(cfg: Mapping, config_path=None, library: str | None = None) -> str | None:
    """Sample wells of a legacy config as reports should print them, else ``None``.

    The raw ``splitpipe.sample_wells`` text (``'A1-B12'``) when it is what the
    library samples. A library whose ``excluded_round1_wells`` remove wells
    from that range (DESIGN.md section 18.1) samples the translated explicit
    well list instead (``'A2,A3,...,B12'``), which is returned. ``library``
    names the library (its ``sublibrary_name``); without it the answer is the
    one every library of the config shares, and ``None`` when the libraries
    differ, since no single text would describe them all. ``None`` for a
    ``barcode_layout`` config.
    """
    translated = pipeline_config.translate_legacy(cfg, config_path)
    legacy = translated[pipeline_config.TRANSLATION_KEY]["layout"]
    if legacy is None:
        return None
    raw = str(legacy["sample_wells"])
    full = ",".join(
        well if plate == 1 else f"p{plate}.{well}"
        for plate, well in barcode_layout.parse_legacy_wells(raw)
    )
    specs = {}
    for entry in translated.get("libraries") or []:
        (own,) = entry["samples"].values()
        specs[str(entry.get("sublibrary_name"))] = raw if str(own) == full else str(own)
    if library is not None:
        if str(library) not in specs:
            raise KeyError(f"library {library!r} is not in the config's libraries")
        return specs[str(library)]
    distinct = set(specs.values())
    if not distinct:
        return raw
    return distinct.pop() if len(distinct) == 1 else None


def audit_whitelist(layout, *, kit: str = "", chemistry: object = None) -> AuditWhitelist:
    """Build the :class:`AuditWhitelist` of a ``barcode_layout.BarcodeLayout``."""
    table = barcode_contract.contract_table(layout)
    stypes = {
        (rnd, sequence): row.stype
        for rnd in (1, 2, 3)
        for sequence, row in layout.rounds[rnd].by_sequence.items()
    }
    table["stype"] = pd.Series(
        [stypes[(rnd, seq)] for rnd, seq in zip(table["bc_round"], table["sequence"])],
        dtype=object,
        index=table.index,
    )
    sample_winds = sorted(layout.allowed_round1_winds())
    return AuditWhitelist(
        library=layout.library,
        kit=str(kit),
        chemistry=chemistry,
        barcode_table=table,
        sample_wells=tuple(layout.well_label(1, wind) for wind in sample_winds),
        allowed_bc1_winds=frozenset(int(wind) for wind in layout.kept_round1_winds()),
        amplicon_sequence=layout_amplicon(layout),
        barcode_spans=layout_spans(layout),
        artifact_sha256=str(layout.whitelist_identity),
    )


def config_layout(cfg: Mapping, config_path, library: str):
    """The layout of ``library`` from the config (quiet; errors name the key)."""
    return barcode_layout.load_layout(cfg, config_path, library, quiet=True)


def load_audit_config(config_path: Path) -> dict:
    """Read and validate a pipeline config (``pipeline_config.load_config``)."""
    return pipeline_config.load_config(config_path)


def in_bc1_namespace(wind, allowed_winds) -> bool:
    """True when the Round-1 well index ``wind`` (int or digit string) is allowed."""
    return int(wind) in {int(value) for value in allowed_winds}


def resolve_r2_paths(
    cfg: Mapping, library: str, arm: str, config_path=None
) -> list[Path]:
    """Barcode-read (R2) FASTQs of one library and arm (``GEX`` or ``gRNA``).

    Resolved through ``fastq_inputs.resolve_fastq_pairs`` (DESIGN.md section
    4.6), in the order the pipeline uses; errors name the config key.
    """
    arm_key = {"GEX": "gex", "gRNA": "grna"}.get(arm)
    if arm_key is None:
        raise ValueError(f"arm must be GEX or gRNA, got {arm!r}")
    pairs = fastq_inputs.resolve_fastq_pairs(
        cfg, library, arm_key, config_path=None if config_path is None else str(config_path)
    )
    if not pairs:
        raise FileNotFoundError(f"{library} {arm}: no FASTQ pairs resolved")
    return [Path(pair.r2) for pair in pairs]


def read_r2_windows(
    paths: Sequence[Path],
    windows: Sequence[tuple[int, int]],
) -> list[tuple[str, str, str]]:
    """Read selected windows from a logical concatenation of R2 FASTQs."""
    result = []
    logical_index = 0
    window_index = 0
    final_end = windows[-1][1]
    for path in paths:
        if logical_index >= final_end:
            break
        opener = gzip.open if str(path).endswith(".gz") else open
        with opener(path, "rt") as handle:
            while logical_index < final_end:
                header = handle.readline()
                if not header:
                    break
                sequence = handle.readline().rstrip("\r\n").upper()
                plus = handle.readline()
                quality = handle.readline().rstrip("\r\n")
                if not sequence or not plus or not quality:
                    raise ValueError(f"Truncated FASTQ record in {path}")
                while (
                    window_index < len(windows)
                    and logical_index >= windows[window_index][1]
                ):
                    window_index += 1
                if window_index >= len(windows):
                    return result
                start, end = windows[window_index]
                if start <= logical_index < end:
                    result.append((f"{start}:{end}", sequence, quality))
                logical_index += 1
    expected = sum(end - start for start, end in windows)
    if len(result) != expected:
        raise ValueError(
            f"Requested {expected:,} R2 records but recovered {len(result):,}"
        )
    return result


def _calibration_counts(
    corrector: PilotBarcodeCorrector,
    records: Iterable[tuple[str, str, str]],
    window: str,
) -> Counter:
    counts = Counter()
    for record_window, sequence, _quality in records:
        if record_window != window:
            continue
        umi, bc1, bc2, bc3 = corrector.raw_parts(sequence)
        if (
            umi
            and bc1 in corrector.sequences_by_round[1]
            and bc2 in corrector.sequences_by_round[2]
            and bc3 in corrector.sequences_by_round[3]
        ):
            counts[(bc1, bc2, bc3)] += 1
    return counts


def _calibration_threshold(
    counts: Mapping[tuple[str, str, str], int],
    perfect_fraction: float = 0.92,
) -> int:
    if not counts:
        return 5
    ordered = sorted(counts.values(), reverse=True)
    total = sum(ordered)
    cumulative = 0
    best_value = ordered[-1]
    best_delta = float("inf")
    for value in ordered:
        cumulative += value
        delta = abs(cumulative / total - perfect_fraction)
        if delta < best_delta:
            best_delta = delta
            best_value = value
    return max(5, int(best_value))


def make_policy_corrector(
    contract: AuditWhitelist,
    maximum_edits: int,
    calibration_counts: Mapping[tuple[str, str, str], int],
    barcode_table: pd.DataFrame | None = None,
) -> PilotBarcodeCorrector:
    corrector = PilotBarcodeCorrector(
        contract.barcode_table if barcode_table is None else barcode_table,
        contract.amplicon_sequence,
        max_mismatches=maximum_edits,
        perfect_cell_fraction=0.92,
    )
    corrector.perfect_combination_counts = Counter(calibration_counts)
    corrector.perfect_count_threshold = _calibration_threshold(calibration_counts)
    return corrector


def _raw_parts_and_matches(corrector: PilotBarcodeCorrector, sequence: str):
    umi, raw1, raw2, raw3 = corrector.raw_parts(sequence)
    raw_parts = (raw1, raw2, raw3)
    matches = []
    for round_number, raw in enumerate(raw_parts, start=1):
        distance, candidates = corrector.index_by_round[round_number].match(
            raw, max_dist=2
        )
        matches.append((distance, candidates))
    return umi, raw_parts, matches


def classify_native_read(
    sequence: str,
    corrector: PilotBarcodeCorrector,
    native_maximum_edits: int,
    allowed_bc1_winds: Iterable[int],
    diagnostic_corrector: PilotBarcodeCorrector | None = None,
) -> dict:
    if len(sequence) < len(corrector.amplicon):
        return {"category": "too_short", "failed_round": 0}
    diagnostic_corrector = diagnostic_corrector or corrector
    umi, raw_parts, matches = _raw_parts_and_matches(
        diagnostic_corrector, sequence
    )
    if "N" in "".join(raw_parts):
        failed = next(
            (index for index, value in enumerate(raw_parts, start=1) if "N" in value),
            0,
        )
        return {"category": "ambiguous_bases", "failed_round": failed}

    call = corrector.call(sequence)
    if call.valid:
        bc1_wind = call.cell.split("_")[0]
        if not in_bc1_namespace(bc1_wind, allowed_bc1_winds):
            return {
                "category": "outside_allowed_bc1_namespace",
                "failed_round": 1,
                "bc1_wind": bc1_wind,
            }
        return {
            "category": "valid_native",
            "failed_round": 0,
            "bc1_wind": bc1_wind,
        }

    for round_number, (distance, candidates) in enumerate(matches, start=1):
        if distance is None or not candidates:
            return {
                "category": "no_whitelist_neighbor_d2",
                "failed_round": round_number,
            }
    for round_number, (_distance, candidates) in enumerate(matches, start=1):
        if len(candidates) > 1:
            return {
                "category": "ambiguous_nearest_whitelist",
                "failed_round": round_number,
            }
    maximum_observed = max(int(distance) for distance, _ in matches)
    if maximum_observed > native_maximum_edits:
        return {
            "category": "unique_only_beyond_native_distance",
            "failed_round": next(
                index
                for index, (distance, _candidates) in enumerate(matches, start=1)
                if int(distance) == maximum_observed
            ),
        }
    return {
        "category": "unsupported_corrected_combination",
        "failed_round": 0,
    }


def _quality_update(
    counter: Counter,
    arm: str,
    category: str,
    corrector: PilotBarcodeCorrector,
    sequence: str,
    quality: str,
) -> None:
    for symbol, label in (("N", "UMI"), ("1", "BC1"), ("2", "BC2"), ("3", "BC3")):
        start, end = corrector.spans[symbol]
        observed_sequence = sequence[start:end]
        observed_quality = quality[start:end]
        scores = [ord(value) - 33 for value in observed_quality]
        key = (arm, category, label)
        counter[(key, "reads")] += 1
        counter[(key, "bases")] += len(scores)
        counter[(key, "quality_sum")] += sum(scores)
        counter[(key, "q30_bases")] += sum(value >= 30 for value in scores)
        counter[(key, "n_bases")] += observed_sequence.count("N")


def _error_updates(
    counter: Counter,
    arm: str,
    corrector: PilotBarcodeCorrector,
    sequence: str,
) -> None:
    _umi, raw_parts, matches = _raw_parts_and_matches(corrector, sequence)
    for round_number, (raw, (distance, candidates)) in enumerate(
        zip(raw_parts, matches), start=1
    ):
        if distance is None or len(candidates) != 1:
            continue
        reference = next(iter(candidates))
        for position, (observed, expected) in enumerate(zip(raw, reference), start=1):
            if observed != expected:
                counter[(arm, round_number, position, observed, expected)] += 1


def _policy_acceptance(
    sequence: str,
    corrector: PilotBarcodeCorrector,
    allowed_winds: Iterable[int],
) -> tuple[bool, bool, str]:
    call = corrector.call(sequence)
    if not call.valid:
        return False, False, ""
    wind = call.cell.split("_")[0]
    return True, in_bc1_namespace(wind, allowed_winds), wind


def load_full_run_validity(output_dir: Path, library: str, arm: str) -> tuple[int, int]:
    if arm == "GEX":
        frame = pd.read_csv(
            output_dir / f"gex_{library}" / "process" / "pre_align_stats.csv"
        )
        values = dict(zip(frame["statistic"], frame["value"]))
        return int(float(values["number_of_reads"])), int(
            float(values["reads_valid_barcode"])
        )
    path = output_dir / "grna_barcodes" / f"{library}_extraction_stats.yaml"
    payload = yaml.safe_load(path.read_text())
    payload = payload.get(library, payload)
    return int(payload["total_reads"]), int(payload["reads_valid_barcode"])


def audit_library(
    config_path: Path,
    output_dir: Path,
    work_dir: Path,
    library: str,
    windows: Sequence[tuple[int, int]] = DEFAULT_WINDOWS,
) -> Path:
    cfg = load_audit_config(config_path)
    step2_layout = config_layout(cfg, config_path, library)
    step1a_layout = barcode_contract.load_layout_contract(cfg, config_path, library)
    kit, chemistry = layout_labels(cfg, config_path, step2_layout)
    contract = audit_whitelist(step1a_layout, kit=kit, chemistry=chemistry)
    parity = barcode_contract.validate_step2_layout_contract(
        step2_layout, step1a_layout, raise_on_mismatch=False
    )
    # The audit replays Step 2 on a sample; its parity rows keep the stage label
    # of the Parse-era audit products.
    parity["contract_stage"] = pd.Series(
        ["pilot_step2_runtime"] * len(parity), dtype=object, index=parity.index
    )
    whitelist_tables = {
        "Step1a": contract.barcode_table,
        "Step2_runtime": audit_whitelist(step2_layout).barcode_table,
    }

    records = {
        arm: read_r2_windows(
            resolve_r2_paths(cfg, library, arm, config_path=config_path), windows
        )
        for arm in ("GEX", "gRNA")
    }
    window_names = [f"{start}:{end}" for start, end in windows]
    gex_calibration_window = window_names[-1]
    grna_calibration_window = window_names[0]
    bases = {
        source: make_policy_corrector(
            contract, 2, {}, barcode_table=barcode_table
        )
        for source, barcode_table in whitelist_tables.items()
    }
    calibrations = {
        "GEX": _calibration_counts(
            bases["Step1a"], records["GEX"], gex_calibration_window
        ),
        "gRNA": _calibration_counts(
            bases["Step2_runtime"], records["gRNA"], grna_calibration_window
        ),
    }
    correctors = {
        (whitelist_source, calibration_source, maximum): make_policy_corrector(
            contract,
            maximum,
            calibrations[calibration_source],
            barcode_table=whitelist_tables[whitelist_source],
        )
        for whitelist_source in ("Step1a", "Step2_runtime")
        for calibration_source in ("GEX", "gRNA")
        for maximum in (0, 1, 2)
    }

    summary_counts = Counter()
    failure_round_counts = Counter()
    quality_counts = Counter()
    error_counts = Counter()
    policy_counts = Counter()
    well_counts = Counter()
    for arm, arm_records in records.items():
        native_calibration = arm
        native_whitelist = "Step1a" if arm == "GEX" else "Step2_runtime"
        native_maximum = 2 if arm == "GEX" else 1
        native = correctors[
            (native_whitelist, native_calibration, native_maximum)
        ]
        for window, sequence, quality in arm_records:
            classification = classify_native_read(
                sequence,
                native,
                native_maximum,
                contract.allowed_bc1_winds,
                diagnostic_corrector=correctors[
                    (native_whitelist, native_calibration, 2)
                ],
            )
            category = classification["category"]
            summary_counts[(arm, window, category)] += 1
            failure_round_counts[
                (arm, category, int(classification.get("failed_round", 0)))
            ] += 1
            _quality_update(
                quality_counts, arm, category, native, sequence, quality
            )
            if category != "valid_native":
                _error_updates(
                    error_counts,
                    arm,
                    correctors[(native_whitelist, native_calibration, 2)],
                    sequence,
                )

            for whitelist_source in ("Step1a", "Step2_runtime"):
                for calibration_source in ("GEX", "gRNA"):
                    for maximum in (0, 1, 2):
                        before, after, wind = _policy_acceptance(
                            sequence,
                            correctors[
                                (
                                    whitelist_source,
                                    calibration_source,
                                    maximum,
                                )
                            ],
                            contract.allowed_bc1_winds,
                        )
                        policy_counts[
                            (
                                arm,
                                whitelist_source,
                                calibration_source,
                                maximum,
                                False,
                            )
                        ] += int(before)
                        policy_counts[
                            (
                                arm,
                                whitelist_source,
                                calibration_source,
                                maximum,
                                True,
                            )
                        ] += int(after)
                        if (
                            whitelist_source == native_whitelist
                            and calibration_source == native_calibration
                            and maximum == native_maximum
                            and before
                        ):
                            well_counts[
                                (
                                    arm,
                                    str(wind).zfill(2),
                                    in_bc1_namespace(
                                        wind, contract.allowed_bc1_winds
                                    ),
                                )
                            ] += 1

    task_dir = work_dir / "barcode_rejection" / library
    task_dir.mkdir(parents=True, exist_ok=True)
    parity.to_csv(task_dir / "barcode_contract_parity.csv", index=False)

    summary_rows = []
    for (arm, window, category), count in sorted(summary_counts.items()):
        total = sum(
            value
            for (a, w, _category), value in summary_counts.items()
            if a == arm and w == window
        )
        full_total, full_valid = load_full_run_validity(
            output_dir, library, arm
        )
        native_sample_valid = sum(
            value
            for (a, w, c), value in summary_counts.items()
            if a == arm and w == window and c == "valid_native"
        )
        sample_fraction = native_sample_valid / total
        full_fraction = full_valid / full_total
        summary_rows.append(
            {
                "sublibrary": library,
                "arm": arm,
                "window": window,
                "category": category,
                "read_count": count,
                "window_read_count": total,
                "fraction": count / total,
                "sample_native_valid_fraction": sample_fraction,
                "full_run_native_valid_fraction": full_fraction,
                "sample_minus_full_percentage_points": 100
                * (sample_fraction - full_fraction),
                "replay_warning_over_3pp": abs(sample_fraction - full_fraction)
                > 0.03,
            }
        )
    pd.DataFrame(summary_rows).to_csv(
        task_dir / "barcode_rejection_summary.csv", index=False
    )

    pd.DataFrame(
        [
            {
                "sublibrary": library,
                "arm": arm,
                "category": category,
                "failed_round": round_number,
                "read_count": count,
            }
            for (arm, category, round_number), count in sorted(
                failure_round_counts.items()
            )
        ]
    ).to_csv(task_dir / "barcode_failure_by_round.csv", index=False)

    quality_rows = []
    for key in sorted(
        {base_key for base_key, _measure in quality_counts}
    ):
        arm, category, segment = key
        reads = quality_counts[(key, "reads")]
        bases = quality_counts[(key, "bases")]
        quality_rows.append(
            {
                "sublibrary": library,
                "arm": arm,
                "category": category,
                "segment": segment,
                "reads": reads,
                "bases": bases,
                "mean_phred": quality_counts[(key, "quality_sum")] / max(1, bases),
                "q30_fraction": quality_counts[(key, "q30_bases")] / max(1, bases),
                "n_fraction": quality_counts[(key, "n_bases")] / max(1, bases),
            }
        )
    pd.DataFrame(quality_rows).to_csv(
        task_dir / "barcode_quality_by_status.csv", index=False
    )

    total_by_arm = {arm: len(records[arm]) for arm in ("GEX", "gRNA")}
    policy_rows = []
    for (
        arm,
        whitelist_source,
        calibration,
        maximum,
        enforce_namespace,
    ), accepted in sorted(
        policy_counts.items()
    ):
        total = total_by_arm[arm]
        policy_rows.append(
            {
                "sublibrary": library,
                "input_arm": arm,
                "whitelist_source": whitelist_source,
                "calibration_arm": calibration,
                "maximum_edit_distance": maximum,
                "namespace_enforced": enforce_namespace,
                "accepted_reads": accepted,
                "sampled_reads": total,
                "accepted_fraction": accepted / total,
                "calibration_exact_triples": sum(calibrations[calibration].values()),
                "calibration_supported_combinations": len(calibrations[calibration]),
                "combination_count_threshold": _calibration_threshold(
                    calibrations[calibration]
                ),
            }
        )
    pd.DataFrame(policy_rows).to_csv(
        task_dir / "barcode_policy_grid.csv", index=False
    )

    pd.DataFrame(
        [
            {
                "sublibrary": library,
                "input_arm": arm,
                "whitelist_source": whitelist_source,
                "calibration_arm": calibration,
                "maximum_edit_distance": maximum,
                "accepted_fraction": accepted
                / total_by_arm[arm],
            }
            for (
                arm,
                whitelist_source,
                calibration,
                maximum,
                enforce_namespace,
            ), accepted in sorted(policy_counts.items())
            if enforce_namespace
        ]
    ).to_csv(task_dir / "barcode_calibration_transfer.csv", index=False)

    pd.DataFrame(
        [
            {
                "sublibrary": library,
                "arm": arm,
                "bc1_wind": wind,
                "in_allowed_namespace": in_namespace,
                "read_count": count,
            }
            for (arm, wind, in_namespace), count in sorted(well_counts.items())
        ]
    ).to_csv(task_dir / "barcode_well_balance.csv", index=False)

    pd.DataFrame(
        [
            {
                "sublibrary": library,
                "arm": arm,
                "bc_round": round_number,
                "barcode_position": position,
                "observed_base": observed,
                "expected_base": expected,
                "read_count": count,
            }
            for (
                arm,
                round_number,
                position,
                observed,
                expected,
            ), count in sorted(error_counts.items())
        ]
    ).to_csv(task_dir / "barcode_error_spectrum.csv", index=False)

    manifest = {
        "schema_version": 1,
        "sublibrary": library,
        "windows": [list(value) for value in windows],
        "records_per_arm": total_by_arm,
        "contract_sha256": contract.artifact_sha256,
        "allowed_bc1_winds": len(contract.allowed_bc1_winds),
        "contains_read_identifiers_or_sequences": False,
    }
    (task_dir / "manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n"
    )
    return task_dir


def _assert_public_privacy(frame: pd.DataFrame, name: str) -> None:
    forbidden = FORBIDDEN_PUBLISHED_COLUMNS.intersection(frame.columns)
    if forbidden:
        raise AssertionError(f"{name} exposes forbidden columns: {sorted(forbidden)}")


def _make_plots(report_dir: Path, summary: pd.DataFrame, policy: pd.DataFrame) -> None:
    mpl_cache = Path(
        os.environ.setdefault(
            "MPLCONFIGDIR", "/tmp/csm_barcode_rejection_qc_mplcache"
        )
    )
    mpl_cache.mkdir(parents=True, exist_ok=True)
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plot_dir = report_dir / "plots"
    plot_dir.mkdir(parents=True, exist_ok=True)
    combined = (
        summary.groupby(["arm", "category"], as_index=False)["read_count"].sum()
    )
    combined["fraction"] = combined["read_count"] / combined.groupby("arm")[
        "read_count"
    ].transform("sum")
    pivot = combined.pivot(index="category", columns="arm", values="fraction").fillna(0)
    pivot = pivot.reindex([value for value in FAILURE_ORDER if value in pivot.index])
    ax = pivot.plot(kind="bar", figsize=(11, 5))
    ax.set(ylabel="Fraction of sampled reads", title="Native barcode outcomes")
    ax.tick_params(axis="x", labelrotation=35)
    ax.figure.tight_layout()
    ax.figure.savefig(plot_dir / "barcode_rejection_causes.png", dpi=180)
    plt.close(ax.figure)

    selected = policy[policy["namespace_enforced"]].copy()
    selected["policy"] = (
        selected["whitelist_source"].astype(str)
        + " whitelist, "
        + selected["calibration_arm"].astype(str)
        + " calibration, d"
        + selected["maximum_edit_distance"].astype(str)
    )
    grouped = (
        selected.groupby(["input_arm", "policy"], as_index=False)[
            "accepted_fraction"
        ].mean()
    )
    pivot = grouped.pivot(
        index="policy", columns="input_arm", values="accepted_fraction"
    )
    ax = pivot.plot(kind="bar", figsize=(11, 5))
    ax.set(ylabel="Accepted fraction", title="Harmonized barcode policy grid")
    ax.tick_params(axis="x", labelrotation=35)
    ax.figure.tight_layout()
    ax.figure.savefig(plot_dir / "barcode_policy_sensitivity.png", dpi=180)
    plt.close(ax.figure)


def aggregate(
    config_path: Path,
    work_dir: Path,
    aggregate_dir: Path,
    asset_dir: Path,
) -> dict[str, pd.DataFrame]:
    cfg = load_audit_config(config_path)
    libraries = pipeline_config.library_names(cfg)
    aggregate_dir.mkdir(parents=True, exist_ok=True)
    asset_dir.mkdir(parents=True, exist_ok=True)
    stems = (
        "barcode_contract_parity",
        "barcode_rejection_summary",
        "barcode_failure_by_round",
        "barcode_quality_by_status",
        "barcode_policy_grid",
        "barcode_calibration_transfer",
        "barcode_well_balance",
        "barcode_error_spectrum",
    )
    products = {}
    for stem in stems:
        paths = [
            work_dir / "barcode_rejection" / library / f"{stem}.csv"
            for library in libraries
        ]
        missing = [str(path) for path in paths if not path.exists()]
        if missing:
            raise FileNotFoundError(f"Missing {stem} products: {missing}")
        frame = pd.concat([pd.read_csv(path) for path in paths], ignore_index=True)
        _assert_public_privacy(frame, stem)
        frame.to_csv(aggregate_dir / f"{stem}.csv", index=False)
        products[f"{stem}.csv"] = frame
    _make_plots(
        asset_dir,
        products["barcode_rejection_summary.csv"],
        products["barcode_policy_grid.csv"],
    )
    return products


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)
    audit = subparsers.add_parser("audit")
    audit.add_argument("--config", default="config.yaml")
    audit.add_argument("--output-dir", default=None)
    audit.add_argument("--work-dir", default="output/pilot_4_sublib_audit/work")
    audit.add_argument("--library", required=True)
    audit.add_argument("--windows", default="0:200000,3000000:4000000")
    combine = subparsers.add_parser("aggregate")
    combine.add_argument("--config", default="config.yaml")
    combine.add_argument("--work-dir", default="output/pilot_4_sublib_audit/work")
    combine.add_argument(
        "--aggregate-dir",
        default="output/pilot_4_sublib_audit/barcode_rejection",
        help="Dedicated directory for detailed aggregate CSV products",
    )
    combine.add_argument(
        "--asset-dir",
        default="docs/assets/pilot_4_sublib_audit",
        help="Report asset directory; only compact plots are written here",
    )
    return parser


def main() -> None:
    args = build_parser().parse_args()
    config_path = Path(args.config).resolve()
    if args.command == "audit":
        cfg = load_audit_config(config_path)
        result = audit_library(
            config_path,
            resolve_output_dir(config_path, cfg, args.output_dir),
            Path(args.work_dir).resolve(),
            args.library,
            parse_windows(args.windows),
        )
    else:
        result = aggregate(
            config_path,
            Path(args.work_dir).resolve(),
            Path(args.aggregate_dir).resolve(),
            Path(args.asset_dir).resolve(),
        )
    print(result)


if __name__ == "__main__":
    main()
