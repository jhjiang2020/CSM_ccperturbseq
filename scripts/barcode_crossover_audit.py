#!/usr/bin/env python3
"""Paired GEX/gRNA R2 barcode-decoder crossover and linker audit."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import math
import os
import random
import sys
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Mapping, Sequence

import pandas as pd

try:
    import edlib
except ImportError:
    edlib = None

# Sibling imports (DESIGN.md section 14, rule 10). Whitelists come from the
# native barcode layout (barcode_rejection_qc helpers); no Parse module is used.
try:
    import scripts.barcode_contract as barcode_contract
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.barcode_contract"):
        raise
    import barcode_contract
try:
    import scripts.barcode_rejection_qc as barcode_qc
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.barcode_rejection_qc"):
        raise
    import barcode_rejection_qc as barcode_qc
try:
    from scripts.qc_gex_grna_contamination import (
        FixedLengthBarcodeEditIndex,
        PilotBarcodeCorrector,
    )
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.qc_gex_grna_contamination"):
        raise
    from qc_gex_grna_contamination import (
        FixedLengthBarcodeEditIndex,
        PilotBarcodeCorrector,
    )

AuditWhitelist = barcode_qc.AuditWhitelist
_calibration_threshold = barcode_qc._calibration_threshold
load_full_run_validity = barcode_qc.load_full_run_validity
make_policy_corrector = barcode_qc.make_policy_corrector
resolve_output_dir = barcode_qc.resolve_output_dir
resolve_r2_paths = barcode_qc.resolve_r2_paths


AMPLICON_LENGTH = 58
STEP1A_R2_MIN_LENGTH = 58
STEP2_R2_MIN_LENGTH = 50
STEP2_CALIBRATION = (0, 200_000)
STEP1A_CALIBRATION = (3_000_000, 4_000_000)
EVALUATION_POOL = (4_000_000, 6_000_000)
EVALUATION_READS = 500_000
L23 = "ATGAGGGGTCAG"
L12 = "TCCAACCACCTC"
LINKER_SPECS = {
    "L23": (L23, 18),
    "L12": (L12, 38),
}
ROUND_LABELS = {1: "BC1", 2: "BC2", 3: "BC3"}
# Barcode source of each decoder profile (decoder_summary.csv column and
# manifest). Products made before v3 lack the column; their step2_historical
# profile decoded the Parse runtime collection ("configured_runtime_collection").
PROFILE_BARCODE_SOURCES = {
    "step1a_native": "persisted_step1a_contract",
    "step2_historical": "config_barcode_layout",
    "step2_future_contract_aligned": "persisted_step1a_contract",
}
FORBIDDEN_PUBLIC_COLUMNS = {
    "read_id",
    "record_index",
    "sequence",
    "quality",
    "cell",
    "cell_barcode",
    "bc_wells",
    "bc_bci",
}


@dataclass(frozen=True)
class LinkerCandidate:
    start: int
    end: int
    distance: int


@dataclass(frozen=True)
class LinkerPair:
    status: str
    l23: LinkerCandidate | None = None
    l12: LinkerCandidate | None = None
    sensitivity_only: bool = False


@dataclass(frozen=True)
class DecoderProfile:
    name: str
    corrector: PilotBarcodeCorrector
    r2_min_length: int
    enforce_namespace: bool


def stable_seed(library: str, arm: str, version: str = "crossover_v1") -> int:
    payload = f"{version}\x1f{library}\x1f{arm}".encode()
    return int.from_bytes(hashlib.sha256(payload).digest()[:8], "big")


def iter_r2_records(
    paths: Sequence[Path], stop: int
) -> Iterable[tuple[int, str, str]]:
    logical_index = 0
    for path in paths:
        if logical_index >= stop:
            break
        opener = gzip.open if str(path).endswith(".gz") else open
        with opener(path, "rt") as handle:
            while logical_index < stop:
                header = handle.readline()
                if not header:
                    break
                sequence = handle.readline().rstrip("\r\n").upper()
                plus = handle.readline()
                quality = handle.readline().rstrip("\r\n")
                if not sequence or not plus or not quality:
                    raise ValueError(f"Truncated FASTQ record in {path}")
                yield logical_index, sequence, quality
                logical_index += 1
    if logical_index < stop:
        raise ValueError(f"Only recovered {logical_index:,} records; need {stop:,}")


def exact_combo(
    corrector: PilotBarcodeCorrector, sequence: str
) -> tuple[str, str, str] | None:
    _umi, bc1, bc2, bc3 = corrector.raw_parts(sequence)
    if (
        bc1 in corrector.sequences_by_round[1]
        and bc2 in corrector.sequences_by_round[2]
        and bc3 in corrector.sequences_by_round[3]
    ):
        return bc1, bc2, bc3
    return None


def collect_sample_and_calibration(
    paths: Sequence[Path],
    library: str,
    arm: str,
    calibration_correctors: Mapping[str, PilotBarcodeCorrector],
    evaluation_reads: int = EVALUATION_READS,
    evaluation_pool: tuple[int, int] = EVALUATION_POOL,
) -> tuple[
    list[tuple[str, str]],
    dict[str, Counter],
    dict,
]:
    if evaluation_reads <= 0:
        raise ValueError("evaluation_reads must be positive")
    pool_start, pool_end = evaluation_pool
    if pool_start < 0 or pool_end <= pool_start:
        raise ValueError("invalid evaluation pool")
    if evaluation_reads > pool_end - pool_start:
        raise ValueError("evaluation sample exceeds evaluation pool")
    calibration_window = (
        STEP1A_CALIBRATION if arm == "GEX" else STEP2_CALIBRATION
    )
    cal_start, cal_end = calibration_window
    if max(cal_start, pool_start) < min(cal_end, pool_end):
        raise ValueError("calibration and evaluation windows overlap")

    rng = random.Random(stable_seed(library, arm))
    reservoir: list[tuple[int, str, str]] = []
    seen = 0
    calibration_counts = {
        name: Counter() for name in calibration_correctors
    }
    for index, sequence, quality in iter_r2_records(paths, pool_end):
        if cal_start <= index < cal_end:
            for name, corrector in calibration_correctors.items():
                combination = exact_combo(corrector, sequence)
                if combination is not None:
                    calibration_counts[name][combination] += 1
        if pool_start <= index < pool_end:
            seen += 1
            record = (index, sequence, quality)
            if len(reservoir) < evaluation_reads:
                reservoir.append(record)
            else:
                replace = rng.randrange(seen)
                if replace < evaluation_reads:
                    reservoir[replace] = record
    if seen != pool_end - pool_start:
        raise AssertionError(f"Evaluation pool has {seen:,} reads")
    if len(reservoir) != evaluation_reads:
        raise AssertionError(f"Reservoir has {len(reservoir):,} reads")
    reservoir.sort(key=lambda value: value[0])
    digest = hashlib.sha256()
    for index, _sequence, _quality in reservoir:
        digest.update(f"{index}\n".encode())
    sample = [(sequence, quality) for _index, sequence, quality in reservoir]
    manifest = {
        "arm": arm,
        "calibration_window": list(calibration_window),
        "evaluation_pool": list(evaluation_pool),
        "evaluation_reads": evaluation_reads,
        "seed": stable_seed(library, arm),
        "selected_index_digest_sha256": digest.hexdigest(),
    }
    return sample, calibration_counts, manifest


def fixed_parts(
    sequence: str, contract: AuditWhitelist
) -> dict[int, str]:
    result = {}
    for round_number in (1, 2, 3):
        start, end = contract.barcode_spans[round_number]
        result[round_number] = sequence[start:end] if len(sequence) >= end else ""
    return result


def classify_round(
    observed: str,
    index: FixedLengthBarcodeEditIndex,
) -> tuple[str, int | None, set[str]]:
    if len(observed) != index.length:
        return "too_short", None, set()
    if "N" in observed or any(base not in "ACGT" for base in observed):
        return "n_containing", None, set()
    distance, matches = index.match(observed, max_dist=2)
    if distance is None or not matches:
        return "no_neighbor_d2", None, set()
    if len(matches) > 1:
        return "ambiguous_nearest", int(distance), matches
    return f"unique_d{int(distance)}", int(distance), matches


def classify_decoder_round(
    observed: str,
    profile: DecoderProfile,
    round_number: int,
    gate_pass: bool,
) -> tuple[str, int | None, set[str]]:
    if not gate_pass:
        return "r2_length_gate_failed", None, set()
    index = profile.corrector.index_by_round[round_number]
    if len(observed) != index.length:
        return "too_short_for_segment", None, set()
    if "N" in observed or any(base not in "ACGT" for base in observed):
        return "n_containing", None, set()
    distance, matches = index.match(
        observed, max_dist=profile.corrector.max_mismatches
    )
    if distance is None or not matches:
        return "no_neighbor_within_profile", None, set()
    if len(matches) > 1:
        return "ambiguous_nearest", int(distance), matches
    return f"unique_d{int(distance)}", int(distance), matches


def classify_bc1_reference(
    observed: str,
    index: FixedLengthBarcodeEditIndex,
    reference_groups: Mapping[str, str],
) -> tuple[str, int | None, set[str]]:
    category, distance, matches = classify_round(observed, index)
    if not category.startswith("unique_"):
        return category, distance, matches
    reference = next(iter(matches))
    group = reference_groups[reference]
    return f"{group}_d{distance}", distance, matches


def _levenshtein(a: str, b: str, cutoff: int) -> int:
    if abs(len(a) - len(b)) > cutoff:
        return cutoff + 1
    previous = list(range(len(b) + 1))
    for row, a_base in enumerate(a, start=1):
        current = [row]
        row_min = row
        for column, b_base in enumerate(b, start=1):
            value = min(
                current[-1] + 1,
                previous[column] + 1,
                previous[column - 1] + int(a_base != b_base),
            )
            current.append(value)
            row_min = min(row_min, value)
        if row_min > cutoff:
            return cutoff + 1
        previous = current
    return previous[-1]


def linker_candidates(
    sequence: str,
    linker: str,
    expected_start: int,
    maximum_edits: int,
    maximum_shift: int = 4,
) -> list[LinkerCandidate]:
    lower = max(0, expected_start - maximum_shift)
    upper = min(
        len(sequence),
        expected_start + maximum_shift + len(linker) + maximum_edits,
    )
    target = sequence[lower:upper]
    candidates: set[tuple[int, int, int]] = set()
    if edlib is not None:
        result = edlib.align(
            linker,
            target,
            mode="HW",
            k=maximum_edits,
            task="locations",
        )
        if result["editDistance"] >= 0:
            distance = int(result["editDistance"])
            for start, end_inclusive in result.get("locations", []):
                global_start = lower + int(start)
                global_end = lower + int(end_inclusive) + 1
                if abs(global_start - expected_start) <= maximum_shift:
                    candidates.add((global_start, global_end, distance))
    else:
        best = maximum_edits + 1
        for start in range(lower, min(len(sequence), expected_start + maximum_shift) + 1):
            for length in range(
                max(1, len(linker) - maximum_edits),
                len(linker) + maximum_edits + 1,
            ):
                observed = sequence[start : start + length]
                if len(observed) != length:
                    continue
                distance = _levenshtein(linker, observed, maximum_edits)
                if distance < best:
                    best = distance
                    candidates = {(start, start + length, distance)}
                elif distance == best and distance <= maximum_edits:
                    candidates.add((start, start + length, distance))
        candidates = {
            value for value in candidates if value[2] <= maximum_edits
        }
    return [
        LinkerCandidate(*value)
        for value in sorted(candidates, key=lambda item: (item[2], item[0], item[1]))
    ]


def _primary_linker_pair(
    sequence: str,
    maximum_edits: int,
) -> LinkerPair:
    candidate_sets = {
        name: linker_candidates(sequence, linker, expected, maximum_edits)
        for name, (linker, expected) in LINKER_SPECS.items()
    }
    plausible = []
    for l23 in candidate_sets["L23"]:
        for l12 in candidate_sets["L12"]:
            gap = l12.start - l23.end
            if 6 <= gap <= 10:
                score = (
                    l23.distance + l12.distance,
                    abs(l23.start - 18) + abs(l12.start - 38),
                    abs((l23.end - l23.start) - len(L23))
                    + abs((l12.end - l12.start) - len(L12)),
                )
                plausible.append((score, l23, l12))
    if not plausible:
        if candidate_sets["L23"] and candidate_sets["L12"]:
            return LinkerPair("inconsistent_pair")
        if candidate_sets["L23"]:
            return LinkerPair("l23_only")
        if candidate_sets["L12"]:
            return LinkerPair("l12_only")
        return LinkerPair("no_pair")
    plausible.sort(key=lambda value: value[0])
    best_score = plausible[0][0]
    best = [value for value in plausible if value[0] == best_score]
    unique_coordinates = {
        (value[1].start, value[1].end, value[2].start, value[2].end)
        for value in best
    }
    if len(unique_coordinates) != 1:
        return LinkerPair("ambiguous_pair")
    _score, l23, l12 = best[0]
    return LinkerPair("unique_pair", l23=l23, l12=l12)


def locate_linker_pair(sequence: str) -> LinkerPair:
    primary = _primary_linker_pair(sequence, 2)
    if primary.status == "unique_pair":
        return primary
    sensitivity = _primary_linker_pair(sequence, 3)
    if sensitivity.status == "unique_pair":
        return LinkerPair(
            "d3_sensitivity_only",
            l23=sensitivity.l23,
            l12=sensitivity.l12,
            sensitivity_only=True,
        )
    return primary


def linker_offset_pattern(pair: LinkerPair) -> str:
    if pair.l23 is None or pair.l12 is None:
        return "unresolved"
    values = (
        pair.l23.start - 18,
        pair.l23.end - 30,
        pair.l12.start - 38,
        pair.l12.end - 50,
    )
    if values == (0, 0, 0, 0):
        if pair.l23.distance or pair.l12.distance:
            return "intact_position_linker_damage"
        return "intact_position"
    if values[0] == values[2] and values[0] != 0:
        return "global_or_upstream_shift"
    if values[0] == 0 and values[2] != 0:
        return "l23_bc2_interval_disturbance"
    if values[2] == 0 and values[3] != 0:
        return "l12_disturbance_affecting_bc1"
    return "other_or_compound_shift"


def linker_anchored_parts(
    sequence: str, pair: LinkerPair
) -> dict[int, str]:
    if pair.status != "unique_pair" or pair.l23 is None or pair.l12 is None:
        return {1: "", 2: "", 3: ""}
    spans = {
        3: (pair.l23.start - 8, pair.l23.start),
        2: (pair.l23.end, pair.l23.end + 8),
        1: (pair.l12.end, pair.l12.end + 8),
    }
    return {
        round_number: (
            sequence[start:end]
            if start >= 0 and end <= len(sequence) and end - start == 8
            else ""
        )
        for round_number, (start, end) in spans.items()
    }


def decoder_call(
    profile: DecoderProfile,
    sequence: str,
    allowed_winds: Iterable[int],
) -> dict:
    gate_pass = len(sequence) >= profile.r2_min_length
    call = profile.corrector.call(sequence) if gate_pass else None
    unrestricted = bool(call and call.valid)
    in_namespace = False
    if unrestricted:
        in_namespace = barcode_qc.in_bc1_namespace(
            call.cell.split("_")[0], allowed_winds
        )
    accepted = unrestricted and (
        in_namespace if profile.enforce_namespace else True
    )
    return {
        "gate_pass": gate_pass,
        "unrestricted": unrestricted,
        "in_namespace": in_namespace,
        "accepted": accepted,
        "cell": call.cell if unrestricted else "",
    }


def wilson_interval(successes: int, total: int, z: float = 1.95996398454):
    if total <= 0:
        return math.nan, math.nan
    proportion = successes / total
    denominator = 1 + z * z / total
    center = (proportion + z * z / (2 * total)) / denominator
    half = (
        z
        * math.sqrt(
            proportion * (1 - proportion) / total
            + z * z / (4 * total * total)
        )
        / denominator
    )
    return max(0.0, center - half), min(1.0, center + half)


def _quality_update(
    counter: Counter,
    key: tuple,
    observed: str,
    quality: str,
) -> None:
    scores = [ord(value) - 33 for value in quality]
    counter[(key, "reads")] += 1
    counter[(key, "bases")] += len(scores)
    counter[(key, "quality_sum")] += sum(scores)
    counter[(key, "q30_bases")] += sum(value >= 30 for value in scores)
    counter[(key, "n_bases")] += observed.count("N")


def _rows_from_quality(counter: Counter, library: str) -> list[dict]:
    rows = []
    for key in sorted({key for key, _measure in counter}):
        arm, segment, category = key
        reads = counter[(key, "reads")]
        bases = counter[(key, "bases")]
        rows.append(
            {
                "sublibrary": library,
                "input_arm": arm,
                "segment": segment,
                "category": category,
                "reads": reads,
                "bases": bases,
                "mean_phred": counter[(key, "quality_sum")] / max(1, bases),
                "q30_fraction": counter[(key, "q30_bases")] / max(1, bases),
                "n_fraction": counter[(key, "n_bases")] / max(1, bases),
            }
        )
    return rows


def _write_frame(task_dir: Path, name: str, rows: list[dict]) -> None:
    frame = pd.DataFrame(rows)
    forbidden = FORBIDDEN_PUBLIC_COLUMNS & set(frame.columns)
    if forbidden:
        raise AssertionError(f"{name} exposes forbidden columns: {forbidden}")
    frame.to_csv(task_dir / name, index=False)


def audit_library(
    config_path: Path,
    output_dir: Path,
    work_dir: Path,
    library: str,
    evaluation_reads: int = EVALUATION_READS,
) -> Path:
    cfg = barcode_qc.load_audit_config(config_path)
    # "runtime" is the layout of the config, which gRNA Step 2 decodes with;
    # the contract is the layout GEX Step 1a was made with.
    runtime_layout = barcode_qc.config_layout(cfg, config_path, library)
    kit, chemistry = barcode_qc.layout_labels(cfg, config_path, runtime_layout)
    contract = barcode_qc.audit_whitelist(
        barcode_contract.load_layout_contract(cfg, config_path, library),
        kit=kit,
        chemistry=chemistry,
    )
    amplicon = contract.amplicon_sequence
    runtime_table = barcode_qc.audit_whitelist(runtime_layout).barcode_table
    canonical_base = make_policy_corrector(contract, 2, {})
    runtime_base = make_policy_corrector(
        contract, 2, {}, barcode_table=runtime_table
    )

    gex_r2_paths = resolve_r2_paths(cfg, library, "GEX", config_path=config_path)
    grna_r2_paths = resolve_r2_paths(cfg, library, "gRNA", config_path=config_path)
    gex_sample, gex_calibration, gex_manifest = collect_sample_and_calibration(
        gex_r2_paths,
        library,
        "GEX",
        {"canonical": canonical_base},
        evaluation_reads=evaluation_reads,
    )
    grna_sample, grna_calibration, grna_manifest = collect_sample_and_calibration(
        grna_r2_paths,
        library,
        "gRNA",
        {"canonical": canonical_base, "runtime": runtime_base},
        evaluation_reads=evaluation_reads,
    )

    gex_counts = gex_calibration["canonical"]
    grna_canonical_counts = grna_calibration["canonical"]
    grna_runtime_counts = grna_calibration["runtime"]
    profiles = [
        DecoderProfile(
            "step1a_native",
            make_policy_corrector(contract, 2, gex_counts),
            STEP1A_R2_MIN_LENGTH,
            False,
        ),
        DecoderProfile(
            "step2_historical",
            make_policy_corrector(
                contract,
                1,
                grna_runtime_counts,
                barcode_table=runtime_table,
            ),
            STEP2_R2_MIN_LENGTH,
            False,
        ),
        DecoderProfile(
            "step2_future_contract_aligned",
            make_policy_corrector(contract, 1, grna_canonical_counts),
            STEP2_R2_MIN_LENGTH,
            True,
        ),
    ]
    allowed_bc1_winds = frozenset(int(value) for value in contract.allowed_bc1_winds)
    harmonized = {
        (calibration, distance): make_policy_corrector(
            contract,
            distance,
            gex_counts if calibration == "GEX" else grna_canonical_counts,
        )
        for calibration in ("GEX", "gRNA")
        for distance in (0, 1, 2)
    }
    canonical_indices = {
        round_number: FixedLengthBarcodeEditIndex(
            contract.barcode_table.loc[
                contract.barcode_table["bc_round"] == round_number,
                "sequence",
            ],
            max_dist=2,
        )
        for round_number in (1, 2, 3)
    }
    round1 = contract.barcode_table[
        contract.barcode_table["bc_round"] == 1
    ]
    intended_sequences = set(
        round1.loc[
            round1["well"].isin(contract.sample_wells), "sequence"
        ]
    )
    canonical_sequences = set(round1["sequence"])
    runtime_sequences = set(
        runtime_table.loc[runtime_table["bc_round"] == 1, "sequence"]
    )
    reference_groups = {
        sequence: (
            "intended_a1_b12"
            if sequence in intended_sequences
            else "normal_c1_d12"
        )
        for sequence in canonical_sequences
    }
    reference_groups.update(
        {
            sequence: "runtime_only_auxiliary"
            for sequence in runtime_sequences - canonical_sequences
        }
    )
    bc1_all_index = FixedLengthBarcodeEditIndex(
        reference_groups, max_dist=2
    )
    bc1_intended_index = FixedLengthBarcodeEditIndex(
        intended_sequences, max_dist=2
    )

    decoder_counts = Counter()
    decoder_round_counts = Counter()
    concordance_counts = Counter()
    round_counts = Counter()
    failure_masks = Counter()
    reference_counts = Counter()
    quality_counts = Counter()
    linker_quality_counts = Counter()
    cycle_counts = Counter()
    error_counts = Counter()
    linker_counts = Counter()
    linker_offsets = Counter()
    linker_rescue = Counter()
    policy_counts = Counter()
    decoder_pairs = (
        ("step1a_native", "step2_historical"),
        ("step1a_native", "step2_future_contract_aligned"),
        ("step2_historical", "step2_future_contract_aligned"),
    )

    for arm, sample in (("GEX", gex_sample), ("gRNA", grna_sample)):
        for sequence, quality in sample:
            calls = {}
            parts = fixed_parts(sequence, contract)
            for profile in profiles:
                result = decoder_call(
                    profile, sequence, allowed_bc1_winds
                )
                calls[profile.name] = result
                decoder_counts[(arm, profile.name, "sampled")] += 1
                for metric in (
                    "gate_pass",
                    "unrestricted",
                    "in_namespace",
                    "accepted",
                ):
                    decoder_counts[(arm, profile.name, metric)] += int(
                        result[metric]
                    )
                for round_number in (1, 2, 3):
                    category, _distance, _matches = classify_decoder_round(
                        parts[round_number],
                        profile,
                        round_number,
                        result["gate_pass"],
                    )
                    decoder_round_counts[
                        (arm, profile.name, round_number, category)
                    ] += 1
            for left, right in decoder_pairs:
                left_valid = calls[left]["accepted"]
                right_valid = calls[right]["accepted"]
                if left_valid and right_valid:
                    state = (
                        "both_same_call"
                        if calls[left]["cell"] == calls[right]["cell"]
                        else "both_different_call"
                    )
                elif left_valid:
                    state = "left_only"
                elif right_valid:
                    state = "right_only"
                else:
                    state = "neither"
                concordance_counts[(arm, left, right, state)] += 1

            categories = {}
            for round_number in (1, 2, 3):
                category, distance, matches = classify_round(
                    parts[round_number], canonical_indices[round_number]
                )
                categories[round_number] = category
                round_counts[(arm, round_number, category)] += 1
                start, end = contract.barcode_spans[round_number]
                observed_quality = quality[start:end] if len(quality) >= end else ""
                _quality_update(
                    quality_counts,
                    (arm, ROUND_LABELS[round_number], category),
                    parts[round_number],
                    observed_quality,
                )
                if distance is not None and len(matches) == 1:
                    reference = next(iter(matches))
                    for position, (observed, expected) in enumerate(
                        zip(parts[round_number], reference), start=1
                    ):
                        if observed != expected:
                            error_counts[
                                (
                                    arm,
                                    round_number,
                                    position,
                                    observed,
                                    expected,
                                )
                            ] += 1
            mask = "".join(
                "1" if categories[round_number].startswith("unique_") else "0"
                for round_number in (1, 2, 3)
            )
            failure_masks[(arm, mask)] += 1

            bc1_category, _bc1_distance, _bc1_matches = classify_bc1_reference(
                parts[1], bc1_all_index, reference_groups
            )
            reference_counts[(arm, bc1_category)] += 1
            for cycle in range(min(len(sequence), AMPLICON_LENGTH)):
                score = ord(quality[cycle]) - 33 if cycle < len(quality) else -1
                cycle_counts[(arm, bc1_category, cycle + 1, "bases")] += 1
                cycle_counts[(arm, bc1_category, cycle + 1, "quality_sum")] += max(
                    0, score
                )
                cycle_counts[(arm, bc1_category, cycle + 1, "q30")] += int(
                    score >= 30
                )
                cycle_counts[(arm, bc1_category, cycle + 1, "n")] += int(
                    sequence[cycle] == "N"
                )

            pair = locate_linker_pair(sequence)
            offset_pattern = linker_offset_pattern(pair)
            linker_counts[
                (arm, pair.status, offset_pattern)
            ] += 1
            for linker_name, (linker_sequence, expected_start) in (
                LINKER_SPECS.items()
            ):
                expected_end = expected_start + len(linker_sequence)
                observed_linker = (
                    sequence[expected_start:expected_end]
                    if len(sequence) >= expected_end
                    else ""
                )
                linker_quality = (
                    quality[expected_start:expected_end]
                    if len(quality) >= expected_end
                    else ""
                )
                _quality_update(
                    linker_quality_counts,
                    (arm, linker_name, pair.status),
                    observed_linker,
                    linker_quality,
                )
            fixed_intended = bc1_category.startswith("intended_a1_b12_")
            anchored_intended = False
            anchored_category = "not_evaluable"
            if pair.status == "unique_pair" and pair.l23 and pair.l12:
                offsets = (
                    pair.l23.start - 18,
                    pair.l23.end - 30,
                    pair.l12.start - 38,
                    pair.l12.end - 50,
                )
                linker_offsets[
                    (
                        arm,
                        *offsets,
                        pair.l23.distance,
                        pair.l12.distance,
                    )
                ] += 1
                anchored = linker_anchored_parts(sequence, pair)
                anchored_category, _distance, _matches = classify_round(
                    anchored[1], bc1_intended_index
                )
                anchored_intended = anchored_category.startswith("unique_")
            rescue_state = (
                "fixed_intended"
                if fixed_intended
                else (
                    "rescued_to_intended"
                    if anchored_intended
                    else "not_rescued"
                )
            )
            linker_rescue[
                (
                    arm,
                    bc1_category,
                    pair.status,
                    offset_pattern,
                    anchored_category,
                    rescue_state,
                )
            ] += 1

            for calibration in ("GEX", "gRNA"):
                for distance in (0, 1, 2):
                    corrector = harmonized[(calibration, distance)]
                    call = corrector.call(sequence)
                    before = bool(call.valid)
                    after = before and barcode_qc.in_bc1_namespace(
                        call.cell.split("_")[0], allowed_bc1_winds
                    )
                    policy_counts[
                        (arm, calibration, distance, False)
                    ] += int(before)
                    policy_counts[
                        (arm, calibration, distance, True)
                    ] += int(after)

    task_dir = work_dir / "barcode_crossover" / library
    task_dir.mkdir(parents=True, exist_ok=True)
    decoder_rows = []
    for arm in ("GEX", "gRNA"):
        for profile in profiles:
            sampled = decoder_counts[(arm, profile.name, "sampled")]
            accepted = decoder_counts[(arm, profile.name, "accepted")]
            lower, upper = wilson_interval(accepted, sampled)
            full_total = full_valid = None
            if (
                (arm == "GEX" and profile.name == "step1a_native")
                or (arm == "gRNA" and profile.name == "step2_historical")
            ):
                full_total, full_valid = load_full_run_validity(
                    output_dir, library, arm
                )
            full_fraction = (
                full_valid / full_total if full_total else math.nan
            )
            fraction = accepted / sampled
            decoder_rows.append(
                {
                    "sublibrary": library,
                    "input_arm": arm,
                    "decoder": profile.name,
                    "barcode_source": PROFILE_BARCODE_SOURCES[profile.name],
                    "sampled_reads": sampled,
                    "r2_length_gate_reads": decoder_counts[
                        (arm, profile.name, "gate_pass")
                    ],
                    "valid_unrestricted_reads": decoder_counts[
                        (arm, profile.name, "unrestricted")
                    ],
                    "valid_intended_namespace_reads": decoder_counts[
                        (arm, profile.name, "in_namespace")
                    ],
                    "accepted_reads": accepted,
                    "accepted_fraction": fraction,
                    "accepted_wilson_lower": lower,
                    "accepted_wilson_upper": upper,
                    "full_run_native_fraction": full_fraction,
                    "sample_minus_full_percentage_points": (
                        100 * (fraction - full_fraction)
                        if not math.isnan(full_fraction)
                        else math.nan
                    ),
                    "replay_warning_over_3pp": (
                        abs(fraction - full_fraction) > 0.03
                        if not math.isnan(full_fraction)
                        else False
                    ),
                }
            )
    _write_frame(task_dir, "decoder_summary.csv", decoder_rows)
    _write_frame(
        task_dir,
        "decoder_round_summary.csv",
        [
            {
                "sublibrary": library,
                "input_arm": arm,
                "decoder": decoder_name,
                "bc_round": round_number,
                "segment": ROUND_LABELS[round_number],
                "mapping_category": category,
                "read_count": count,
                "fraction": count / evaluation_reads,
            }
            for (
                arm,
                decoder_name,
                round_number,
                category,
            ), count in sorted(decoder_round_counts.items())
        ],
    )
    _write_frame(
        task_dir,
        "decoder_concordance.csv",
        [
            {
                "sublibrary": library,
                "input_arm": arm,
                "left_decoder": left,
                "right_decoder": right,
                "concordance_state": state,
                "read_count": count,
            }
            for (arm, left, right, state), count in sorted(
                concordance_counts.items()
            )
        ],
    )
    _write_frame(
        task_dir,
        "round_mapping_summary.csv",
        [
            {
                "sublibrary": library,
                "input_arm": arm,
                "bc_round": round_number,
                "segment": ROUND_LABELS[round_number],
                "mapping_category": category,
                "read_count": count,
                "fraction": count / evaluation_reads,
            }
            for (arm, round_number, category), count in sorted(
                round_counts.items()
            )
        ],
    )
    _write_frame(
        task_dir,
        "failure_mask_summary.csv",
        [
            {
                "sublibrary": library,
                "input_arm": arm,
                "bc1_bc2_bc3_unique_mask": mask,
                "read_count": count,
                "fraction": count / evaluation_reads,
            }
            for arm in ("GEX", "gRNA")
            for mask in (f"{value:03b}" for value in range(8))
            for count in [failure_masks[(arm, mask)]]
        ],
    )
    _write_frame(
        task_dir,
        "bc1_reference_summary.csv",
        [
            {
                "sublibrary": library,
                "input_arm": arm,
                "reference_category": category,
                "read_count": count,
                "fraction": count / evaluation_reads,
            }
            for (arm, category), count in sorted(reference_counts.items())
        ],
    )
    _write_frame(
        task_dir,
        "quality_by_round_outcome.csv",
        _rows_from_quality(quality_counts, library),
    )
    _write_frame(
        task_dir,
        "linker_quality_by_status.csv",
        _rows_from_quality(linker_quality_counts, library),
    )
    _write_frame(
        task_dir,
        "cycle_quality.csv",
        [
            {
                "sublibrary": library,
                "input_arm": arm,
                "bc1_reference_category": category,
                "r2_cycle": cycle,
                "bases": values,
                "mean_phred": cycle_counts[
                    (arm, category, cycle, "quality_sum")
                ]
                / max(1, values),
                "q30_fraction": cycle_counts[
                    (arm, category, cycle, "q30")
                ]
                / max(1, values),
                "n_fraction": cycle_counts[
                    (arm, category, cycle, "n")
                ]
                / max(1, values),
            }
            for (arm, category, cycle, measure), values in sorted(
                cycle_counts.items()
            )
            if measure == "bases"
        ],
    )
    _write_frame(
        task_dir,
        "error_spectrum.csv",
        [
            {
                "sublibrary": library,
                "input_arm": arm,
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
        ],
    )
    _write_frame(
        task_dir,
        "linker_summary.csv",
        [
            {
                "sublibrary": library,
                "input_arm": arm,
                "linker_status": status,
                "offset_pattern": pattern,
                "read_count": count,
                "fraction": count / evaluation_reads,
            }
            for (arm, status, pattern), count in sorted(linker_counts.items())
        ],
    )
    _write_frame(
        task_dir,
        "linker_offset_summary.csv",
        [
            {
                "sublibrary": library,
                "input_arm": arm,
                "l23_start_offset": l23_start,
                "l23_end_offset": l23_end,
                "l12_start_offset": l12_start,
                "l12_end_offset": l12_end,
                "l23_edit_distance": l23_distance,
                "l12_edit_distance": l12_distance,
                "l23_length_delta": l23_end - l23_start,
                "l12_length_delta": l12_end - l12_start,
                "indel_signature": (
                    f"L23:{l23_end - l23_start:+d};"
                    f"L12:{l12_end - l12_start:+d}"
                ),
                "read_count": count,
            }
            for (
                arm,
                l23_start,
                l23_end,
                l12_start,
                l12_end,
                l23_distance,
                l12_distance,
            ), count in sorted(linker_offsets.items())
        ],
    )
    _write_frame(
        task_dir,
        "linker_rescue_summary.csv",
        [
            {
                "sublibrary": library,
                "input_arm": arm,
                "fixed_bc1_reference_category": fixed_category,
                "linker_status": status,
                "offset_pattern": pattern,
                "anchored_bc1_category": anchored_category,
                "rescue_state": rescue_state,
                "read_count": count,
            }
            for (
                arm,
                fixed_category,
                status,
                pattern,
                anchored_category,
                rescue_state,
            ), count in sorted(linker_rescue.items())
        ],
    )
    _write_frame(
        task_dir,
        "policy_grid.csv",
        [
            {
                "sublibrary": library,
                "input_arm": arm,
                "calibration_arm": calibration,
                "maximum_edit_distance": distance,
                "namespace_enforced": namespace,
                "accepted_reads": count,
                "sampled_reads": evaluation_reads,
                "accepted_fraction": count / evaluation_reads,
            }
            for (
                arm,
                calibration,
                distance,
                namespace,
            ), count in sorted(policy_counts.items())
        ],
    )
    manifest = {
        "schema_version": 1,
        "sublibrary": library,
        "kit": kit,
        "chemistry": chemistry,
        "amplicon_length": len(amplicon),
        "step1a_calibration": gex_manifest,
        "step2_calibration": grna_manifest,
        "calibration_thresholds": {
            "step1a_gex_canonical": _calibration_threshold(gex_counts),
            "step2_grna_canonical": _calibration_threshold(
                grna_canonical_counts
            ),
            "step2_grna_runtime": _calibration_threshold(grna_runtime_counts),
        },
        "canonical_bc1_sequences": len(canonical_sequences),
        "intended_bc1_sequences": len(intended_sequences),
        "runtime_bc1_sequences": len(runtime_sequences),
        "runtime_only_auxiliary_bc1_sequences": len(
            runtime_sequences - canonical_sequences
        ),
        "decoder_profiles": {
            "step1a_native": {
                "barcode_source": PROFILE_BARCODE_SOURCES["step1a_native"],
                "maximum_edit_distance": 2,
                "calibration_arm": "GEX",
                "r2_min_length": STEP1A_R2_MIN_LENGTH,
                "namespace_enforced": False,
            },
            "step2_historical": {
                # The name is kept for product continuity; since v3 this is
                # the Step 2 decoder on the config's barcode layout, not the
                # Parse runtime collection.
                "barcode_source": PROFILE_BARCODE_SOURCES["step2_historical"],
                "maximum_edit_distance": 1,
                "calibration_arm": "gRNA",
                "r2_min_length": STEP2_R2_MIN_LENGTH,
                "namespace_enforced": False,
            },
            "step2_future_contract_aligned": {
                "barcode_source": PROFILE_BARCODE_SOURCES["step2_future_contract_aligned"],
                "maximum_edit_distance": 1,
                "calibration_arm": "gRNA",
                "r2_min_length": STEP2_R2_MIN_LENGTH,
                "namespace_enforced": True,
            },
        },
        "linker_alignment": {
            "method": "semiglobal",
            "linker_lengths": {"L23": len(L23), "L12": len(L12)},
            "expected_starts_zero_based": {"L23": 18, "L12": 38},
            "maximum_start_shift": 4,
            "primary_maximum_edit_distance": 2,
            "sensitivity_maximum_edit_distance": 3,
            "bc2_gap_bounds": [6, 10],
        },
        "input_r2": {
            arm: [
                {
                    "path": str(path),
                    "size_bytes": int(path.stat().st_size),
                    "mtime_ns": int(path.stat().st_mtime_ns),
                }
                for path in paths
            ]
            for arm, paths in (("GEX", gex_r2_paths), ("gRNA", grna_r2_paths))
        },
        "contains_read_identifiers_or_sequences": False,
    }
    (task_dir / "manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n"
    )
    return task_dir


CROSSOVER_PRODUCTS = (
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


def _make_plots(
    asset_dir: Path,
    decoder: pd.DataFrame,
    reference: pd.DataFrame,
    rescue: pd.DataFrame,
) -> None:
    os.environ.setdefault(
        "MPLCONFIGDIR", "/tmp/csm_barcode_crossover_mplcache"
    )
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plot_dir = asset_dir / "plots"
    plot_dir.mkdir(parents=True, exist_ok=True)
    decoder_plot = (
        decoder.groupby(["input_arm", "decoder"], as_index=False)
        .agg(accepted_reads=("accepted_reads", "sum"), sampled_reads=("sampled_reads", "sum"))
    )
    decoder_plot["accepted_fraction"] = (
        decoder_plot["accepted_reads"] / decoder_plot["sampled_reads"]
    )
    pivot = decoder_plot.pivot(
        index="decoder", columns="input_arm", values="accepted_fraction"
    )
    ax = pivot.plot(kind="bar", figsize=(10, 5))
    ax.set(ylabel="Accepted fraction", title="Same R2 reads through each decoder")
    ax.tick_params(axis="x", labelrotation=25)
    ax.figure.tight_layout()
    ax.figure.savefig(plot_dir / "barcode_crossover_decoders.png", dpi=180)
    plt.close(ax.figure)

    reference_plot = (
        reference.groupby(["input_arm", "reference_category"], as_index=False)[
            "read_count"
        ].sum()
    )
    reference_plot["fraction"] = reference_plot["read_count"] / reference_plot.groupby(
        "input_arm"
    )["read_count"].transform("sum")
    pivot = reference_plot.pivot(
        index="reference_category", columns="input_arm", values="fraction"
    ).fillna(0)
    ax = pivot.plot(kind="bar", figsize=(11, 5))
    ax.set(ylabel="Fraction of sampled reads", title="Fixed-slice BC1 reference outcomes")
    ax.tick_params(axis="x", labelrotation=35)
    ax.figure.tight_layout()
    ax.figure.savefig(plot_dir / "barcode_crossover_bc1_causes.png", dpi=180)
    plt.close(ax.figure)

    rescue_plot = (
        rescue.groupby(["input_arm", "rescue_state"], as_index=False)[
            "read_count"
        ].sum()
    )
    rescue_plot["fraction"] = rescue_plot["read_count"] / rescue_plot.groupby(
        "input_arm"
    )["read_count"].transform("sum")
    pivot = rescue_plot.pivot(
        index="rescue_state", columns="input_arm", values="fraction"
    ).fillna(0)
    ax = pivot.plot(kind="bar", figsize=(9, 5))
    ax.set(ylabel="Fraction of sampled reads", title="Linker-anchored BC1 rescue")
    ax.tick_params(axis="x", labelrotation=25)
    ax.figure.tight_layout()
    ax.figure.savefig(plot_dir / "barcode_crossover_linker_rescue.png", dpi=180)
    plt.close(ax.figure)


def aggregate(
    config_path: Path,
    work_dir: Path,
    aggregate_dir: Path,
    asset_dir: Path,
) -> dict[str, pd.DataFrame]:
    cfg = barcode_qc.load_audit_config(config_path)
    libraries = barcode_qc.pipeline_config.library_names(cfg)
    aggregate_dir.mkdir(parents=True, exist_ok=True)
    asset_dir.mkdir(parents=True, exist_ok=True)
    products = {}
    for name in CROSSOVER_PRODUCTS:
        paths = [
            work_dir / "barcode_crossover" / library / name
            for library in libraries
        ]
        missing = [str(path) for path in paths if not path.exists()]
        if missing:
            raise FileNotFoundError(f"Missing {name}: {missing}")
        frame = pd.concat([pd.read_csv(path) for path in paths], ignore_index=True)
        if (
            name
            in ("quality_by_round_outcome.csv", "linker_quality_by_status.csv")
            and "arm" in frame.columns
            and "input_arm" not in frame.columns
        ):
            frame = frame.rename(columns={"arm": "input_arm"})
        if name == "linker_offset_summary.csv":
            frame["l23_length_delta"] = (
                frame["l23_end_offset"] - frame["l23_start_offset"]
            )
            frame["l12_length_delta"] = (
                frame["l12_end_offset"] - frame["l12_start_offset"]
            )
            frame["indel_signature"] = frame.apply(
                lambda row: (
                    f"L23:{int(row['l23_length_delta']):+d};"
                    f"L12:{int(row['l12_length_delta']):+d}"
                ),
                axis=1,
            )
        forbidden = FORBIDDEN_PUBLIC_COLUMNS & set(frame.columns)
        if forbidden:
            raise AssertionError(f"{name} exposes forbidden columns: {forbidden}")
        frame.to_csv(aggregate_dir / name, index=False)
        products[name] = frame
    manifests = [
        json.loads(
            (
                work_dir / "barcode_crossover" / library / "manifest.json"
            ).read_text()
        )
        for library in libraries
    ]
    (aggregate_dir / "manifest.json").write_text(
        json.dumps(
            {
                "schema_version": 1,
                "libraries": manifests,
                "products": list(CROSSOVER_PRODUCTS),
                "contains_read_identifiers_or_sequences": False,
            },
            indent=2,
            sort_keys=True,
        )
        + "\n"
    )
    _make_plots(
        asset_dir,
        products["decoder_summary.csv"],
        products["bc1_reference_summary.csv"],
        products["linker_rescue_summary.csv"],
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
    audit.add_argument("--evaluation-reads", type=int, default=EVALUATION_READS)
    combine = subparsers.add_parser("aggregate")
    combine.add_argument("--config", default="config.yaml")
    combine.add_argument("--work-dir", default="output/pilot_4_sublib_audit/work")
    combine.add_argument(
        "--aggregate-dir",
        default="output/pilot_4_sublib_audit/barcode_crossover",
    )
    combine.add_argument(
        "--asset-dir", default="docs/assets/pilot_4_sublib_audit"
    )
    return parser


def main() -> None:
    args = build_parser().parse_args()
    config_path = Path(args.config).resolve()
    if args.command == "audit":
        cfg = barcode_qc.load_audit_config(config_path)
        result = audit_library(
            config_path,
            resolve_output_dir(config_path, cfg, args.output_dir),
            Path(args.work_dir).resolve(),
            args.library,
            args.evaluation_reads,
        )
    else:
        result = aggregate(
            config_path,
            Path(args.work_dir).resolve(),
            Path(args.aggregate_dir).resolve(),
            Path(args.asset_dir).resolve(),
        )
    if isinstance(result, Mapping):
        print(
            {
                name: int(len(frame))
                for name, frame in result.items()
            }
        )
    else:
        print(result)


if __name__ == "__main__":
    main()
