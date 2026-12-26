#!/usr/bin/env python3
"""Preflight and finalize a manifest-driven external GEX rRNA audit."""

from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import time
from pathlib import Path

import pandas as pd

try:
    from scripts.rrna_barcode_diagnostic import (
        load_fastq_pair_manifest,
        sha256_file,
    )
except ImportError:
    from rrna_barcode_diagnostic import load_fastq_pair_manifest, sha256_file


def _normalized_name(header: bytes) -> bytes:
    token = header.strip().split()[0]
    if token.startswith(b"@"):
        token = token[1:]
    if token.endswith((b"/1", b"/2")):
        token = token[:-2]
    return token


def _read_binary_record(handle, path: Path):
    header = handle.readline()
    if not header:
        return None
    sequence = handle.readline().rstrip(b"\r\n")
    plus = handle.readline()
    quality = handle.readline().rstrip(b"\r\n")
    if not sequence or not plus or not quality:
        raise ValueError(f"Truncated FASTQ record in {path}")
    if not header.startswith(b"@") or not plus.startswith(b"+"):
        raise ValueError(f"Malformed FASTQ record in {path}")
    if len(sequence) != len(quality):
        raise ValueError(f"Sequence/quality length mismatch in {path}")
    return _normalized_name(header), len(sequence)


def _decompressor(path: Path, threads: int) -> list[str]:
    if shutil.which("pigz"):
        return ["pigz", "-p", str(max(1, threads)), "-dc", str(path)]
    return ["gzip", "-cd", str(path)]


def preflight_pair(
    r1_path: Path,
    r2_path: Path,
    *,
    threads: int,
    expected_r1_length: int,
    expected_r2_length: int,
) -> dict:
    before = {
        "r1_size_bytes": r1_path.stat().st_size,
        "r2_size_bytes": r2_path.stat().st_size,
        "r1_mtime_ns": r1_path.stat().st_mtime_ns,
        "r2_mtime_ns": r2_path.stat().st_mtime_ns,
        "r1_device": r1_path.stat().st_dev,
        "r2_device": r2_path.stat().st_dev,
        "r1_inode": r1_path.stat().st_ino,
        "r2_inode": r2_path.stat().st_ino,
    }
    worker_threads = max(1, threads // 2)
    r1_process = subprocess.Popen(
        _decompressor(r1_path, worker_threads), stdout=subprocess.PIPE
    )
    r2_process = subprocess.Popen(
        _decompressor(r2_path, worker_threads), stdout=subprocess.PIPE
    )
    assert r1_process.stdout is not None and r2_process.stdout is not None
    count = 0
    r1_lengths = set()
    r2_lengths = set()
    try:
        while True:
            r1 = _read_binary_record(r1_process.stdout, r1_path)
            r2 = _read_binary_record(r2_process.stdout, r2_path)
            if r1 is None and r2 is None:
                break
            if r1 is None or r2 is None:
                raise ValueError(f"R1/R2 count mismatch: {r1_path}, {r2_path}")
            count += 1
            if r1[0] != r2[0]:
                raise ValueError(
                    f"R1/R2 name mismatch at record {count:,}: "
                    f"{r1_path.name}, {r2_path.name}"
                )
            r1_lengths.add(r1[1])
            r2_lengths.add(r2[1])
    except BaseException:
        r1_process.terminate()
        r2_process.terminate()
        raise
    finally:
        r1_process.stdout.close()
        r2_process.stdout.close()
    r1_return = r1_process.wait()
    r2_return = r2_process.wait()
    if r1_return or r2_return:
        raise RuntimeError(
            f"FASTQ decompression failed: R1={r1_return}, R2={r2_return}"
        )
    if r1_lengths != {expected_r1_length}:
        raise AssertionError(f"Unexpected R1 lengths: {sorted(r1_lengths)}")
    if r2_lengths != {expected_r2_length}:
        raise AssertionError(f"Unexpected R2 lengths: {sorted(r2_lengths)}")
    after = {
        "r1_size_bytes": r1_path.stat().st_size,
        "r2_size_bytes": r2_path.stat().st_size,
        "r1_mtime_ns": r1_path.stat().st_mtime_ns,
        "r2_mtime_ns": r2_path.stat().st_mtime_ns,
    }
    for key, value in after.items():
        if value != before[key]:
            raise AssertionError(f"Source FASTQ metadata changed for {key}")
    return {
        "paired_records": count,
        "r1_length": expected_r1_length,
        "r2_length": expected_r2_length,
        "gzip_integrity": True,
        "record_name_parity": True,
        "source_metadata_unchanged": True,
        **before,
    }


def preflight_command(args) -> None:
    manifest_path = Path(args.fastq_manifest).resolve()
    pairs = load_fastq_pair_manifest(manifest_path)
    task_index = int(args.task_index)
    if task_index < 1 or task_index > len(pairs):
        raise ValueError(f"Task index {task_index} is outside 1-{len(pairs)}")
    r1, r2 = (Path(value) for value in pairs[task_index - 1])
    started = time.time()
    result = preflight_pair(
        r1,
        r2,
        threads=args.threads,
        expected_r1_length=args.expected_r1_length,
        expected_r2_length=args.expected_r2_length,
    )
    payload = {
        "schema_version": 1,
        "task_index": task_index,
        "lane_id": (
            pd.read_csv(manifest_path).iloc[task_index - 1].get(
                "lane_id", f"pair_{task_index:02d}"
            )
        ),
        "r1_path": str(r1),
        "r2_path": str(r2),
        "fastq_manifest_path": str(manifest_path),
        "fastq_manifest_sha256": sha256_file(manifest_path),
        "elapsed_seconds": time.time() - started,
        **result,
    }
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    destination = output_dir / f"lane_{task_index:02d}.json"
    destination.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    print(destination)


def aggregate_preflight(args) -> None:
    manifest_path = Path(args.fastq_manifest).resolve()
    manifest = pd.read_csv(manifest_path)
    pairs = load_fastq_pair_manifest(manifest_path)
    if len(pairs) != args.expected_pairs:
        raise AssertionError(
            f"Expected {args.expected_pairs} FASTQ pairs, found {len(pairs)}"
        )
    preflight_dir = Path(args.preflight_dir).resolve()
    paths = sorted(preflight_dir.glob("lane_*.json"))
    if len(paths) != len(pairs):
        raise AssertionError(
            f"Expected {len(pairs)} preflight results, found {len(paths)}"
        )
    payloads = [json.loads(path.read_text()) for path in paths]
    expected_hash = sha256_file(manifest_path)
    rows = []
    for index, ((r1, r2), payload) in enumerate(zip(pairs, payloads), start=1):
        if int(payload["task_index"]) != index:
            raise AssertionError("Preflight task indexes are incomplete or reordered")
        if payload["fastq_manifest_sha256"] != expected_hash:
            raise AssertionError("Preflight input-manifest hashes differ")
        if (payload["r1_path"], payload["r2_path"]) != (r1, r2):
            raise AssertionError(f"Preflight paths differ for task {index}")
        for key in (
            "gzip_integrity",
            "record_name_parity",
            "source_metadata_unchanged",
        ):
            if payload.get(key) is not True:
                raise AssertionError(f"Preflight task {index} failed {key}")
        if int(payload["r1_length"]) != args.expected_r1_length:
            raise AssertionError(f"Task {index} R1 length mismatch")
        if int(payload["r2_length"]) != args.expected_r2_length:
            raise AssertionError(f"Task {index} R2 length mismatch")
        rows.append(payload)
    identities = {
        (int(row["r1_device"]), int(row["r1_inode"])) for row in rows
    } | {(int(row["r2_device"]), int(row["r2_inode"])) for row in rows}
    if len(identities) != 2 * len(rows):
        raise AssertionError("FASTQ manifest contains hard-linked duplicate files")
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    lane_table = pd.DataFrame(rows)
    lane_table.to_csv(output_dir / "fastq_lane_counts.csv", index=False)
    fastq_pairs = [
        {"r1_path": str(Path(r1).resolve()), "r2_path": str(Path(r2).resolve())}
        for r1, r2 in pairs
    ]
    summary = {
        "schema_version": 1,
        "project": args.project,
        "validated": True,
        "fastq_pair_count": len(rows),
        "total_paired_records": int(lane_table["paired_records"].sum()),
        "r1_length": args.expected_r1_length,
        "r2_length": args.expected_r2_length,
        "gzip_integrity": True,
        "record_name_parity": True,
        "source_metadata_unchanged": True,
        "fastq_manifest_path": str(manifest_path),
        "fastq_manifest_sha256": expected_hash,
        "fastq_pairs": fastq_pairs,
    }
    destination = output_dir / "fastq_summary.json"
    destination.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    print(destination)


def _population_value(frame: pd.DataFrame, population: str) -> pd.Series:
    selected = frame[
        (frame["population"] == population)
        & (frame["definition"] == "r1_primary")
    ]
    if len(selected) != 1:
        raise AssertionError(f"Missing unique R1 primary row for {population}")
    return selected.iloc[0]


def finalize_command(args) -> None:
    output_dir = Path(args.output_dir).resolve()
    preflight = json.loads((output_dir / "fastq_summary.json").read_text())
    run = json.loads((output_dir / "run_manifest.json").read_text())
    summary = json.loads((output_dir / "summary.json").read_text())
    population = pd.read_csv(output_dir / "population_summary.csv")
    families = pd.read_csv(output_dir / "rrna_family_summary.csv")
    rounds = pd.read_csv(output_dir / "barcode_round_status_summary.csv")
    probes = pd.read_csv(output_dir / "probe_type_summary.csv")

    raw = int(summary["raw"])
    valid = int(summary["valid"])
    rejected = int(summary["rejected"])
    if raw != valid + rejected:
        raise AssertionError("Raw pairs do not partition into valid and rejected")
    if raw != int(preflight["total_paired_records"]):
        raise AssertionError("Audit total does not match preflight total")
    all_rrna = _population_value(population, "all_raw")
    valid_rrna = _population_value(population, "barcode_valid")
    rejected_rrna = _population_value(population, "barcode_rejected")
    if int(all_rrna["read_pairs"]) != int(
        valid_rrna["read_pairs"] + rejected_rrna["read_pairs"]
    ):
        raise AssertionError("rRNA pairs do not partition by barcode status")
    if int(families["r1_primary_read_pairs"].sum()) != int(
        all_rrna["read_pairs"]
    ):
        raise AssertionError("rRNA families do not reconcile")
    contract = run["barcode_contract"]
    kit = str(contract["kit"])
    wells = int(contract["physical_sample_wells"])
    if kit != args.expected_kit:
        raise AssertionError(
            f"Audit used kit {kit}, expected {args.expected_kit}"
        )
    if wells != int(args.expected_sample_wells):
        raise AssertionError(
            f"Audit used {wells} physical wells, "
            f"expected {args.expected_sample_wells}"
        )
    if run["r2_rrna_analysis"] != args.expected_r2_mode:
        raise AssertionError(
            f"R2 rRNA analysis was {run['r2_rrna_analysis']}, "
            f"expected {args.expected_r2_mode}"
        )

    round_rows = []
    for round_number in (1, 2, 3):
        selected = rounds[rounds["bc_round"] == round_number]
        passing = int(
            selected.loc[
                selected["status"].isin(["exact", "unique_corrected"]),
                "read_pairs",
            ].sum()
        )
        round_rows.append(
            {
                "round": f"BC{round_number}",
                "passing": passing,
                "fraction": passing / raw,
            }
        )
    valid_probes = probes[
        (probes["population"] == "barcode_valid") & (probes["read_pairs"] > 0)
    ].copy()
    valid_probes = valid_probes.sort_values("read_pairs", ascending=False)

    family_lines = "\n".join(
        f"| {row.family} | {int(row.r1_primary_read_pairs):,} | "
        f"{row.fraction_of_r1_primary:.2%} |"
        for row in families.sort_values(
            "r1_primary_read_pairs", ascending=False
        ).itertuples()
    )
    round_lines = "\n".join(
        f"| {row['round']} | {row['passing']:,} | {row['fraction']:.2%} |"
        for row in round_rows
    )
    probe_lines = "\n".join(
        f"| {row.probe_type} | {int(row.read_pairs):,} | "
        f"{int(row.r1_primary_read_pairs):,} | {row.r1_primary_fraction:.2%} |"
        for row in valid_probes.itertuples()
    )
    # sample_well_range is the splitpipe.sample_wells text ('A1-B12') or, for
    # a library with excluded Round-1 wells inside that range, the explicit
    # list of the wells it samples ('A2,A3,...'), which reads as a list.
    well_range = contract.get("sample_well_range")
    if not well_range:
        well_phrase = f"all {wells} physical wells"
    elif "," in str(well_range):
        well_phrase = f"all {wells} physical wells ({well_range})"
    else:
        well_phrase = f"all {wells} {well_range} physical wells"
    if run["r2_rrna_analysis"] == "disabled-short-read":
        r2_boundary = (
            "- Only R1 was aligned for rRNA. R2 contains the 58-nt Parse "
            "technical\n  amplicon plus a few downstream bases, so R2 rRNA, "
            "junction, and\n  mate-overlap analyses were disabled rather than "
            "reported as zero."
        )
    else:
        r2_boundary = (
            "- Headline rRNA is called from R1 only. R2 rRNA, junction, and "
            "mate-overlap\n  analyses also ran; because R2 opens with the 58-nt "
            "Parse technical\n  amplicon, its alignments describe read-through "
            "past the barcode and are\n  reported separately rather than folded "
            "into the headline fraction."
        )
    report = f"""# {args.title}

> **Operating instructions:** This report describes the inputs and methods
> recorded below. Use the [v2.0 quick start](QUICKSTART.md) and
> [UGER resource guide](UGER_RESOURCES.md) for current setup/submission.
> Dataset-specific raw-read metrics and STAR/BAM evidence do not establish
> equivalence to the kallisto expression backend.

Status: completed and reconciled.

## Headline results

| Population | Read pairs | R1 rRNA pairs | R1 rRNA fraction |
|---|---:|---:|---:|
| All raw GEX | {raw:,} | {int(all_rrna['read_pairs']):,} | {all_rrna['fraction']:.2%} |
| Barcode-valid | {valid:,} | {int(valid_rrna['read_pairs']):,} | {valid_rrna['fraction']:.2%} |
| Barcode-rejected | {rejected:,} | {int(rejected_rrna['read_pairs']):,} | {rejected_rrna['fraction']:.2%} |

The primary rRNA definition is at least 50 aligned bases at at least 95%
identity in the {preflight['r1_length']}-nt GEX R1. The sensitivity definition
(at least 30 aligned bases at at least 90% identity) remains in
`population_summary.csv`.

## Barcode extraction

Production barcode-valid pairs: **{valid:,} ({valid / raw:.2%})**. Production
barcode-rejected pairs: **{rejected:,} ({rejected / raw:.2%})**.

| Independent round | Exact or uniquely corrected | Fraction of raw pairs |
|---|---:|---:|
{round_lines}

The decoder used the barcode layout `{kit}` v{contract['chemistry']}, {well_phrase},
and the full {contract['round_sequence_counts']['1']}-sequence Round-1
collection.

## rRNA family composition

| rRNA family | R1 pairs | Fraction of R1 rRNA |
|---|---:|---:|
{family_lines}

## Barcode-valid rRNA by Round-1 probe type

| Probe type | Barcode-valid pairs | R1 rRNA pairs | R1 rRNA fraction |
|---|---:|---:|---:|
{probe_lines}

## Technical boundaries

- Inputs comprised {preflight['fastq_pair_count']} unique paired FASTQ lanes
  and passed gzip integrity, per-record mate-name parity, and fixed-length
  checks (R1 {preflight['r1_length']} nt; R2 {preflight['r2_length']} nt).
{r2_boundary}
- Source FASTQs were opened read-only. No read identifiers, barcode sequences,
  or raw sequences are retained in the durable audit products.
"""
    report_path = output_dir / f"{args.project}_RRNA_AUDIT.md"
    report_path.write_text(report)
    validation = {
        "schema_version": 1,
        "project": args.project,
        "validated": True,
        "raw_equals_valid_plus_rejected": True,
        "raw_matches_preflight": True,
        "rrna_partitions_by_barcode_status": True,
        "rrna_families_reconcile": True,
        "barcode_contract_matches_expected": True,
        "r2_mode_matches_expected": True,
        "kit": kit,
        "chemistry": contract["chemistry"],
        "physical_sample_wells": wells,
        "r2_rrna_analysis": run["r2_rrna_analysis"],
        "r1_length": int(preflight["r1_length"]),
        "r2_length": int(preflight["r2_length"]),
        "report_path": str(report_path),
    }
    (output_dir / "validation.json").write_text(
        json.dumps(validation, indent=2, sort_keys=True) + "\n"
    )
    print(report_path)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)

    preflight = subparsers.add_parser("preflight-fastq")
    preflight.add_argument("--fastq-manifest", required=True)
    preflight.add_argument("--task-index", type=int, required=True)
    preflight.add_argument("--output-dir", required=True)
    preflight.add_argument("--threads", type=int, default=4)
    preflight.add_argument("--expected-r1-length", type=int, default=54)
    preflight.add_argument("--expected-r2-length", type=int, default=61)
    preflight.set_defaults(func=preflight_command)

    aggregate = subparsers.add_parser("aggregate-preflight")
    aggregate.add_argument("--project", required=True)
    aggregate.add_argument("--fastq-manifest", required=True)
    aggregate.add_argument("--preflight-dir", required=True)
    aggregate.add_argument("--output-dir", required=True)
    aggregate.add_argument("--expected-pairs", type=int, default=16)
    aggregate.add_argument("--expected-r1-length", type=int, default=54)
    aggregate.add_argument("--expected-r2-length", type=int, default=61)
    aggregate.set_defaults(func=aggregate_preflight)

    finalize = subparsers.add_parser("finalize")
    finalize.add_argument("--project", required=True)
    finalize.add_argument("--output-dir", required=True)
    finalize.add_argument(
        "--title",
        default="THP-1 Sublibrary 11 Full rRNA Audit",
        help="Level-1 heading of the generated per-library report",
    )
    finalize.add_argument(
        "--expected-kit",
        default="WT_mega",
        help="Parse kit the audit must have decoded with",
    )
    finalize.add_argument(
        "--expected-sample-wells",
        type=int,
        default=96,
        help="Number of physical Round-1 wells the audit must have used",
    )
    finalize.add_argument(
        "--expected-r2-mode",
        choices=["enabled", "disabled-short-read"],
        default="disabled-short-read",
        help="R2 rRNA analysis mode the audit must have run in",
    )
    finalize.set_defaults(func=finalize_command)
    return parser


def main() -> None:
    args = build_parser().parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
