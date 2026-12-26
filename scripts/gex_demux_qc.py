#!/usr/bin/env python3
"""Sample sheets, index-orientation choice, and QC for a bcl2fastq GEX run.

The rRNA audit downstream of this script asserts that every FASTQ has a single
R1 length and a single R2 length, and that R2 carries the Parse technical
amplicon. Both facts are established here rather than assumed.
"""

from __future__ import annotations

import argparse
import gzip
import json
import xml.etree.ElementTree as ElementTree
from pathlib import Path

import pandas as pd
import yaml


COMPLEMENT = str.maketrans("ACGTN", "TGCAN")
SAMPLE_COLUMNS = ("sample_id", "condition", "level", "index", "index2")
# i7 orientation is fixed by the sequencing chemistry, but i5 differs between
# instrument workflows. Probing all four combinations costs one tile and turns a
# silent 100%-undetermined run into an explicit failure.
ORIENTATIONS = ("i7fwd_i5fwd", "i7fwd_i5rc", "i7rc_i5fwd", "i7rc_i5rc")


def reverse_complement(sequence: str) -> str:
    return str(sequence).upper().translate(COMPLEMENT)[::-1]


def load_samples(path: Path) -> pd.DataFrame:
    frame = pd.read_csv(path, dtype={"index": str, "index2": str})
    missing = [name for name in SAMPLE_COLUMNS if name not in frame.columns]
    if missing:
        raise ValueError(f"{path} is missing columns: {missing}")
    if frame["sample_id"].duplicated().any():
        raise ValueError(f"{path} contains duplicate sample_id values")
    for column in ("index", "index2"):
        frame[column] = frame[column].astype(str).str.upper()
    if frame.duplicated(["index", "index2"]).any():
        raise ValueError(f"{path} contains duplicate index pairs")
    return frame


def oriented_indexes(frame: pd.DataFrame, orientation: str) -> pd.DataFrame:
    if orientation not in ORIENTATIONS:
        raise ValueError(f"Unknown orientation: {orientation}")
    result = frame.copy()
    if orientation.startswith("i7rc"):
        result["index"] = result["index"].map(reverse_complement)
    if orientation.endswith("i5rc"):
        result["index2"] = result["index2"].map(reverse_complement)
    return result


def render_samplesheet(frame: pd.DataFrame) -> str:
    lines = [
        "[Header]",
        "IEMFileVersion,4",
        "",
        "[Settings]",
        "",
        "[Data]",
        "Sample_ID,index,index2",
    ]
    # Iterate as dicts: a column literally named "index" collides with the
    # namedtuple field that itertuples reserves for the frame index.
    lines.extend(
        f"{row['sample_id']},{row['index']},{row['index2']}"
        for row in frame.to_dict("records")
    )
    return "\n".join(lines) + "\n"


def write_samplesheet_command(args) -> None:
    frame = oriented_indexes(
        load_samples(Path(args.samples)), args.orientation
    )
    destination = Path(args.output)
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(render_samplesheet(frame))
    print(destination)


def bases_mask(run_info_path: Path, data_cycles: int = 0) -> str:
    """Build a --use-bases-mask from the run's own declared cycle counts.

    ``data_cycles`` truncates each non-index read to that many cycles, which the
    index-orientation probe uses to avoid converting 300 cycles it will not read.
    The remainder is spelled out as an explicit ``n<count>`` rather than ``n*`` so
    the mask never depends on shell globbing.
    """
    reads = []
    for read in ElementTree.parse(run_info_path).getroot().iter("Read"):
        cycles = int(read.attrib["NumCycles"])
        indexed = str(read.attrib.get("IsIndexedRead", "N")).upper() == "Y"
        reads.append((cycles, indexed))
    if not reads:
        raise ValueError(f"{run_info_path} declares no reads")
    parts = []
    for cycles, indexed in reads:
        if indexed:
            parts.append(f"I{cycles}")
        elif data_cycles and data_cycles < cycles:
            parts.append(f"Y{data_cycles}n{cycles - data_cycles}")
        else:
            parts.append(f"Y{cycles}")
    return ",".join(parts)


def bases_mask_command(args) -> None:
    print(bases_mask(Path(args.run_info), args.data_cycles))


def summarize_stats(path: Path) -> dict:
    """Reduce a bcl2fastq Stats.json to assignment counts and unknown indexes."""
    stats = json.loads(Path(path).read_text())
    per_sample: dict[str, int] = {}
    perfect: dict[str, int] = {}
    assigned = 0
    undetermined = 0
    clusters_pf = 0
    for lane in stats.get("ConversionResults", []):
        clusters_pf += int(lane.get("TotalClustersPF", 0))
        for sample in lane.get("DemuxResults", []):
            name = str(sample["SampleId"])
            reads = int(sample.get("NumberReads", 0))
            per_sample[name] = per_sample.get(name, 0) + reads
            assigned += reads
            for metric in sample.get("IndexMetrics", []):
                counts = metric.get("MismatchCounts", {})
                perfect[name] = perfect.get(name, 0) + int(counts.get("0", 0))
        undetermined += int(lane.get("Undetermined", {}).get("NumberReads", 0))
    unknown: dict[str, int] = {}
    for entry in stats.get("UnknownBarcodes", []):
        for barcode, count in entry.get("Barcodes", {}).items():
            unknown[barcode] = unknown.get(barcode, 0) + int(count)
    total = assigned + undetermined
    return {
        "assigned_reads": assigned,
        "undetermined_reads": undetermined,
        "total_reads": total,
        "clusters_pf": clusters_pf,
        "assigned_fraction": (assigned / total) if total else 0.0,
        "per_sample_reads": per_sample,
        "per_sample_perfect_index_reads": perfect,
        "top_unknown_barcodes": dict(
            sorted(unknown.items(), key=lambda item: item[1], reverse=True)[:20]
        ),
    }


def choose_orientation_command(args) -> None:
    probe_dir = Path(args.probe_dir)
    results = {}
    for orientation in ORIENTATIONS:
        stats_path = probe_dir / orientation / "Stats" / "Stats.json"
        if not stats_path.exists():
            raise FileNotFoundError(f"Probe result is missing: {stats_path}")
        results[orientation] = summarize_stats(stats_path)
    ranked = sorted(
        results.items(),
        key=lambda item: item[1]["assigned_fraction"],
        reverse=True,
    )
    winner, winner_stats = ranked[0]
    runner_up, runner_up_stats = ranked[1]
    winner_fraction = winner_stats["assigned_fraction"]
    runner_up_fraction = runner_up_stats["assigned_fraction"]
    ratio = (
        winner_fraction / runner_up_fraction
        if runner_up_fraction > 0
        else float("inf")
    )
    payload = {
        "schema_version": 1,
        "probe_dir": str(probe_dir.resolve()),
        "orientations": results,
        "selected": winner,
        "selected_assigned_fraction": winner_fraction,
        "runner_up": runner_up,
        "runner_up_assigned_fraction": runner_up_fraction,
        "separation_ratio": None if ratio == float("inf") else ratio,
        "minimum_assigned_fraction": args.minimum_assigned_fraction,
        "minimum_separation_ratio": args.minimum_separation_ratio,
    }
    destination = Path(args.output)
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    if winner_fraction < args.minimum_assigned_fraction or (
        ratio < args.minimum_separation_ratio
    ):
        top = winner_stats["top_unknown_barcodes"]
        observed = "\n".join(
            f"  {barcode}: {count:,}" for barcode, count in list(top.items())[:10]
        )
        raise SystemExit(
            "No index orientation demultiplexes this run cleanly.\n"
            f"Best was {winner} at {winner_fraction:.2%} assigned "
            f"(runner-up {runner_up} at {runner_up_fraction:.2%}).\n"
            "Most frequent observed index pairs:\n"
            f"{observed}\n"
            f"Full probe detail: {destination}"
        )
    print(winner)


def _read_fastq_sequences(path: Path, limit: int) -> list[str]:
    sequences = []
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as handle:
        while len(sequences) < limit:
            header = handle.readline()
            if not header:
                break
            sequence = handle.readline().rstrip("\r\n")
            handle.readline()
            handle.readline()
            sequences.append(sequence)
    return sequences


def verify_read_roles_command(args) -> None:
    """Confirm R2, not R1, carries the barcode amplicon.

    Split-pool geometry puts the cDNA in R1 and the technical amplicon (58 nt in
    the v3 read structure) in R2. A swapped manifest would silently align
    barcodes against the rRNA reference and report a meaningless rRNA fraction,
    so the roles are measured, not assumed. Whitelists and barcode windows come
    from the barcode layout of the config (``barcode_layout`` block, or the
    legacy ``splitpipe`` keys); the layout of ``--library`` is used, by default
    the first library of the config.
    """
    # Imported here rather than at module scope: the sample-sheet and QC
    # commands are also used from environments without the pipeline modules.
    try:
        import scripts.barcode_rejection_qc as barcode_qc
    except ModuleNotFoundError as error:
        if error.name not in ("scripts", "scripts.barcode_rejection_qc"):
            raise
        import barcode_rejection_qc as barcode_qc

    config_path = Path(args.config).resolve()
    cfg = barcode_qc.load_audit_config(config_path)
    library = getattr(args, "library", None)
    if not library:
        names = barcode_qc.pipeline_config.library_names(cfg)
        if not names:
            raise SystemExit(
                f"{config_path}: config key libraries is empty; verify-read-roles "
                "needs a library to load the barcode layout (--library)"
            )
        library = names[0]
    layout = barcode_qc.config_layout(cfg, config_path, library)
    kit, chemistry = barcode_qc.layout_labels(cfg, config_path, layout)
    contract = barcode_qc.audit_whitelist(layout, kit=kit, chemistry=chemistry)
    amplicon = contract.amplicon_sequence
    table = contract.barcode_table
    whitelists = {
        round_number: set(
            table.loc[table["bc_round"] == round_number, "sequence"].astype(str)
        )
        for round_number in (1, 2, 3)
    }
    # barcode_spans is ordered (UMI, BC1, BC2, BC3) in amplicon coordinates.
    spans = {
        round_number: contract.barcode_spans[round_number]
        for round_number in (1, 2, 3)
    }
    observed = {}
    for role, path in (("R1", Path(args.r1)), ("R2", Path(args.r2))):
        sequences = _read_fastq_sequences(path, args.records)
        if not sequences:
            raise ValueError(f"{path} contained no records")
        hits = 0
        for sequence in sequences:
            if all(
                sequence[start:end] in whitelists[round_number]
                for round_number, (start, end) in spans.items()
            ):
                hits += 1
        observed[role] = {
            "records": len(sequences),
            "all_three_rounds_exact": hits,
            "fraction": hits / len(sequences),
        }
    payload = {
        "schema_version": 1,
        "kit": kit,
        "chemistry": chemistry,
        "library": library,
        "whitelist_identity": contract.artifact_sha256,
        "amplicon_length": len(amplicon),
        "barcode_spans": {
            str(round_number): list(span) for round_number, span in spans.items()
        },
        "r1_path": str(Path(args.r1).resolve()),
        "r2_path": str(Path(args.r2).resolve()),
        "observed": observed,
        "barcode_read": (
            "R2"
            if observed["R2"]["fraction"] > observed["R1"]["fraction"]
            else "R1"
        ),
        "minimum_fraction": args.minimum_fraction,
    }
    destination = Path(args.output)
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    if payload["barcode_read"] != "R2":
        raise SystemExit(
            "R1 matched the barcode whitelist better than R2 "
            f"({observed['R1']['fraction']:.2%} versus "
            f"{observed['R2']['fraction']:.2%}). The mates are swapped relative "
            f"to the audit's expectation. Detail: {destination}"
        )
    if observed["R2"]["fraction"] < args.minimum_fraction:
        raise SystemExit(
            f"Only {observed['R2']['fraction']:.2%} of R2 records matched all "
            "three Round whitelists exactly, below the required "
            f"{args.minimum_fraction:.2%}. Either the barcode layout of the config "
            "(barcode_layout block, or splitpipe.kit/chemistry) is wrong or these "
            f"are not split-pool libraries. Detail: {destination}"
        )
    print(destination)


def _sample_fastq(fastq_dir: Path, sample_id: str, mate: str) -> Path:
    matches = sorted(fastq_dir.glob(f"{sample_id}_S*_{mate}_001.fastq.gz"))
    if len(matches) != 1:
        raise FileNotFoundError(
            f"Expected exactly one {mate} FASTQ for {sample_id}, "
            f"found {[str(path) for path in matches]}"
        )
    return matches[0]


def qc_command(args) -> None:
    samples = load_samples(Path(args.samples))
    stats = summarize_stats(Path(args.stats_json))
    fastq_dir = Path(args.fastq_dir).resolve()
    manifest_dir = Path(args.manifest_dir)
    manifest_dir.mkdir(parents=True, exist_ok=True)
    missing = [
        sample_id
        for sample_id in samples["sample_id"]
        if sample_id not in stats["per_sample_reads"]
    ]
    if missing:
        raise SystemExit(f"bcl2fastq produced no output for samples: {missing}")
    rows = []
    for row in samples.to_dict("records"):
        sample_id = str(row["sample_id"])
        reads = int(stats["per_sample_reads"][sample_id])
        perfect = int(stats["per_sample_perfect_index_reads"].get(sample_id, 0))
        r1 = _sample_fastq(fastq_dir, sample_id, "R1")
        r2 = _sample_fastq(fastq_dir, sample_id, "R2")
        manifest_path = manifest_dir / f"{sample_id}.csv"
        pd.DataFrame(
            [
                {
                    "lane_id": args.lane_id,
                    "r1_path": str(r1),
                    "r2_path": str(r2),
                }
            ]
        ).to_csv(manifest_path, index=False)
        rows.append(
            {
                "sample_id": sample_id,
                "condition": str(row["condition"]),
                "level": int(row["level"]),
                "reads": reads,
                "fraction_of_assigned": (
                    reads / stats["assigned_reads"] if stats["assigned_reads"] else 0.0
                ),
                "fraction_of_total": (
                    reads / stats["total_reads"] if stats["total_reads"] else 0.0
                ),
                "perfect_index_reads": perfect,
                "perfect_index_fraction": (perfect / reads) if reads else 0.0,
                "r1_path": str(r1),
                "r2_path": str(r2),
                "fastq_manifest": str(manifest_path.resolve()),
            }
        )
    table = pd.DataFrame(rows)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    table.to_csv(output_dir / "demux_sample_counts.csv", index=False)
    read_roles = (
        json.loads(Path(args.read_roles).read_text()) if args.read_roles else None
    )
    payload = {
        "schema_version": 1,
        "run_id": args.run_id,
        "fastq_dir": str(fastq_dir),
        "samples": len(table),
        "assigned_reads": stats["assigned_reads"],
        "undetermined_reads": stats["undetermined_reads"],
        "total_reads": stats["total_reads"],
        "clusters_pf": stats["clusters_pf"],
        "assigned_fraction": stats["assigned_fraction"],
        "undetermined_fraction": (
            stats["undetermined_reads"] / stats["total_reads"]
            if stats["total_reads"]
            else 0.0
        ),
        # An unindexed PhiX spike-in lands here by construction, so a non-trivial
        # undetermined fraction is expected rather than an error.
        "top_unknown_barcodes": stats["top_unknown_barcodes"],
        "per_sample": rows,
        "read_roles": read_roles,
    }
    destination = output_dir / "demux_qc.json"
    destination.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    print(destination)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)

    sheet = subparsers.add_parser("write-samplesheet")
    sheet.add_argument("--samples", required=True)
    sheet.add_argument("--orientation", required=True, choices=ORIENTATIONS)
    sheet.add_argument("--output", required=True)
    sheet.set_defaults(func=write_samplesheet_command)

    mask = subparsers.add_parser("bases-mask")
    mask.add_argument("--run-info", required=True)
    mask.add_argument(
        "--data-cycles",
        type=int,
        default=0,
        help="Truncate every non-index read to this many cycles; 0 keeps all",
    )
    mask.set_defaults(func=bases_mask_command)

    choose = subparsers.add_parser("choose-orientation")
    choose.add_argument("--probe-dir", required=True)
    choose.add_argument("--output", required=True)
    choose.add_argument("--minimum-assigned-fraction", type=float, default=0.60)
    choose.add_argument("--minimum-separation-ratio", type=float, default=3.0)
    choose.set_defaults(func=choose_orientation_command)

    roles = subparsers.add_parser("verify-read-roles")
    roles.add_argument("--config", required=True)
    roles.add_argument(
        "--library",
        default=None,
        help="Library whose barcode layout is used; default: the first library of the config",
    )
    roles.add_argument("--r1", required=True)
    roles.add_argument("--r2", required=True)
    roles.add_argument("--records", type=int, default=100_000)
    roles.add_argument("--minimum-fraction", type=float, default=0.20)
    roles.add_argument("--output", required=True)
    roles.set_defaults(func=verify_read_roles_command)

    qc = subparsers.add_parser("qc")
    qc.add_argument("--samples", required=True)
    qc.add_argument("--stats-json", required=True)
    qc.add_argument("--fastq-dir", required=True)
    qc.add_argument("--manifest-dir", required=True)
    qc.add_argument("--output-dir", required=True)
    qc.add_argument("--run-id", required=True)
    qc.add_argument("--lane-id", default="L001")
    qc.add_argument("--read-roles", default=None)
    qc.set_defaults(func=qc_command)
    return parser


def main() -> None:
    args = build_parser().parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
