#!/usr/bin/env python3
"""Full-raw GEX rRNA burden and barcode-failure audit.

The production command streams every paired GEX FASTQ record.  R1 rRNA
classification is independent of barcode status; the Step-1a barcode replay is
performed on R2 in the same pass only to avoid a second multi-billion-read
scan.  Read identifiers and sequences are never written to durable output.

Large STAR/BAM and memory-mapped join products live in task-specific scratch.
Only aggregate CSV/JSON products are installed under the durable output
directory.
"""

from __future__ import annotations

import argparse
import contextlib
import gzip
import hashlib
import itertools
import json
import math
import os
import shutil
import subprocess
import sys
import time
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Iterator, Mapping, Sequence

import numpy as np
import pandas as pd
import yaml

# Sibling imports (DESIGN.md section 14, rule 10). Barcode whitelists and the
# read structure come from the native barcode layout; no Parse module is used.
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
    import scripts.fastq_inputs as fastq_inputs
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.fastq_inputs"):
        raise
    import fastq_inputs

make_policy_corrector = barcode_qc.make_policy_corrector

# Barcode-contract modes of full-audit: the layout GEX Step 1a was made with
# (process directory, native or Parse-made), or the layout of the config (for
# libraries without a Step 1a run, e.g. external or protocol-test libraries).
CONTRACT_MODES = ("step1a", "config")


LIBRARIES = ("C1", "C2", "T1", "T2")
ANCHORS = {
    "C1": {"raw": 452_146_811, "valid": 307_020_753, "rejected": 145_126_058},
    "C2": {"raw": 363_646_678, "valid": 244_524_486, "rejected": 119_122_192},
    "T1": {"raw": 440_532_021, "valid": 295_657_828, "rejected": 144_874_193},
    "T2": {"raw": 424_520_644, "valid": 270_569_454, "rejected": 153_951_190},
}
LOADED_CELLS = {"C1": 16_250, "C2": 16_250, "T1": 18_750, "T2": 18_750}

ROUND_STATUS = {
    "not_evaluated": 0,
    "exact": 1,
    "unique_corrected": 2,
    "ambiguous": 3,
    "unmatched": 4,
    "contains_N": 5,
    "too_short": 6,
}
ROUND_STATUS_NAME = {value: key for key, value in ROUND_STATUS.items()}
PROBE_CODE = {
    "unresolved": 0,
    "N6": 1,
    "polyT": 2,
    "other": 3,
    "RTX_ibh": 4,
    "X_ibh": 5,
    "X_ibm": 6,
    "X_ibm_it": 7,
    "X_ith": 8,
    "X_itm": 9,
}
PROBE_NAME = {value: key for key, value in PROBE_CODE.items()}
FAMILY_CODE = {
    "none": 0,
    "18S": 1,
    "5.8S": 2,
    "28S": 3,
    "5S": 4,
    "MT-RNR1": 5,
    "MT-RNR2": 6,
    "ETS": 7,
    "ITS": 8,
    "rRNA_pseudogene": 9,
    "other_rRNA": 10,
    "ambiguous_rRNA": 11,
}
FAMILY_NAME = {value: key for key, value in FAMILY_CODE.items()}

# GRCh38 coordinates are 1-based closed here and converted at extraction.
CORE_REFERENCE_INTERVALS = (
    {
        "name": "45S",
        "accession": "NR_046235.3",
        "contig": "GL000220.1",
        "start": 105_424,
        "end": 118_780,
        "strand": "+",
        "family": "45S",
    },
    {
        "name": "5S",
        "accession": "NR_023374.1",
        "contig": "chr1",
        "start": 228_634_869,
        "end": 228_634_989,
        "strand": "-",
        "family": "5S",
    },
    {
        "name": "MT-RNR1",
        "accession": "NC_012920.1",
        "contig": "chrM",
        "start": 648,
        "end": 1_601,
        "strand": "+",
        "family": "MT-RNR1",
    },
    {
        "name": "MT-RNR2",
        "accession": "NC_012920.1",
        "contig": "chrM",
        "start": 1_671,
        "end": 3_229,
        "strand": "+",
        "family": "MT-RNR2",
    },
)

# Relative to NR_046235.3/45S, 1-based closed.
RRNA45_REGIONS = (
    ("ETS", 1, 3_654),
    ("18S", 3_655, 5_523),
    ("ITS", 5_524, 6_600),
    ("5.8S", 6_601, 6_757),
    ("ITS", 6_758, 7_924),
    ("28S", 7_925, 12_994),
    ("ETS", 12_995, 13_357),
)

PUBLISHED_FORBIDDEN_COLUMNS = {
    "read_id",
    "read_name",
    "qname",
    "sequence",
    "r1_sequence",
    "r2_sequence",
    "cell_barcode",
    "bc_wells",
    "barcode_sequence",
}

SMOKE_EXPECTED = {
    "raw": 100_000,
    "valid": 67_784,
    "rejected": 32_216,
    "all_r1_primary": 32_619,
    "valid_r1_primary": 20_227,
    "rejected_r1_primary": 12_392,
    "rejected_either_sensitivity": 13_148,
    "direct_l12": 426,
    "exploratory_l23": 138,
    "partial_barcode_no_boundary": 11_761,
    "no_barcode_round_no_boundary": 823,
    "paired_confirmed_l12": 416,
}

SMOKE_COMPACT_PRODUCTS = (
    "barcode_mask_summary.csv",
    "barcode_quality_summary.csv",
    "barcode_round_status_summary.csv",
    "barcode_structure_summary.csv",
    "junction_hotspots.csv",
    "junction_summary.csv",
    "molecule_proxy.json",
    "paired_overlap_summary.csv",
    "population_summary.csv",
    "probe_family_summary.csv",
    "probe_type_summary.csv",
    "rrna_family_summary.csv",
    "run_manifest.json",
    "star_multimap_reconciliation.csv",
    "summary.json",
)


def load_yaml(path: Path) -> dict:
    with path.open() as handle:
        payload = yaml.safe_load(handle)
    if not isinstance(payload, dict):
        raise ValueError(f"Expected mapping in {path}")
    return payload


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(4 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def sha256_text(value: str) -> str:
    return hashlib.sha256(value.encode()).hexdigest()


def reverse_complement(sequence: str) -> str:
    return sequence.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def normalize_read_name(header: str) -> str:
    token = header.strip().split()[0]
    if token.startswith("@"):
        token = token[1:]
    if token.endswith("/1") or token.endswith("/2"):
        token = token[:-2]
    return token


@dataclass(frozen=True)
class FastqRecord:
    header: str
    sequence: str
    quality: str


def read_fastq_record(handle) -> FastqRecord | None:
    header = handle.readline()
    if not header:
        return None
    sequence = handle.readline().rstrip("\r\n").upper()
    plus = handle.readline()
    quality = handle.readline().rstrip("\r\n")
    if not sequence or not plus or not quality:
        raise ValueError("Truncated FASTQ record")
    if not header.startswith("@") or not plus.startswith("+"):
        raise ValueError("Malformed FASTQ record")
    if len(sequence) != len(quality):
        raise ValueError("FASTQ sequence/quality lengths differ")
    return FastqRecord(header.rstrip("\r\n"), sequence, quality)


def iter_fastq_pairs(
    pairs: Sequence[tuple[str, str]],
) -> Iterator[tuple[FastqRecord, FastqRecord]]:
    """Yield all pairs and force gzip CRC validation by reading to EOF."""
    for r1_path, r2_path in pairs:
        opener1 = gzip.open if str(r1_path).endswith(".gz") else open
        opener2 = gzip.open if str(r2_path).endswith(".gz") else open
        with opener1(r1_path, "rt") as r1_handle, opener2(
            r2_path, "rt"
        ) as r2_handle:
            record_number = 0
            while True:
                r1 = read_fastq_record(r1_handle)
                r2 = read_fastq_record(r2_handle)
                if r1 is None and r2 is None:
                    break
                if r1 is None or r2 is None:
                    raise ValueError(
                        f"R1/R2 record-count mismatch: {r1_path}, {r2_path}"
                    )
                record_number += 1
                if normalize_read_name(r1.header) != normalize_read_name(r2.header):
                    raise ValueError(
                        f"R1/R2 name mismatch in {r1_path} at {record_number:,}"
                    )
                yield r1, r2


def load_fastq_pair_manifest(path: Path) -> list[tuple[str, str]]:
    """Load an explicit, ordered R1/R2 manifest without discovering FASTQs."""
    frame = pd.read_csv(path)
    required = {"r1_path", "r2_path"}
    missing = sorted(required - set(frame.columns))
    if missing:
        raise ValueError(f"FASTQ manifest is missing columns: {missing}")
    if frame.empty:
        raise ValueError("FASTQ manifest has no pairs")
    pairs = []
    used_paths = set()
    for row_number, row in enumerate(frame.to_dict("records"), start=1):
        r1 = Path(str(row["r1_path"])).resolve()
        r2 = Path(str(row["r2_path"])).resolve()
        if not r1.is_file() or not r2.is_file():
            raise FileNotFoundError(
                f"FASTQ manifest row {row_number} does not resolve: {r1}, {r2}"
            )
        if r1 == r2:
            raise ValueError(f"FASTQ manifest row {row_number} uses one file twice")
        for path_value in (r1, r2):
            if path_value in used_paths:
                raise ValueError(f"FASTQ manifest reuses a file: {path_value}")
            used_paths.add(path_value)
        pairs.append((str(r1), str(r2)))
    return pairs


def load_expected_records(path: Path, pairs: Sequence[tuple[str, str]]) -> int:
    payload = json.loads(path.read_text())
    expected = int(payload["total_paired_records"])
    if expected <= 0:
        raise ValueError("Expected-record manifest must contain a positive count")
    manifest_pairs = payload.get("fastq_pairs")
    if manifest_pairs is not None:
        observed_pairs = [
            {"r1_path": str(Path(r1).resolve()), "r2_path": str(Path(r2).resolve())}
            for r1, r2 in pairs
        ]
        normalized_manifest = [
            {
                "r1_path": str(Path(item["r1_path"]).resolve()),
                "r2_path": str(Path(item["r2_path"]).resolve()),
            }
            for item in manifest_pairs
        ]
        if normalized_manifest != observed_pairs:
            raise ValueError(
                "Expected-record manifest FASTQ order does not match audit input"
            )
    if payload.get("validated") is not True:
        raise ValueError("Expected-record manifest is not marked validated")
    return expected


def resolve_source_fasta(cfg: Mapping, override: str | None) -> Path:
    if override:
        return Path(override).resolve()
    configured = cfg.get("rrna_barcode_diagnostic", {}).get("source_fasta")
    if configured:
        return Path(str(configured)).resolve()
    genome_dir = Path(str(cfg["paths"]["genome_dir"])).resolve()
    candidate = genome_dir.parent / "refdata-gex-GRCh38-2024-A" / "fasta" / "genome.fa"
    if candidate.exists():
        return candidate
    raise FileNotFoundError(
        "Set rrna_barcode_diagnostic.source_fasta or pass --source-fasta"
    )


def parse_gtf_attributes(value: str) -> dict[str, str]:
    attributes = {}
    for item in value.rstrip().split(";"):
        item = item.strip()
        if not item:
            continue
        key, _, val = item.partition(" ")
        attributes[key] = val.strip().strip('"')
    return attributes


def iter_gencode_rrna_features(path: Path) -> Iterator[dict]:
    opener = gzip.open if str(path).endswith(".gz") else open
    accepted = {"rRNA", "rRNA_pseudogene"}
    with opener(path, "rt") as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip().split("\t")
            if len(fields) != 9 or fields[2] != "gene":
                continue
            attrs = parse_gtf_attributes(fields[8])
            gene_type = attrs.get("gene_type", attrs.get("gene_biotype", ""))
            if gene_type not in accepted:
                continue
            yield {
                "contig": fields[0],
                "start": int(fields[3]),
                "end": int(fields[4]),
                "strand": fields[6],
                "gene_id": attrs.get("gene_id", "unknown").split(".")[0],
                "gene_name": attrs.get("gene_name", ""),
                "gene_type": gene_type,
            }


def write_fasta_record(handle, name: str, sequence: str, width: int = 80) -> None:
    handle.write(f">{name}\n")
    for start in range(0, len(sequence), width):
        handle.write(sequence[start : start + width] + "\n")


def prepare_reference(args) -> None:
    """Build and pin the small core+sensitivity STAR reference."""
    try:
        import pysam
    except ImportError as exc:
        raise RuntimeError("prepare-reference requires pysam in splitpipe") from exc

    config_path = Path(args.config).resolve()
    cfg = load_yaml(config_path)
    source_fasta = resolve_source_fasta(cfg, args.source_fasta)
    gtf_path = Path(args.gencode_gtf).resolve() if args.gencode_gtf else None
    if not source_fasta.exists():
        raise FileNotFoundError(source_fasta)
    if gtf_path is not None and not gtf_path.exists():
        raise FileNotFoundError(gtf_path)
    if gtf_path is None and not args.allow_core_only:
        raise FileNotFoundError(
            "GENCODE v44 GTF is required unless --allow-core-only is explicit"
        )

    reference_dir = Path(args.reference_dir).resolve()
    reference_dir.mkdir(parents=True, exist_ok=True)
    fasta_path = reference_dir / "human_rrna_core_sensitivity.fa"
    manifest_path = reference_dir / "reference_manifest.json"
    star_dir = reference_dir / "star"
    if star_dir.exists() and not args.force:
        raise FileExistsError(
            f"{star_dir} already exists; use --force only for an intentional rebuild"
        )
    if star_dir.exists():
        shutil.rmtree(star_dir)

    fasta = pysam.FastaFile(str(source_fasta))
    source_contigs = set(fasta.references)
    components = []
    with fasta_path.open("w") as output:
        for item in CORE_REFERENCE_INTERVALS:
            if item["contig"] not in source_contigs:
                raise ValueError(f"Source FASTA lacks {item['contig']}")
            sequence = fasta.fetch(
                item["contig"], item["start"] - 1, item["end"]
            ).upper()
            if item["strand"] == "-":
                sequence = reverse_complement(sequence)
            expected_length = item["end"] - item["start"] + 1
            if len(sequence) != expected_length:
                raise AssertionError(f"Length mismatch for {item['name']}")
            name = f"CORE_{item['name']}"
            write_fasta_record(output, name, sequence)
            components.append(
                {
                    **item,
                    "reference_name": name,
                    "length": len(sequence),
                    "sha256": sha256_text(sequence),
                    "source": "GRCh38 source FASTA",
                }
            )

        sensitivity_n = 0
        if gtf_path is not None:
            for feature in iter_gencode_rrna_features(gtf_path):
                if feature["contig"] not in source_contigs:
                    continue
                sequence = fasta.fetch(
                    feature["contig"], feature["start"] - 1, feature["end"]
                ).upper()
                if feature["strand"] == "-":
                    sequence = reverse_complement(sequence)
                if len(sequence) < 30:
                    continue
                name = (
                    f"GENCODEv44_{feature['gene_type']}_"
                    f"{feature['gene_id']}_{sensitivity_n}"
                )
                write_fasta_record(output, name, sequence)
                components.append(
                    {
                        **feature,
                        "reference_name": name,
                        "length": len(sequence),
                        "sha256": sha256_text(sequence),
                        "source": "GENCODE v44 primary-assembly GTF",
                        "family": feature["gene_type"],
                    }
                )
                sensitivity_n += 1
    fasta.close()

    manifest = {
        "schema_version": 1,
        "created_unix": time.time(),
        "source_fasta": {
            "path": str(source_fasta),
            "fai_sha256": sha256_file(Path(str(source_fasta) + ".fai")),
        },
        "gencode_v44_gtf": (
            {"path": str(gtf_path), "sha256": sha256_file(gtf_path)}
            if gtf_path is not None
            else None
        ),
        "fasta": {
            "path": str(fasta_path),
            "sha256": sha256_file(fasta_path),
        },
        "components": components,
        "rrna45_regions": [
            {"family": family, "start": start, "end": end}
            for family, start, end in RRNA45_REGIONS
        ],
        "excludes_ribosomal_protein_mrna": True,
    }
    manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")

    star_dir.mkdir()
    command = [
        args.star,
        "--runMode",
        "genomeGenerate",
        "--runThreadN",
        str(args.threads),
        "--genomeDir",
        str(star_dir),
        "--genomeFastaFiles",
        str(fasta_path),
        "--genomeSAindexNbases",
        "7",
        "--genomeChrBinNbits",
        "12",
        "--limitGenomeGenerateRAM",
        str(8_000_000_000),
    ]
    subprocess.run(command, check=True)
    manifest["star"] = {
        "directory": str(star_dir),
        "command": command,
        "genome_file_sha256": sha256_file(star_dir / "Genome"),
    }
    manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    print(manifest_path)


def calibration_counts(
    corrector,
    r2_paths: Sequence[str],
    sample_start: int = 3_000_000,
    sample_end: int = 4_000_000,
) -> Counter:
    """Count perfect barcode combinations across a deterministic R2 window.

    The pilot default reads records 3,000,000-4,000,000 and requires the library
    to be at least that deep. A ``sample_end`` of 0 instead consumes every record
    from ``sample_start`` onward, which is the only workable window for libraries
    shorter than the pilot default (for example a MiSeq protocol test).
    """
    exhaustive = sample_end == 0
    if not exhaustive and sample_end <= sample_start:
        raise ValueError(
            f"Calibration window must be non-empty: "
            f"start={sample_start:,}, end={sample_end:,}"
        )
    counts = Counter()
    index = 0
    for path in r2_paths:
        opener = gzip.open if str(path).endswith(".gz") else open
        with opener(path, "rt") as handle:
            while exhaustive or index < sample_end:
                record = read_fastq_record(handle)
                if record is None:
                    break
                if index >= sample_start:
                    umi, bc1, bc2, bc3 = corrector.raw_parts(record.sequence)
                    if (
                        umi
                        and bc1 in corrector.sequences_by_round[1]
                        and bc2 in corrector.sequences_by_round[2]
                        and bc3 in corrector.sequences_by_round[3]
                    ):
                        counts[(bc1, bc2, bc3)] += 1
                index += 1
        if not exhaustive and index >= sample_end:
            break
    if not exhaustive and index < sample_end:
        raise ValueError(
            f"Calibration requested through {sample_end:,}, found {index:,}"
        )
    if index <= sample_start:
        raise ValueError(
            f"Calibration window starts at {sample_start:,} but only "
            f"{index:,} R2 records exist"
        )
    return counts


def independent_round_status(corrector, sequence: str) -> tuple[int, int, int]:
    _umi, raw1, raw2, raw3 = corrector.raw_parts(sequence)
    if not raw1:
        return (ROUND_STATUS["too_short"],) * 3
    result = []
    for round_number, raw in enumerate((raw1, raw2, raw3), start=1):
        if "N" in raw:
            result.append(ROUND_STATUS["contains_N"])
            continue
        distance, candidates = corrector.index_by_round[round_number].match(
            raw, max_dist=2
        )
        if distance is None or not candidates:
            result.append(ROUND_STATUS["unmatched"])
        elif len(candidates) != 1:
            result.append(ROUND_STATUS["ambiguous"])
        elif int(distance) == 0:
            result.append(ROUND_STATUS["exact"])
        else:
            result.append(ROUND_STATUS["unique_corrected"])
    return tuple(result)


def round_pass_mask(statuses: Sequence[int]) -> int:
    passing = {ROUND_STATUS["exact"], ROUND_STATUS["unique_corrected"]}
    return sum((1 << index) for index, value in enumerate(statuses) if value in passing)


def phred_scores(quality: str) -> np.ndarray:
    return np.frombuffer(quality.encode("ascii"), dtype=np.uint8).astype(np.int16) - 33


def update_quality_counters(
    counters: Counter,
    sequence: str,
    quality: str,
    corrector,
    statuses: Sequence[int],
) -> None:
    scores = phred_scores(quality)
    for round_number, symbol in enumerate(("1", "2", "3"), start=1):
        start, end = corrector.spans[symbol]
        status = ROUND_STATUS_NAME[int(statuses[round_number - 1])]
        segment = sequence[start:end]
        segment_scores = scores[start:end]
        key = (round_number, status)
        counters[(key, "segments")] += 1
        counters[(key, "bases")] += len(segment)
        counters[(key, "q30_bases")] += int((segment_scores >= 30).sum())
        counters[(key, "phred_sum")] += int(segment_scores.sum())
        counters[(key, "n_bases")] += segment.count("N")
        for position, (base, score) in enumerate(zip(segment, segment_scores), start=1):
            pkey = (round_number, status, position)
            counters[(pkey, "bases")] += 1
            counters[(pkey, "q30_bases")] += int(score >= 30)
            counters[(pkey, "phred_sum")] += int(score)
            counters[(pkey, "n_bases")] += int(base == "N")


def probe_type_maps_from_frame(
    frame: pd.DataFrame,
) -> tuple[dict[str, int], dict[str, str], dict[str, int]]:
    round1 = frame[frame["bc_round"].astype(int) == 1]
    seq_to_probe = {}
    seq_to_wind = {}
    bci_to_probe = {}
    for row in round1.to_dict("records"):
        raw_stype = str(row.get("stype", ""))
        stype = raw_stype.upper()
        if stype == "R":
            probe_name = "N6"
        elif stype == "T":
            probe_name = "polyT"
        elif raw_stype in PROBE_CODE:
            probe_name = raw_stype
        else:
            probe_name = "other"
        probe = PROBE_CODE[probe_name]
        sequence = str(row["sequence"]).upper()
        seq_to_probe[sequence] = probe
        seq_to_wind[sequence] = str(int(row["wind"])).zfill(2)
        bci_to_probe[str(int(row["bci"]))] = probe
    return seq_to_probe, seq_to_wind, bci_to_probe


def probe_type_maps(
    barcode_csv: Path,
) -> tuple[dict[str, int], dict[str, str], dict[str, int]]:
    return probe_type_maps_from_frame(pd.read_csv(barcode_csv, comment="#"))


def hash_cell_umi(cell: str, umi: str) -> int:
    if not cell or not umi:
        return 0
    # CPython's SipHash-backed string hash is substantially cheaper than
    # constructing a cryptographic digest for >1.6 billion records. Production
    # wrappers set PYTHONHASHSEED=0 so this molecule proxy is reproducible.
    value = hash(f"{cell}\x1f{umi}") & ((1 << 64) - 1)
    return value or 1


def wilson_interval(successes: int, total: int, z: float = 1.95996398454) -> tuple[float, float]:
    if total <= 0:
        return (float("nan"), float("nan"))
    p = successes / total
    denominator = 1 + z * z / total
    center = (p + z * z / (2 * total)) / denominator
    half = z * math.sqrt(p * (1 - p) / total + z * z / (4 * total * total)) / denominator
    return max(0.0, center - half), min(1.0, center + half)


def alignment_call(
    aligned_bases: int,
    edit_bases: int,
    *,
    primary_min_aligned: int = 50,
    primary_min_identity: float = 0.95,
    sensitivity_min_aligned: int = 30,
    sensitivity_min_identity: float = 0.90,
) -> tuple[bool, bool, float]:
    identity = (
        max(0.0, (aligned_bases - edit_bases) / aligned_bases)
        if aligned_bases
        else 0.0
    )
    primary = aligned_bases >= primary_min_aligned and identity >= primary_min_identity
    sensitivity = (
        aligned_bases >= sensitivity_min_aligned
        and identity >= sensitivity_min_identity
    )
    return primary, sensitivity, identity


def family_for_alignment(
    reference_name: str,
    reference_start: int,
    reference_end: int,
    manifest: Mapping,
) -> str:
    component = next(
        (
            item
            for item in manifest["components"]
            if item["reference_name"] == reference_name
        ),
        None,
    )
    if component is None:
        return "other_rRNA"
    if reference_name == "CORE_45S":
        overlaps = []
        for family, start, end in RRNA45_REGIONS:
            overlap = max(
                0,
                min(reference_end, end) - max(reference_start + 1, start) + 1,
            )
            overlaps.append((overlap, family))
        return max(overlaps)[1] if max(overlaps)[0] else "other_rRNA"
    family = str(component.get("family", "other_rRNA"))
    if family == "rRNA":
        return "other_rRNA"
    return family if family in FAMILY_CODE else "other_rRNA"


class HyperLogLog:
    """Small fixed-memory unique-molecule proxy."""

    def __init__(self, precision: int = 16):
        if precision < 10 or precision > 20:
            raise ValueError("HyperLogLog precision must be 10-20")
        self.precision = precision
        self.registers = np.zeros(1 << precision, dtype=np.uint8)

    def add_hashes(self, values: np.ndarray) -> None:
        values = np.asarray(values, dtype=np.uint64)
        values = values[values != 0]
        for value in values:
            integer = int(value)
            register = integer >> (64 - self.precision)
            suffix = integer & ((1 << (64 - self.precision)) - 1)
            rank = (
                (64 - self.precision) - suffix.bit_length() + 1
                if suffix
                else 64 - self.precision + 1
            )
            if rank > self.registers[register]:
                self.registers[register] = rank

    def estimate(self) -> float:
        m = len(self.registers)
        alpha = 0.7213 / (1 + 1.079 / m)
        raw = alpha * m * m / np.power(
            2.0, -self.registers.astype(float)
        ).sum()
        zero = int((self.registers == 0).sum())
        if raw <= 2.5 * m and zero:
            return m * math.log(m / zero)
        return float(raw)


def resolve_star(value: str | None, cfg: Mapping) -> str:
    if value:
        return value
    configured = cfg.get("rrna_barcode_diagnostic", {}).get("star")
    if configured:
        return str(configured)
    discovered = shutil.which("STAR")
    if discovered:
        return discovered
    raise FileNotFoundError(
        "STAR is not on PATH; pass --star or set config key "
        "rrna_barcode_diagnostic.star to the STAR executable"
    )


def star_command(
    star: str,
    reference_dir: Path,
    fifo: Path,
    prefix: Path,
    threads: int,
) -> list[str]:
    return [
        star,
        "--genomeDir",
        str(reference_dir / "star"),
        "--runThreadN",
        str(threads),
        "--readFilesIn",
        str(fifo),
        "--outFileNamePrefix",
        str(prefix),
        "--outSAMtype",
        "BAM",
        "Unsorted",
        "--outSAMunmapped",
        "None",
        "--outSAMattributes",
        "NH",
        "HI",
        "AS",
        "nM",
        "NM",
        "MD",
        "--outFilterMultimapNmax",
        "1000",
        "--winAnchorMultimapNmax",
        "1000",
        "--outSAMmultNmax",
        "1",
        "--outFilterMatchNmin",
        "25",
        "--outFilterMatchNminOverLread",
        "0",
        "--outFilterScoreMinOverLread",
        "0",
        "--outFilterMismatchNoverReadLmax",
        "0.20",
        "--alignEndsType",
        "Local",
        "--alignIntronMax",
        "1",
        "--alignMatesGapMax",
        "1",
        "--seedSearchStartLmax",
        "20",
    ]


def open_star_process(
    command: Sequence[str],
    log_path: Path,
) -> tuple[subprocess.Popen, object]:
    log_handle = log_path.open("w")
    process = subprocess.Popen(
        list(command),
        stdout=log_handle,
        stderr=subprocess.STDOUT,
        text=True,
    )
    return process, log_handle


def require_star_startup(
    processes: Sequence[tuple[str, subprocess.Popen]],
    seconds: float = 1.0,
) -> None:
    """Fail before opening FIFOs if STAR rejected arguments/reference."""
    deadline = time.time() + seconds
    while time.time() < deadline:
        failures = [
            (name, process.returncode)
            for name, process in processes
            if process.poll() is not None
        ]
        if failures:
            raise RuntimeError(f"STAR failed during startup: {failures}")
        time.sleep(0.1)


def write_fastq(handle, serial: int, record: FastqRecord) -> None:
    handle.write(
        f"@r{serial}\n{record.sequence}\n+\n{record.quality}\n"
    )


def synthetic_serial(qname: str) -> int:
    if not qname.startswith("r") or not qname[1:].isdigit():
        raise ValueError(f"Unexpected synthetic query name: {qname!r}")
    return int(qname[1:])


def original_query_coordinates(alignment) -> tuple[int, int]:
    start = int(alignment.query_alignment_start)
    end = int(alignment.query_alignment_end)
    length = int(alignment.query_length)
    if alignment.is_reverse:
        return length - end, length - start
    return start, end


def original_query_sequence(alignment) -> str:
    sequence = alignment.query_sequence or ""
    return reverse_complement(sequence) if alignment.is_reverse else sequence


def alignment_candidate(alignment, manifest: Mapping) -> dict:
    aligned = int(
        sum(
            length
            for operation, length in (alignment.cigartuples or [])
            if operation in (0, 7, 8)
        )
    )
    nm = int(alignment.get_tag("NM")) if alignment.has_tag("NM") else aligned
    primary, sensitivity, identity = alignment_call(aligned, nm)
    short95 = aligned >= 30 and identity >= 0.95
    family = family_for_alignment(
        alignment.reference_name,
        int(alignment.reference_start),
        int(alignment.reference_end),
        manifest,
    )
    query_start, query_end = original_query_coordinates(alignment)
    sequence = original_query_sequence(alignment)
    l12 = (
        short95
        and abs(query_start - 44) <= 2
        and len(sequence) >= 50
        and sequence[38:44] == "TCCAAC"
        and sequence[44:50] != "CACCTC"
    )
    l23 = (
        short95
        and abs(query_start - 24) <= 2
        and len(sequence) >= 30
        and sequence[18:24] == "ATGAGG"
    )
    return {
        "aligned": aligned,
        "nm": nm,
        "identity": identity,
        "primary": primary,
        "sensitivity": sensitivity,
        "short95": short95,
        "family": family,
        "score": int(alignment.get_tag("AS")) if alignment.has_tag("AS") else aligned - nm,
        "query_start": query_start,
        "query_end": query_end,
        "direct_l12": l12,
        "exploratory_l23": l23,
        "reference_name": alignment.reference_name,
        "reference_start": int(alignment.reference_start),
        "strand": "-" if alignment.is_reverse else "+",
    }


def collapse_alignment_group(candidates: Sequence[dict]) -> dict:
    if not candidates:
        return {
            "primary": False,
            "sensitivity": False,
            "short95": False,
            "family": "none",
            "direct_l12": False,
            "exploratory_l23": False,
            "junction_details": [],
        }
    best_score = max(item["score"] for item in candidates)
    best = [item for item in candidates if item["score"] == best_score]
    passing_families = {
        item["family"] for item in best if item["sensitivity"]
    }
    if not passing_families:
        family = "none"
    elif len(passing_families) == 1:
        family = next(iter(passing_families))
    else:
        # Prefer a mature/core family if all ambiguity comes from the sensitivity
        # pseudogene panel; otherwise retain an explicit ambiguous label.
        core = passing_families - {"rRNA_pseudogene", "other_rRNA"}
        family = next(iter(core)) if len(core) == 1 else "ambiguous_rRNA"
    junction_details = []
    for junction_type, field in (
        ("direct_l12", "direct_l12"),
        ("exploratory_l23", "exploratory_l23"),
    ):
        eligible = [item for item in candidates if item[field]]
        if eligible:
            selected = max(
                eligible,
                key=lambda item: (
                    item["score"],
                    item["identity"],
                    item["aligned"],
                ),
            )
            junction_details.append(
                {
                    "junction_type": junction_type,
                    "family": selected["family"],
                    "reference_name": selected["reference_name"],
                    "reference_start_0based": selected["reference_start"],
                    "strand": selected["strand"],
                    "query_start_0based": selected["query_start"],
                }
            )
    return {
        "primary": any(item["primary"] for item in candidates),
        "sensitivity": any(item["sensitivity"] for item in candidates),
        "short95": any(item["short95"] for item in candidates),
        "family": family,
        "direct_l12": any(item["direct_l12"] for item in candidates),
        "exploratory_l23": any(item["exploratory_l23"] for item in candidates),
        "junction_details": junction_details,
    }


def parse_bam_to_memmap(
    bam_path: Path,
    array_path: Path,
    total_records: int,
    manifest: Mapping,
    *,
    mate: str,
    hotspot_path: Path | None = None,
) -> dict:
    try:
        import pysam
    except ImportError as exc:
        raise RuntimeError("full-audit requires pysam in splitpipe") from exc

    # columns: strict primary, sensitivity, family, short-95, L12, L23
    array = np.memmap(
        array_path, mode="w+", dtype=np.uint8, shape=(total_records, 6)
    )
    counters = Counter()
    hotspots = Counter()
    current_serial = None
    current = []

    def finish(serial: int | None, candidates: list[dict]) -> None:
        if serial is None:
            return
        call = collapse_alignment_group(candidates)
        array[serial, 0] = int(call["primary"])
        array[serial, 1] = int(call["sensitivity"])
        array[serial, 2] = FAMILY_CODE[call["family"]]
        array[serial, 3] = int(call["short95"])
        array[serial, 4] = int(call["direct_l12"])
        array[serial, 5] = int(call["exploratory_l23"])
        counters["mapped_serials"] += 1
        counters["primary_serials"] += int(call["primary"])
        counters["sensitivity_serials"] += int(call["sensitivity"])
        counters["direct_l12"] += int(call["direct_l12"])
        counters["exploratory_l23"] += int(call["exploratory_l23"])
        if mate == "R2":
            for detail in call["junction_details"]:
                hotspots[tuple(detail.values())] += 1

    with pysam.AlignmentFile(str(bam_path), "rb", check_sq=False) as handle:
        for alignment in handle.fetch(until_eof=True):
            if alignment.is_unmapped:
                continue
            serial = synthetic_serial(alignment.query_name)
            if serial < 0 or serial >= total_records:
                raise AssertionError(f"STAR serial is out of range: {serial}")
            if current_serial is None:
                current_serial = serial
            if serial != current_serial:
                finish(current_serial, current)
                current_serial = serial
                current = []
            current.append(alignment_candidate(alignment, manifest))
        finish(current_serial, current)
    array.flush()
    del array
    if hotspot_path is not None:
        columns = [
            "junction_type",
            "family",
            "reference_name",
            "reference_start_0based",
            "strand",
            "query_start_0based",
        ]
        hotspot_rows = [
            dict(zip(columns, values), read_pairs=count)
            for values, count in hotspots.items()
        ]
        hotspot_frame = pd.DataFrame(
            hotspot_rows, columns=columns + ["read_pairs"]
        )
        if not hotspot_frame.empty:
            hotspot_frame = hotspot_frame.sort_values(
                "read_pairs", ascending=False
            )
        hotspot_frame.to_csv(hotspot_path, index=False)
        counters["junction_hotspots"] = len(hotspot_frame)
        counters["top10_junction_hotspot_fraction"] = (
            float(hotspot_frame.head(10)["read_pairs"].sum())
            / float(hotspot_frame["read_pairs"].sum())
            if not hotspot_frame.empty
            else float("nan")
        )
    return dict(counters)


def trim_step1a_r1(record: FastqRecord) -> FastqRecord:
    tso = "AACGCAGAGTGAATGGG"
    position = record.sequence.find(tso, 0, 15 + len(tso))
    if position < 0:
        return record
    start = position + len(tso)
    return FastqRecord(
        record.header, record.sequence[start:], record.quality[start:]
    )


def paired_end_overlap(
    r1_sequence: str,
    r2_sequence: str,
    *,
    minimum_overlap: int = 20,
    minimum_identity: float = 0.95,
    anchor_length: int = 12,
) -> tuple[int, float, int]:
    """Return overlap, identity, and inferred fragment length without sequence."""
    left = r1_sequence.upper()
    right = reverse_complement(r2_sequence.upper())
    maximum = min(len(left), len(right))
    candidate_lengths = set()
    if maximum < minimum_overlap:
        return 0, float("nan"), 0
    # In a true suffix/prefix overlap, either terminal anchor identifies the
    # candidate overlap length. Requiring one exact 12-mer keeps this bounded
    # paired diagnostic inexpensive and conservative.
    terminal = left[-anchor_length:]
    start = 0
    while True:
        position = right.find(terminal, start)
        if position < 0:
            break
        candidate_lengths.add(position + anchor_length)
        start = position + 1
    initial = right[:anchor_length]
    start = 0
    while True:
        position = left.find(initial, start)
        if position < 0:
            break
        candidate_lengths.add(len(left) - position)
        start = position + 1
    best = (0, 0.0)
    for length in candidate_lengths:
        if length < minimum_overlap or length > maximum:
            continue
        a = left[-length:]
        b = right[:length]
        identity = sum(x == y for x, y in zip(a, b)) / length
        if identity >= minimum_identity and (length, identity) > best:
            best = (length, identity)
    if not best[0]:
        return 0, float("nan"), 0
    return best[0], best[1], len(left) + len(right) - best[0]


def aggregate_overlap_sample(
    sample_path: Path,
    annotation_path: Path,
    r1_call_path: Path,
    r2_call_path: Path,
    total_records: int,
    output_path: Path,
) -> pd.DataFrame:
    columns = ["serial", "overlap_bases", "overlap_identity", "fragment_length"]
    sample = pd.read_csv(sample_path, names=columns)
    annotation = np.memmap(
        annotation_path, mode="r", dtype=np.uint8, shape=(total_records, 12)
    )
    r1 = np.memmap(
        r1_call_path, mode="r", dtype=np.uint8, shape=(total_records, 6)
    )
    r2 = np.memmap(
        r2_call_path, mode="r", dtype=np.uint8, shape=(total_records, 6)
    )
    serials = sample["serial"].to_numpy(dtype=np.int64)
    sample["barcode_pass_mask"] = [
        format(value, "03b") for value in annotation[serials, 1]
    ]
    sample["rrna_status"] = np.where(
        (r1[serials, 0] == 1) | (r2[serials, 0] == 1),
        "primary_either_mate",
        np.where(
            (r1[serials, 1] == 1) | (r2[serials, 1] == 1),
            "sensitivity_only",
            "non_rrna",
        ),
    )
    rows = []
    for (rrna_status, mask), frame in sample.groupby(
        ["rrna_status", "barcode_pass_mask"], dropna=False
    ):
        supported = frame["overlap_bases"] > 0
        rows.append(
            {
                "rrna_status": rrna_status,
                "barcode_pass_mask": mask,
                "sampled_rejected_pairs": len(frame),
                "overlap_supported_pairs": int(supported.sum()),
                "overlap_supported_fraction": float(supported.mean()),
                "median_overlap_bases": float(
                    frame.loc[supported, "overlap_bases"].median()
                )
                if supported.any()
                else float("nan"),
                "median_inferred_fragment_length": float(
                    frame.loc[supported, "fragment_length"].median()
                )
                if supported.any()
                else float("nan"),
            }
        )
    result = pd.DataFrame(rows)
    result.to_csv(output_path, index=False)
    del annotation, r1, r2
    return result


def run_star_multimap_reconciliation(
    *,
    star: str,
    genome_dir: Path,
    fastq_path: Path,
    prefix: Path,
    threads: int,
    r1_call_path: Path,
    total_records: int,
    sampled_records: int,
    output_path: Path,
) -> dict:
    """Measure how many production-style NH>3 reads are explicitly rRNA."""
    command = [
        star,
        "--genomeDir",
        str(genome_dir),
        "--runThreadN",
        str(threads),
        "--readFilesIn",
        str(fastq_path),
        "--outFileNamePrefix",
        str(prefix),
        "--outSAMtype",
        "BAM",
        "Unsorted",
        "--outSAMunmapped",
        "None",
        "--outSAMattributes",
        "NH",
        "HI",
        "AS",
        "nM",
        "NM",
        "--outFilterMultimapNmax",
        "10000",
        "--winAnchorMultimapNmax",
        "10000",
        "--outSAMmultNmax",
        "1",
        "--clip3pAdapterSeq",
        reverse_complement("TCCAACCACCTC"),
    ]
    log_path = Path(str(prefix) + "driver.log")
    with log_path.open("w") as log:
        subprocess.run(command, check=True, stdout=log, stderr=subprocess.STDOUT)
    try:
        import pysam
    except ImportError as exc:
        raise RuntimeError("multimap reconciliation requires pysam") from exc

    r1_calls = np.memmap(
        r1_call_path, mode="r", dtype=np.uint8, shape=(total_records, 6)
    )
    sample_serials = set()
    with fastq_path.open() as sample_handle:
        while True:
            record = read_fastq_record(sample_handle)
            if record is None:
                break
            sample_serials.add(synthetic_serial(normalize_read_name(record.header)))
    if len(sample_serials) != sampled_records:
        raise AssertionError(
            f"Reconciliation sample has {len(sample_serials):,} unique records; "
            f"expected {sampled_records:,}"
        )
    seen = set()
    counts = Counter()
    counts["r1_rrna"] = int(
        sum(bool(r1_calls[serial, 0]) for serial in sample_serials)
    )
    bam_path = Path(str(prefix) + "Aligned.out.bam")
    with pysam.AlignmentFile(str(bam_path), "rb", check_sq=False) as handle:
        for alignment in handle.fetch(until_eof=True):
            if alignment.is_unmapped:
                continue
            serial = synthetic_serial(alignment.query_name)
            if serial in seen:
                continue
            seen.add(serial)
            nh = int(alignment.get_tag("NH")) if alignment.has_tag("NH") else 1
            too_many = nh > 3
            rrna = bool(r1_calls[serial, 0])
            counts["mapped"] += 1
            counts["production_too_many_loci_proxy"] += int(too_many)
            counts["rrna_and_too_many_loci"] += int(rrna and too_many)
    counts["sampled_barcode_valid"] = int(sampled_records)
    counts["not_output_by_high_allowance_star"] = int(sampled_records - len(seen))
    result = {
        "population": "deterministic barcode-valid R1 sample",
        "sampled_read_pairs": counts["sampled_barcode_valid"],
        "mapped_by_high_allowance_star": counts["mapped"],
        "production_too_many_loci_proxy_read_pairs": counts[
            "production_too_many_loci_proxy"
        ],
        "r1_rrna_read_pairs": counts["r1_rrna"],
        "rrna_and_too_many_loci_read_pairs": counts[
            "rrna_and_too_many_loci"
        ],
        "fraction_of_too_many_loci_explicitly_rrna": (
            counts["rrna_and_too_many_loci"]
            / counts["production_too_many_loci_proxy"]
            if counts["production_too_many_loci_proxy"]
            else float("nan")
        ),
        "not_output_by_high_allowance_star": counts[
            "not_output_by_high_allowance_star"
        ],
        "production_multimap_limit": 3,
        "sensitivity_multimap_limit": 10000,
        "command": command,
    }
    pd.DataFrame(
        [{key: value for key, value in result.items() if key != "command"}]
    ).to_csv(output_path, index=False)
    del r1_calls
    return result


def layout_probe_frame(layout) -> pd.DataFrame:
    """Round-1 decoding whitelist of a layout as ``bc_round, sequence, bci, wind, stype``.

    ``bci`` is the effective bci of the layout, the value the replica decoder
    reports in ``BarcodeCall.barcode_indices``.
    """
    rows = [
        {
            "bc_round": 1,
            "sequence": sequence,
            "bci": int(row.bci),
            "wind": int(row.wind),
            "stype": row.stype,
        }
        for sequence, row in layout.rounds[1].by_sequence.items()
    ]
    return pd.DataFrame(rows, columns=["bc_round", "sequence", "bci", "wind", "stype"])


def _layout_set_records(layout, contract) -> list[dict]:
    """Per-round barcode sets of a layout (ids, hashes, decoded sequences)."""
    records = []
    for round_number in (1, 2, 3):
        whitelist = layout.rounds[round_number]
        records.append(
            {
                "bc_round": round_number,
                "set_ids": list(whitelist.set_ids),
                "set_table_sha256": [
                    str(barcode_set.table_sha256) for barcode_set in whitelist.sets
                ],
                "sequences": int(
                    (contract.barcode_table["bc_round"] == round_number).sum()
                ),
            }
        )
    return records


def prepare_corrector(
    cfg: Mapping,
    config_path: Path,
    library: str,
    r2_paths: Sequence[str],
    *,
    contract_mode: str = "step1a",
    calibration_start: int = 3_000_000,
    calibration_end: int = 4_000_000,
):
    """Barcode whitelist, calibrated replica decoder and probe-type maps.

    ``contract_mode`` ``step1a``: the layout GEX Step 1a was made with, read
    from the library's process directory (``barcode_extraction.step1a_process_template``;
    native ``run_definition.json`` or Parse-made ``run_proc_def.json`` plus
    ``barcode_data.csv``). ``config``: the layout of the config
    (``barcode_layout`` block, or the legacy ``splitpipe`` keys), for libraries
    without a Step 1a run.
    """
    if contract_mode not in CONTRACT_MODES:
        raise ValueError(
            f"Unknown barcode contract mode {contract_mode!r}; "
            f"use one of {', '.join(CONTRACT_MODES)}"
        )
    config_layout = barcode_qc.config_layout(cfg, config_path, library)
    kit, chemistry = barcode_qc.layout_labels(cfg, config_path, config_layout)
    if contract_mode == "step1a":
        layout = barcode_contract.load_layout_contract(cfg, config_path, library)
        process_dir = barcode_contract.resolve_step1a_process_dir(
            {**cfg, "barcode_extraction": cfg.get("barcode_extraction") or {}},
            Path(config_path),
            library,
        )
        contract_source = {
            "mode": "persisted_step1a",
            "process_dir": str(process_dir),
            "vintage": "legacy" if layout.legacy else "native",
        }
    else:
        layout = config_layout
        contract_source = {"mode": "config_layout"}
    contract = barcode_qc.audit_whitelist(layout, kit=kit, chemistry=chemistry)
    seq_to_probe, _seq_to_wind, bci_to_probe = probe_type_maps_from_frame(
        layout_probe_frame(layout)
    )
    round1_stypes = (
        contract.barcode_table[contract.barcode_table["bc_round"] == 1]["stype"]
        .astype(str)
        .value_counts()
        .sort_index()
        .to_dict()
    )
    well_spec = barcode_qc.legacy_sample_well_spec(cfg, config_path, library=library)
    contract_source.update(
        {
            "whitelist_identity": layout.whitelist_identity,
            "layout_identity": layout.layout_identity,
            "read_structure": layout.read_structure.name,
            "samples": {
                name: len(winds) for name, winds in layout.samples.items()
            },
            "excluded_round1_wells": len(layout.excluded_round1_winds()),
            "round1_probe_types": {
                str(key): int(value) for key, value in round1_stypes.items()
            },
            "barcode_sets": _layout_set_records(layout, contract),
        }
    )
    if well_spec is not None:
        contract_source["sample_well_range"] = well_spec
    counts = calibration_counts(
        make_policy_corrector(contract, 2, {}),
        r2_paths,
        sample_start=calibration_start,
        sample_end=calibration_end,
    )
    corrector = make_policy_corrector(contract, 2, counts)
    return (
        contract,
        corrector,
        seq_to_probe,
        bci_to_probe,
        counts,
        contract_source,
    )


def quality_rows(library: str, counters: Counter) -> pd.DataFrame:
    rows = []
    keys = sorted(
        key for key, metric in counters if metric == "bases" and len(key) == 2
    )
    for key in keys:
        bases = counters[(key, "bases")]
        rows.append(
            {
                "sublibrary": library,
                "bc_round": key[0],
                "status": key[1],
                "cycle_within_barcode": 0,
                "segments": counters[(key, "segments")],
                "bases": bases,
                "q30_fraction": counters[(key, "q30_bases")] / bases if bases else float("nan"),
                "mean_phred": counters[(key, "phred_sum")] / bases if bases else float("nan"),
                "n_fraction": counters[(key, "n_bases")] / bases if bases else float("nan"),
            }
        )
    position_keys = sorted(
        key for key, metric in counters if metric == "bases" and len(key) == 3
    )
    for key in position_keys:
        bases = counters[(key, "bases")]
        rows.append(
            {
                "sublibrary": library,
                "bc_round": key[0],
                "status": key[1],
                "cycle_within_barcode": key[2],
                "segments": 0,
                "bases": bases,
                "q30_fraction": counters[(key, "q30_bases")] / bases if bases else float("nan"),
                "mean_phred": counters[(key, "phred_sum")] / bases if bases else float("nan"),
                "n_fraction": counters[(key, "n_bases")] / bases if bases else float("nan"),
            }
        )
    return pd.DataFrame(rows)


def summarize_memmaps(
    library: str,
    total: int,
    annotation_path: Path,
    molecule_path: Path,
    r1_path: Path,
    r2_path: Path,
    output_dir: Path,
    quality: Counter,
    chunk_size: int = 5_000_000,
    r2_rrna_enabled: bool = True,
) -> dict:
    annotation = np.memmap(
        annotation_path, mode="r", dtype=np.uint8, shape=(total, 12)
    )
    molecules = np.memmap(molecule_path, mode="r", dtype=np.uint64, shape=(total,))
    r1 = np.memmap(r1_path, mode="r", dtype=np.uint8, shape=(total, 6))
    r2 = np.memmap(r2_path, mode="r", dtype=np.uint8, shape=(total, 6))
    counters = Counter()
    family_counts = Counter()
    mask_counts = Counter()
    probe_counts = Counter()
    probe_family_counts = Counter()
    junction_counts = Counter()
    round_status_counts = Counter()
    structure_counts = Counter()
    all_rrna_hll = HyperLogLog()
    valid_rrna_hll = HyperLogLog()

    for start in range(0, total, chunk_size):
        end = min(total, start + chunk_size)
        ann = np.asarray(annotation[start:end])
        rr1 = np.asarray(r1[start:end])
        rr2 = np.asarray(r2[start:end])
        valid = ann[:, 0] == 1
        rejected = ~valid
        r2_evaluated = ann[:, 6] == 1
        r1_primary = rr1[:, 0] == 1
        r1_sensitivity = rr1[:, 1] == 1
        r2_primary = rr2[:, 0] == 1
        r2_sensitivity = rr2[:, 1] == 1
        concordant_family = (
            (rr1[:, 2] != FAMILY_CODE["none"])
            & (rr1[:, 2] == rr2[:, 2])
        )
        paired_support = (
            (rr1[:, 3] == 1)
            & r2_sensitivity
            & r2_evaluated
            & concordant_family
            if r2_rrna_enabled
            else np.zeros(len(ann), dtype=bool)
        )
        paired_rescue = paired_support & ~r1_primary
        r1_paired_supported = r1_primary | paired_support
        either_primary = (
            r1_primary | r2_primary if r2_rrna_enabled else r1_primary
        )
        either_sensitivity = (
            r1_sensitivity | r2_sensitivity
            if r2_rrna_enabled
            else r1_sensitivity
        )

        counters["raw"] += len(ann)
        counters["valid"] += int(valid.sum())
        counters["rejected"] += int(rejected.sum())
        for population, selection in (
            ("all", np.ones(len(ann), dtype=bool)),
            ("valid", valid),
            ("rejected", rejected),
        ):
            counters[f"{population}_r1_primary"] += int(
                (selection & r1_primary).sum()
            )
            counters[f"{population}_r1_sensitivity"] += int(
                (selection & r1_sensitivity).sum()
            )
            counters[f"{population}_r1_paired_supported_primary"] += int(
                (selection & r1_paired_supported).sum()
            )
            counters[f"{population}_r1_paired_rescued"] += int(
                (selection & paired_rescue).sum()
            )
            counters[f"{population}_r2_evaluated"] += int(
                (selection & r2_evaluated).sum()
            )
            counters[f"{population}_r2_primary"] += int(
                (selection & r2_primary).sum()
            )
            counters[f"{population}_either_primary"] += int(
                (selection & either_primary).sum()
            )
            counters[f"{population}_either_sensitivity"] += int(
                (selection & either_sensitivity).sum()
            )
        counters["both_primary"] += int((r1_primary & r2_primary).sum())

        for family_code in np.unique(rr1[r1_primary, 2]):
            family_counts[FAMILY_NAME[int(family_code)]] += int(
                ((rr1[:, 2] == family_code) & r1_primary).sum()
            )
        for mask in range(8):
            selection = ann[:, 1] == mask
            mask_counts[(mask, "total")] += int(selection.sum())
            mask_counts[(mask, "r1_primary")] += int(
                (selection & r1_primary).sum()
            )
        for round_index in range(3):
            for status_code in ROUND_STATUS_NAME:
                selection = ann[:, 2 + round_index] == status_code
                round_status_counts[(round_index + 1, status_code, "total")] += int(
                    selection.sum()
                )
                round_status_counts[
                    (round_index + 1, status_code, "r1_primary")
                ] += int((selection & r1_primary).sum())
        for name, selection in (
            ("r1_or_r2_too_short", ann[:, 7] == 1),
            ("production_combination_support_rejection", rejected & (ann[:, 1] == 7)),
            ("l23_exact", ann[:, 8] == 1),
            ("l12_exact", ann[:, 9] == 1),
            ("l23_prefix_ATGAGG", ann[:, 10] == 1),
            ("l12_prefix_TCCAAC", ann[:, 11] == 1),
        ):
            structure_counts[(name, "total")] += int(selection.sum())
            structure_counts[(name, "r1_primary")] += int(
                (selection & r1_primary).sum()
            )
        for population, pop_selection in (
            ("all_raw", np.ones(len(ann), dtype=bool)),
            ("barcode_valid", valid),
            ("barcode_rejected", rejected),
        ):
            for probe_code in PROBE_NAME:
                selection = pop_selection & (ann[:, 5] == probe_code)
                probe_counts[(population, probe_code, "total")] += int(
                    selection.sum()
                )
                probe_counts[(population, probe_code, "r1_primary")] += int(
                    (selection & r1_primary).sum()
                )
                for family_code in np.unique(rr1[selection & r1_primary, 2]):
                    probe_family_counts[
                        (population, probe_code, int(family_code))
                    ] += int(
                        (
                            selection
                            & r1_primary
                            & (rr1[:, 2] == family_code)
                        ).sum()
                    )
        if r2_rrna_enabled:
            l12 = rejected & (rr2[:, 4] == 1) & r2_sensitivity
            l23 = rejected & (rr2[:, 5] == 1) & r2_sensitivity
            junction_counts["direct_l12"] += int(l12.sum())
            junction_counts["paired_confirmed_l12"] += int(
                (l12 & r1_sensitivity).sum()
            )
            junction_counts["exploratory_l23"] += int(l23.sum())
            junction_counts["rrna_associated_no_boundary"] += int(
                (
                    rejected
                    & either_sensitivity
                    & ~l12
                    & ~l23
                    & (ann[:, 1] != 0)
                ).sum()
            )
            junction_counts["rrna_no_recognizable_barcode_structure"] += int(
                (
                    rejected
                    & either_sensitivity
                    & ~l12
                    & ~l23
                    & (ann[:, 1] == 0)
                ).sum()
            )
            junction_counts["non_rrna_barcode_failure"] += int(
                (rejected & ~either_sensitivity).sum()
            )

        molecule_chunk = np.asarray(molecules[start:end])
        all_rrna_hll.add_hashes(molecule_chunk[r1_primary])
        valid_rrna_hll.add_hashes(molecule_chunk[valid & r1_primary])

    if counters["raw"] != counters["valid"] + counters["rejected"]:
        raise AssertionError("Raw != valid + rejected")
    if counters["all_r1_primary"] != (
        counters["valid_r1_primary"] + counters["rejected_r1_primary"]
    ):
        raise AssertionError("R1 rRNA does not partition by barcode status")
    if counters["all_r1_primary"] > counters["all_r1_sensitivity"]:
        raise AssertionError("Primary rRNA calls are not a subset of sensitivity calls")
    if sum(family_counts.values()) != counters["all_r1_primary"]:
        raise AssertionError("rRNA family counts do not reconcile to R1 primary")
    if sum(mask_counts[(mask, "total")] for mask in range(8)) != counters["raw"]:
        raise AssertionError("Barcode pass masks do not partition all raw reads")
    for population, denominator in (
        ("all_raw", counters["raw"]),
        ("barcode_valid", counters["valid"]),
        ("barcode_rejected", counters["rejected"]),
    ):
        if (
            sum(
                probe_counts[(population, probe, "total")]
                for probe in PROBE_NAME
            )
            != denominator
        ):
            raise AssertionError(f"Probe categories do not partition {population}")

    output_dir.mkdir(parents=True, exist_ok=True)
    population_rows = []
    for population, denominator in (
        ("all_raw", counters["raw"]),
        ("barcode_valid", counters["valid"]),
        ("barcode_rejected", counters["rejected"]),
    ):
        prefix = {"all_raw": "all", "barcode_valid": "valid", "barcode_rejected": "rejected"}[population]
        definitions = ["r1_primary", "r1_sensitivity"]
        if r2_rrna_enabled:
            definitions.extend(
                [
                    "r1_paired_supported_primary",
                    "r1_paired_rescued",
                    "r2_primary",
                    "either_primary",
                    "either_sensitivity",
                ]
            )
        for definition in definitions:
            numerator = counters[f"{prefix}_{definition}"]
            if definition == "r2_primary":
                definition_denominator = counters[f"{prefix}_r2_evaluated"]
            else:
                definition_denominator = denominator
            low, high = wilson_interval(numerator, definition_denominator)
            population_rows.append(
                {
                    "sublibrary": library,
                    "population": population,
                    "definition": definition,
                    "read_pairs": int(numerator),
                    "denominator_read_pairs": int(definition_denominator),
                    "fraction": numerator / definition_denominator
                    if definition_denominator
                    else float("nan"),
                    "wilson95_low": low,
                    "wilson95_high": high,
                    "r2_sampling_status": (
                        "all_rejected_plus_deterministic_valid_subsample"
                        if definition
                        in {"r2_primary", "either_primary", "either_sensitivity"}
                        else (
                            "disabled_short_read"
                            if not r2_rrna_enabled
                            else "not_applicable"
                        )
                    ),
                }
            )
    pd.DataFrame(population_rows).to_csv(
        output_dir / "population_summary.csv", index=False
    )
    pd.DataFrame(
        [
            {
                "sublibrary": library,
                "family": family,
                "r1_primary_read_pairs": count,
                "fraction_of_r1_primary": count / counters["all_r1_primary"]
                if counters["all_r1_primary"]
                else float("nan"),
            }
            for family, count in sorted(family_counts.items())
        ]
    ).to_csv(output_dir / "rrna_family_summary.csv", index=False)
    pd.DataFrame(
        [
            {
                "sublibrary": library,
                "barcode_pass_mask": format(mask, "03b"),
                "bc1_pass": bool(mask & 1),
                "bc2_pass": bool(mask & 2),
                "bc3_pass": bool(mask & 4),
                "read_pairs": mask_counts[(mask, "total")],
                "r1_primary_read_pairs": mask_counts[(mask, "r1_primary")],
                "r1_primary_fraction": (
                    mask_counts[(mask, "r1_primary")]
                    / mask_counts[(mask, "total")]
                    if mask_counts[(mask, "total")]
                    else float("nan")
                ),
            }
            for mask in range(8)
        ]
    ).to_csv(output_dir / "barcode_mask_summary.csv", index=False)
    pd.DataFrame(
        [
            {
                "sublibrary": library,
                "bc_round": round_number,
                "status": ROUND_STATUS_NAME[status_code],
                "read_pairs": round_status_counts[
                    (round_number, status_code, "total")
                ],
                "r1_primary_read_pairs": round_status_counts[
                    (round_number, status_code, "r1_primary")
                ],
            }
            for round_number in (1, 2, 3)
            for status_code in sorted(ROUND_STATUS_NAME)
        ]
    ).to_csv(output_dir / "barcode_round_status_summary.csv", index=False)
    pd.DataFrame(
        [
            {
                "sublibrary": library,
                "structure_metric": name,
                "read_pairs": structure_counts[(name, "total")],
                "r1_primary_read_pairs": structure_counts[
                    (name, "r1_primary")
                ],
                "r1_primary_fraction": (
                    structure_counts[(name, "r1_primary")]
                    / structure_counts[(name, "total")]
                    if structure_counts[(name, "total")]
                    else float("nan")
                ),
            }
            for name in sorted({key[0] for key in structure_counts})
        ]
    ).to_csv(output_dir / "barcode_structure_summary.csv", index=False)
    pd.DataFrame(
        [
            {
                "sublibrary": library,
                "population": population,
                "probe_type": PROBE_NAME[probe],
                "read_pairs": probe_counts[(population, probe, "total")],
                "r1_primary_read_pairs": probe_counts[
                    (population, probe, "r1_primary")
                ],
                "r1_primary_fraction": (
                    probe_counts[(population, probe, "r1_primary")]
                    / probe_counts[(population, probe, "total")]
                    if probe_counts[(population, probe, "total")]
                    else float("nan")
                ),
            }
            for population in ("all_raw", "barcode_valid", "barcode_rejected")
            for probe in sorted(PROBE_NAME)
        ]
    ).to_csv(output_dir / "probe_type_summary.csv", index=False)
    pd.DataFrame(
        [
            {
                "sublibrary": library,
                "population": population,
                "probe_type": PROBE_NAME[probe],
                "rrna_family": FAMILY_NAME[family],
                "r1_primary_read_pairs": count,
            }
            for (population, probe, family), count in sorted(
                probe_family_counts.items()
            )
        ]
    ).to_csv(output_dir / "probe_family_summary.csv", index=False)
    junction_frame = pd.DataFrame(
        [
            {
                "sublibrary": library,
                "category": category,
                "read_pairs": count,
                "fraction_of_barcode_rejected": count / counters["rejected"],
                "analysis_status": "enabled",
            }
            for category, count in sorted(junction_counts.items())
        ],
        columns=[
            "sublibrary",
            "category",
            "read_pairs",
            "fraction_of_barcode_rejected",
            "analysis_status",
        ],
    )
    if not r2_rrna_enabled:
        junction_frame = pd.DataFrame(
            [
                {
                    "sublibrary": library,
                    "category": "not_evaluated",
                    "read_pairs": 0,
                    "fraction_of_barcode_rejected": float("nan"),
                    "analysis_status": "disabled_short_read",
                }
            ]
        )
    junction_frame.to_csv(output_dir / "junction_summary.csv", index=False)
    quality_rows(library, quality).to_csv(
        output_dir / "barcode_quality_summary.csv", index=False
    )
    molecule_proxy = {
        "all_r1_primary_cell_umi_hll": all_rrna_hll.estimate(),
        "barcode_valid_r1_primary_cell_umi_hll": valid_rrna_hll.estimate(),
        "hll_precision": all_rrna_hll.precision,
        "hll_relative_standard_error": 1.04 / math.sqrt(len(all_rrna_hll.registers)),
    }
    (output_dir / "molecule_proxy.json").write_text(
        json.dumps(molecule_proxy, indent=2, sort_keys=True) + "\n"
    )
    summary = {key: int(value) for key, value in counters.items()}
    summary.update(
        {f"junction_{key}": int(value) for key, value in junction_counts.items()}
    )
    summary.update(molecule_proxy)
    (output_dir / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n"
    )
    del annotation, molecules, r1, r2
    return summary


def resolve_gex_pairs(cfg: Mapping, config_path: Path, library: str) -> list[tuple[str, str]]:
    """GEX ``(R1, R2)`` pairs of ``library`` in pipeline order.

    Resolved through ``fastq_inputs.resolve_fastq_pairs`` (DESIGN.md section 2
    rule 8): ``libraries[].gex_fastqs`` when given, else discovery of
    ``libraries[].gex_prefix`` under ``paths.fastq_dir``; pair 0 is the
    calibration pair. Errors name the config key.
    """
    pairs = fastq_inputs.resolve_fastq_pairs(
        cfg, library, "gex", config_path=str(config_path)
    )
    if not pairs:
        raise FileNotFoundError(
            f"{library}: no GEX FASTQ pairs resolved (libraries[].gex_fastqs or "
            "libraries[].gex_prefix under paths.fastq_dir)"
        )
    return [(str(pair.r1), str(pair.r2)) for pair in pairs]


def full_audit(args) -> None:
    config_path = Path(args.config).resolve()
    cfg = load_yaml(config_path)
    library = args.library
    if args.valid_r2_sample_modulus <= 0:
        raise ValueError("--valid-r2-sample-modulus must be positive")
    if args.quality_sample_modulus <= 0:
        raise ValueError("--quality-sample-modulus must be positive")
    if args.reconciliation_sample_modulus <= 0:
        raise ValueError("--reconciliation-sample-modulus must be positive")
    if args.overlap_mode == "enabled" and args.overlap_sample_modulus <= 0:
        raise ValueError("--overlap-sample-modulus must be positive")
    if args.fastq_manifest:
        fastq_manifest_path = Path(args.fastq_manifest).resolve()
        pairs = load_fastq_pair_manifest(fastq_manifest_path)
    else:
        fastq_manifest_path = None
        pairs = resolve_gex_pairs(cfg, config_path, library)
    r2_paths = [pair[1] for pair in pairs]
    reference_dir = Path(args.reference_dir).resolve()
    manifest_path = reference_dir / "reference_manifest.json"
    manifest = json.loads(manifest_path.read_text())
    if sha256_file(Path(manifest["fasta"]["path"])) != manifest["fasta"]["sha256"]:
        raise AssertionError("rRNA reference FASTA hash does not match manifest")

    (
        contract,
        corrector,
        seq_to_probe,
        bci_to_probe,
        calibration,
        contract_source,
    ) = prepare_corrector(
        cfg,
        config_path,
        library,
        r2_paths,
        contract_mode=args.barcode_contract_mode,
        calibration_start=args.calibration_start,
        calibration_end=args.calibration_end,
    )
    anchor = ANCHORS.get(library)
    expected_records_manifest_path = None
    if args.max_records:
        expected = args.max_records
        expected_source = "max_records"
    elif args.expected_records_manifest:
        expected_records_manifest_path = Path(
            args.expected_records_manifest
        ).resolve()
        expected = load_expected_records(expected_records_manifest_path, pairs)
        expected_source = "validated_preflight_manifest"
    elif anchor is not None:
        expected_records_manifest_path = None
        expected = anchor["raw"]
        expected_source = "pilot_anchor"
    else:
        raise ValueError(
            "External audits require --expected-records-manifest or --max-records"
        )
    r2_rrna_enabled = args.r2_rrna_mode == "enabled"
    overlap_enabled = args.overlap_mode == "enabled"
    durable_root = Path(args.output_dir).resolve()
    if not args.direct_output:
        durable_root = durable_root / library
    if durable_root.exists() and not args.force:
        raise FileExistsError(
            f"{durable_root} already exists; use --force for an intentional rerun"
        )
    durable_root.mkdir(parents=True, exist_ok=True)
    scratch = Path(args.scratch_dir).resolve() / f"rrna_{library}_{os.getpid()}"
    scratch.mkdir(parents=True, exist_ok=False)
    annotation_path = scratch / "barcode_annotations.uint8.mmap"
    molecule_path = scratch / "cell_umi_hash.uint64.mmap"
    r1_calls_path = scratch / "r1_rrna.uint8.mmap"
    r2_calls_path = scratch / "r2_rrna.uint8.mmap"
    annotation = np.memmap(
        annotation_path, mode="w+", dtype=np.uint8, shape=(expected, 12)
    )
    molecule_hash = np.memmap(
        molecule_path, mode="w+", dtype=np.uint64, shape=(expected,)
    )
    r1_fifo = scratch / "all_R1.fifo"
    r2_fifo = scratch / "rejected_R2.fifo"
    reconciliation_fastq = scratch / "barcode_valid_reconciliation.fastq"
    overlap_sample_path = scratch / "rejected_overlap_sample.csv"
    os.mkfifo(r1_fifo)
    if r2_rrna_enabled:
        os.mkfifo(r2_fifo)

    star = resolve_star(args.star, cfg)
    r1_threads = (
        max(1, args.threads // 2) if r2_rrna_enabled else max(1, args.threads)
    )
    r2_threads = max(1, args.threads - r1_threads) if r2_rrna_enabled else 0
    r1_prefix = scratch / "r1_"
    r2_prefix = scratch / "r2_"
    r1_command = star_command(
        star, reference_dir, r1_fifo, r1_prefix, r1_threads
    )
    r2_command = (
        star_command(star, reference_dir, r2_fifo, r2_prefix, r2_threads)
        if r2_rrna_enabled
        else None
    )
    r1_process, r1_log = open_star_process(r1_command, scratch / "r1_star.log")
    if r2_rrna_enabled:
        r2_process, r2_log = open_star_process(
            r2_command, scratch / "r2_star.log"
        )
    else:
        r2_process, r2_log = None, None
    star_processes = [("R1", r1_process)]
    if r2_process is not None:
        star_processes.append(("R2", r2_process))
    try:
        require_star_startup(tuple(star_processes))
    except BaseException:
        for _name, process in star_processes:
            if process.poll() is None:
                process.terminate()
        r1_log.close()
        if r2_log is not None:
            r2_log.close()
        raise

    counters = Counter()
    quality = Counter()
    started = time.time()
    stream_error = None
    try:
        with contextlib.ExitStack() as stack:
            r1_output = stack.enter_context(
                r1_fifo.open("w", buffering=1024 * 1024)
            )
            r2_output = (
                stack.enter_context(r2_fifo.open("w", buffering=1024 * 1024))
                if r2_rrna_enabled
                else None
            )
            reconciliation_output = stack.enter_context(
                reconciliation_fastq.open("w", buffering=1024 * 1024)
            )
            overlap_output = (
                stack.enter_context(
                    overlap_sample_path.open("w", buffering=1024 * 1024)
                )
                if overlap_enabled
                else None
            )
            for serial, (r1, r2) in enumerate(iter_fastq_pairs(pairs)):
                if serial >= expected:
                    if args.max_records:
                        break
                    raise AssertionError("Raw FASTQ exceeds expected anchor")
                statuses = independent_round_status(corrector, r2.sequence)
                mask = round_pass_mask(statuses)
                call = corrector.call(r2.sequence)
                production_valid = (
                    len(r1.sequence) >= args.minimum_r1_length
                    and len(r2.sequence) >= len(corrector.amplicon)
                    and call.valid
                )
                annotation[serial, 0] = int(production_valid)
                annotation[serial, 1] = mask
                annotation[serial, 2:5] = statuses
                r2_evaluated = r2_rrna_enabled and (
                    not production_valid
                    or serial % args.valid_r2_sample_modulus
                    == args.valid_r2_sample_offset
                    % args.valid_r2_sample_modulus
                )
                annotation[serial, 6] = int(r2_evaluated)
                annotation[serial, 7] = int(
                    len(r1.sequence) < args.minimum_r1_length
                    or len(r2.sequence) < len(corrector.amplicon)
                )
                annotation[serial, 8] = int(r2.sequence[18:30] == "ATGAGGGGTCAG")
                annotation[serial, 9] = int(r2.sequence[38:50] == "TCCAACCACCTC")
                annotation[serial, 10] = int(r2.sequence[18:24] == "ATGAGG")
                annotation[serial, 11] = int(r2.sequence[38:44] == "TCCAAC")
                umi, raw1, raw2, raw3 = corrector.raw_parts(r2.sequence)
                raw_proxy = "_".join((raw1, raw2, raw3))
                molecule_hash[serial] = hash_cell_umi(raw_proxy, umi)
                corrected_bc1 = ""
                if statuses[0] == ROUND_STATUS["exact"]:
                    corrected_bc1 = raw1
                elif statuses[0] == ROUND_STATUS["unique_corrected"]:
                    distance, matches = corrector.index_by_round[1].match(
                        raw1, max_dist=2
                    )
                    if distance is not None and len(matches) == 1:
                        corrected_bc1 = next(iter(matches))
                probe = seq_to_probe.get(
                    corrected_bc1, PROBE_CODE["unresolved"]
                )
                if production_valid:
                    # Resolve the corrected BC1 from the well/index fields without
                    # retaining the sequence in output.
                    call_bc1_index = call.barcode_indices.split("_")[0]
                    probe = bci_to_probe.get(
                        call_bc1_index,
                        seq_to_probe.get(corrected_bc1, PROBE_CODE["other"]),
                    )
                    molecule_hash[serial] = hash_cell_umi(call.cell, call.umi)
                annotation[serial, 5] = probe
                if (
                    serial % args.quality_sample_modulus
                    == args.quality_sample_offset % args.quality_sample_modulus
                ):
                    update_quality_counters(
                        quality, r2.sequence, r2.quality, corrector, statuses
                    )
                counters["raw"] += 1
                counters["valid"] += int(production_valid)
                counters["rejected"] += int(not production_valid)
                write_fastq(r1_output, serial, r1)
                if r2_evaluated and r2_output is not None:
                    write_fastq(r2_output, serial, r2)
                if (
                    production_valid
                    and serial % args.reconciliation_sample_modulus
                    == args.reconciliation_sample_offset
                    % args.reconciliation_sample_modulus
                ):
                    write_fastq(
                        reconciliation_output, serial, trim_step1a_r1(r1)
                    )
                    counters["reconciliation_sampled"] += 1
                if (
                    overlap_enabled
                    and not production_valid
                    and serial % args.overlap_sample_modulus
                    == args.overlap_sample_offset % args.overlap_sample_modulus
                ):
                    overlap, identity, fragment_length = paired_end_overlap(
                        r1.sequence, r2.sequence
                    )
                    assert overlap_output is not None
                    overlap_output.write(
                        f"{serial},{overlap},{identity},{fragment_length}\n"
                    )
                    counters["overlap_sampled"] += 1
                if (serial + 1) % args.progress_every == 0:
                    elapsed = max(1.0, time.time() - started)
                    print(
                        f"{library}: {serial + 1:,} pairs; "
                        f"{(serial + 1) / elapsed:,.0f} pairs/s; "
                        f"valid {counters['valid'] / (serial + 1):.3%}",
                        flush=True,
                    )
    except BaseException as exc:
        stream_error = exc
    finally:
        annotation.flush()
        molecule_hash.flush()
        del annotation, molecule_hash

    if stream_error is not None:
        for _name, process in star_processes:
            if process.poll() is None:
                process.terminate()
        for _name, process in star_processes:
            try:
                process.wait(timeout=30)
            except subprocess.TimeoutExpired:
                process.kill()
        r1_log.close()
        if r2_log is not None:
            r2_log.close()
        raise stream_error

    r1_return = r1_process.wait()
    r2_return = r2_process.wait() if r2_process is not None else 0
    r1_log.close()
    if r2_log is not None:
        r2_log.close()
    if r1_return or r2_return:
        raise RuntimeError(
            f"STAR failed: R1 exit={r1_return}, R2 exit={r2_return}; see {scratch}"
        )
    observed = int(counters["raw"])
    if observed != expected:
        raise AssertionError(f"Expected {expected:,} records, observed {observed:,}")
    if (
        not args.max_records
        and expected_source == "pilot_anchor"
        and anchor is not None
    ):
        for key in ("raw", "valid", "rejected"):
            if counters[key] != anchor[key]:
                raise AssertionError(
                    f"{library} {key}: replay {counters[key]:,} != "
                    f"production anchor {anchor[key]:,}"
                )

    r1_bam = Path(str(r1_prefix) + "Aligned.out.bam")
    r2_bam = Path(str(r2_prefix) + "Aligned.out.bam")
    r1_parse = parse_bam_to_memmap(
        r1_bam, r1_calls_path, observed, manifest, mate="R1"
    )
    if r2_rrna_enabled:
        r2_parse = parse_bam_to_memmap(
            r2_bam,
            r2_calls_path,
            observed,
            manifest,
            mate="R2",
            hotspot_path=durable_root / "junction_hotspots.csv",
        )
    else:
        r2_calls = np.memmap(
            r2_calls_path, mode="w+", dtype=np.uint8, shape=(observed, 6)
        )
        r2_calls[:] = 0
        r2_calls.flush()
        del r2_calls
        pd.DataFrame(
            columns=[
                "junction_type",
                "family",
                "reference_name",
                "reference_start_0based",
                "strand",
                "query_start_0based",
                "read_pairs",
            ]
        ).to_csv(durable_root / "junction_hotspots.csv", index=False)
        r2_parse = {
            "status": "disabled_short_read",
            "reason": (
                "R2 contains the 58-nt Parse technical amplicon and only "
                "three downstream bases"
            ),
        }
    multimap_reconciliation = run_star_multimap_reconciliation(
        star=star,
        genome_dir=Path(str(cfg["paths"]["genome_dir"])).resolve(),
        fastq_path=reconciliation_fastq,
        prefix=scratch / "full_genome_reconciliation_",
        threads=args.threads,
        r1_call_path=r1_calls_path,
        total_records=observed,
        sampled_records=int(counters["reconciliation_sampled"]),
        output_path=durable_root / "star_multimap_reconciliation.csv",
    )
    if overlap_enabled:
        overlap_summary = aggregate_overlap_sample(
            overlap_sample_path,
            annotation_path,
            r1_calls_path,
            r2_calls_path,
            observed,
            durable_root / "paired_overlap_summary.csv",
        )
    else:
        overlap_summary = pd.DataFrame(
            [
                {
                    "sublibrary": library,
                    "analysis_status": "disabled_short_read",
                    "sampled_rejected_pairs": 0,
                    "overlap_supported_pairs": 0,
                }
            ]
        )
        overlap_summary.to_csv(
            durable_root / "paired_overlap_summary.csv", index=False
        )
    summary = summarize_memmaps(
        library,
        observed,
        annotation_path,
        molecule_path,
        r1_calls_path,
        r2_calls_path,
        durable_root,
        quality,
        r2_rrna_enabled=r2_rrna_enabled,
    )
    run_manifest = {
        "schema_version": 1,
        "sublibrary": library,
        "expected_records": expected,
        "expected_records_source": expected_source,
        "input_fastq_manifest": (
            {
                "path": str(fastq_manifest_path),
                "sha256": sha256_file(fastq_manifest_path),
            }
            if fastq_manifest_path is not None
            else None
        ),
        "preflight_manifest": (
            {
                "path": str(expected_records_manifest_path),
                "sha256": sha256_file(expected_records_manifest_path),
            }
            if expected_records_manifest_path is not None
            else None
        ),
        "raw_fastq_pairs": [
            {
                "r1": str(r1),
                "r2": str(r2),
                "r1_size": Path(r1).stat().st_size,
                "r2_size": Path(r2).stat().st_size,
            }
            for r1, r2 in pairs
        ],
        "barcode_contract_sha256": contract.artifact_sha256,
        "barcode_contract": {
            "kit": contract.kit,
            "chemistry": contract.chemistry,
            "physical_sample_wells": len(contract.sample_wells),
            "allowed_bc1_winds": len(contract.allowed_bc1_winds),
            "round_sequence_counts": {
                str(round_number): int(
                    (
                        contract.barcode_table["bc_round"].astype(int)
                        == round_number
                    ).sum()
                )
                for round_number in (1, 2, 3)
            },
            **contract_source,
        },
        "barcode_calibration_combinations": len(calibration),
        "barcode_calibration_threshold": corrector.perfect_count_threshold,
        "barcode_calibration_window": {
            "start": args.calibration_start,
            "end": args.calibration_end,
            "mode": (
                "to_end_of_library"
                if args.calibration_end == 0
                else "fixed_window"
            ),
        },
        "valid_r2_sampling": {
            "modulus": args.valid_r2_sample_modulus,
            "offset": args.valid_r2_sample_offset,
            "all_rejected_r2_evaluated": r2_rrna_enabled,
            "status": (
                "enabled" if r2_rrna_enabled else "disabled_short_read"
            ),
        },
        "barcode_quality_sampling": {
            "modulus": args.quality_sample_modulus,
            "offset": args.quality_sample_offset,
        },
        "reference_manifest_sha256": sha256_file(manifest_path),
        "star_commands": {"R1": r1_command, "R2": r2_command},
        "threads": {"total": args.threads, "R1_STAR": r1_threads, "R2_STAR": r2_threads},
        "r2_rrna_analysis": args.r2_rrna_mode,
        "r1_parse": r1_parse,
        "r2_parse": r2_parse,
        "star_multimap_reconciliation": multimap_reconciliation,
        "paired_overlap_sample": {
            "modulus": args.overlap_sample_modulus,
            "offset": args.overlap_sample_offset,
            "sampled_rejected_pairs": int(counters["overlap_sampled"]),
            "aggregate_rows": len(overlap_summary),
            "status": args.overlap_mode,
            "sequences_published": False,
        },
        "summary": summary,
        "gzip_integrity_and_pair_parity": True,
        "raw_identifiers_or_sequences_published": False,
        "scratch": str(scratch),
    }
    (durable_root / "run_manifest.json").write_text(
        json.dumps(run_manifest, indent=2, sort_keys=True) + "\n"
    )
    if not args.keep_scratch:
        shutil.rmtree(scratch)
    print(durable_root)


def student_t_summary(values: Sequence[float]) -> dict[str, float]:
    clean = np.asarray([value for value in values if np.isfinite(value)], dtype=float)
    if not len(clean):
        return {
            "n_libraries": 0,
            "mean": float("nan"),
            "sd": float("nan"),
            "ci95_low": float("nan"),
            "ci95_high": float("nan"),
        }
    mean = float(clean.mean())
    sd = float(clean.std(ddof=1)) if len(clean) > 1 else float("nan")
    tcrit = {2: 12.706204736, 3: 4.30265273, 4: 3.182446305}.get(
        len(clean), 1.959963985
    )
    half = tcrit * sd / math.sqrt(len(clean)) if len(clean) > 1 else float("nan")
    return {
        "n_libraries": len(clean),
        "mean": mean,
        "sd": sd,
        "ci95_low": mean - half if np.isfinite(half) else float("nan"),
        "ci95_high": mean + half if np.isfinite(half) else float("nan"),
    }


def load_library_products(root: Path) -> dict[str, dict[str, pd.DataFrame]]:
    products = {}
    required = (
        "population_summary.csv",
        "rrna_family_summary.csv",
        "barcode_mask_summary.csv",
        "barcode_round_status_summary.csv",
        "barcode_structure_summary.csv",
        "probe_type_summary.csv",
        "junction_summary.csv",
        "junction_hotspots.csv",
        "star_multimap_reconciliation.csv",
        "paired_overlap_summary.csv",
        "barcode_quality_summary.csv",
    )
    for library in LIBRARIES:
        library_dir = root / library
        missing = [name for name in required if not (library_dir / name).exists()]
        if missing:
            raise FileNotFoundError(f"{library}: missing products {missing}")
        products[library] = {
            name: pd.read_csv(library_dir / name) for name in required
        }
        optional_probe_family = library_dir / "probe_family_summary.csv"
        if optional_probe_family.exists():
            products[library]["probe_family_summary.csv"] = pd.read_csv(
                optional_probe_family
            )
        products[library]["summary"] = json.loads(
            (library_dir / "summary.json").read_text()
        )
        products[library]["manifest"] = json.loads(
            (library_dir / "run_manifest.json").read_text()
        )
    return products


def primary_population_value(frame: pd.DataFrame, population: str, field: str) -> float:
    row = frame[
        (frame["population"] == population)
        & (frame["definition"] == "r1_primary")
    ]
    if len(row) != 1:
        raise AssertionError(f"Missing unique {population}/r1_primary row")
    return float(row.iloc[0][field])


def build_central_summary(
    products: Mapping[str, Mapping],
    metrics_path: Path,
) -> pd.DataFrame:
    metrics = pd.read_csv(metrics_path).set_index("sublibrary")
    rows = []
    for library in LIBRARIES:
        frame = products[library]["population_summary.csv"]
        summary = products[library]["summary"]
        raw = int(summary["raw"])
        valid = int(summary["valid"])
        rejected = int(summary["rejected"])
        all_rrna = int(primary_population_value(frame, "all_raw", "read_pairs"))
        valid_rrna = int(
            primary_population_value(frame, "barcode_valid", "read_pairs")
        )
        rejected_rrna = int(
            primary_population_value(frame, "barcode_rejected", "read_pairs")
        )
        either_row = frame[
            (frame["population"] == "all_raw")
            & (frame["definition"] == "either_primary")
        ].iloc[0]
        non_rrna = raw - all_rrna
        rejected_non_rrna = rejected - rejected_rrna
        fail_given_rrna = rejected_rrna / all_rrna if all_rrna else float("nan")
        fail_given_non = (
            rejected_non_rrna / non_rrna if non_rrna else float("nan")
        )
        metric = metrics.loc[library]
        rows.append(
            {
                "sublibrary": library,
                "total_raw_gex_pairs": raw,
                "r1_rrna_pairs": all_rrna,
                "r1_rrna_fraction": all_rrna / raw,
                "r1_rrna_wilson95_low": primary_population_value(
                    frame, "all_raw", "wilson95_low"
                ),
                "r1_rrna_wilson95_high": primary_population_value(
                    frame, "all_raw", "wilson95_high"
                ),
                "either_mate_rrna_pairs": int(either_row["read_pairs"]),
                "either_mate_rrna_fraction": float(either_row["fraction"]),
                "barcode_valid_pairs": valid,
                "barcode_valid_rrna_pairs": valid_rrna,
                "barcode_valid_rrna_fraction": valid_rrna / valid,
                "barcode_rejected_pairs": rejected,
                "barcode_rejected_rrna_pairs": rejected_rrna,
                "barcode_rejected_rrna_fraction": rejected_rrna / rejected,
                "rrna_from_barcode_valid_fraction": valid_rrna / all_rrna
                if all_rrna
                else float("nan"),
                "rrna_from_barcode_rejected_fraction": rejected_rrna / all_rrna
                if all_rrna
                else float("nan"),
                "non_rrna_barcode_valid_pairs": valid - valid_rrna,
                "p_barcode_failure_given_rrna": fail_given_rrna,
                "p_barcode_failure_given_non_rrna": fail_given_non,
                "barcode_failure_rrna_risk_ratio": fail_given_rrna / fail_given_non
                if fail_given_non
                else float("nan"),
                "loaded_cells": int(metric["loaded_cells"]),
                "gex_good_cells": int(metric["gex_good_cells"]),
                "gex_grna_good_cells": int(metric["gex_grna_good_cells_t5"]),
                "rrna_pairs_per_loaded_cell": all_rrna / metric["loaded_cells"],
                "rrna_pairs_per_gex_good_cell": all_rrna
                / metric["gex_good_cells"],
                "rrna_pairs_per_gex_grna_good_cell": all_rrna
                / metric["gex_grna_good_cells_t5"],
            }
        )
    frame = pd.DataFrame(rows)
    numeric_sum = (
        "total_raw_gex_pairs",
        "r1_rrna_pairs",
        "either_mate_rrna_pairs",
        "barcode_valid_pairs",
        "barcode_valid_rrna_pairs",
        "barcode_rejected_pairs",
        "barcode_rejected_rrna_pairs",
        "non_rrna_barcode_valid_pairs",
        "loaded_cells",
        "gex_good_cells",
        "gex_grna_good_cells",
    )
    combined = {"sublibrary": "Combined"}
    for column in numeric_sum:
        combined[column] = frame[column].sum()
    combined["r1_rrna_fraction"] = (
        combined["r1_rrna_pairs"] / combined["total_raw_gex_pairs"]
    )
    low, high = wilson_interval(
        int(combined["r1_rrna_pairs"]), int(combined["total_raw_gex_pairs"])
    )
    combined["r1_rrna_wilson95_low"] = low
    combined["r1_rrna_wilson95_high"] = high
    combined["either_mate_rrna_fraction"] = (
        combined["either_mate_rrna_pairs"] / combined["total_raw_gex_pairs"]
    )
    combined["barcode_valid_rrna_fraction"] = (
        combined["barcode_valid_rrna_pairs"] / combined["barcode_valid_pairs"]
    )
    combined["barcode_rejected_rrna_fraction"] = (
        combined["barcode_rejected_rrna_pairs"]
        / combined["barcode_rejected_pairs"]
    )
    combined["rrna_from_barcode_valid_fraction"] = (
        combined["barcode_valid_rrna_pairs"] / combined["r1_rrna_pairs"]
    )
    combined["rrna_from_barcode_rejected_fraction"] = (
        combined["barcode_rejected_rrna_pairs"] / combined["r1_rrna_pairs"]
    )
    combined["p_barcode_failure_given_rrna"] = (
        combined["barcode_rejected_rrna_pairs"] / combined["r1_rrna_pairs"]
    )
    combined["p_barcode_failure_given_non_rrna"] = (
        (
            combined["barcode_rejected_pairs"]
            - combined["barcode_rejected_rrna_pairs"]
        )
        / (
            combined["total_raw_gex_pairs"] - combined["r1_rrna_pairs"]
        )
    )
    combined["barcode_failure_rrna_risk_ratio"] = (
        combined["p_barcode_failure_given_rrna"]
        / combined["p_barcode_failure_given_non_rrna"]
    )
    combined["rrna_pairs_per_loaded_cell"] = (
        combined["r1_rrna_pairs"] / combined["loaded_cells"]
    )
    combined["rrna_pairs_per_gex_good_cell"] = (
        combined["r1_rrna_pairs"] / combined["gex_good_cells"]
    )
    combined["rrna_pairs_per_gex_grna_good_cell"] = (
        combined["r1_rrna_pairs"] / combined["gex_grna_good_cells"]
    )
    return pd.concat([frame, pd.DataFrame([combined])], ignore_index=True)


def build_ci_summary(central: pd.DataFrame) -> pd.DataFrame:
    libraries = central[central["sublibrary"].isin(LIBRARIES)]
    rows = []
    for metric in (
        "r1_rrna_fraction",
        "barcode_valid_rrna_fraction",
        "barcode_rejected_rrna_fraction",
        "rrna_from_barcode_rejected_fraction",
        "p_barcode_failure_given_rrna",
        "p_barcode_failure_given_non_rrna",
        "barcode_failure_rrna_risk_ratio",
        "rrna_pairs_per_loaded_cell",
        "rrna_pairs_per_gex_good_cell",
        "rrna_pairs_per_gex_grna_good_cell",
    ):
        row = {"metric": metric}
        row.update(student_t_summary(libraries[metric].astype(float).tolist()))
        rows.append(row)
    return pd.DataFrame(rows)


def build_depletion_scenarios(central: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for library_row in central.to_dict("records"):
        rrna_fraction = float(library_row["r1_rrna_fraction"])
        raw = int(library_row["total_raw_gex_pairs"])
        for depletion, non_retention in itertools.product(
            (0.50, 0.75, 0.90, 0.95), (1.00, 0.95, 0.90)
        ):
            remaining_molecule_fraction = (
                rrna_fraction * (1 - depletion)
                + (1 - rrna_fraction) * non_retention
            )
            useful_fraction_after = (
                (1 - rrna_fraction) * non_retention
                / remaining_molecule_fraction
            )
            raw_budget_fraction_for_same_non_rrna = (
                remaining_molecule_fraction / non_retention
            )
            rows.append(
                {
                    "sublibrary": library_row["sublibrary"],
                    "rrna_depletion_efficiency": depletion,
                    "non_rrna_retention": non_retention,
                    "post_depletion_molecule_fraction": remaining_molecule_fraction,
                    "post_depletion_non_rrna_fraction": useful_fraction_after,
                    "raw_budget_fraction_for_same_non_rrna": raw_budget_fraction_for_same_non_rrna,
                    "raw_read_pair_savings_fraction": 1
                    - raw_budget_fraction_for_same_non_rrna,
                    "raw_read_pair_savings": raw
                    * (1 - raw_budget_fraction_for_same_non_rrna),
                    "break_even_depletion_cost_per_library_in_read_pair_equivalents": raw
                    * (1 - raw_budget_fraction_for_same_non_rrna),
                    "pre_rt_interpretation": "can reduce capture and abnormal ligation",
                    "post_barcoding_interpretation": "reduces sequencing waste only",
                }
            )
    return pd.DataFrame(rows)


def build_n6_scenarios(products: Mapping[str, Mapping]) -> pd.DataFrame:
    rows = []
    for library in LIBRARIES:
        probe = products[library]["probe_type_summary.csv"]
        for fraction in (0.25, 0.50, 0.75, 1.00):
            n6 = probe[
                (probe["population"] == "barcode_valid")
                & (probe["probe_type"] == "N6")
            ]
            if len(n6) != 1:
                raise AssertionError(f"{library}: missing unique N6 probe row")
            n6 = n6.iloc[0]
            rrna_removed = float(n6["r1_primary_read_pairs"]) * fraction
            non_rrna_lost = (
                float(n6["read_pairs"])
                - float(n6["r1_primary_read_pairs"])
            ) * fraction
            rows.append(
                {
                    "sublibrary": library,
                    "n6_probe_reduction": fraction,
                    "resolvable_population": "barcode-valid only",
                    "rrna_read_pairs_removed": rrna_removed,
                    "non_rrna_n6_read_pairs_lost": non_rrna_lost,
                    "rrna_to_non_rrna_loss_ratio": rrna_removed / non_rrna_lost
                    if non_rrna_lost
                    else float("nan"),
                }
            )
    return pd.DataFrame(rows)


def interpolate_fraction_for_recovery(
    frame: pd.DataFrame, target: float
) -> tuple[float, str]:
    frame = frame.sort_values("fraction")
    full = float(frame.iloc[-1]["median_umi_gex_good"])
    desired = target * full
    if desired > frame["median_umi_gex_good"].max():
        return float("nan"), "above_pilot_supported_range"
    if desired <= frame.iloc[0]["median_umi_gex_good"]:
        # Do not extrapolate below the first measured depth.
        return float(frame.iloc[0]["fraction"]), "bounded_at_shallowest_measured"
    values = frame[["fraction", "median_umi_gex_good"]].to_numpy(float)
    for (f0, u0), (f1, u1) in zip(values, values[1:]):
        if u0 <= desired <= u1:
            fraction = f0 + (desired - u0) * (f1 - f0) / (u1 - u0)
            return float(fraction), "interpolated_within_measured_depths"
    return float("nan"), "not_resolved"


def build_rarefaction_savings(
    downsampling_dir: Path,
    central: pd.DataFrame,
    depletion: pd.DataFrame,
) -> pd.DataFrame:
    rows = []
    for library in LIBRARIES:
        path = downsampling_dir / f"gex_{library}.csv"
        if not path.exists():
            raise FileNotFoundError(path)
        curve = pd.read_csv(path)
        raw = int(
            central.loc[
                central["sublibrary"] == library, "total_raw_gex_pairs"
            ].iloc[0]
        )
        for target in (0.90, 0.95, 0.99):
            pilot_fraction, status = interpolate_fraction_for_recovery(curve, target)
            rows.append(
                {
                    "sublibrary": library,
                    "median_umi_recovery_target": target,
                    "rrna_depletion_efficiency": 0.0,
                    "non_rrna_retention": 1.0,
                    "required_pilot_depth_fraction": pilot_fraction,
                    "required_raw_read_pairs": raw * pilot_fraction
                    if np.isfinite(pilot_fraction)
                    else float("nan"),
                    "status": status,
                }
            )
            scenarios = depletion[
                (depletion["sublibrary"] == library)
                & (depletion["rrna_depletion_efficiency"].isin((0.50, 0.75, 0.90, 0.95)))
            ]
            for scenario in scenarios.to_dict("records"):
                rows.append(
                    {
                        "sublibrary": library,
                        "median_umi_recovery_target": target,
                        "rrna_depletion_efficiency": scenario[
                            "rrna_depletion_efficiency"
                        ],
                        "non_rrna_retention": scenario["non_rrna_retention"],
                        "required_pilot_depth_fraction": pilot_fraction,
                        "required_raw_read_pairs": (
                            raw
                            * pilot_fraction
                            * scenario["raw_budget_fraction_for_same_non_rrna"]
                            if np.isfinite(pilot_fraction)
                            else float("nan")
                        ),
                        "status": status,
                    }
                )
    return pd.DataFrame(rows)


def concatenate_products(
    products: Mapping[str, Mapping], name: str
) -> pd.DataFrame:
    return pd.concat(
        [products[library][name] for library in LIBRARIES], ignore_index=True
    )


def make_aggregate_plots(
    asset_dir: Path,
    central: pd.DataFrame,
    masks: pd.DataFrame,
    depletion: pd.DataFrame,
) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plot_dir = asset_dir / "plots"
    plot_dir.mkdir(parents=True, exist_ok=True)
    libraries = central[central["sublibrary"].isin(LIBRARIES)].copy()
    fig, ax = plt.subplots(figsize=(7.2, 4.4))
    x = np.arange(len(libraries))
    ax.bar(
        x - 0.18,
        100 * libraries["barcode_valid_rrna_fraction"],
        width=0.36,
        label="Barcode-valid",
    )
    ax.bar(
        x + 0.18,
        100 * libraries["barcode_rejected_rrna_fraction"],
        width=0.36,
        label="Barcode-rejected",
    )
    ax.set_xticks(x, libraries["sublibrary"])
    ax.set_ylabel("R1 rRNA-positive read pairs (%)")
    ax.legend(frameon=False)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(plot_dir / "rrna_valid_vs_rejected.png", dpi=180)
    plt.close(fig)

    aggregate_masks = (
        masks.groupby("barcode_pass_mask", as_index=False)[
            ["read_pairs", "r1_primary_read_pairs"]
        ]
        .sum()
        .sort_values("barcode_pass_mask")
    )
    aggregate_masks["fraction"] = (
        aggregate_masks["r1_primary_read_pairs"] / aggregate_masks["read_pairs"]
    )
    fig, ax = plt.subplots(figsize=(7.2, 4.4))
    ax.bar(
        aggregate_masks["barcode_pass_mask"],
        aggregate_masks["fraction"] * 100,
    )
    ax.set_xlabel("Independent BC1/BC2/BC3 pass mask")
    ax.set_ylabel("R1 rRNA-positive read pairs (%)")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(plot_dir / "rrna_by_barcode_mask.png", dpi=180)
    plt.close(fig)

    combined = depletion[
        (depletion["sublibrary"] == "Combined")
        & (depletion["non_rrna_retention"] == 1.0)
    ]
    fig, ax = plt.subplots(figsize=(6.8, 4.4))
    ax.plot(
        100 * combined["rrna_depletion_efficiency"],
        combined["raw_read_pair_savings"] / 1e6,
        marker="o",
    )
    ax.set_xlabel("rRNA depletion efficiency (%)")
    ax.set_ylabel("Read-pair savings at equal non-rRNA yield (millions)")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(plot_dir / "rrna_depletion_read_savings.png", dpi=180)
    plt.close(fig)


def format_int(value) -> str:
    return f"{int(round(float(value))):,}"


def format_pct(value, digits: int = 1) -> str:
    return f"{100 * float(value):.{digits}f}%"


REPORT_BEGIN = "<!-- BEGIN FULL-RAW GEX RRNA AUDIT -->"
REPORT_END = "<!-- END FULL-RAW GEX RRNA AUDIT -->"


def render_report_section(
    central: pd.DataFrame,
    ci: pd.DataFrame,
    families: pd.DataFrame,
    junctions: pd.DataFrame,
    depletion: pd.DataFrame,
    multimap: pd.DataFrame | None = None,
) -> str:
    combined = central[central["sublibrary"] == "Combined"].iloc[0]
    libraries = central[central["sublibrary"].isin(LIBRARIES)]
    ci_rrna = ci[ci["metric"] == "r1_rrna_fraction"].iloc[0]
    family_combined = (
        families.groupby("family", as_index=False)["r1_primary_read_pairs"]
        .sum()
        .sort_values("r1_primary_read_pairs", ascending=False)
    )
    family_text = ", ".join(
        f"{row.family} {format_pct(row.r1_primary_read_pairs / combined.r1_rrna_pairs)}"
        for row in family_combined.head(6).itertuples()
    )
    junction_combined = junctions.groupby("category")["read_pairs"].sum()
    scenario = depletion[
        (depletion["sublibrary"] == "Combined")
        & (depletion["rrna_depletion_efficiency"] == 0.90)
        & (depletion["non_rrna_retention"] == 0.95)
    ].iloc[0]
    if multimap is not None and not multimap.empty:
        too_many = float(
            multimap["production_too_many_loci_proxy_read_pairs"].sum()
        )
        too_many_rrna = float(
            multimap["rrna_and_too_many_loci_read_pairs"].sum()
        )
        multimap_text = (
            "In the deterministic barcode-valid reconciliation sample, "
            f"{format_pct(too_many_rrna / too_many)} of reads that would exceed "
            "the production STAR three-locus limit are explicitly rRNA-compatible."
            if too_many
            else "The STAR multimapping reconciliation sample contained no NH>3 reads."
        )
    else:
        multimap_text = ""
    table_lines = [
        "| Sublibrary | Raw pairs | R1 rRNA | All raw | Valid-BC rRNA | Rejected-BC rRNA |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for row in libraries.itertuples():
        table_lines.append(
            "| {s} | {raw} | {n} | {p} | {vp} | {rp} |".format(
                s=row.sublibrary,
                raw=format_int(row.total_raw_gex_pairs),
                n=format_int(row.r1_rrna_pairs),
                p=format_pct(row.r1_rrna_fraction),
                vp=format_pct(row.barcode_valid_rrna_fraction),
                rp=format_pct(row.barcode_rejected_rrna_fraction),
            )
        )
    table_lines.append(
        "| **Combined** | **{raw}** | **{n}** | **{p}** | **{vp}** | **{rp}** |".format(
            raw=format_int(combined.total_raw_gex_pairs),
            n=format_int(combined.r1_rrna_pairs),
            p=format_pct(combined.r1_rrna_fraction),
            vp=format_pct(combined.barcode_valid_rrna_fraction),
            rp=format_pct(combined.barcode_rejected_rrna_fraction),
        )
    )
    return f"""{REPORT_BEGIN}
## Full-Raw GEX rRNA Burden and Barcode Failure

This census classifies all {format_int(combined.total_raw_gex_pairs)} raw GEX read
pairs. The headline rRNA definition is based on the cDNA mate (R1: at least 50
aligned bases at at least 95% identity) and is applied before barcode status is
used. Every rejected R2 is analyzed separately for mate support and junction
structure. Confidence intervals on each read fraction are Wilson intervals;
the four-library mean uses a Student-t interval and describes uncertainty in
this pilot mean, not a future-library prediction.

{chr(10).join(table_lines)}

Across the four libraries, {format_int(combined.r1_rrna_pairs)} pairs
({format_pct(combined.r1_rrna_fraction)}) are R1 rRNA-positive. The unweighted
library mean is {format_pct(ci_rrna["mean"])} (95% Student-t CI
{format_pct(max(0, ci_rrna["ci95_low"]))}–{format_pct(min(1, ci_rrna["ci95_high"]))}).
Barcode-rejected reads contribute
{format_pct(combined.rrna_from_barcode_rejected_fraction)} of all R1 rRNA
reads. Barcode failure occurs in
{format_pct(combined.p_barcode_failure_given_rrna)} of rRNA reads versus
{format_pct(combined.p_barcode_failure_given_non_rrna)} of non-rRNA reads
(risk ratio {combined.barcode_failure_rrna_risk_ratio:.2f}). This association
supports rRNA as a contributor to barcode loss but does not, on its own, prove
misligation.

The leading rRNA families/regions are {family_text}. Among rejected reads, the
strict direct L12-side junction category contains
{format_int(junction_combined.get("direct_l12", 0))} pairs, including
{format_int(junction_combined.get("paired_confirmed_l12", 0))} with concordant
R1 rRNA support. These strict boundary calls are reported separately from
general rRNA association.

{multimap_text}

![rRNA burden in valid and rejected barcode populations](assets/pilot_4_sublib_audit/plots/rrna_valid_vs_rejected.png)

![rRNA burden by independent barcode-round pass mask](assets/pilot_4_sublib_audit/plots/rrna_by_barcode_mask.png)

### Depletion decision model

The primary opportunity calculation uses the all-raw R1 rRNA fraction, not
only barcode-valid reads. Under 90% rRNA depletion and 95% non-rRNA retention,
the estimated read-pair budget for the same non-rRNA yield is
{format_pct(scenario.raw_budget_fraction_for_same_non_rrna)} of the current
budget, a saving of approximately {format_int(scenario.raw_read_pair_savings)}
pairs across these four libraries. Pre-RT depletion can reduce both rRNA
capture and abnormal ligation; post-barcoding depletion can reduce sequencing
waste but cannot repair barcode failures. The break-even coefficient is the
reported read-pair saving multiplied by the local sequencing price per read
pair; depletion is cost-saving only when its incremental preparation cost is
below that value.

![Read-pair savings under rRNA depletion](assets/pilot_4_sublib_audit/plots/rrna_depletion_read_savings.png)

Detailed reconciled tables are stored under
`output/pilot_4_sublib_audit/rrna_barcode_diagnostic/aggregate/`; only the small
report-facing tables and plots are copied into `docs/assets`.
{REPORT_END}"""


def update_markdown_report(report_path: Path, section: str) -> None:
    text = report_path.read_text() if report_path.exists() else ""
    if REPORT_BEGIN in text and REPORT_END in text:
        start = text.index(REPORT_BEGIN)
        end = text.index(REPORT_END, start) + len(REPORT_END)
        updated = text[:start].rstrip() + "\n\n" + section + text[end:]
    else:
        updated = text.rstrip() + "\n\n" + section + "\n"
    report_path.write_text(updated)


def aggregate(args) -> None:
    root = Path(args.output_dir).resolve()
    aggregate_dir = root / "aggregate"
    aggregate_dir.mkdir(parents=True, exist_ok=True)
    products = load_library_products(root)
    metrics_path = Path(args.library_metrics).resolve()
    central = build_central_summary(products, metrics_path)
    ci = build_ci_summary(central)
    families = concatenate_products(products, "rrna_family_summary.csv")
    masks = concatenate_products(products, "barcode_mask_summary.csv")
    probes = concatenate_products(products, "probe_type_summary.csv")
    probe_family_frames = [
        products[library]["probe_family_summary.csv"]
        for library in LIBRARIES
        if "probe_family_summary.csv" in products[library]
    ]
    probe_families = (
        pd.concat(probe_family_frames, ignore_index=True)
        if probe_family_frames
        else pd.DataFrame()
    )
    round_status = concatenate_products(
        products, "barcode_round_status_summary.csv"
    )
    structure = concatenate_products(products, "barcode_structure_summary.csv")
    junctions = concatenate_products(products, "junction_summary.csv")
    hotspots = concatenate_products(products, "junction_hotspots.csv")
    multimap = concatenate_products(products, "star_multimap_reconciliation.csv")
    overlap = concatenate_products(products, "paired_overlap_summary.csv")
    quality = concatenate_products(products, "barcode_quality_summary.csv")
    population = concatenate_products(products, "population_summary.csv")
    depletion = build_depletion_scenarios(central)
    depletion["sequencing_cost_per_million_read_pairs"] = (
        args.sequencing_cost_per_million
    )
    depletion["depletion_cost_per_library"] = args.depletion_cost_per_library
    depletion["sequencing_cost_savings"] = (
        depletion["raw_read_pair_savings"]
        / 1_000_000
        * args.sequencing_cost_per_million
        if args.sequencing_cost_per_million is not None
        else float("nan")
    )
    library_units = depletion["sublibrary"].map(
        lambda value: 4 if value == "Combined" else 1
    )
    depletion["net_cost_savings"] = (
        depletion["sequencing_cost_savings"]
        - library_units * args.depletion_cost_per_library
        if args.depletion_cost_per_library is not None
        else float("nan")
    )
    n6 = build_n6_scenarios(products)
    rarefaction = build_rarefaction_savings(
        Path(args.downsampling_dir).resolve(), central, depletion
    )
    tables = {
        "central_summary.csv": central,
        "four_library_ci.csv": ci,
        "population_summary.csv": population,
        "rrna_family_summary.csv": families,
        "barcode_mask_summary.csv": masks,
        "probe_type_summary.csv": probes,
        "barcode_round_status_summary.csv": round_status,
        "barcode_structure_summary.csv": structure,
        "junction_summary.csv": junctions,
        "junction_hotspots.csv": hotspots,
        "star_multimap_reconciliation.csv": multimap,
        "paired_overlap_summary.csv": overlap,
        "barcode_quality_summary.csv": quality,
        "depletion_scenarios.csv": depletion,
        "n6_reduction_scenarios.csv": n6,
        "rarefaction_depletion_budget.csv": rarefaction,
    }
    if not probe_families.empty:
        tables["probe_family_summary.csv"] = probe_families
    for name, frame in tables.items():
        frame.to_csv(aggregate_dir / name, index=False)

    asset_dir = Path(args.asset_dir).resolve()
    asset_dir.mkdir(parents=True, exist_ok=True)
    # Deliberately limited to report-facing compact tables.
    central.to_csv(asset_dir / "rrna_central_summary.csv", index=False)
    ci.to_csv(asset_dir / "rrna_four_library_ci.csv", index=False)
    depletion[depletion["sublibrary"] == "Combined"].to_csv(
        asset_dir / "rrna_depletion_scenarios.csv", index=False
    )
    make_aggregate_plots(asset_dir, central, masks, depletion)
    section = render_report_section(
        central, ci, families, junctions, depletion, multimap
    )
    update_markdown_report(Path(args.report_path).resolve(), section)
    manifest = {
        "schema_version": 1,
        "libraries": list(LIBRARIES),
        "anchors": ANCHORS,
        "central_summary_sha256": sha256_file(aggregate_dir / "central_summary.csv"),
        "published_assets": [
            "rrna_central_summary.csv",
            "rrna_four_library_ci.csv",
            "rrna_depletion_scenarios.csv",
            "plots/rrna_valid_vs_rejected.png",
            "plots/rrna_by_barcode_mask.png",
            "plots/rrna_depletion_read_savings.png",
        ],
        "detailed_products_directory": str(aggregate_dir),
        "published_outputs_contain_identifiers_or_sequences": False,
    }
    (aggregate_dir / "aggregate_manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n"
    )
    validate_outputs(root, asset_dir, Path(args.report_path).resolve())
    print(aggregate_dir)


def validate_outputs(root: Path, asset_dir: Path, report_path: Path) -> dict:
    products = load_library_products(root)
    checks = {}
    for library in LIBRARIES:
        summary = products[library]["summary"]
        for key in ("raw", "valid", "rejected"):
            if int(summary[key]) != ANCHORS[library][key]:
                raise AssertionError(
                    f"{library} {key}: {summary[key]} != {ANCHORS[library][key]}"
                )
        if int(summary["raw"]) != int(summary["valid"]) + int(summary["rejected"]):
            raise AssertionError(f"{library}: raw does not partition")
        if int(summary["rejected_r2_evaluated"]) != int(summary["rejected"]):
            raise AssertionError(
                f"{library}: not every rejected R2 received an outcome"
            )
        population = products[library]["population_summary.csv"]
        primary = population[population["definition"] == "r1_primary"]
        sensitivity = population[population["definition"] == "r1_sensitivity"]
        merged = primary.merge(
            sensitivity, on=["sublibrary", "population"], suffixes=("_p", "_s")
        )
        if (merged["read_pairs_p"] > merged["read_pairs_s"]).any():
            raise AssertionError(f"{library}: primary is not subset of sensitivity")
        junction = products[library]["junction_summary.csv"].set_index("category")
        direct = int(junction.loc["direct_l12", "read_pairs"])
        rejected_sensitivity = int(
            population[
                (population["population"] == "barcode_rejected")
                & (population["definition"] == "either_sensitivity")
            ]["read_pairs"].iloc[0]
        )
        if direct > rejected_sensitivity:
            raise AssertionError(f"{library}: direct junction exceeds rRNA rejected")
        checks[library] = "passed"

    scan_paths = list(asset_dir.glob("rrna_*.csv"))
    if (root / "aggregate").exists():
        scan_paths.extend((root / "aggregate").glob("*.csv"))
    for path in scan_paths:
        columns = set(pd.read_csv(path, nrows=0).columns)
        forbidden = sorted(columns & PUBLISHED_FORBIDDEN_COLUMNS)
        if forbidden:
            raise AssertionError(f"{path} publishes forbidden columns: {forbidden}")
    report_text = report_path.read_text()
    if REPORT_BEGIN not in report_text or REPORT_END not in report_text:
        raise AssertionError("Markdown rRNA section is absent")
    validation = {
        "status": "passed",
        "libraries": checks,
        "published_tables_checked": len(scan_paths),
        "identifiers_or_sequences_published": False,
    }
    validation_path = root / "aggregate" / "validation.json"
    validation_path.parent.mkdir(parents=True, exist_ok=True)
    validation_path.write_text(
        json.dumps(validation, indent=2, sort_keys=True) + "\n"
    )
    return validation


def validate_command(args) -> None:
    result = validate_outputs(
        Path(args.output_dir).resolve(),
        Path(args.asset_dir).resolve(),
        Path(args.report_path).resolve(),
    )
    print(json.dumps(result, indent=2, sort_keys=True))


def build_smoke_structure_tables(
    annotation: np.ndarray,
    r1: np.ndarray,
    r2: np.ndarray,
) -> tuple[dict[str, pd.DataFrame], dict[str, int]]:
    """Build aggregate-only R2 structure tables for the retained smoke arrays."""
    if annotation.ndim != 2 or annotation.shape[1] != 12:
        raise ValueError("Smoke barcode annotation must have 12 columns")
    if r1.shape != (len(annotation), 6) or r2.shape != (len(annotation), 6):
        raise ValueError("Smoke rRNA arrays must have one six-column row per pair")

    total = len(annotation)
    valid = annotation[:, 0] == 1
    rejected = ~valid
    mask = annotation[:, 1]
    r1_primary = r1[:, 0] == 1
    r1_sensitivity = r1[:, 1] == 1
    r2_primary = r2[:, 0] == 1
    r2_sensitivity = r2[:, 1] == 1
    either_primary = r1_primary | r2_primary
    either_sensitivity = r1_sensitivity | r2_sensitivity
    direct_l12 = rejected & r2_sensitivity & (r2[:, 4] == 1)
    exploratory_l23 = rejected & r2_sensitivity & (r2[:, 5] == 1)
    overlapping_boundaries = direct_l12 & exploratory_l23
    if overlapping_boundaries.any():
        raise AssertionError(
            "Smoke strict L12 and exploratory L23 boundary calls overlap"
        )
    paired_confirmed_l12 = direct_l12 & r1_sensitivity
    partial_no_boundary = (
        rejected
        & either_sensitivity
        & ~direct_l12
        & ~exploratory_l23
        & (mask != 0)
    )
    no_round_no_boundary = (
        rejected
        & either_sensitivity
        & ~direct_l12
        & ~exploratory_l23
        & (mask == 0)
    )
    non_rrna_rejected = rejected & ~either_sensitivity

    taxonomy_selections = (
        (
            "strict_l12_boundary",
            direct_l12,
            "rRNA begins at cycle 45 ±2 after retained TCCAAC",
        ),
        (
            "exploratory_l23_boundary",
            exploratory_l23,
            "rRNA begins at cycle 25 ±2 after retained ATGAGG",
        ),
        (
            "partial_barcode_no_boundary",
            partial_no_boundary,
            "At least one barcode round passes; no strict linker boundary",
        ),
        (
            "no_barcode_round_no_boundary",
            no_round_no_boundary,
            "No barcode round passes; no strict linker boundary",
        ),
        (
            "non_rrna_barcode_failure",
            non_rrna_rejected,
            "No pair-level sensitivity rRNA call",
        ),
    )
    rejected_rrna = int((rejected & either_sensitivity).sum())
    taxonomy_rows = []
    for category, selection, interpretation in taxonomy_selections:
        count = int(selection.sum())
        taxonomy_rows.append(
            {
                "category": category,
                "read_pairs": count,
                "fraction_of_rejected": count / int(rejected.sum()),
                "fraction_of_rejected_rrna": (
                    count / rejected_rrna
                    if category != "non_rrna_barcode_failure"
                    else float("nan")
                ),
                "interpretation": interpretation,
            }
        )
    taxonomy = pd.DataFrame(taxonomy_rows)

    rrna_status = np.full(total, "not_rrna", dtype=object)
    rrna_status[either_sensitivity] = "pair_sensitivity"
    rrna_status[either_primary] = "pair_primary"
    rrna_status[r1_primary] = "r1_primary"
    detail = pd.DataFrame(
        {
            "production_status": np.where(valid, "barcode_valid", "barcode_rejected"),
            "rrna_status": rrna_status,
            "barcode_pass_mask": [format(int(value), "03b") for value in mask],
            "bc1_pass": (mask & 1) != 0,
            "bc2_pass": (mask & 2) != 0,
            "bc3_pass": (mask & 4) != 0,
            "l23_exact": annotation[:, 8] == 1,
            "l12_exact": annotation[:, 9] == 1,
            "l23_prefix_ATGAGG": annotation[:, 10] == 1,
            "l12_prefix_TCCAAC": annotation[:, 11] == 1,
        }
    )
    structure_by_status = (
        detail.groupby(
            [
                "production_status",
                "rrna_status",
                "barcode_pass_mask",
                "bc1_pass",
                "bc2_pass",
                "bc3_pass",
                "l23_exact",
                "l12_exact",
                "l23_prefix_ATGAGG",
                "l12_prefix_TCCAAC",
            ],
            dropna=False,
        )
        .size()
        .rename("read_pairs")
        .reset_index()
    )

    linker_rows = []
    for population, population_selection in (
        ("all_raw", np.ones(total, dtype=bool)),
        ("barcode_valid", valid),
        ("barcode_rejected", rejected),
    ):
        for pass_mask in range(8):
            selection = population_selection & (mask == pass_mask)
            denominator = int(selection.sum())
            linker_rows.append(
                {
                    "population": population,
                    "barcode_pass_mask": format(pass_mask, "03b"),
                    "bc1_pass": bool(pass_mask & 1),
                    "bc2_pass": bool(pass_mask & 2),
                    "bc3_pass": bool(pass_mask & 4),
                    "read_pairs": denominator,
                    "r1_primary_read_pairs": int(
                        (selection & r1_primary).sum()
                    ),
                    "either_sensitivity_read_pairs": int(
                        (selection & either_sensitivity).sum()
                    ),
                    "l12_exact_read_pairs": int(
                        (selection & (annotation[:, 9] == 1)).sum()
                    ),
                    "l12_prefix_read_pairs": int(
                        (selection & (annotation[:, 11] == 1)).sum()
                    ),
                    "l23_exact_read_pairs": int(
                        (selection & (annotation[:, 8] == 1)).sum()
                    ),
                    "l23_prefix_read_pairs": int(
                        (selection & (annotation[:, 10] == 1)).sum()
                    ),
                }
            )
    linker_by_mask = pd.DataFrame(linker_rows)

    mate_evidence = pd.DataFrame(
        [
            {
                "population": "barcode_rejected",
                "read_pairs": int(rejected.sum()),
                "r1_primary": int((rejected & r1_primary).sum()),
                "r2_primary": int((rejected & r2_primary).sum()),
                "both_primary": int(
                    (rejected & r1_primary & r2_primary).sum()
                ),
                "r1_only_primary": int(
                    (rejected & r1_primary & ~r2_primary).sum()
                ),
                "r2_only_primary": int(
                    (rejected & ~r1_primary & r2_primary).sum()
                ),
                "either_primary": int((rejected & either_primary).sum()),
                "r1_sensitivity": int((rejected & r1_sensitivity).sum()),
                "r2_sensitivity": int((rejected & r2_sensitivity).sum()),
                "both_sensitivity": int(
                    (rejected & r1_sensitivity & r2_sensitivity).sum()
                ),
                "either_sensitivity": rejected_rrna,
                "strict_l12_boundary": int(direct_l12.sum()),
                "paired_confirmed_l12": int(paired_confirmed_l12.sum()),
                "exploratory_l23_boundary": int(exploratory_l23.sum()),
            }
        ]
    )

    stats = {
        "raw": total,
        "valid": int(valid.sum()),
        "rejected": int(rejected.sum()),
        "all_r1_primary": int(r1_primary.sum()),
        "valid_r1_primary": int((valid & r1_primary).sum()),
        "rejected_r1_primary": int((rejected & r1_primary).sum()),
        "rejected_either_sensitivity": rejected_rrna,
        "direct_l12": int(direct_l12.sum()),
        "exploratory_l23": int(exploratory_l23.sum()),
        "partial_barcode_no_boundary": int(partial_no_boundary.sum()),
        "no_barcode_round_no_boundary": int(no_round_no_boundary.sum()),
        "paired_confirmed_l12": int(paired_confirmed_l12.sum()),
        "non_rrna_barcode_failure": int(non_rrna_rejected.sum()),
    }
    return (
        {
            "smoke_rejected_structure_taxonomy.csv": taxonomy,
            "smoke_r2_structure_by_status.csv": structure_by_status,
            "smoke_linker_by_barcode_mask.csv": linker_by_mask,
            "smoke_rejected_mate_evidence.csv": mate_evidence,
        },
        stats,
    )


def validate_smoke_products(
    durable_dir: Path,
    report_path: Path,
    stats: Mapping[str, int],
) -> dict:
    for key, expected in SMOKE_EXPECTED.items():
        observed = int(stats[key])
        if observed != expected:
            raise AssertionError(f"Smoke {key}: {observed:,} != {expected:,}")
    if stats["raw"] != stats["valid"] + stats["rejected"]:
        raise AssertionError("Smoke raw pairs do not partition by barcode status")
    if stats["all_r1_primary"] != (
        stats["valid_r1_primary"] + stats["rejected_r1_primary"]
    ):
        raise AssertionError("Smoke R1 rRNA pairs do not partition by barcode status")
    rrna_taxonomy = (
        stats["direct_l12"]
        + stats["exploratory_l23"]
        + stats["partial_barcode_no_boundary"]
        + stats["no_barcode_round_no_boundary"]
    )
    if rrna_taxonomy != stats["rejected_either_sensitivity"]:
        raise AssertionError("Smoke rejected rRNA taxonomy does not reconcile")
    if stats["paired_confirmed_l12"] > stats["direct_l12"]:
        raise AssertionError("Paired-confirmed L12 exceeds direct L12")
    if stats["rejected"] != (
        rrna_taxonomy + stats["non_rrna_barcode_failure"]
    ):
        raise AssertionError("Smoke rejected-read taxonomy does not partition")

    scan_paths = sorted(durable_dir.glob("*.csv"))
    for path in scan_paths:
        columns = set(pd.read_csv(path, nrows=0).columns)
        forbidden = sorted(columns & PUBLISHED_FORBIDDEN_COLUMNS)
        if forbidden:
            raise AssertionError(f"{path} publishes forbidden columns: {forbidden}")
    text = report_path.read_text()
    if "Interim C1 100k" not in text or "not a random sample" not in text:
        raise AssertionError("Smoke report is missing its interim sampling warning")
    if "/Volumes/" in text or "/broad/hptmp/" in text:
        raise AssertionError("Smoke report publishes a local or scratch path")
    if any(token in text for token in ("read_id", "read_name", "cell_barcode")):
        raise AssertionError("Smoke report contains a forbidden identifier label")
    if any(token in text.lower() for token in ("junction", "boundary-concordant")):
        raise AssertionError("Smoke report includes excluded R2-boundary interpretation")

    validation = {
        "status": "passed",
        "source_population": "first 100,000 C1 GEX read pairs",
        "descriptive_not_random_sample": True,
        "reconciliations": {key: int(stats[key]) for key in sorted(stats)},
        "published_tables_checked": len(scan_paths),
        "identifiers_or_sequences_published": False,
    }
    (durable_dir / "smoke_validation.json").write_text(
        json.dumps(validation, indent=2, sort_keys=True) + "\n"
    )
    return validation


def make_smoke_report_plots(
    asset_dir: Path,
    taxonomy: pd.DataFrame,
    linker_by_mask: pd.DataFrame,
) -> list[Path]:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plot_dir = asset_dir / "plots"
    plot_dir.mkdir(parents=True, exist_ok=True)
    rrna = taxonomy[
        taxonomy["category"] != "non_rrna_barcode_failure"
    ].copy()
    labels = {
        "strict_l12_boundary": "Strict L12",
        "exploratory_l23_boundary": "Exploratory L23",
        "partial_barcode_no_boundary": "Partial barcode,\nno boundary",
        "no_barcode_round_no_boundary": "No barcode round,\nno boundary",
    }
    colors = {
        "strict_l12_boundary": "#2A6FBB",
        "exploratory_l23_boundary": "#6BAED6",
        "partial_barcode_no_boundary": "#F28E2B",
        "no_barcode_round_no_boundary": "#9E9E9E",
    }
    fig, ax = plt.subplots(figsize=(7.4, 3.8))
    left = 0.0
    for row in rrna.itertuples():
        width = 100 * row.fraction_of_rejected_rrna
        ax.barh(
            ["Rejected, rRNA-associated"],
            [width],
            left=left,
            color=colors[row.category],
            label=f"{labels[row.category]} ({row.read_pairs:,})",
        )
        if width >= 5:
            ax.text(
                left + width / 2,
                0,
                f"{width:.1f}%",
                ha="center",
                va="center",
                color="white" if row.category != "no_barcode_round_no_boundary" else "black",
                fontsize=9,
                fontweight="bold",
            )
        left += width
    ax.set_xlim(0, 100)
    ax.set_xlabel("Fraction of 13,148 rejected rRNA-associated pairs (%)")
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.28), ncol=2)
    fig.tight_layout()
    taxonomy_path = plot_dir / "rrna_smoke_rejected_taxonomy.png"
    fig.savefig(taxonomy_path, dpi=180, bbox_inches="tight")
    plt.close(fig)

    rejected = linker_by_mask[
        linker_by_mask["population"] == "barcode_rejected"
    ].copy()
    rejected = rejected.sort_values("barcode_pass_mask")
    rejected["non_rrna"] = (
        rejected["read_pairs"] - rejected["either_sensitivity_read_pairs"]
    )
    fig, ax = plt.subplots(figsize=(7.4, 4.4))
    x = np.arange(len(rejected))
    ax.bar(
        x,
        rejected["non_rrna"],
        label="No pair-level rRNA call",
        color="#BDBDBD",
    )
    ax.bar(
        x,
        rejected["either_sensitivity_read_pairs"],
        bottom=rejected["non_rrna"],
        label="rRNA-associated",
        color="#E15759",
    )
    ax.set_xticks(x, rejected["barcode_pass_mask"])
    ax.set_xlabel("Independent pass mask shown as BC3–BC2–BC1")
    ax.set_ylabel("Rejected read pairs")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False)
    fig.tight_layout()
    mask_path = plot_dir / "rrna_smoke_rejected_barcode_masks.png"
    fig.savefig(mask_path, dpi=180)
    plt.close(fig)
    return [taxonomy_path, mask_path]


def render_smoke_report_legacy(
    durable_dir: Path,
    report_path: Path,
    stats: Mapping[str, int],
    tables: Mapping[str, pd.DataFrame],
    source_manifest_sha256: str,
) -> None:
    population = pd.read_csv(durable_dir / "population_summary.csv")
    round_status = pd.read_csv(durable_dir / "barcode_round_status_summary.csv")
    mask_summary = pd.read_csv(durable_dir / "barcode_mask_summary.csv")
    structure = pd.read_csv(durable_dir / "barcode_structure_summary.csv")
    probe = pd.read_csv(durable_dir / "probe_type_summary.csv")
    overlap = pd.read_csv(durable_dir / "paired_overlap_summary.csv")
    mate = tables["smoke_rejected_mate_evidence.csv"].iloc[0]
    taxonomy = tables["smoke_rejected_structure_taxonomy.csv"]

    def population_value(population_name: str, definition: str, field: str) -> float:
        row = population[
            (population["population"] == population_name)
            & (population["definition"] == definition)
        ]
        if len(row) != 1:
            raise AssertionError(
                f"Missing smoke population row {population_name}/{definition}"
            )
        return float(row.iloc[0][field])

    barcode_rows = []
    for round_number in (1, 2, 3):
        current = round_status[round_status["bc_round"] == round_number].set_index(
            "status"
        )
        exact = int(current.loc["exact", "read_pairs"])
        corrected = int(current.loc["unique_corrected", "read_pairs"])
        barcode_rows.append(
            (
                f"BC{round_number}",
                exact,
                corrected,
                exact + corrected,
                stats["raw"] - exact - corrected,
            )
        )
    all_three = int(
        mask_summary.loc[
            mask_summary["barcode_pass_mask"].astype(str).str.zfill(3) == "111",
            "read_pairs",
        ].iloc[0]
    )

    structure_values = structure.set_index("structure_metric")["read_pairs"]
    l12_exact = int(structure_values["l12_exact"])
    l12_prefix = int(structure_values["l12_prefix_TCCAAC"])
    l23_exact = int(structure_values["l23_exact"])
    l23_prefix = int(structure_values["l23_prefix_ATGAGG"])

    rejected_primary_fraction = population_value(
        "barcode_rejected", "r1_primary", "fraction"
    )
    valid_primary_fraction = population_value(
        "barcode_valid", "r1_primary", "fraction"
    )
    rejected_sensitivity_fraction = population_value(
        "barcode_rejected", "either_sensitivity", "fraction"
    )
    fail_given_rrna = stats["rejected_r1_primary"] / stats["all_r1_primary"]
    non_rrna = stats["raw"] - stats["all_r1_primary"]
    rejected_non_rrna = stats["rejected"] - stats["rejected_r1_primary"]
    fail_given_non_rrna = rejected_non_rrna / non_rrna
    risk_ratio = fail_given_rrna / fail_given_non_rrna

    overlap_rrna = overlap[overlap["rrna_status"] != "non_rrna"]
    overlap_rrna_sampled = int(overlap_rrna["sampled_rejected_pairs"].sum())
    overlap_rrna_supported = int(overlap_rrna["overlap_supported_pairs"].sum())
    overlap_all_sampled = int(overlap["sampled_rejected_pairs"].sum())
    overlap_all_supported = int(overlap["overlap_supported_pairs"].sum())

    valid_probe = probe[probe["population"] == "barcode_valid"].set_index(
        "probe_type"
    )
    n6_rrna = float(valid_probe.loc["N6", "r1_primary_fraction"])
    polyt_rrna = float(valid_probe.loc["polyT", "r1_primary_fraction"])

    barcode_table = "\n".join(
        "| {name} | {exact:,} ({exact_pct:.2%}) | {corrected:,} ({corrected_pct:.2%}) | "
        "{passed:,} ({passed_pct:.2%}) | {failed:,} ({failed_pct:.2%}) |".format(
            name=name,
            exact=exact,
            exact_pct=exact / stats["raw"],
            corrected=corrected,
            corrected_pct=corrected / stats["raw"],
            passed=passed,
            passed_pct=passed / stats["raw"],
            failed=failed,
            failed_pct=failed / stats["raw"],
        )
        for name, exact, corrected, passed, failed in barcode_rows
    )
    taxonomy_order = [
        "strict_l12_boundary",
        "exploratory_l23_boundary",
        "partial_barcode_no_boundary",
        "no_barcode_round_no_boundary",
    ]
    taxonomy_labels = {
        "strict_l12_boundary": "Strict L12-side boundary",
        "exploratory_l23_boundary": "Exploratory L23-side boundary",
        "partial_barcode_no_boundary": "At least one barcode round; no boundary",
        "no_barcode_round_no_boundary": "No barcode round; no boundary",
    }
    taxonomy_index = taxonomy.set_index("category")
    taxonomy_table = "\n".join(
        "| {label} | {count:,} | {rrna_fraction:.2%} | {rejected_fraction:.2%} |".format(
            label=taxonomy_labels[category],
            count=int(taxonomy_index.loc[category, "read_pairs"]),
            rrna_fraction=float(
                taxonomy_index.loc[category, "fraction_of_rejected_rrna"]
            ),
            rejected_fraction=float(
                taxonomy_index.loc[category, "fraction_of_rejected"]
            ),
        )
        for category in taxonomy_order
    )

    text = f"""# Interim C1 100k rRNA–Barcode Structure Report

> **Operating instructions:** This report describes the inputs and methods
> recorded below. Use the [v2.0 quick start](QUICKSTART.md) and
> [UGER resource guide](UGER_RESOURCES.md) for current setup/submission.
> Dataset-specific raw-read metrics and STAR/BAM evidence do not establish
> equivalence to the kallisto expression backend.

> **Interim status.** This is a descriptive analysis of the first 100,000
> paired-end records in the C1 GEX FASTQ. It is not a random sample, it supplies
> no between-library uncertainty estimate, and it must not replace the running
> C1/C2/T1/T2 full-production census.

## Executive summary

The smoke run contained **{stats["valid"]:,} production barcode-valid pairs**
and **{stats["rejected"]:,} rejected pairs**. The primary R1 definition called
**{stats["all_r1_primary"]:,} pairs ({stats["all_r1_primary"] / stats["raw"]:.2%})**
rRNA. R1 rRNA was more common among rejected pairs
({rejected_primary_fraction:.2%}) than barcode-valid pairs
({valid_primary_fraction:.2%}). Equivalently, barcode failure occurred in
{fail_given_rrna:.2%} of R1-rRNA pairs versus {fail_given_non_rrna:.2%} of
non-rRNA pairs (descriptive risk ratio **{risk_ratio:.2f}**).

That association does **not** mean that most barcode failures are demonstrated
rRNA–linker misligation events. Under the sensitive pair-level definition,
**{stats["rejected_either_sensitivity"]:,} rejected pairs
({rejected_sensitivity_fraction:.2%})** were rRNA-associated. Only
**{stats["direct_l12"] + stats["exploratory_l23"]:,}
({(stats["direct_l12"] + stats["exploratory_l23"]) / stats["rejected_either_sensitivity"]:.2%})**
had an rRNA alignment beginning at a narrowly defined L12 or L23 boundary.
Most—**{stats["partial_barcode_no_boundary"]:,} pairs
({stats["partial_barcode_no_boundary"] / stats["rejected_either_sensitivity"]:.2%})**—still
had at least one recognizable barcode round but no boundary-concordant junction.

## What can be inferred from R2?

The first 58 R2 bases have fixed Parse-v3 coordinates:

```text
cycles       1–10   11–18   19–30   31–38   39–50   51–58
field        UMI    BC3     L23     BC2     L12     BC1
```

All 100,000 smoke pairs were long enough to expose these slices. This supports
five progressively stronger inference levels:

1. **Fixed-slice recovery:** UMI, three barcode segments, and two linker
   segments can be extracted at their expected coordinates.
2. **Independent barcode evidence:** each barcode is exact, uniquely corrected,
   ambiguous, or unmatched against its own Round-1/2/3 reference.
3. **Linker evidence:** full linker or diagnostic prefix can be tested at the
   expected coordinate without requiring a valid cell barcode.
4. **Production cell barcode:** Step 1a also requires a supported joint
   three-round combination. Context can resolve an independently ambiguous
   segment or reject three individually plausible segments, so this is not a
   simple subset of the independent pass mask.
5. **Boundary-concordant rRNA:** an R2 rRNA alignment begins precisely where a
   disrupted linker predicts an abnormal junction.

Independent fixed-slice barcode evidence was:

| Round | Exact | Uniquely corrected | Independent pass | Ambiguous/unmatched |
|---|---:|---:|---:|---:|
{barcode_table}

The `111` mask—BC3, BC2, and BC1 all independently passing—occurred in
**{all_three:,} reads ({all_three / stats["raw"]:.2%})**. It should not be
subtracted directly from the {stats["valid"]:,} production-valid pairs because
the combination-aware production decoder can both rescue and reject calls
relative to independent per-round classification.

### Linker evidence at the expected positions

| Evidence | Read pairs | Fraction of all smoke pairs |
|---|---:|---:|
| Exact L12 `TCCAACCACCTC` | {l12_exact:,} | {l12_exact / stats["raw"]:.2%} |
| L12 BC2-side prefix `TCCAAC` | {l12_prefix:,} | {l12_prefix / stats["raw"]:.2%} |
| Exact L23 `ATGAGGGGTCAG` | {l23_exact:,} | {l23_exact / stats["raw"]:.2%} |
| L23 prefix `ATGAGG` | {l23_prefix:,} | {l23_prefix / stats["raw"]:.2%} |

These are exact fixed-position motif tests. They are deliberately conservative
and are not equivalent to a semiglobal search that allows substitutions,
indels, or positional displacement. A failed exact linker test therefore means
“not exact at the expected coordinate,” not “the complete molecule has no
recoverable linker.”

## What “no diagnostic junction boundary” means

The strict L12-side rule requires:

- retained `TCCAAC` at R2 cycles 39–44;
- disrupted/noncanonical `CACCTC` at cycles 45–50; and
- at least 30 aligned rRNA bases at ≥95% identity beginning at cycle 45 ±2.

The exploratory L23 rule analogously retains `ATGAGG` and places rRNA at cycle
25 ±2. These rules detect a very specific structure: rRNA replacing sequence
immediately after one linker half. They intentionally do not call:

- an intact barcode/probe followed later by an rRNA insert;
- rRNA beginning away from either expected boundary;
- a shifted or indel-containing junction outside the ±2-cycle window;
- an rRNA molecule visible only from R1 when R2 never reaches the cDNA;
- a damaged molecule whose residual sequence does not align uniquely enough.

The {stats["rejected_either_sensitivity"]:,} rejected rRNA-associated pairs
partition exactly as follows:

| Exclusive category | Read pairs | Rejected rRNA-associated | All rejected |
|---|---:|---:|---:|
{taxonomy_table}

Thus **95.71%** lacked either strict boundary, but this population is not
structure-free: **89.45%** retained at least one independently mappable
barcode round. The final 6.26% only means that none of BC1/BC2/BC3 passed its
independent reference test; exact or partial linker evidence may still remain.

![Rejected rRNA-associated structure taxonomy](assets/pilot_4_sublib_audit/plots/rrna_smoke_rejected_taxonomy.png)

![Rejected reads by independent barcode mask](assets/pilot_4_sublib_audit/plots/rrna_smoke_rejected_barcode_masks.png)

## Paired-mate evidence and reconstruction limits

Every rejected R2 was aligned to the rRNA reference. Among rejected pairs,
R1 gave {int(mate.r1_primary):,} primary rRNA calls, R2 gave
{int(mate.r2_primary):,}, and the pair-level union was
{int(mate.either_primary):,}. The L12 category contained
{stats["paired_confirmed_l12"]:,}/{stats["direct_l12"]:,}
({stats["paired_confirmed_l12"] / stats["direct_l12"]:.2%}) cases with
concordant R1 sensitivity evidence.

The conservative mate-overlap check sampled {overlap_all_sampled:,} rejected
pairs and reconstructed an overlap in {overlap_all_supported:,}
({overlap_all_supported / overlap_all_sampled:.2%}). Within the
{overlap_rrna_sampled:,} sampled rRNA-associated pairs,
{overlap_rrna_supported:,} ({overlap_rrna_supported / overlap_rrna_sampled:.2%})
had supported overlap. This is useful physical-molecule evidence, but the
subsample is small and the exact-anchor overlap algorithm intentionally misses
many imperfect or longer inserts.

## Biological and technical interpretation

| Question | Smoke evidence | Interim interpretation |
|---|---|---|
| Is rRNA associated with barcode failure? | Rejected R1-rRNA {rejected_primary_fraction:.2%}; valid R1-rRNA {valid_primary_fraction:.2%}; descriptive risk ratio {risk_ratio:.2f}. | **Supported association**, not causality. |
| Does direct rRNA–linker junction formation explain most failures? | Only {stats["direct_l12"] + stats["exploratory_l23"]:,}/{stats["rejected_either_sensitivity"]:,} sensitive rejected-rRNA pairs have a strict boundary. | **Unsupported as the dominant demonstrated mechanism** in this smoke window. |
| Is R2 generally uninterpretable after rejection? | {stats["partial_barcode_no_boundary"]:,} rejected rRNA pairs retain at least one passing barcode round. | **Unsupported**; partial structure is usually recoverable. |
| Is N6 capture a plausible major rRNA route? | Among barcode-valid reads, R1-rRNA is {n6_rrna:.2%} for N6 versus {polyt_rrna:.2%} for poly(T). | **Supported**, while probe-type interpretation among rejected reads remains vulnerable to BC1 damage. |
| Would deeper sequencing repair the problem? | Barcode/linker loss is structural; rRNA consumes reads in both valid and rejected populations. | **No**. More reads deepen both useful molecules and systematic waste. |

## Options for the next experimental discussion

| Option | What it could improve | What it cannot establish or repair | Best next test |
|---|---|---|---|
| Pre-RT rRNA depletion | Reduce rRNA capture before barcoding and potentially reduce abnormal rRNA-associated ligation. | May lose cells/material and adds preparation cost. | Matched depleted/undepleted aliquots with equal cell input. |
| Reduce the N6-probe fraction | Reduce the strongest barcode-valid rRNA capture route. | May reduce non-polyadenylated biological coverage and does not target every poly(T)-associated rRNA molecule. | N6 dose series with matched GEX complexity and rRNA fraction. |
| Round-1/linker or ligation redesign | Could prevent a recurrent physical boundary failure if the full census confirms it. | Strict boundaries currently explain only a minority of rRNA-associated failures. | Include ligation/linker controls and quantify junction hotspots before redesign. |
| Computational linker anchoring | Recover shifted linkers or uniquely supported barcodes when sequence evidence remains. | Cannot recreate a missing BC1 or safely assign an unsupported cell-barcode combination. | Benchmark rescue against valid molecules and collision/error controls. |
| Matched factorial pilot | Separate reduced rRNA capture from improved barcode retention. | Requires additional preparation and sequencing. | Cross depletion/no-depletion with current/reduced N6 while holding cell input and read depth fixed. |

No protocol change is recommended definitively from this ordered C1 smoke
window. The four-library census should determine whether the rRNA burden,
boundary fraction, barcode-mask pattern, probe association, and junction
hotspots reproduce across C1/C2/T1/T2.

## Reproducibility and provenance

- Compact tables: [`output/pilot_4_sublib_audit/rrna_barcode_diagnostic/smoke_C1_100k/`](../output/pilot_4_sublib_audit/rrna_barcode_diagnostic/smoke_C1_100k/)
- R2 structure definition: [`docs/ILLUMINA_100_CYCLE_SEQUENCING.md`](ILLUMINA_100_CYCLE_SEQUENCING.md)
- Audit implementation: [`scripts/rrna_barcode_diagnostic.py`](../scripts/rrna_barcode_diagnostic.py)
- Source run-manifest SHA-256: `{source_manifest_sha256}`

The preserved products contain aggregate counts only. The report and its assets
contain no read identifiers, cell barcodes, or complete raw sequences.
"""
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text(text)


def render_smoke_report(
    durable_dir: Path,
    report_path: Path,
    stats: Mapping[str, int],
    tables: Mapping[str, pd.DataFrame],
    source_manifest_sha256: str,
) -> None:
    population = pd.read_csv(durable_dir / "population_summary.csv")
    round_status = pd.read_csv(durable_dir / "barcode_round_status_summary.csv")
    probe = pd.read_csv(durable_dir / "probe_type_summary.csv")
    families = pd.read_csv(durable_dir / "rrna_family_summary.csv")
    rejected_masks = tables["smoke_linker_by_barcode_mask.csv"]
    rejected_masks = rejected_masks[
        rejected_masks["population"] == "barcode_rejected"
    ].copy()

    def population_fraction(population_name: str) -> float:
        row = population[
            (population["population"] == population_name)
            & (population["definition"] == "r1_primary")
        ]
        if len(row) != 1:
            raise AssertionError(
                f"Missing smoke population row {population_name}/r1_primary"
            )
        return float(row.iloc[0]["fraction"])

    barcode_rows = []
    for round_number in (1, 2, 3):
        current = round_status[round_status["bc_round"] == round_number].set_index(
            "status"
        )
        values = {
            status: int(current.loc[status, "read_pairs"])
            for status in ("exact", "unique_corrected", "ambiguous", "unmatched")
        }
        barcode_rows.append((f"BC{round_number}", values))
    barcode_table = "\n".join(
        "| {name} | {exact:,} ({exact_pct:.2%}) | "
        "{corrected:,} ({corrected_pct:.2%}) | "
        "{ambiguous:,} ({ambiguous_pct:.2%}) | "
        "{unmatched:,} ({unmatched_pct:.2%}) |".format(
            name=name,
            exact=values["exact"],
            exact_pct=values["exact"] / stats["raw"],
            corrected=values["unique_corrected"],
            corrected_pct=values["unique_corrected"] / stats["raw"],
            ambiguous=values["ambiguous"],
            ambiguous_pct=values["ambiguous"] / stats["raw"],
            unmatched=values["unmatched"],
            unmatched_pct=values["unmatched"] / stats["raw"],
        )
        for name, values in barcode_rows
    )

    rejected_all_three = int(
        rejected_masks.loc[
            rejected_masks["barcode_pass_mask"].astype(str).str.zfill(3) == "111",
            "read_pairs",
        ].iloc[0]
    )
    rejected_any_round_failure = stats["rejected"] - rejected_all_three
    rejected_round_failures = {
        "BC1": int(
            rejected_masks.loc[~rejected_masks["bc1_pass"], "read_pairs"].sum()
        ),
        "BC2": int(
            rejected_masks.loc[~rejected_masks["bc2_pass"], "read_pairs"].sum()
        ),
        "BC3": int(
            rejected_masks.loc[~rejected_masks["bc3_pass"], "read_pairs"].sum()
        ),
    }

    family_order = ("18S", "28S", "MT-RNR2", "MT-RNR1")
    family_index = families.set_index("family")
    family_rows = []
    major_total = 0
    for family in family_order:
        count = int(family_index.loc[family, "r1_primary_read_pairs"])
        major_total += count
        family_rows.append(
            f"| {family} | {count:,} | "
            f"{count / stats['all_r1_primary']:.2%} |"
        )
    other = stats["all_r1_primary"] - major_total
    family_rows.append(
        f"| Other annotated rRNA regions | {other:,} | "
        f"{other / stats['all_r1_primary']:.2%} |"
    )
    family_table = "\n".join(family_rows)

    valid_fraction = population_fraction("barcode_valid")
    rejected_fraction = population_fraction("barcode_rejected")
    fail_given_rrna = stats["rejected_r1_primary"] / stats["all_r1_primary"]
    non_rrna = stats["raw"] - stats["all_r1_primary"]
    rejected_non_rrna = stats["rejected"] - stats["rejected_r1_primary"]
    fail_given_non_rrna = rejected_non_rrna / non_rrna
    risk_ratio = fail_given_rrna / fail_given_non_rrna

    valid_probe = probe[probe["population"] == "barcode_valid"].set_index(
        "probe_type"
    )
    n6_total = int(valid_probe.loc["N6", "read_pairs"])
    n6_rrna = int(valid_probe.loc["N6", "r1_primary_read_pairs"])
    polyt_total = int(valid_probe.loc["polyT", "read_pairs"])
    polyt_rrna = int(valid_probe.loc["polyT", "r1_primary_read_pairs"])
    valid_rrna = stats["valid_r1_primary"]
    if n6_rrna + polyt_rrna != valid_rrna:
        raise AssertionError("Valid rRNA pairs do not partition by N6/poly(T) BC1")

    text = f"""# C1 GEX 100k-Pair Smoke Report: rRNA and Barcode Recovery

> **Operating instructions:** This report describes the inputs and methods
> recorded below. Use the [v2.0 quick start](QUICKSTART.md) and
> [UGER resource guide](UGER_RESOURCES.md) for current setup/submission.
> Dataset-specific raw-read metrics and STAR/BAM evidence do not establish
> equivalence to the kallisto expression backend.

> **Interim C1 100k result.** This covers the first 100,000 PE150 C1 GEX
> records. It is not a random sample and is superseded by the full
> C1/C2/T1/T2 census in
> [PILOT_4_SUBLIB_RRNA_BARCODE_REPORT.md](PILOT_4_SUBLIB_RRNA_BARCODE_REPORT.md).

## 1. rRNA abundance

**{stats["all_r1_primary"]:,}/100,000 pairs
({stats["all_r1_primary"] / stats["raw"]:.2%}) were rRNA-positive.**

Every count below requires direct alignment of the 150-nt R1 cDNA mate to the
pinned human rRNA reference: at least 50 aligned bases at ≥95% identity. STAR
local alignment soft-clips TSO or adapter sequence. R2 barcode, linker, probe,
and adapter sequence is excluded from the rRNA call. The reference excludes
ribosomal-protein mRNAs.

| rRNA family | R1-supported pairs | Share of rRNA pairs |
|---|---:|---:|
{family_table}

## 2. Barcode extraction

Step 1a accepted **{stats["valid"]:,} pairs
({stats["valid"] / stats["raw"]:.2%})** and rejected **{stats["rejected"]:,}
({stats["rejected"] / stats["raw"]:.2%})**. All 100,000 R2 reads were long
enough for the complete 58-base barcode amplicon, and none of the fixed
barcode slices contained `N`.

| Fixed R2 slice | Exact | Uniquely corrected | Ambiguous | No whitelist match ≤2 |
|---|---:|---:|---:|---:|
{barcode_table}

Among rejected pairs, **{rejected_any_round_failure:,}
({rejected_any_round_failure / stats["rejected"]:.2%})** failed at least one
independent barcode round. The overlapping failure counts were BC1
{rejected_round_failures["BC1"]:,}
({rejected_round_failures["BC1"] / stats["rejected"]:.2%}), BC2
{rejected_round_failures["BC2"]:,}
({rejected_round_failures["BC2"] / stats["rejected"]:.2%}), and BC3
{rejected_round_failures["BC3"]:,}
({rejected_round_failures["BC3"] / stats["rejected"]:.2%}). The other
**{rejected_all_three:,} rejected pairs
({rejected_all_three / stats["rejected"]:.2%})** passed all three slices
independently but failed the production joint-combination support rule.

| Barcode outcome | Pairs | R1-supported rRNA | rRNA fraction |
|---|---:|---:|---:|
| Valid | {stats["valid"]:,} | {stats["valid_r1_primary"]:,} | {valid_fraction:.2%} |
| Rejected | {stats["rejected"]:,} | {stats["rejected_r1_primary"]:,} | {rejected_fraction:.2%} |

In this window, {fail_given_rrna:.2%} of rRNA pairs failed barcode extraction,
versus {fail_given_non_rrna:.2%} of non-rRNA pairs (descriptive risk ratio
{risk_ratio:.2f}). This is an association, not a mechanistic assignment.

## 3. rRNA captured by random-hexamer versus poly(T) Round-1 probes

All {valid_rrna:,} barcode-valid rRNA pairs had an unambiguous Round-1 probe
barcode.

| Round-1 probe | Barcode-valid pairs | R1-supported rRNA | rRNA within probe | Share of valid rRNA |
|---|---:|---:|---:|---:|
| Random hexamer (N6) | {n6_total:,} | {n6_rrna:,} | {n6_rrna / n6_total:.2%} | {n6_rrna / valid_rrna:.2%} |
| Poly(T) | {polyt_total:,} | {polyt_rrna:,} | {polyt_rrna / polyt_total:.2%} | {polyt_rrna / valid_rrna:.2%} |

Random-hexamer BC1 molecules therefore contributed **{n6_rrna:,}/
{valid_rrna:,} ({n6_rrna / valid_rrna:.2%})** of valid-barcode rRNA pairs,
versus **{polyt_rrna:,}/{valid_rrna:,}
({polyt_rrna / valid_rrna:.2%})** from poly(T) BC1 molecules.

Compact source tables:
[`output/pilot_4_sublib_audit/rrna_barcode_diagnostic/smoke_C1_100k/`](../output/pilot_4_sublib_audit/rrna_barcode_diagnostic/smoke_C1_100k/).
Source run-manifest SHA-256: `{source_manifest_sha256}`.
"""
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text(text)


def smoke_report_command(args) -> None:
    source_dir = Path(args.smoke_dir).resolve()
    durable_dir = Path(args.output_dir).resolve()
    report_path = Path(args.report_path).resolve()
    missing = [
        name for name in SMOKE_COMPACT_PRODUCTS if not (source_dir / name).exists()
    ]
    if missing:
        raise FileNotFoundError(f"Smoke source is missing compact products: {missing}")
    if durable_dir.exists() and any(durable_dir.iterdir()) and not args.force:
        raise FileExistsError(
            f"{durable_dir} is not empty; use --force for an intentional refresh"
        )
    durable_dir.mkdir(parents=True, exist_ok=True)

    manifest_path = source_dir / "run_manifest.json"
    source_manifest_sha256 = sha256_file(manifest_path)
    manifest = json.loads(manifest_path.read_text())
    total = int(manifest["summary"]["raw"])
    if total != SMOKE_EXPECTED["raw"]:
        raise AssertionError(
            f"Smoke source has {total:,} records, expected {SMOKE_EXPECTED['raw']:,}"
        )
    scratch = Path(args.scratch_dir).resolve() if args.scratch_dir else Path(
        manifest["scratch"]
    )
    annotation_path = scratch / "barcode_annotations.uint8.mmap"
    r1_path = scratch / "r1_rrna.uint8.mmap"
    r2_path = scratch / "r2_rrna.uint8.mmap"
    for path in (annotation_path, r1_path, r2_path):
        if not path.exists():
            raise FileNotFoundError(f"Retained smoke memmap is missing: {path}")

    annotation = np.memmap(
        annotation_path, mode="r", dtype=np.uint8, shape=(total, 12)
    )
    r1 = np.memmap(r1_path, mode="r", dtype=np.uint8, shape=(total, 6))
    r2 = np.memmap(r2_path, mode="r", dtype=np.uint8, shape=(total, 6))
    tables, stats = build_smoke_structure_tables(annotation, r1, r2)
    del annotation, r1, r2

    for name in SMOKE_COMPACT_PRODUCTS:
        source = source_dir / name
        destination = durable_dir / name
        if source.resolve() != destination.resolve():
            shutil.copy2(source, destination)
    for name, frame in tables.items():
        frame.to_csv(durable_dir / name, index=False)

    render_smoke_report(
        durable_dir,
        report_path,
        stats,
        tables,
        source_manifest_sha256,
    )
    smoke_manifest = {
        "schema_version": 1,
        "library": "C1",
        "population": "first 100,000 paired-end GEX records",
        "random_sample": False,
        "source_run_manifest_sha256": source_manifest_sha256,
        "source_reference_manifest_sha256": manifest["reference_manifest_sha256"],
        "compact_source_products": list(SMOKE_COMPACT_PRODUCTS),
        "derived_tables": sorted(tables),
        "report": "docs/PILOT_100K_RRNA_BARCODE_SMOKE_REPORT.md",
        "plots": [],
        "identifiers_or_sequences_published": False,
    }
    (durable_dir / "smoke_report_manifest.json").write_text(
        json.dumps(smoke_manifest, indent=2, sort_keys=True) + "\n"
    )
    validation = validate_smoke_products(durable_dir, report_path, stats)
    print(json.dumps(validation, indent=2, sort_keys=True))


CENSUS_SOURCE_TABLES = (
    "central_summary.csv",
    "four_library_ci.csv",
    "population_summary.csv",
    "rrna_family_summary.csv",
    "barcode_round_status_summary.csv",
    "barcode_structure_summary.csv",
    "barcode_mask_summary.csv",
    "probe_type_summary.csv",
)
CENSUS_OPTIONAL_TABLES = ("probe_family_summary.csv",)
CENSUS_DERIVED_TABLES = ("probe_capture_comparison.csv",)
CENSUS_FAMILY_ORDER = ("18S", "28S", "MT-RNR2", "MT-RNR1")
CENSUS_ROUND_STATUSES = ("exact", "unique_corrected", "ambiguous", "unmatched")
CENSUS_SCOPE_PHRASE = "Full four-sublibrary census"


def boolean_column(frame: pd.DataFrame, name: str) -> pd.Series:
    """Read a pass flag written either as a CSV literal or as a real boolean."""
    return frame[name].astype(str).str.strip().str.lower().isin({"true", "1"})


def build_census_figures(
    tables: Mapping[str, pd.DataFrame],
    anchors: Mapping[str, Mapping[str, int]] = ANCHORS,
    libraries: Sequence[str] = LIBRARIES,
) -> dict:
    """Reconcile the aggregate census tables into report-ready figures.

    Pure arithmetic on already-reconciled products: every published number is
    checked against an independent total before it can reach the report.
    """
    missing = [name for name in CENSUS_SOURCE_TABLES if name not in tables]
    if missing:
        raise FileNotFoundError(f"Census aggregate is missing tables: {missing}")
    central = tables["central_summary.csv"].set_index("sublibrary")
    for label in (*libraries, "Combined"):
        if label not in central.index:
            raise AssertionError(f"central_summary.csv has no {label} row")

    per_library: dict[str, dict] = {}
    for library in libraries:
        row = central.loc[library]
        counts = {
            "raw": int(row["total_raw_gex_pairs"]),
            "valid": int(row["barcode_valid_pairs"]),
            "rejected": int(row["barcode_rejected_pairs"]),
        }
        for key, expected in anchors[library].items():
            if counts[key] != int(expected):
                raise AssertionError(
                    f"{library} {key}: {counts[key]:,} != {int(expected):,}"
                )
        if counts["raw"] != counts["valid"] + counts["rejected"]:
            raise AssertionError(f"{library}: raw pairs do not partition")
        per_library[library] = {
            **counts,
            "rrna": int(row["r1_rrna_pairs"]),
            "rrna_fraction": float(row["r1_rrna_fraction"]),
            "wilson_low": float(row["r1_rrna_wilson95_low"]),
            "wilson_high": float(row["r1_rrna_wilson95_high"]),
            "either_mate_rrna": int(row["either_mate_rrna_pairs"]),
            "valid_rrna": int(row["barcode_valid_rrna_pairs"]),
            "valid_rrna_fraction": float(row["barcode_valid_rrna_fraction"]),
            "rejected_rrna": int(row["barcode_rejected_rrna_pairs"]),
            "rejected_rrna_fraction": float(row["barcode_rejected_rrna_fraction"]),
        }
        if per_library[library]["rrna"] != (
            per_library[library]["valid_rrna"] + per_library[library]["rejected_rrna"]
        ):
            raise AssertionError(f"{library}: rRNA pairs do not partition")

    combined = central.loc["Combined"]
    totals = {
        "raw": int(combined["total_raw_gex_pairs"]),
        "valid": int(combined["barcode_valid_pairs"]),
        "rejected": int(combined["barcode_rejected_pairs"]),
        "rrna": int(combined["r1_rrna_pairs"]),
        "either_mate_rrna": int(combined["either_mate_rrna_pairs"]),
        "valid_rrna": int(combined["barcode_valid_rrna_pairs"]),
        "rejected_rrna": int(combined["barcode_rejected_rrna_pairs"]),
    }
    for key, value in totals.items():
        expected = sum(per_library[library][key] for library in libraries)
        if value != expected:
            raise AssertionError(
                f"Combined {key}: {value:,} != library sum {expected:,}"
            )
    if totals["raw"] != totals["valid"] + totals["rejected"]:
        raise AssertionError("Combined raw pairs do not partition")
    if totals["rrna"] != totals["valid_rrna"] + totals["rejected_rrna"]:
        raise AssertionError("Combined rRNA pairs do not partition")
    totals["rrna_fraction"] = float(combined["r1_rrna_fraction"])
    totals["either_mate_rrna_fraction"] = float(combined["either_mate_rrna_fraction"])
    totals["valid_fraction"] = totals["valid"] / totals["raw"]
    totals["rejected_fraction"] = totals["rejected"] / totals["raw"]
    totals["valid_rrna_fraction"] = float(combined["barcode_valid_rrna_fraction"])
    totals["rejected_rrna_fraction"] = float(combined["barcode_rejected_rrna_fraction"])
    totals["p_failure_given_rrna"] = float(combined["p_barcode_failure_given_rrna"])
    totals["p_failure_given_non_rrna"] = float(
        combined["p_barcode_failure_given_non_rrna"]
    )
    totals["failure_risk_ratio"] = float(combined["barcode_failure_rrna_risk_ratio"])

    population = tables["population_summary.csv"]
    all_raw = population[population["population"] == "all_raw"]
    primary_total = int(
        all_raw.loc[all_raw["definition"] == "r1_primary", "read_pairs"].sum()
    )
    if primary_total != totals["rrna"]:
        raise AssertionError(
            f"population_summary R1 primary {primary_total:,} != census "
            f"{totals['rrna']:,}"
        )
    sensitivity_total = int(
        all_raw.loc[all_raw["definition"] == "r1_sensitivity", "read_pairs"].sum()
    )
    if sensitivity_total < totals["rrna"]:
        raise AssertionError("R1 primary calls are not a subset of the sensitivity tier")

    families = (
        tables["rrna_family_summary.csv"]
        .groupby("family", as_index=False)["r1_primary_read_pairs"]
        .sum()
    )
    family_counts = {
        str(row.family): int(row.r1_primary_read_pairs) for row in families.itertuples()
    }
    if sum(family_counts.values()) != totals["rrna"]:
        raise AssertionError("rRNA family counts do not reconcile with the census total")
    named_families = [
        (family, family_counts.get(family, 0)) for family in CENSUS_FAMILY_ORDER
    ]
    other_families = totals["rrna"] - sum(count for _, count in named_families)
    if other_families < 0:
        raise AssertionError("Named rRNA families exceed the census rRNA total")

    round_status = (
        tables["barcode_round_status_summary.csv"]
        .groupby(["bc_round", "status"], as_index=False)["read_pairs"]
        .sum()
    )
    rounds: dict[int, dict[str, int]] = {}
    contains_n: dict[int, int] = {}
    round_too_short: dict[int, int] = {}
    for number in (1, 2, 3):
        current = round_status[round_status["bc_round"] == number].set_index("status")[
            "read_pairs"
        ]
        if int(current.sum()) != totals["raw"]:
            raise AssertionError(
                f"BC{number} status counts do not sum to the raw census"
            )
        rounds[number] = {
            status: int(current.get(status, 0)) for status in CENSUS_ROUND_STATUSES
        }
        contains_n[number] = int(current.get("contains_N", 0))
        round_too_short[number] = int(current.get("too_short", 0))

    structure = (
        tables["barcode_structure_summary.csv"]
        .groupby("structure_metric", as_index=False)["read_pairs"]
        .sum()
        .set_index("structure_metric")["read_pairs"]
    )
    combination_support = int(structure["production_combination_support_rejection"])
    if combination_support > totals["rejected"]:
        raise AssertionError("Combination-support rejections exceed rejected pairs")
    per_library_structure = (
        tables["barcode_structure_summary.csv"]
        .set_index(["sublibrary", "structure_metric"])["read_pairs"]
    )
    for library in libraries:
        library_support = int(
            per_library_structure.loc[
                (library, "production_combination_support_rejection")
            ]
        )
        if library_support > per_library[library]["rejected"]:
            raise AssertionError(
                f"{library}: combination-support rejections exceed rejected pairs"
            )
        per_library[library]["combination_support"] = library_support
        per_library[library]["round_failure_rejected"] = (
            per_library[library]["rejected"] - library_support
        )
    if combination_support != sum(
        per_library[library]["combination_support"] for library in libraries
    ):
        raise AssertionError("Combination-support rejections do not sum by library")

    masks = tables["barcode_mask_summary.csv"]
    if int(masks["read_pairs"].sum()) != totals["raw"]:
        raise AssertionError("Barcode pass-mask counts do not sum to the raw census")
    passes = {number: boolean_column(masks, f"bc{number}_pass") for number in (1, 2, 3)}
    all_pass_total = int(
        masks.loc[passes[1] & passes[2] & passes[3], "read_pairs"].sum()
    )
    if combination_support > all_pass_total:
        raise AssertionError(
            "Combination-support rejections exceed pairs passing all three slices"
        )
    valid_round_failure = totals["valid"] - (all_pass_total - combination_support)
    if valid_round_failure < 0:
        raise AssertionError(
            "Accepted pairs exceed the pairs that pass all three barcode slices"
        )
    round_failures: dict[int, dict[str, float]] = {}
    for number in (1, 2, 3):
        failed = int(masks.loc[~passes[number], "read_pairs"].sum())
        round_failures[number] = {
            "pairs": failed,
            "fraction_of_raw": failed / totals["raw"] if totals["raw"] else 0.0,
            "rejected_floor": (
                max(0.0, (failed - valid_round_failure) / failed) if failed else 0.0
            ),
        }

    valid_probes = tables["probe_type_summary.csv"]
    valid_probes = valid_probes[valid_probes["population"] == "barcode_valid"]
    probe_totals = {}
    for probe in ("N6", "polyT"):
        rows = valid_probes[valid_probes["probe_type"] == probe]
        probe_totals[probe] = {
            "pairs": int(rows["read_pairs"].sum()),
            "rrna": int(rows["r1_primary_read_pairs"].sum()),
        }
    if (
        probe_totals["N6"]["rrna"] + probe_totals["polyT"]["rrna"]
        != totals["valid_rrna"]
    ):
        raise AssertionError("Valid rRNA pairs do not partition by N6/poly(T) BC1")
    if (
        probe_totals["N6"]["pairs"] + probe_totals["polyT"]["pairs"]
        != totals["valid"]
    ):
        raise AssertionError("Barcode-valid pairs do not partition by N6/poly(T) BC1")
    for library in libraries:
        rows = valid_probes[valid_probes["sublibrary"] == library].set_index(
            "probe_type"
        )
        for probe in ("N6", "polyT"):
            per_library[library][f"{probe}_pairs"] = int(rows.loc[probe, "read_pairs"])
            per_library[library][f"{probe}_rrna"] = int(
                rows.loc[probe, "r1_primary_read_pairs"]
            )
        if (
            per_library[library]["N6_rrna"] + per_library[library]["polyT_rrna"]
            != per_library[library]["valid_rrna"]
        ):
            raise AssertionError(
                f"{library}: valid rRNA pairs do not partition by N6/poly(T) BC1"
            )
        n6_rate = (
            per_library[library]["N6_rrna"]
            / per_library[library]["N6_pairs"]
        )
        polyt_rate = (
            per_library[library]["polyT_rrna"]
            / per_library[library]["polyT_pairs"]
        )
        rate_ratio = n6_rate / polyt_rate
        per_library[library].update(
            {
                "probe_pair_ratio_n6_to_polyt": (
                    per_library[library]["N6_pairs"]
                    / per_library[library]["polyT_pairs"]
                ),
                "rrna_pair_ratio_n6_to_polyt": (
                    per_library[library]["N6_rrna"]
                    / per_library[library]["polyT_rrna"]
                ),
                "N6_rrna_rate": n6_rate,
                "polyT_rrna_rate": polyt_rate,
                "rrna_rate_ratio_n6_to_polyt": rate_ratio,
                "rrna_rate_relative_difference": rate_ratio - 1.0,
            }
        )

    n6_rate = probe_totals["N6"]["rrna"] / probe_totals["N6"]["pairs"]
    polyt_rate = (
        probe_totals["polyT"]["rrna"] / probe_totals["polyT"]["pairs"]
    )
    pooled_rate_ratio = n6_rate / polyt_rate
    probe_comparison = {
        "probe_pair_ratio_n6_to_polyt": (
            probe_totals["N6"]["pairs"] / probe_totals["polyT"]["pairs"]
        ),
        "rrna_pair_ratio_n6_to_polyt": (
            probe_totals["N6"]["rrna"] / probe_totals["polyT"]["rrna"]
        ),
        "N6_rrna_rate": n6_rate,
        "polyT_rrna_rate": polyt_rate,
        "rrna_rate_ratio_n6_to_polyt": pooled_rate_ratio,
        "rrna_rate_relative_difference": pooled_rate_ratio - 1.0,
        "library_rate_ratio_summary": student_t_summary(
            [
                per_library[library]["rrna_rate_ratio_n6_to_polyt"]
                for library in libraries
            ]
        ),
    }

    ci = tables["four_library_ci.csv"].set_index("metric")
    probe_family = tables.get("probe_family_summary.csv")
    probe_family_libraries = (
        sorted({str(value) for value in probe_family["sublibrary"].unique()})
        if probe_family is not None and not probe_family.empty
        else []
    )

    return {
        "libraries": list(libraries),
        "per_library": per_library,
        "totals": totals,
        "sensitivity_rrna": sensitivity_total,
        "families": {
            "named": named_families,
            "other": other_families,
            "all": family_counts,
        },
        "rounds": rounds,
        "contains_n": contains_n,
        "round_too_short": round_too_short,
        "structure": {
            "r1_or_r2_too_short": int(structure["r1_or_r2_too_short"]),
            "production_combination_support_rejection": combination_support,
        },
        "round_failure_rejected": totals["rejected"] - combination_support,
        "all_slices_pass": all_pass_total,
        "valid_round_failure": valid_round_failure,
        "round_failures": round_failures,
        "probe_totals": probe_totals,
        "probe_comparison": probe_comparison,
        "ci": {
            "rrna_fraction": {
                "mean": float(ci.loc["r1_rrna_fraction", "mean"]),
                "low": float(ci.loc["r1_rrna_fraction", "ci95_low"]),
                "high": float(ci.loc["r1_rrna_fraction", "ci95_high"]),
            },
            "risk_ratio": {
                "mean": float(ci.loc["barcode_failure_rrna_risk_ratio", "mean"]),
                "low": float(ci.loc["barcode_failure_rrna_risk_ratio", "ci95_low"]),
                "high": float(ci.loc["barcode_failure_rrna_risk_ratio", "ci95_high"]),
            },
        },
        "probe_family_libraries": probe_family_libraries,
    }


def render_census_report(figures: Mapping, provenance: Mapping) -> str:
    """Render the four-sublibrary census report in the smoke-report format."""
    libraries = list(figures["libraries"])
    per_library = figures["per_library"]
    totals = figures["totals"]
    def percent(value) -> str:
        return format_pct(value, 2)

    abundance_rows = [
        "| {s} | {raw} | {n} | {p} | {low}–{high} |".format(
            s=library,
            raw=format_int(per_library[library]["raw"]),
            n=format_int(per_library[library]["rrna"]),
            p=percent(per_library[library]["rrna_fraction"]),
            low=percent(per_library[library]["wilson_low"]),
            high=percent(per_library[library]["wilson_high"]),
        )
        for library in libraries
    ]
    abundance_rows.append(
        "| **Combined** | **{raw}** | **{n}** | **{p}** | — |".format(
            raw=format_int(totals["raw"]),
            n=format_int(totals["rrna"]),
            p=percent(totals["rrna_fraction"]),
        )
    )

    family_rows = [
        f"| {family} | {format_int(count)} | {percent(count / totals['rrna'])} |"
        for family, count in figures["families"]["named"]
    ]
    family_rows.append(
        "| Other annotated rRNA regions | {n} | {p} |".format(
            n=format_int(figures["families"]["other"]),
            p=percent(figures["families"]["other"] / totals["rrna"]),
        )
    )

    round_rows = [
        "| BC{number} | {exact} ({exact_p}) | {corrected} ({corrected_p}) | "
        "{ambiguous} ({ambiguous_p}) | {unmatched} ({unmatched_p}) |".format(
            number=number,
            exact=format_int(values["exact"]),
            exact_p=percent(values["exact"] / totals["raw"]),
            corrected=format_int(values["unique_corrected"]),
            corrected_p=percent(values["unique_corrected"] / totals["raw"]),
            ambiguous=format_int(values["ambiguous"]),
            ambiguous_p=percent(values["ambiguous"] / totals["raw"]),
            unmatched=format_int(values["unmatched"]),
            unmatched_p=percent(values["unmatched"] / totals["raw"]),
        )
        for number, values in sorted(figures["rounds"].items())
    ]

    rejection_rows = [
        "| {s} | {rejected} | {round_fail} ({round_fail_p}) | {support} ({support_p}) |".format(
            s=library,
            rejected=format_int(per_library[library]["rejected"]),
            round_fail=format_int(per_library[library]["round_failure_rejected"]),
            round_fail_p=percent(
                per_library[library]["round_failure_rejected"]
                / per_library[library]["rejected"]
            ),
            support=format_int(per_library[library]["combination_support"]),
            support_p=percent(
                per_library[library]["combination_support"]
                / per_library[library]["rejected"]
            ),
        )
        for library in libraries
    ]
    rejection_rows.append(
        "| **Combined** | **{rejected}** | **{round_fail} ({round_fail_p})** | "
        "**{support} ({support_p})** |".format(
            rejected=format_int(totals["rejected"]),
            round_fail=format_int(figures["round_failure_rejected"]),
            round_fail_p=percent(
                figures["round_failure_rejected"] / totals["rejected"]
            ),
            support=format_int(
                figures["structure"]["production_combination_support_rejection"]
            ),
            support_p=percent(
                figures["structure"]["production_combination_support_rejection"]
                / totals["rejected"]
            ),
        )
    )

    outcome_rows = [
        "| {s} | {valid} | {valid_p} | {rejected} | {rejected_p} |".format(
            s=library,
            valid=format_int(per_library[library]["valid"]),
            valid_p=percent(per_library[library]["valid_rrna_fraction"]),
            rejected=format_int(per_library[library]["rejected"]),
            rejected_p=percent(per_library[library]["rejected_rrna_fraction"]),
        )
        for library in libraries
    ]
    outcome_rows.append(
        "| **Combined** | **{valid}** | **{valid_p}** | **{rejected}** | "
        "**{rejected_p}** |".format(
            valid=format_int(totals["valid"]),
            valid_p=percent(totals["valid_rrna_fraction"]),
            rejected=format_int(totals["rejected"]),
            rejected_p=percent(totals["rejected_rrna_fraction"]),
        )
    )

    round_failure_text = ", ".join(
        "BC{number} {pairs} ({fraction})".format(
            number=number,
            pairs=format_int(values["pairs"]),
            fraction=percent(values["fraction_of_raw"]),
        )
        for number, values in sorted(figures["round_failures"].items())
    )
    floor_text = ", ".join(
        "{fraction} (BC{number})".format(
            number=number, fraction=percent(values["rejected_floor"])
        )
        for number, values in sorted(figures["round_failures"].items())
    )

    n6 = figures["probe_totals"]["N6"]
    polyt = figures["probe_totals"]["polyT"]
    probe_rows = [
        "| Random hexamer (N6) | {pairs} | {rrna} | {within} | {share} |".format(
            pairs=format_int(n6["pairs"]),
            rrna=format_int(n6["rrna"]),
            within=percent(n6["rrna"] / n6["pairs"]),
            share=percent(n6["rrna"] / totals["valid_rrna"]),
        ),
        "| Poly(T) | {pairs} | {rrna} | {within} | {share} |".format(
            pairs=format_int(polyt["pairs"]),
            rrna=format_int(polyt["rrna"]),
            within=percent(polyt["rrna"] / polyt["pairs"]),
            share=percent(polyt["rrna"] / totals["valid_rrna"]),
        ),
    ]
    probe_library_rows = [
        "| {s} | {probe_ratio:.2f} | {rrna_ratio:.2f} | "
        "{n6_within} vs {polyt_within} | {rate_ratio:.2f}× ({relative}) |".format(
            s=library,
            probe_ratio=per_library[library][
                "probe_pair_ratio_n6_to_polyt"
            ],
            rrna_ratio=per_library[library][
                "rrna_pair_ratio_n6_to_polyt"
            ],
            n6_within=percent(per_library[library]["N6_rrna_rate"]),
            polyt_within=percent(per_library[library]["polyT_rrna_rate"]),
            rate_ratio=per_library[library][
                "rrna_rate_ratio_n6_to_polyt"
            ],
            relative=percent(
                per_library[library]["rrna_rate_relative_difference"]
            ),
        )
        for library in libraries
    ]
    comparison = figures["probe_comparison"]
    probe_library_rows.append(
        "| **Combined** | **{probe_ratio:.2f}** | **{rrna_ratio:.2f}** | "
        "**{n6_within} vs {polyt_within}** | "
        "**{rate_ratio:.2f}× ({relative})** |".format(
            probe_ratio=comparison["probe_pair_ratio_n6_to_polyt"],
            rrna_ratio=comparison["rrna_pair_ratio_n6_to_polyt"],
            n6_within=percent(comparison["N6_rrna_rate"]),
            polyt_within=percent(comparison["polyT_rrna_rate"]),
            rate_ratio=comparison["rrna_rate_ratio_n6_to_polyt"],
            relative=percent(comparison["rrna_rate_relative_difference"]),
        )
    )

    contains_n_total = sum(figures["contains_n"].values())
    too_short_clause = (
        "No read pair in any of the four libraries was too short for the\n"
        "complete 58-base barcode amplicon"
        if figures["structure"]["r1_or_r2_too_short"] == 0
        else "{n} pairs were too short for the complete 58-base barcode\n"
        "amplicon".format(n=format_int(figures["structure"]["r1_or_r2_too_short"]))
    )
    probe_family_note = ""
    absent_probe_family = [
        library
        for library in libraries
        if library not in figures["probe_family_libraries"]
    ]
    if figures["probe_family_libraries"] and absent_probe_family:
        probe_family_note = (
            "\n\nThe probe × rRNA-family cross-tabulation was emitted for "
            f"{', '.join(figures['probe_family_libraries'])} only,\n"
            "so it is not reported here."
        )
    manifest_text = "\n".join(
        f"- {library} `{provenance['run_manifest_sha256'][library]}`"
        for library in libraries
    )

    newline = chr(10)
    return f"""# C1/C2/T1/T2 GEX Census Report: rRNA and Barcode Recovery

> **Operating instructions:** This report describes the inputs and methods
> recorded below. Use the [v2.0 quick start](QUICKSTART.md) and
> [UGER resource guide](UGER_RESOURCES.md) for current setup/submission.
> Dataset-specific raw-read metrics and STAR/BAM evidence do not establish
> equivalence to the kallisto expression backend.

> **{CENSUS_SCOPE_PHRASE}.** This classifies every one of the
> {format_int(totals["raw"])} raw PE150 GEX read pairs from
> {", ".join(libraries)} — a complete enumeration, not a sample. It supersedes
> the interim [100k C1 smoke report](PILOT_100K_RRNA_BARCODE_SMOKE_REPORT.md).

## 1. rRNA abundance

**{format_int(totals["rrna"])}/{format_int(totals["raw"])} pairs
({percent(totals["rrna_fraction"])}) were rRNA-positive.**

Every count below requires direct alignment of the 150-nt R1 cDNA mate to the
pinned human rRNA reference: at least 50 aligned bases at ≥95% identity. STAR
local alignment soft-clips TSO or adapter sequence. R2 barcode, linker, probe,
and adapter sequence is excluded from the rRNA call. The reference excludes
ribosomal-protein mRNAs.

| Sublibrary | Raw pairs | R1-supported rRNA | rRNA fraction | Wilson 95% CI |
|---|---:|---:|---:|---:|
{newline.join(abundance_rows)}

The unweighted four-library mean is
{percent(figures["ci"]["rrna_fraction"]["mean"])} (95% Student-t CI
{percent(max(0.0, figures["ci"]["rrna_fraction"]["low"]))}–{percent(min(1.0, figures["ci"]["rrna_fraction"]["high"]))}),
which describes uncertainty in this pilot mean rather than a prediction for a
future library. Two looser calls bracket the headline count from above:
accepting an rRNA call on either mate gives
{format_int(totals["either_mate_rrna"])} pairs
({percent(totals["either_mate_rrna_fraction"])}), and relaxing the R1 threshold
to the sensitivity tier of at least 30 aligned bases at ≥90% identity gives
{format_int(figures["sensitivity_rrna"])} pairs
({percent(figures["sensitivity_rrna"] / totals["raw"])}).

| rRNA family | R1-supported pairs | Share of rRNA pairs |
|---|---:|---:|
{newline.join(family_rows)}

## 2. Barcode extraction

Step 1a accepted **{format_int(totals["valid"])} pairs
({percent(totals["valid_fraction"])})** and rejected
**{format_int(totals["rejected"])}
({percent(totals["rejected_fraction"])})**.
{too_short_clause}, and only {format_int(contains_n_total)} pairs
({format_pct(contains_n_total / totals["raw"], 4)}) carried an `N` inside a
fixed barcode slice.

| Fixed R2 slice | Exact | Uniquely corrected | Ambiguous | No whitelist match ≤2 |
|---|---:|---:|---:|---:|
{newline.join(round_rows)}

Among rejected pairs, **{format_int(figures["round_failure_rejected"])}
({percent(figures["round_failure_rejected"] / totals["rejected"])})** failed at
least one independent barcode round. The other
**{format_int(figures["structure"]["production_combination_support_rejection"])}
rejected pairs
({percent(figures["structure"]["production_combination_support_rejection"] / totals["rejected"])})**
passed all three slices independently but failed the production
joint-combination support rule.

| Sublibrary | Rejected pairs | Failed ≥1 independent round | Passed all slices, failed combination support |
|---|---:|---:|---:|
{newline.join(rejection_rows)}

At census scale the independent pass-mask is tabulated over all raw pairs
rather than per barcode outcome, so the per-round failure counts share that
denominator:
{round_failure_text}.
Those counts are not exclusive to rejected pairs, but only
{format_int(figures["valid_round_failure"])} accepted pairs
({percent(figures["valid_round_failure"] / totals["valid"])} of accepted pairs)
carry any independent-round failure, which places a floor of
{floor_text}
on the rejected share of each count.

| Sublibrary | Accepted pairs | rRNA in accepted | Rejected pairs | rRNA in rejected |
|---|---:|---:|---:|---:|
{newline.join(outcome_rows)}

Across the census, {percent(totals["p_failure_given_rrna"])} of rRNA pairs
failed barcode extraction, versus
{percent(totals["p_failure_given_non_rrna"])} of non-rRNA pairs (descriptive
risk ratio {totals["failure_risk_ratio"]:.2f}; four-library mean
{figures["ci"]["risk_ratio"]["mean"]:.2f}, 95% Student-t CI
{figures["ci"]["risk_ratio"]["low"]:.2f}–{figures["ci"]["risk_ratio"]["high"]:.2f}).
This is an association, not a mechanistic assignment.

## 3. rRNA captured by random-hexamer versus poly(T) Round-1 probes

All {format_int(totals["valid"])} barcode-valid pairs—including all
{format_int(totals["valid_rrna"])} barcode-valid rRNA pairs—were assigned
unambiguously to an N6 or poly(T) Round-1 probe from the recorded BC1.
Probe-type ratios therefore use the barcode-valid cohort only; rejected pairs
with unresolved BC1 are excluded.

| Round-1 probe | Barcode-valid pairs | R1-supported rRNA | rRNA within probe | Share of valid rRNA |
|---|---:|---:|---:|---:|
{newline.join(probe_rows)}

Random-hexamer BC1 molecules therefore contributed **{format_int(n6["rrna"])}/
{format_int(totals["valid_rrna"])} ({percent(n6["rrna"] / totals["valid_rrna"])})**
of valid-barcode rRNA pairs, versus
**{format_int(polyt["rrna"])}/{format_int(totals["valid_rrna"])}
({percent(polyt["rrna"] / totals["valid_rrna"])})** from poly(T) BC1 molecules.
The same ordering holds in every sublibrary.

Here, apparent rRNA capture rate means the fraction of barcode-valid read
pairs assigned to a probe type whose R1 meets the primary rRNA criterion.
The N6/poly(T) rate ratio is the N6 fraction divided by the poly(T) fraction;
the parenthetical relative difference is `(rate ratio - 1) × 100%`. These are
read-pair metrics and can include RT, amplification, and sequencing biases.

| Sublibrary | Valid-pair N6:poly(T) | rRNA-pair N6:poly(T) | rRNA rate, N6 vs poly(T) | N6/poly(T) rate ratio (relative difference) |
|---|---:|---:|---:|---:|
{newline.join(probe_library_rows)}{probe_family_note}

The unweighted four-library mean N6/poly(T) rRNA rate ratio is
{comparison["library_rate_ratio_summary"]["mean"]:.2f}×
(95% Student-t CI
{comparison["library_rate_ratio_summary"]["ci95_low"]:.2f}–
{comparison["library_rate_ratio_summary"]["ci95_high"]:.2f}).

Compact source tables:
[`output/pilot_4_sublib_audit/rrna_barcode_diagnostic/aggregate/`](../output/pilot_4_sublib_audit/rrna_barcode_diagnostic/aggregate/).
Reconciled `central_summary.csv` SHA-256:
`{provenance["central_summary_sha256"]}`.
Shared rRNA reference-manifest SHA-256:
`{provenance["reference_manifest_sha256"]}`.
Per-library run-manifest SHA-256:

{manifest_text}
"""


def census_reconciliations(figures: Mapping) -> dict[str, int]:
    """Flatten the integer identities that the census report stands on."""
    totals = figures["totals"]
    reconciliations = {
        "raw": int(totals["raw"]),
        "valid": int(totals["valid"]),
        "rejected": int(totals["rejected"]),
        "r1_rrna": int(totals["rrna"]),
        "valid_r1_rrna": int(totals["valid_rrna"]),
        "rejected_r1_rrna": int(totals["rejected_rrna"]),
        "either_mate_rrna": int(totals["either_mate_rrna"]),
        "sensitivity_r1_rrna": int(figures["sensitivity_rrna"]),
        "all_slices_pass": int(figures["all_slices_pass"]),
        "combination_support_rejection": int(
            figures["structure"]["production_combination_support_rejection"]
        ),
        "round_failure_rejected": int(figures["round_failure_rejected"]),
        "valid_round_failure": int(figures["valid_round_failure"]),
        "n6_valid_pairs": int(figures["probe_totals"]["N6"]["pairs"]),
        "n6_valid_rrna": int(figures["probe_totals"]["N6"]["rrna"]),
        "polyt_valid_pairs": int(figures["probe_totals"]["polyT"]["pairs"]),
        "polyt_valid_rrna": int(figures["probe_totals"]["polyT"]["rrna"]),
        "other_rrna_families": int(figures["families"]["other"]),
    }
    for family, count in figures["families"]["named"]:
        reconciliations[f"family_{family}"] = int(count)
    for number, values in sorted(figures["round_failures"].items()):
        reconciliations[f"bc{number}_round_failure_all_raw"] = int(values["pairs"])
    return reconciliations


def probe_capture_comparison_frame(figures: Mapping) -> pd.DataFrame:
    rows = []
    for library in figures["libraries"]:
        values = figures["per_library"][library]
        rows.append(
            {
                "sublibrary": library,
                "n6_valid_pairs": values["N6_pairs"],
                "polyt_valid_pairs": values["polyT_pairs"],
                "valid_pair_ratio_n6_to_polyt": values[
                    "probe_pair_ratio_n6_to_polyt"
                ],
                "n6_rrna_pairs": values["N6_rrna"],
                "polyt_rrna_pairs": values["polyT_rrna"],
                "rrna_pair_ratio_n6_to_polyt": values[
                    "rrna_pair_ratio_n6_to_polyt"
                ],
                "n6_rrna_rate": values["N6_rrna_rate"],
                "polyt_rrna_rate": values["polyT_rrna_rate"],
                "rrna_rate_ratio_n6_to_polyt": values[
                    "rrna_rate_ratio_n6_to_polyt"
                ],
                "rrna_rate_relative_difference": values[
                    "rrna_rate_relative_difference"
                ],
            }
        )
    comparison = figures["probe_comparison"]
    rows.append(
        {
            "sublibrary": "Combined",
            "n6_valid_pairs": figures["probe_totals"]["N6"]["pairs"],
            "polyt_valid_pairs": figures["probe_totals"]["polyT"]["pairs"],
            "valid_pair_ratio_n6_to_polyt": comparison[
                "probe_pair_ratio_n6_to_polyt"
            ],
            "n6_rrna_pairs": figures["probe_totals"]["N6"]["rrna"],
            "polyt_rrna_pairs": figures["probe_totals"]["polyT"]["rrna"],
            "rrna_pair_ratio_n6_to_polyt": comparison[
                "rrna_pair_ratio_n6_to_polyt"
            ],
            "n6_rrna_rate": comparison["N6_rrna_rate"],
            "polyt_rrna_rate": comparison["polyT_rrna_rate"],
            "rrna_rate_ratio_n6_to_polyt": comparison[
                "rrna_rate_ratio_n6_to_polyt"
            ],
            "rrna_rate_relative_difference": comparison[
                "rrna_rate_relative_difference"
            ],
        }
    )
    return pd.DataFrame(rows)


def validate_census_products(
    aggregate_dir: Path,
    report_path: Path,
    figures: Mapping,
) -> dict:
    totals = figures["totals"]
    if totals["raw"] != totals["valid"] + totals["rejected"]:
        raise AssertionError("Census raw pairs do not partition by barcode status")
    if totals["rrna"] != totals["valid_rrna"] + totals["rejected_rrna"]:
        raise AssertionError("Census rRNA pairs do not partition by barcode status")
    if figures["round_failure_rejected"] + figures["structure"][
        "production_combination_support_rejection"
    ] != totals["rejected"]:
        raise AssertionError("Rejected pairs do not partition by failure mode")
    if (
        figures["probe_totals"]["N6"]["rrna"] + figures["probe_totals"]["polyT"]["rrna"]
        != totals["valid_rrna"]
    ):
        raise AssertionError("Valid rRNA pairs do not partition by N6/poly(T) BC1")
    comparison = figures["probe_comparison"]
    if not (
        comparison["rrna_rate_ratio_n6_to_polyt"] > 0
        and math.isclose(
            comparison["rrna_rate_relative_difference"],
            comparison["rrna_rate_ratio_n6_to_polyt"] - 1.0,
            rel_tol=0,
            abs_tol=1e-12,
        )
    ):
        raise AssertionError("N6/poly(T) rRNA rate comparison is inconsistent")

    scan_paths = [
        aggregate_dir / name
        for name in (
            *CENSUS_SOURCE_TABLES,
            *CENSUS_OPTIONAL_TABLES,
            *CENSUS_DERIVED_TABLES,
        )
        if (aggregate_dir / name).exists()
    ]
    for path in scan_paths:
        columns = set(pd.read_csv(path, nrows=0).columns)
        forbidden = sorted(columns & PUBLISHED_FORBIDDEN_COLUMNS)
        if forbidden:
            raise AssertionError(f"{path} publishes forbidden columns: {forbidden}")
    text = report_path.read_text()
    if CENSUS_SCOPE_PHRASE not in text or "complete enumeration" not in text:
        raise AssertionError("Census report is missing its scope statement")
    if "/Volumes/" in text or "/broad/hptmp/" in text:
        raise AssertionError("Census report publishes a local or scratch path")
    if any(token in text for token in ("read_id", "read_name", "cell_barcode")):
        raise AssertionError("Census report contains a forbidden identifier label")

    validation = {
        "status": "passed",
        "source_population": (
            f"all {totals['raw']:,} raw GEX read pairs from "
            f"{', '.join(figures['libraries'])}"
        ),
        "complete_enumeration": True,
        "libraries": {library: "passed" for library in figures["libraries"]},
        "reconciliations": census_reconciliations(figures),
        "probe_comparison": figures["probe_comparison"],
        "published_tables_checked": len(scan_paths),
        "identifiers_or_sequences_published": False,
    }
    (aggregate_dir / "census_validation.json").write_text(
        json.dumps(validation, indent=2, sort_keys=True) + "\n"
    )
    return validation


def census_report_command(args) -> None:
    aggregate_dir = Path(args.aggregate_dir).resolve()
    library_root = Path(args.library_dir).resolve()
    report_path = Path(args.report_path).resolve()
    if report_path.exists() and not args.force:
        raise FileExistsError(
            f"{report_path} already exists; use --force for an intentional refresh"
        )
    tables = {}
    for name in CENSUS_SOURCE_TABLES:
        path = aggregate_dir / name
        if not path.exists():
            raise FileNotFoundError(f"Census aggregate is missing {path}")
        tables[name] = pd.read_csv(path)
    for name in CENSUS_OPTIONAL_TABLES:
        path = aggregate_dir / name
        if path.exists():
            tables[name] = pd.read_csv(path)
    figures = build_census_figures(tables)

    run_manifest_sha256 = {}
    reference_sha256 = {}
    for library in LIBRARIES:
        manifest_path = library_root / library / "run_manifest.json"
        if not manifest_path.exists():
            raise FileNotFoundError(f"Missing per-library run manifest: {manifest_path}")
        run_manifest_sha256[library] = sha256_file(manifest_path)
        reference_sha256[library] = str(
            json.loads(manifest_path.read_text())["reference_manifest_sha256"]
        )
    if len(set(reference_sha256.values())) != 1:
        raise AssertionError(
            f"Libraries were audited against different references: {reference_sha256}"
        )
    provenance = {
        "central_summary_sha256": sha256_file(aggregate_dir / "central_summary.csv"),
        "run_manifest_sha256": run_manifest_sha256,
        "reference_manifest_sha256": next(iter(reference_sha256.values())),
    }

    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text(render_census_report(figures, provenance))
    probe_capture_comparison_frame(figures).to_csv(
        aggregate_dir / "probe_capture_comparison.csv", index=False
    )
    manifest = {
        "schema_version": 1,
        "libraries": list(LIBRARIES),
        "anchors": ANCHORS,
        "population": "all raw paired-end GEX records",
        "complete_enumeration": True,
        "source_tables": [
            name
            for name in (*CENSUS_SOURCE_TABLES, *CENSUS_OPTIONAL_TABLES)
            if name in tables
        ],
        "derived_tables": list(CENSUS_DERIVED_TABLES),
        "central_summary_sha256": provenance["central_summary_sha256"],
        "run_manifest_sha256": run_manifest_sha256,
        "reference_manifest_sha256": provenance["reference_manifest_sha256"],
        "report": str(report_path.name),
        "plots": [],
        "identifiers_or_sequences_published": False,
    }
    (aggregate_dir / "census_report_manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n"
    )
    validation = validate_census_products(aggregate_dir, report_path, figures)
    print(json.dumps(validation, indent=2, sort_keys=True))


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)

    reference = subparsers.add_parser(
        "prepare-reference", help="Build the pinned core+sensitivity rRNA STAR index"
    )
    reference.add_argument("--config", default="config.yaml")
    reference.add_argument("--source-fasta", default=None)
    reference.add_argument("--gencode-gtf", default=None)
    reference.add_argument(
        "--reference-dir",
        default="output/pilot_4_sublib_audit/rrna_barcode_diagnostic/reference",
    )
    reference.add_argument("--star", default="STAR")
    reference.add_argument("--threads", type=int, default=4)
    reference.add_argument("--allow-core-only", action="store_true")
    reference.add_argument("--force", action="store_true")
    reference.set_defaults(func=prepare_reference)

    audit = subparsers.add_parser(
        "full-audit", help="Audit every raw pair for one GEX sublibrary"
    )
    audit.add_argument("--config", default="config.yaml")
    audit.add_argument("--library", required=True)
    audit.add_argument(
        "--fastq-manifest",
        default=None,
        help="Explicit ordered CSV with r1_path and r2_path columns",
    )
    audit.add_argument(
        "--expected-records-manifest",
        default=None,
        help="Validated preflight JSON supplying total_paired_records",
    )
    audit.add_argument(
        "--barcode-contract-mode",
        choices=list(CONTRACT_MODES),
        default="step1a",
        help=(
            "step1a: the barcode layout of the library's GEX Step-1a process "
            "directory; config: the barcode layout of --config (libraries "
            "without a Step 1a run). Sample wells come from the layout"
        ),
    )
    audit.add_argument(
        "--reference-dir",
        default="output/pilot_4_sublib_audit/rrna_barcode_diagnostic/reference",
    )
    audit.add_argument(
        "--output-dir",
        default="output/pilot_4_sublib_audit/rrna_barcode_diagnostic",
    )
    audit.add_argument(
        "--direct-output",
        action="store_true",
        help="Write products directly into --output-dir instead of a library child",
    )
    audit.add_argument("--scratch-dir", default="/broad/hptmp/jj")
    audit.add_argument(
        "--calibration-start",
        type=int,
        default=3_000_000,
        help="First R2 record of the barcode-combination calibration window",
    )
    audit.add_argument(
        "--calibration-end",
        type=int,
        default=4_000_000,
        help=(
            "Last R2 record of the calibration window; 0 reads to the end of "
            "the library, which is required below the pilot default depth"
        ),
    )
    audit.add_argument("--star", default=None)
    audit.add_argument("--threads", type=int, default=16)
    audit.add_argument("--minimum-r1-length", type=int, default=45)
    audit.add_argument("--max-records", type=int, default=0)
    audit.add_argument("--progress-every", type=int, default=5_000_000)
    audit.add_argument(
        "--valid-r2-sample-modulus",
        type=int,
        default=200,
        help="Evaluate one in N barcode-valid R2 records; all rejected R2 are evaluated",
    )
    audit.add_argument("--valid-r2-sample-offset", type=int, default=17)
    audit.add_argument(
        "--r2-rrna-mode",
        choices=["enabled", "disabled-short-read"],
        default="enabled",
        help="Disable R2 rRNA alignment when no biological insert remains",
    )
    audit.add_argument(
        "--quality-sample-modulus",
        type=int,
        default=1000,
        help="Deterministic one-in-N sample for detailed per-cycle quality summaries",
    )
    audit.add_argument("--quality-sample-offset", type=int, default=29)
    audit.add_argument(
        "--reconciliation-sample-modulus",
        type=int,
        default=500,
        help="One-in-N barcode-valid R1 sample for production STAR NH>3 reconciliation",
    )
    audit.add_argument("--reconciliation-sample-offset", type=int, default=43)
    audit.add_argument(
        "--overlap-sample-modulus",
        type=int,
        default=10000,
        help="One-in-N rejected pairs for conservative mate-overlap reconstruction",
    )
    audit.add_argument("--overlap-sample-offset", type=int, default=71)
    audit.add_argument(
        "--overlap-mode",
        choices=["enabled", "disabled"],
        default="enabled",
    )
    audit.add_argument("--keep-scratch", action="store_true")
    audit.add_argument("--force", action="store_true")
    audit.set_defaults(func=full_audit)

    aggregate_parser = subparsers.add_parser(
        "aggregate", help="Reconcile four completed library audits and update report"
    )
    aggregate_parser.add_argument(
        "--output-dir",
        default="output/pilot_4_sublib_audit/rrna_barcode_diagnostic",
    )
    aggregate_parser.add_argument(
        "--asset-dir", default="docs/assets/pilot_4_sublib_audit"
    )
    aggregate_parser.add_argument(
        "--report-path", default="docs/PILOT_4_SUBLIB_TECHNICAL_AUDIT.md"
    )
    aggregate_parser.add_argument(
        "--library-metrics",
        default="docs/assets/pilot_4_sublib_audit/library_metrics.csv",
    )
    aggregate_parser.add_argument(
        "--downsampling-dir",
        default="docs/assets/pilot_4_sublib_audit/downsampling",
    )
    aggregate_parser.add_argument(
        "--sequencing-cost-per-million",
        type=float,
        default=None,
        help="Optional currency cost per million paired-end records",
    )
    aggregate_parser.add_argument(
        "--depletion-cost-per-library",
        type=float,
        default=None,
        help="Optional incremental preparation cost for one sublibrary",
    )
    aggregate_parser.set_defaults(func=aggregate)

    validate_parser = subparsers.add_parser(
        "validate", help="Independently validate reconciled durable products"
    )
    validate_parser.add_argument(
        "--output-dir",
        default="output/pilot_4_sublib_audit/rrna_barcode_diagnostic",
    )
    validate_parser.add_argument(
        "--asset-dir", default="docs/assets/pilot_4_sublib_audit"
    )
    validate_parser.add_argument(
        "--report-path", default="docs/PILOT_4_SUBLIB_TECHNICAL_AUDIT.md"
    )
    validate_parser.set_defaults(func=validate_command)

    smoke_parser = subparsers.add_parser(
        "smoke-report",
        help="Publish the aggregate-only interim report from retained C1 100k arrays",
    )
    smoke_parser.add_argument(
        "--smoke-dir",
        required=True,
        help="Completed smoke output directory containing compact C1 products",
    )
    smoke_parser.add_argument(
        "--scratch-dir",
        default=None,
        help="Retained smoke scratch directory; defaults to run_manifest.json",
    )
    smoke_parser.add_argument(
        "--output-dir",
        default=(
            "output/pilot_4_sublib_audit/rrna_barcode_diagnostic/"
            "smoke_C1_100k"
        ),
    )
    smoke_parser.add_argument(
        "--asset-dir", default="docs/assets/pilot_4_sublib_audit"
    )
    smoke_parser.add_argument(
        "--report-path", default="docs/PILOT_100K_RRNA_BARCODE_SMOKE_REPORT.md"
    )
    smoke_parser.add_argument("--force", action="store_true")
    smoke_parser.set_defaults(func=smoke_report_command)

    census_parser = subparsers.add_parser(
        "census-report",
        help="Publish the standalone four-sublibrary census report",
    )
    census_parser.add_argument(
        "--aggregate-dir",
        default=(
            "output/pilot_4_sublib_audit/rrna_barcode_diagnostic/aggregate"
        ),
    )
    census_parser.add_argument(
        "--library-dir",
        default="output/pilot_4_sublib_audit/rrna_barcode_diagnostic",
        help="Root holding the per-library audit directories and run manifests",
    )
    census_parser.add_argument(
        "--report-path", default="docs/PILOT_4_SUBLIB_RRNA_BARCODE_REPORT.md"
    )
    census_parser.add_argument("--force", action="store_true")
    census_parser.set_defaults(func=census_report_command)
    return parser


def main() -> None:
    args = build_parser().parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
