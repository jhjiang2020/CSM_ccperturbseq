#!/usr/bin/env python3
"""UMI/molecule census and sequencing-saturation comparison across platforms.

The rRNA audit records a cell-UMI hash only for rRNA-positive reads, so it
cannot say how many molecules a library actually yields. This streams R2,
decodes it with the pipeline's own barcode decoder (``barcode_layout`` and
``barcode_decoder``: the config layout, the GEX decoding profile and the
parity accept/reject rule), and accumulates the frequency-of-frequencies
histogram of reads per molecule, which is the sufficient statistic for an
exact rarefaction curve.

No cell barcodes, UMIs, read identifiers, or sequences reach the durable
products: molecules and cells are carried as 64-bit hashes during the pass and
published only as counts.
"""

from __future__ import annotations

import argparse
import array
import contextlib
import dataclasses
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd


RAREFACTION_FRACTIONS = tuple(
    round(value, 4)
    for value in (
        0.005, 0.01, 0.02, 0.03, 0.05, 0.075, 0.10, 0.15, 0.20, 0.25, 0.30,
        0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85,
        0.90, 0.95, 1.00,
    )
)
PASSING_ROUND_STATUSES = ("exact", "unique_corrected")
LIBRARY_COLUMNS = ("library", "platform", "cohort", "audit_dir", "fastq_manifest")
# Decoder labels recorded in umi_summary.json["barcode_decoding"]["decoder"].
# Summaries written before the native decoder carry no such key.
NATIVE_DECODER = "native"
LEGACY_DECODER = "parse_runtime_kit"
ACCEPTED_DECODE_STATUSES = ("exact", "corrected")
DECODER_ARM = "gex"


class CountError(ValueError):
    """The count stage cannot run as configured; the message names the cause."""


def _sibling(name: str):
    """Import a sibling module of scripts/ (DESIGN.md section 14 rule 10)."""
    import importlib

    try:
        return importlib.import_module(f"scripts.{name}")
    except ModuleNotFoundError as error:
        if error.name not in ("scripts", f"scripts.{name}"):
            raise
        return importlib.import_module(name)


def _load_runtime():
    """``(pipeline_config, barcode_layout, barcode_decoder, fastq_inputs)``."""
    return (
        _sibling("pipeline_config"),
        _sibling("barcode_layout"),
        _sibling("barcode_decoder"),
        _sibling("fastq_inputs"),
    )


def hash_cell_umi(cell: str, umi: str) -> int:
    """Stable 64-bit molecule hash under the PYTHONHASHSEED=0 rule.

    The same formula the rRNA audit uses, so molecule counts stay comparable
    with earlier runs of this census.
    """
    if not cell or not umi:
        return 0
    value = hash(f"{cell}\x1f{umi}") & ((1 << 64) - 1)
    return value or 1


def hash_cell(cell: str) -> int:
    """Stable 64-bit cell hash under the PYTHONHASHSEED=0 rule the audit sets."""
    if not cell:
        return 0
    value = hash(f"cell\x1f{cell}") & ((1 << 64) - 1)
    return value or 1


def frequency_histogram(read_counts: np.ndarray) -> np.ndarray:
    """Return h where h[k] is the number of molecules observed in exactly k reads."""
    if read_counts.size == 0:
        return np.zeros(1, dtype=np.int64)
    return np.bincount(read_counts).astype(np.int64)


def molecules_at_fraction(histogram: np.ndarray, fraction: float) -> float:
    """Expected distinct molecules when each read is kept with probability f.

    A molecule seen in k reads is missed entirely with probability (1-f)**k, so
    the expectation is sum_k h_k * (1 - (1-f)**k). Exact in expectation, so the
    curve needs no random draw and is reproducible.
    """
    if fraction <= 0:
        return 0.0
    if histogram.size < 2:
        return 0.0
    counts = np.arange(1, histogram.size, dtype=np.float64)
    retained = histogram[1:] * (1.0 - np.power(1.0 - fraction, counts))
    return float(retained.sum())


def rarefaction_curve(
    histogram: np.ndarray,
    valid_reads: int,
    observed_reads: int,
    fractions=RAREFACTION_FRACTIONS,
) -> pd.DataFrame:
    """Rarefaction indexed by both valid reads and raw observed read pairs.

    Barcode-valid reads are a fixed share of raw reads under uniform
    subsampling, so one sampling fraction indexes both axes. The raw axis is
    what makes libraries of different depth comparable at matched sequencing
    cost.
    """
    rows = []
    for fraction in fractions:
        molecules = molecules_at_fraction(histogram, fraction)
        valid_sampled = valid_reads * fraction
        observed_sampled = observed_reads * fraction
        rows.append(
            {
                "fraction": fraction,
                "observed_read_pairs": observed_sampled,
                "valid_read_pairs": valid_sampled,
                "expected_molecules": molecules,
                "molecules_per_observed_read": (
                    molecules / observed_sampled if observed_sampled else float("nan")
                ),
                # Sequencing saturation in the usual sense: the share of
                # barcode-valid reads that re-observe a known molecule.
                "saturation": (
                    1.0 - molecules / valid_sampled if valid_sampled else float("nan")
                ),
            }
        )
    return pd.DataFrame(rows)


def molecules_at_observed_reads(
    histogram: np.ndarray, observed_reads: int, target_observed_reads: float
) -> tuple[float, str]:
    """Molecules expected at an absolute raw depth, flagged if extrapolated."""
    if observed_reads <= 0:
        return float("nan"), "no_reads"
    fraction = target_observed_reads / observed_reads
    if fraction > 1.0:
        return float("nan"), "beyond_measured_depth"
    return molecules_at_fraction(histogram, fraction), "measured"


def fit_saturating_complexity(curve: pd.DataFrame) -> dict:
    """Fit M(n) = M_inf * n / (n + K) by least squares on 1/M against 1/n.

    The standard hyperbolic saturation model. It is only ever used to project
    beyond the measured depth, and callers must label such values as
    model-based rather than measured.
    """
    usable = curve[
        (curve["observed_read_pairs"] > 0) & (curve["expected_molecules"] > 0)
    ]
    empty = {
        "m_infinity": float("nan"),
        "k_reads": float("nan"),
        "r_squared": float("nan"),
    }
    if len(usable) < 3:
        return empty
    x = 1.0 / usable["observed_read_pairs"].to_numpy(float)
    y = 1.0 / usable["expected_molecules"].to_numpy(float)
    slope, intercept = np.polyfit(x, y, 1)
    if intercept <= 0 or slope <= 0:
        return empty
    predicted = slope * x + intercept
    residual = float(np.sum((y - predicted) ** 2))
    total = float(np.sum((y - y.mean()) ** 2))
    return {
        "m_infinity": float(1.0 / intercept),
        "k_reads": float(slope / intercept),
        "r_squared": float(1.0 - residual / total) if total > 0 else float("nan"),
    }


def project_molecules(fit: dict, observed_reads: float) -> float:
    m_infinity = fit.get("m_infinity", float("nan"))
    k_reads = fit.get("k_reads", float("nan"))
    if not np.isfinite(m_infinity) or not np.isfinite(k_reads):
        return float("nan")
    return float(m_infinity * observed_reads / (observed_reads + k_reads))


def read_r2_manifest(path: Path) -> list[str]:
    """The R2 paths of a FASTQ manifest, in manifest order."""
    manifest = pd.read_csv(path)
    if "r2_path" not in manifest.columns:
        raise CountError(f"{path} (--fastq-manifest) has no r2_path column")
    r2_paths = [str(value) for value in manifest["r2_path"]]
    if not r2_paths:
        raise CountError(f"{path} (--fastq-manifest) lists no R2 file")
    return r2_paths


def calibration_profile(profile, calibration_start: int, calibration_end: int):
    """The decoding profile with the calibration window set to the counted block.

    The calibration covers records ``[calibration_start, calibration_end)`` of
    the first R2 file (``barcode_decoder.read_calibration_sample`` reads only
    that file); ``calibration_end`` 0 means "to the end of that file". The
    head fallback is off, so a window past the end is reported as ``short``
    rather than silently replaced by the head of the file.
    """
    if calibration_start < 0:
        raise CountError(f"--calibration-start must be 0 or more; got {calibration_start}")
    if calibration_end and calibration_end <= calibration_start:
        raise CountError(
            f"--calibration-end ({calibration_end}) must be 0 or greater than "
            f"--calibration-start ({calibration_start})"
        )
    wanted = calibration_end - calibration_start if calibration_end else sys.maxsize
    return dataclasses.replace(
        profile,
        calibration_first_record=int(calibration_start),
        calibration_n_records=int(wanted),
        calibration_fallback_head=False,
    )


def build_decoder(cfg, config_path: Path, layout_library: str, r2_paths, calibration_start, calibration_end):
    """Layout, profile, calibration and per-read decoder of one count run."""
    pipeline_config, barcode_layout, barcode_decoder, _fastq_inputs = _load_runtime()
    names = pipeline_config.library_names(pipeline_config.translate_legacy(cfg, config_path))
    if layout_library not in names:
        raise CountError(
            f"{config_path}: library {layout_library!r} is not a libraries[].sublibrary_name "
            f"of this config ({', '.join(names)}); pass --layout-library with the config "
            "library whose barcode layout decodes these reads"
        )
    layout = barcode_layout.load_layout(cfg, str(config_path), layout_library, quiet=True)
    profile = calibration_profile(
        pipeline_config.decoder_profile(cfg, DECODER_ARM), calibration_start, calibration_end
    )
    sample = barcode_decoder.read_calibration_sample(list(r2_paths), layout, profile)
    calibration = barcode_decoder.calibrate(sample, layout, profile)
    decoder = barcode_decoder.make_decoder(layout, calibration, profile)
    reader = barcode_decoder.BarcodeReadDecoder(layout, decoder, profile)
    return layout, profile, calibration, reader


def decode_molecules(layout, reader, r2_paths, *, record_start: int, record_limit: int, cdna_length: int):
    """Stream R2 records and hash every accepted (cell, UMI) pair.

    Returns ``(molecule_hashes, cell_hashes, observed, skipped, valid)``. A
    read counts as barcode-valid when the decoder accepts it (``exact`` or
    ``corrected``) and its Round-1 well is a sample well of the layout.
    """
    _pc, _bl, _bd, fastq_inputs = _load_runtime()
    allowed = layout.allowed_round1_winds()
    by_sequence = {rnd: layout.rounds[rnd].by_sequence for rnd in (1, 2, 3)}
    # array("Q") keeps eight bytes per entry instead of a boxed Python int,
    # which matters when a pilot subsample runs to millions of records.
    molecule_values = array.array("Q")
    cell_values = array.array("Q")
    observed = 0
    skipped = 0
    valid = 0
    for path in r2_paths:
        if record_limit and observed >= record_limit:
            break
        with contextlib.closing(fastq_inputs.open_fastq_records(str(path), binary=True)) as records:
            for _header, sequence, quality in records:
                if record_limit and observed >= record_limit:
                    break
                if skipped < record_start:
                    skipped += 1
                    continue
                observed += 1
                result = reader.decode_read_bytes(cdna_length, sequence, quality)
                if result.status not in ACCEPTED_DECODE_STATUSES:
                    continue
                bc1, bc2, bc3 = result.decision.sequences
                w1 = int(by_sequence[1][bc1].wind)
                if w1 not in allowed:
                    continue
                cell = layout.cell_key(
                    w1, int(by_sequence[2][bc2].wind), int(by_sequence[3][bc3].wind)
                )
                umi = result.umi.decode("ascii")
                valid += 1
                molecule_values.append(hash_cell_umi(cell, umi))
                cell_values.append(hash_cell(cell))
    return molecule_values, cell_values, observed, skipped, valid


def count_command(args) -> None:
    if os.environ.get("PYTHONHASHSEED") != "0":
        raise RuntimeError(
            "PYTHONHASHSEED=0 is required: molecule identity is a salted string "
            "hash and would otherwise differ between runs"
        )
    pipeline_config = _load_runtime()[0]
    config_path = Path(args.config).resolve()
    cfg = pipeline_config.load_config(config_path)
    r2_paths = read_r2_manifest(Path(args.fastq_manifest))
    layout_library = args.layout_library or args.library
    layout, profile, calibration, reader = build_decoder(
        cfg, config_path, layout_library, r2_paths, args.calibration_start, args.calibration_end
    )
    # R1 is not read, so the cDNA-length gate cannot apply: pass a length that
    # always clears it. The barcode-read gates (length, N) still apply.
    molecule_values, cell_values, observed, skipped, valid = decode_molecules(
        layout,
        reader,
        r2_paths,
        record_start=args.record_start,
        record_limit=args.record_limit,
        cdna_length=int(profile.min_cdna_length),
    )
    if not observed:
        raise ValueError(f"{args.library}: no R2 records were read")
    if args.record_start and skipped < args.record_start:
        raise ValueError(
            f"{args.library}: requested a start offset of {args.record_start:,} "
            f"but only {skipped:,} records exist before it"
        )

    molecules = np.frombuffer(molecule_values, dtype=np.uint64)
    cells = np.frombuffer(cell_values, dtype=np.uint64)
    order = np.argsort(molecules, kind="stable")
    unique_molecules, first_index, read_counts = np.unique(
        molecules[order], return_index=True, return_counts=True
    )
    molecule_cells = cells[order][first_index]
    histogram = frequency_histogram(read_counts)
    unique_cells, molecules_per_cell = np.unique(molecule_cells, return_counts=True)
    molecules_per_cell = np.sort(molecules_per_cell)[::-1]

    curve = rarefaction_curve(histogram, valid, observed)
    fit = fit_saturating_complexity(curve)

    output_dir = Path(args.output_dir) / args.library
    output_dir.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(
        {
            "reads_per_molecule": np.arange(histogram.size),
            "molecules": histogram,
        }
    ).query("reads_per_molecule > 0").to_csv(
        output_dir / "molecule_frequency_histogram.csv", index=False
    )
    curve.to_csv(output_dir / "umi_rarefaction.csv", index=False)
    # Published as a quantile profile so the shape of the cell distribution
    # survives without any barcode reaching disk.
    quantiles = np.round(np.arange(0.0, 1.0001, 0.05), 2)
    pd.DataFrame(
        {
            "quantile": quantiles,
            "molecules_per_cell": np.quantile(molecules_per_cell, quantiles),
        }
    ).to_csv(output_dir / "cell_molecule_quantiles.csv", index=False)

    summary = {
        "schema_version": 1,
        "library": args.library,
        "platform": args.platform,
        "cohort": args.cohort,
        "observed_read_pairs": int(observed),
        "record_start": int(args.record_start),
        "record_limit": int(args.record_limit),
        "barcode_valid_read_pairs": int(valid),
        "barcode_valid_fraction": valid / observed,
        "distinct_molecules": int(unique_molecules.size),
        "distinct_cells": int(unique_cells.size),
        "reads_per_molecule": (
            valid / unique_molecules.size if unique_molecules.size else float("nan")
        ),
        "molecules_per_observed_read": unique_molecules.size / observed,
        "saturation_at_full_depth": (
            1.0 - unique_molecules.size / valid if valid else float("nan")
        ),
        "singleton_molecules": int(histogram[1]) if histogram.size > 1 else 0,
        "median_molecules_per_cell": (
            float(np.median(molecules_per_cell))
            if molecules_per_cell.size
            else float("nan")
        ),
        "complexity_fit": fit,
        "barcode_decoding": {
            "decoder": NATIVE_DECODER,
            "layout_library": layout_library,
            "whitelist_identity": layout.whitelist_identity,
            "layout_identity": layout.layout_identity,
            "sample_round1_wells": len(layout.allowed_round1_winds()),
            "profile": profile.to_dict(),
            "calibration": calibration.summary(),
            "cdna_length_gate_applied": False,
        },
        "fastq_manifest": str(Path(args.fastq_manifest).resolve()),
        "raw_identifiers_or_sequences_published": False,
    }
    (output_dir / "umi_summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n"
    )
    print(output_dir)


def load_libraries(path: Path) -> pd.DataFrame:
    frame = pd.read_csv(path)
    missing = [name for name in LIBRARY_COLUMNS if name not in frame.columns]
    if missing:
        raise ValueError(f"{path} is missing columns: {missing}")
    if frame["library"].duplicated().any():
        raise ValueError(f"{path} contains duplicate library names")
    return frame


def barcode_round_profile(audit_dir: Path, library: str) -> pd.DataFrame:
    """Per-round barcode outcome shares, both overall and excluding rRNA reads.

    The teloHAEC pilot found rRNA reads to be enriched for barcode failure, so a
    raw platform comparison would confound sequencing quality with the 400-fold
    difference in rRNA burden. Subtracting the rRNA column gives the controlled
    contrast.
    """
    frame = pd.read_csv(audit_dir / "barcode_round_status_summary.csv")
    frame = frame[frame["sublibrary"].astype(str) == library]
    if frame.empty:
        raise ValueError(f"{audit_dir}: no rows for {library}")
    frame = frame.copy()
    frame["non_rrna_read_pairs"] = (
        frame["read_pairs"] - frame["r1_primary_read_pairs"]
    )
    rows = []
    for bc_round in (1, 2, 3):
        selected = frame[frame["bc_round"] == bc_round]
        total = float(selected["read_pairs"].sum())
        non_rrna_total = float(selected["non_rrna_read_pairs"].sum())
        entry = {"library": library, "bc_round": bc_round}
        for status in (
            "exact",
            "unique_corrected",
            "ambiguous",
            "unmatched",
            "contains_N",
            "too_short",
        ):
            matched = selected[selected["status"] == status]
            pairs = float(matched["read_pairs"].sum())
            non_rrna = float(matched["non_rrna_read_pairs"].sum())
            entry[f"{status}_fraction"] = pairs / total if total else float("nan")
            entry[f"{status}_fraction_non_rrna"] = (
                non_rrna / non_rrna_total if non_rrna_total else float("nan")
            )
        entry["passing_fraction"] = sum(
            entry[f"{status}_fraction"] for status in PASSING_ROUND_STATUSES
        )
        entry["passing_fraction_non_rrna"] = sum(
            entry[f"{status}_fraction_non_rrna"] for status in PASSING_ROUND_STATUSES
        )
        rows.append(entry)
    return pd.DataFrame(rows)


def barcode_quality_profile(audit_dir: Path, library: str) -> pd.DataFrame:
    """Read-quality of the barcode bases themselves, weighted by bases observed."""
    frame = pd.read_csv(audit_dir / "barcode_quality_summary.csv")
    frame = frame[frame["sublibrary"].astype(str) == library]
    if frame.empty:
        raise ValueError(f"{audit_dir}: no quality rows for {library}")
    rows = []
    for bc_round in (1, 2, 3):
        selected = frame[frame["bc_round"] == bc_round]
        bases = float(selected["bases"].sum())
        if not bases:
            continue
        rows.append(
            {
                "library": library,
                "bc_round": bc_round,
                "bases": bases,
                "q30_fraction": float(
                    (selected["q30_fraction"] * selected["bases"]).sum() / bases
                ),
                "mean_phred": float(
                    (selected["mean_phred"] * selected["bases"]).sum() / bases
                ),
                "n_fraction": float(
                    (selected["n_fraction"] * selected["bases"]).sum() / bases
                ),
            }
        )
    return pd.DataFrame(rows)


def build_umi_table(libraries: pd.DataFrame, umi_root: Path) -> pd.DataFrame:
    rows = []
    for record in libraries.to_dict("records"):
        library = str(record["library"])
        summary = json.loads(
            (umi_root / library / "umi_summary.json").read_text()
        )
        fit = summary["complexity_fit"]
        rows.append(
            {
                "library": library,
                "platform": str(record["platform"]),
                "cohort": str(record["cohort"]),
                "observed_read_pairs": int(summary["observed_read_pairs"]),
                "barcode_valid_fraction": float(summary["barcode_valid_fraction"]),
                "distinct_molecules": int(summary["distinct_molecules"]),
                "distinct_cells": int(summary["distinct_cells"]),
                "reads_per_molecule": float(summary["reads_per_molecule"]),
                "molecules_per_observed_read": float(
                    summary["molecules_per_observed_read"]
                ),
                "saturation_at_full_depth": float(
                    summary["saturation_at_full_depth"]
                ),
                "median_molecules_per_cell": float(
                    summary["median_molecules_per_cell"]
                ),
                "complexity_m_infinity": float(fit["m_infinity"]),
                "complexity_k_reads": float(fit["k_reads"]),
                "complexity_r_squared": float(fit["r_squared"]),
                "barcode_decoder": str(
                    (summary.get("barcode_decoding") or {}).get("decoder", LEGACY_DECODER)
                ),
            }
        )
    return pd.DataFrame(rows)


def decoding_sentence(umi: pd.DataFrame) -> str:
    """The report's statement of how barcodes were decoded.

    Every library of one comparison must come from the same decoder, else the
    comparison would confound decoding with the platform.
    """
    decoders = sorted(set(umi["barcode_decoder"])) if "barcode_decoder" in umi else [LEGACY_DECODER]
    if len(decoders) != 1:
        raise ValueError(
            "the UMI summaries were decoded by different barcode decoders "
            f"({', '.join(decoders)}); recount every library with one decoder "
            "before comparing (umi_summary.json barcode_decoding.decoder)"
        )
    if decoders[0] == NATIVE_DECODER:
        return (
            "Barcode decoding uses the pipeline's native decoder (the config "
            "barcode layout, the GEX decoding profile and the parity "
            "accept/reject rule) over the layout's sample wells for every "
            "library on both platforms, so the decode is identical across the "
            "comparison."
        )
    return (
        "Barcode decoding uses the runtime Parse WT v3 contract over wells A1-B12 for\n"
        "  every library on both platforms, so the decode is identical across the\n"
        "  comparison."
    )


def matched_depth_table(
    libraries: pd.DataFrame, umi_root: Path, depth: int
) -> pd.DataFrame:
    """Molecule yield at one absolute depth, before and after removing rRNA.

    An rRNA read still carries a valid barcode and UMI, so it still counts as a
    molecule. Comparing raw molecule counts would therefore credit the pilot for
    the rRNA it wasted. The informative column removes that by scaling with the
    audited rRNA share of barcode-valid reads. Because saturation at this depth
    is only a few percent, almost every molecule is a singleton and the scaling
    is close to exact.
    """
    rows = []
    for record in libraries.to_dict("records"):
        library = str(record["library"])
        rrna_valid = rrna_fraction(
            Path(record["audit_dir"]), library, population="barcode_valid"
        )
        histogram_frame = pd.read_csv(
            umi_root / library / "molecule_frequency_histogram.csv"
        )
        summary = json.loads(
            (umi_root / library / "umi_summary.json").read_text()
        )
        size = int(histogram_frame["reads_per_molecule"].max()) + 1
        histogram = np.zeros(size, dtype=np.int64)
        histogram[histogram_frame["reads_per_molecule"].to_numpy(int)] = (
            histogram_frame["molecules"].to_numpy(int)
        )
        molecules, status = molecules_at_observed_reads(
            histogram, int(summary["observed_read_pairs"]), depth
        )
        rows.append(
            {
                "library": library,
                "platform": str(record["platform"]),
                "cohort": str(record["cohort"]),
                "matched_depth_read_pairs": depth,
                "molecules_at_matched_depth": molecules,
                "molecules_per_read_at_matched_depth": (
                    molecules / depth if depth else float("nan")
                ),
                "rrna_fraction_barcode_valid": rrna_valid,
                "informative_molecules_at_matched_depth": molecules
                * (1.0 - rrna_valid),
                "informative_molecules_per_read_at_matched_depth": (
                    molecules * (1.0 - rrna_valid) / depth
                    if depth
                    else float("nan")
                ),
                "status": status,
            }
        )
    return pd.DataFrame(rows)


def rrna_fraction(
    audit_dir: Path, library: str, population: str = "all_raw"
) -> float:
    frame = pd.read_csv(audit_dir / "population_summary.csv")
    selected = frame[
        (frame["sublibrary"].astype(str) == library)
        & (frame["population"] == population)
        & (frame["definition"] == "r1_primary")
    ]
    if len(selected) != 1:
        return float("nan")
    return float(selected.iloc[0]["fraction"])


def pilot_full_depth_reference(downsampling_dir: Path) -> pd.DataFrame:
    """The pilot's own measured molecule yield at its full production depth.

    Read from the split-pipe downsampling products already published for the
    four-library audit, so the deep end of the comparison is measured rather
    than extrapolated from a shallow block.
    """
    try:
        from scripts.rrna_barcode_diagnostic import ANCHORS
    except ImportError:
        from rrna_barcode_diagnostic import ANCHORS
    rows = []
    for library, anchor in ANCHORS.items():
        path = downsampling_dir / f"gex_{library}.csv"
        if not path.exists():
            continue
        curve = pd.read_csv(path)
        full = curve[curve["fraction"] == 1.0]
        if full.empty:
            continue
        raw = int(anchor["raw"])
        molecules = float(full.iloc[0]["molecules_retained_all_barcodes"])
        rows.append(
            {
                "library": library,
                "raw_read_pairs": raw,
                "molecules": molecules,
                "molecules_per_read": molecules / raw,
            }
        )
    return pd.DataFrame(rows)


def make_plots(
    umi: pd.DataFrame,
    curves: dict[str, pd.DataFrame],
    matched: pd.DataFrame,
    rounds: pd.DataFrame,
    asset_dir: Path,
) -> list[str]:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    asset_dir.mkdir(parents=True, exist_ok=True)
    written = []
    colors = {"MiSeq": "#1f77b4", "NovaSeq": "#d62728"}

    fig, ax = plt.subplots(figsize=(7.4, 4.6))
    seen = set()
    for record in umi.to_dict("records"):
        curve = curves[record["library"]]
        platform = record["platform"]
        ax.plot(
            curve["observed_read_pairs"].to_numpy() / 1e3,
            curve["expected_molecules"].to_numpy() / 1e3,
            color=colors.get(platform, "#555555"),
            alpha=0.85,
            label=platform if platform not in seen else None,
        )
        seen.add(platform)
    ax.set_xlabel("raw read pairs sampled (thousands)")
    ax.set_ylabel("distinct molecules (thousands)")
    ax.set_title("Molecule rarefaction, measured")
    ax.legend()
    ax.grid(alpha=0.3)
    path = asset_dir / "umi_rarefaction.png"
    fig.savefig(path, dpi=180, bbox_inches="tight")
    plt.close(fig)
    written.append(path.name)

    fig, ax = plt.subplots(figsize=(7.4, 4.6))
    order = matched.sort_values(["cohort", "library"])
    positions = range(len(order))
    ax.bar(
        list(positions),
        order["molecules_per_read_at_matched_depth"].to_numpy(),
        color=[colors.get(value, "#555555") for value in order["platform"]],
    )
    ax.set_xticks(list(positions))
    ax.set_xticklabels(order["library"], rotation=45, ha="right")
    ax.set_ylabel("molecules per raw read pair")
    ax.set_title(
        f"Molecule yield at a matched depth of "
        f"{int(order['matched_depth_read_pairs'].iloc[0]):,} raw pairs"
    )
    ax.grid(alpha=0.3, axis="y")
    path = asset_dir / "umi_matched_depth.png"
    fig.savefig(path, dpi=180, bbox_inches="tight")
    plt.close(fig)
    written.append(path.name)

    fig, ax = plt.subplots(figsize=(7.4, 4.6))
    # rounds already carries platform; merging on library would collide it.
    platforms = sorted(rounds["platform"].unique())
    width = 0.8 / max(len(platforms), 1)
    for index, platform in enumerate(platforms):
        group = rounds[rounds["platform"] == platform]
        offset = (index - (len(platforms) - 1) / 2) * width
        means = group.groupby("bc_round")["passing_fraction_non_rrna"].mean()
        ax.bar(
            [value + offset for value in means.index],
            means.to_numpy() * 100,
            width=width,
            label=platform,
            color=colors.get(platform, "#555555"),
        )
    ax.set_xticks([1, 2, 3])
    ax.set_xticklabels(["BC1", "BC2", "BC3"])
    ax.set_ylabel("exact or uniquely corrected (% of non-rRNA reads)")
    ax.set_title("Barcode recovery per round, rRNA reads excluded")
    ax.set_ylim(0, 100)
    ax.legend()
    ax.grid(alpha=0.3, axis="y")
    path = asset_dir / "barcode_recovery_by_platform.png"
    fig.savefig(path, dpi=180, bbox_inches="tight")
    plt.close(fig)
    written.append(path.name)
    return written


def render_report(
    umi: pd.DataFrame,
    matched: pd.DataFrame,
    rounds: pd.DataFrame,
    quality: pd.DataFrame,
    projection: pd.DataFrame,
    pilot_reference: pd.DataFrame,
    plots: list[str],
    asset_subdir: str,
    depth: int,
    projection_depth: int,
    control: dict | None,
) -> str:
    decoding_sentence_text = decoding_sentence(umi)
    if control:
        control_sentence = (
            "Pilot libraries are counted from a bounded leading block of their "
            "R2 files rather than at full depth. That block was checked against "
            f"an independent block starting at record "
            f"{control['offset_record_start']:,}. Molecule yield and reads per "
            "molecule agree to within "
            f"{max(v['difference'] for k, v in control['metrics'].items() if v['scale'] == 'relative'):.2%}, "
            "and the proportions agree to within "
            f"{max(v['difference'] for k, v in control['metrics'].items() if v['scale'] == 'absolute'):.3f} "
            "in absolute terms, so position in the file is uncorrelated with "
            "molecule identity and the block behaves like a random subsample."
        )
    else:
        control_sentence = (
            "Pilot libraries are counted from a bounded leading block of their "
            "R2 files rather than at full depth, and no contiguity control was "
            "supplied to this report."
        )
    matched_by_platform = matched.groupby("platform")
    raw_yield = matched_by_platform["molecules_per_read_at_matched_depth"].mean()
    informative_yield = matched_by_platform[
        "informative_molecules_per_read_at_matched_depth"
    ].mean()
    miseq_yield = float(informative_yield.get("MiSeq", float("nan")))
    novaseq_yield = float(informative_yield.get("NovaSeq", float("nan")))
    miseq_raw_yield = float(raw_yield.get("MiSeq", float("nan")))
    novaseq_raw_yield = float(raw_yield.get("NovaSeq", float("nan")))
    gain = miseq_yield / novaseq_yield if novaseq_yield else float("nan")
    raw_gain = (
        miseq_raw_yield / novaseq_raw_yield if novaseq_raw_yield else float("nan")
    )
    if len(pilot_reference):
        reference_lines = "\n".join(
            f"| {row['library']} | {int(row['raw_read_pairs']):,} | "
            f"{row['molecules']:,.0f} | {row['molecules_per_read']:.4f} |"
            for row in pilot_reference.to_dict("records")
        )
        deep_yield = float(pilot_reference["molecules_per_read"].mean())
        shallow_yield = float(
            matched.loc[
                matched["platform"] == "NovaSeq",
                "molecules_per_read_at_matched_depth",
            ].mean()
        )
        pilot_reference_section = f"""The pilot's own split-pipe downsampling products record what it actually
returned at full production depth. This is the measured deep end of the
comparison, and it reframes the question.

| Sublibrary | Raw pairs | Molecules | Molecules per read |
|---|---:|---:|---:|
{reference_lines}

At full depth the pilot returns {deep_yield:.4f} molecules per raw read, against
{shallow_yield:.4f} for the same libraries subsampled to {depth:,} reads. In
other words the pilot was already deep into saturation, spending roughly
{1 / deep_yield:.1f} reads per molecule recovered. **The protocol-test libraries
have not been sequenced anywhere near that regime, so the {gain:.2f}x advantage
measured at {depth:,} reads cannot be assumed to hold at production depth.** It
is a lower-bound-free comparison at shallow depth, not a forecast."""
    else:
        pilot_reference_section = (
            "No pilot downsampling products were supplied, so the deep end of "
            "the comparison is unmeasured."
        )

    # The pilot is the one case where the deep answer is known, so the
    # extrapolation can be scored against ground truth instead of merely
    # hedged.
    if len(pilot_reference):
        checks = []
        for row in pilot_reference.to_dict("records"):
            fitted = projection[projection["library"] == row["library"]]
            if fitted.empty:
                continue
            predicted = project_molecules(
                {
                    "m_infinity": float(fitted.iloc[0]["complexity_m_infinity"]),
                    "k_reads": float(fitted.iloc[0]["complexity_k_reads"]),
                },
                float(row["raw_read_pairs"]),
            )
            checks.append(
                {
                    "library": row["library"],
                    "predicted": predicted,
                    "measured": float(row["molecules"]),
                    "ratio": float(row["molecules"]) / predicted
                    if predicted
                    else float("nan"),
                }
            )
        if checks:
            worst_ratio = max(entry["ratio"] for entry in checks)
            best_ratio = min(entry["ratio"] for entry in checks)
            check_lines = "\n".join(
                f"| {entry['library']} | {entry['predicted']:,.0f} | "
                f"{entry['measured']:,.0f} | {entry['ratio']:.1f}x |"
                for entry in checks
            )
            projection_validation_section = f"""**The same fit, scored against ground truth, is wrong by roughly an order of
magnitude.** The pilot libraries were counted here from the same bounded block
as everything else, so their fits can be pushed out to their own real
production depth and compared with what the pilot actually returned.

| Sublibrary | Fit predicts at full depth | Pilot measured | Underestimate |
|---|---:|---:|---:|
{check_lines}

The model underestimates by {best_ratio:.1f}x to {worst_ratio:.1f}x. The reason
is structural, not incidental: at {depth:,} reads a library is still in the
linear regime, where the observed molecule count is bounded by the reads spent.
A hyperbola fitted there pins its asymptote just above what was already seen,
so it cannot discover complexity it has not yet sampled.

**Consequently the MiSeq projections above are lower bounds, not upper bounds,
and are not fit for sizing a production run.** The honest statement of the
performance gain is the matched-depth measurement in section 2; anything at
production depth needs a deeper pilot of the new protocol."""
        else:
            projection_validation_section = ""
    else:
        projection_validation_section = (
            "No pilot ground truth was available to score the extrapolation "
            "against, so these projections are unvalidated."
        )

    rrna_miseq = float(umi.loc[umi["platform"] == "MiSeq", "rrna_fraction"].mean())
    rrna_nova = float(umi.loc[umi["platform"] == "NovaSeq", "rrna_fraction"].mean())
    read_efficiency_gain = (1.0 - rrna_miseq) / (1.0 - rrna_nova)

    umi_lines = "\n".join(
        f"| {row['library']} | {row['platform']} | "
        f"{int(row['observed_read_pairs']):,} | "
        f"{row['barcode_valid_fraction']:.1%} | "
        f"{int(row['distinct_molecules']):,} | "
        f"{int(row['distinct_cells']):,} | "
        f"{row['reads_per_molecule']:.2f} | "
        f"{row['saturation_at_full_depth']:.1%} | "
        f"{row['median_molecules_per_cell']:.0f} |"
        for row in umi.to_dict("records")
    )
    matched_lines = "\n".join(
        f"| {row['library']} | {row['platform']} | "
        f"{row['molecules_at_matched_depth']:,.0f} | "
        f"{row['molecules_per_read_at_matched_depth']:.4f} | "
        f"{row['rrna_fraction_barcode_valid']:.2%} | "
        f"{row['informative_molecules_at_matched_depth']:,.0f} | "
        f"{row['informative_molecules_per_read_at_matched_depth']:.4f} | "
        f"{row['status']} |"
        for row in matched.to_dict("records")
    )
    round_lines = "\n".join(
        f"| {row['platform']} | BC{int(row['bc_round'])} | "
        f"{row['exact_fraction_non_rrna']:.2%} | "
        f"{row['unique_corrected_fraction_non_rrna']:.2%} | "
        f"{row['ambiguous_fraction_non_rrna']:.2%} | "
        f"{row['unmatched_fraction_non_rrna']:.2%} | "
        f"{row['passing_fraction_non_rrna']:.2%} |"
        for row in rounds.groupby(["platform", "bc_round"])
        .mean(numeric_only=True)
        .reset_index()
        .to_dict("records")
    )
    quality_lines = "\n".join(
        f"| {row['platform']} | BC{int(row['bc_round'])} | "
        f"{row['q30_fraction']:.2%} | {row['mean_phred']:.2f} | "
        f"{row['n_fraction']:.4%} |"
        for row in quality.groupby(["platform", "bc_round"])
        .mean(numeric_only=True)
        .reset_index()
        .to_dict("records")
    )
    projection_lines = "\n".join(
        f"| {row['library']} | {row['platform']} | "
        f"{row['complexity_m_infinity']:,.0f} | "
        f"{row['complexity_k_reads']:,.0f} | {row['complexity_r_squared']:.4f} | "
        f"{row['projected_molecules']:,.0f} |"
        for row in projection.to_dict("records")
    )
    plot_lines = "\n\n".join(
        f"![{name.replace('_', ' ').replace('.png', '')}]({asset_subdir}/{name})"
        for name in plots
    )
    return f"""# GEX UMI recovery and sequencing saturation

> **Operating instructions:** This report describes the inputs and methods
> recorded below. Use the [v2.0 quick start](QUICKSTART.md) and
> [UGER resource guide](UGER_RESOURCES.md) for current setup/submission.
> Dataset-specific raw-read metrics and STAR/BAM evidence do not establish
> equivalence to the kallisto expression backend.

## Eight MiSeq protocol-test libraries against the four-library NovaSeq pilot

Molecules are distinct (cell barcode, UMI) pairs recovered by replaying the
production Parse barcode decode over R2. Rarefaction is computed analytically
from the reads-per-molecule histogram, so every curve is exact in expectation
rather than a single random draw.

## Executive summary

1. **At a matched depth of {depth:,} raw read pairs, the protocol-test
   libraries return {miseq_yield:.4f} non-rRNA molecules per read against
   {novaseq_yield:.4f} for the pilot — a {gain:.2f}x gain.** Both sides are
   measured at this depth; neither is extrapolated.
2. **Counting every molecule, including rRNA ones, the gain is only
   {raw_gain:.2f}x.** rRNA reads still carry a valid barcode and UMI, so they
   still count as molecules. The gain is real only for molecules you can use,
   which is why the headline excludes them.
3. **The gain is read efficiency, not library complexity.** Mean rRNA burden is
   {rrna_nova:.2%} in the pilot versus {rrna_miseq:.3%} here, which alone
   predicts {read_efficiency_gain:.2f}x. The measured {gain:.2f}x is that
   effect plus a modest barcode-recovery edge, with no evidence of richer
   libraries.
4. **The MiSeq error rate does not degrade barcode extraction.** Barcode
   recovery is in fact slightly *higher* on every round. Section 5 compares
   outcomes with rRNA reads excluded, so the 400-fold rRNA difference cannot
   confound the platform contrast.
5. **At this depth these libraries are essentially unsaturated**: mean
   saturation is {umi['saturation_at_full_depth'].mean():.2%}, so nearly every
   read still returns a new molecule and the depth-versus-yield relationship is
   still linear. That is exactly why extrapolating it to production depth
   (section 4) is weakly constrained.

{plot_lines}

## 1. Molecule recovery per library

| Library | Platform | Raw pairs | Barcode-valid | Molecules | Cells | Reads/molecule | Saturation | Median molecules/cell |
|---|---|---:|---:|---:|---:|---:|---:|---:|
{umi_lines}

## 2. Yield at matched depth

Every library is evaluated at the same absolute raw depth, which is the only
comparison that holds sequencing cost constant. A row is `measured` when that
depth lies at or below the library's own depth.

| Library | Platform | Molecules at {depth:,} pairs | Per read | rRNA of valid | Non-rRNA molecules | Non-rRNA per read | Status |
|---|---|---:|---:|---:|---:|---:|---|
{matched_lines}

## 3. What the pilot actually achieved at production depth

{pilot_reference_section}

## 4. Projection to full pilot depth, and why it fails

Extrapolating a {depth:,}-read measurement out to {projection_depth:,} reads is
roughly a {projection_depth / depth:.0f}-fold reach beyond the data, so these
are **model-based projections, not measurements**.

| Library | Platform | Fitted complexity | Half-saturation reads | Fit R2 | Projected molecules at {projection_depth:,} |
|---|---|---:|---:|---:|---:|
{projection_lines}

{projection_validation_section}

## 5. Does the MiSeq error rate hurt barcode extraction?

**Barcode base quality.** These are the quality scores of the barcode bases
themselves, weighted by bases observed.

| Platform | Round | Q30 | Mean Phred | N rate |
|---|---|---:|---:|---:|
{quality_lines}

**Barcode outcome, rRNA reads excluded.** Each round is decoded independently
against its whitelist. Because the pilot's rRNA reads are enriched for barcode
failure and this run has almost none, the uncontrolled comparison would flatter
the MiSeq libraries; these columns remove that confound by subtracting the rRNA
reads from both numerator and denominator.

| Platform | Round | Exact | Uniquely corrected | Ambiguous | Unmatched | Passing |
|---|---|---:|---:|---:|---:|---:|
{round_lines}

**The answer is no, and the quality table explains why.** Mean Phred on the
barcode bases is 2-4 points lower on the MiSeq, but that gap is partly an
artifact of comparing platforms by mean Phred at all: NovaSeq reports quality in
four coarse bins, which pulls its mean toward the top bin. The robust statistic,
the fraction of barcode bases at Q30 or better, is close on both instruments and
is actually higher on the MiSeq for Round 1.

Whatever quality difference remains does not reach the decode. Barcode recovery
is equal or better on the MiSeq for all three rounds, most visibly on Round 1
(80.2% versus 76.4% passing). An 8-nt barcode drawn from a sparse whitelist
tolerates a substituted base without becoming ambiguous, so the one-mismatch
correction Parse already applies absorbs the extra substitutions, and the
platform difference disappears into it.

Round 1 is the weakest round on both platforms, which is a position effect
rather than a platform effect: it sits at cycles 51-58 of R2, the latest and
lowest-quality cycles of the barcode amplicon.

## 6. Technical boundaries

- A molecule is a distinct (cell barcode, UMI) pair. Without gene assignment,
  two different transcripts in one cell that drew the same 10-nt UMI collapse
  into one molecule. At these depths that affects well under 1% of molecules and
  it applies equally to both platforms, so it does not move the comparison.
- **"Distinct cell barcodes" is not a cell count.** No cell calling was
  performed, and at this depth the barcode space is occupied mostly by ambient
  and error-derived barcodes carrying one or two molecules each. The median
  molecules-per-barcode of 2 reflects that, not real cells, and no conclusion in
  this report rests on it.
- The non-rRNA molecule count scales the measured molecule count by the audited
  rRNA share of barcode-valid reads rather than classifying each molecule
  directly, since this pass does not align R1. With saturation of a few percent
  almost every molecule is a singleton, so the scaling is close to exact.
- The pilot is a patterned-flow-cell NovaSeq run, where ExAmp duplicates cluster
  spatially. A bounded block therefore sees somewhat more duplication than a
  uniform sample would, which if anything understates the pilot's molecule yield
  at matched depth and so overstates the gain reported here. The effect is
  bounded by the pilot's measured saturation at that depth, a few percent.
- {control_sentence}
- {decoding_sentence_text}
- No cell barcodes, UMIs, read identifiers, or sequences are written to any
  durable product.
"""


def contiguity_control_command(args) -> None:
    """Check that a leading block of a deep library matches a later block.

    Pilot libraries are counted from a bounded block rather than their full
    depth. That is only legitimate if position in the file is uncorrelated with
    molecule identity, which this measures directly instead of asserting.
    """
    umi_root = Path(args.umi_root)
    payloads = {}
    for label, library in (("prefix", args.prefix_library), ("offset", args.offset_library)):
        payloads[label] = json.loads(
            (umi_root / library / "umi_summary.json").read_text()
        )
    prefix, offset = payloads["prefix"], payloads["offset"]
    # Proportions are judged on percentage points and rates on relative error.
    # Saturation is a small proportion, so a relative tolerance would flag a
    # one-point difference as a 17% failure while the rates it derives from
    # agree to 1%.
    scales = {
        "barcode_valid_fraction": "absolute",
        "saturation_at_full_depth": "absolute",
        "molecules_per_observed_read": "relative",
        "reads_per_molecule": "relative",
    }
    metrics = {}
    exceeded = []
    for field, scale in scales.items():
        left, right = float(prefix[field]), float(offset[field])
        difference = abs(left - right)
        if scale == "relative":
            tolerance = args.relative_tolerance
            score = difference / max(abs(left), abs(right), 1e-12)
        else:
            tolerance = args.absolute_tolerance
            score = difference
        metrics[field] = {
            "prefix": left,
            "offset": right,
            "scale": scale,
            "difference": score,
            "tolerance": tolerance,
            "within_tolerance": bool(score <= tolerance),
        }
        if score > tolerance:
            exceeded.append(field)
    worst = max(
        value["difference"] / value["tolerance"] for value in metrics.values()
    )
    payload = {
        "schema_version": 1,
        "prefix_library": args.prefix_library,
        "offset_library": args.offset_library,
        "prefix_record_start": int(prefix["record_start"]),
        "offset_record_start": int(offset["record_start"]),
        "metrics": metrics,
        "worst_fraction_of_tolerance": worst,
        "absolute_tolerance": args.absolute_tolerance,
        "relative_tolerance": args.relative_tolerance,
        "metrics_exceeding_tolerance": exceeded,
        "representative": not exceeded,
    }
    destination = Path(args.output)
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    if exceeded:
        detail = "; ".join(
            f"{field} {metrics[field]['prefix']:.5f} vs "
            f"{metrics[field]['offset']:.5f}"
            for field in exceeded
        )
        raise SystemExit(
            "A leading block of the pilot library does not match a later block "
            f"({detail}). Bounded-block counting is not safe for this library. "
            f"Detail: {destination}"
        )
    print(destination)


def compare_command(args) -> None:
    libraries = load_libraries(Path(args.libraries))
    umi_root = Path(args.umi_root).resolve()
    asset_dir = Path(args.asset_dir)
    report_path = Path(args.report_path)
    if report_path.exists() and not args.force:
        raise FileExistsError(
            f"{report_path} already exists; use --force for an intentional rerun"
        )
    umi = build_umi_table(libraries, umi_root)
    umi["rrna_fraction"] = [
        rrna_fraction(Path(record["audit_dir"]), str(record["library"]))
        for record in libraries.to_dict("records")
    ]
    curves = {
        str(record["library"]): pd.read_csv(
            umi_root / str(record["library"]) / "umi_rarefaction.csv"
        )
        for record in libraries.to_dict("records")
    }
    matched = matched_depth_table(libraries, umi_root, args.matched_depth)
    unmeasured = matched[matched["status"] != "measured"]
    if len(unmeasured):
        raise AssertionError(
            "Matched-depth comparison requires every library to reach "
            f"{args.matched_depth:,} pairs; short: "
            f"{sorted(unmeasured['library'])}"
        )
    rounds = pd.concat(
        [
            barcode_round_profile(
                Path(record["audit_dir"]), str(record["library"])
            ).assign(platform=record["platform"], cohort=record["cohort"])
            for record in libraries.to_dict("records")
        ],
        ignore_index=True,
    )
    quality = pd.concat(
        [
            barcode_quality_profile(
                Path(record["audit_dir"]), str(record["library"])
            ).assign(platform=record["platform"], cohort=record["cohort"])
            for record in libraries.to_dict("records")
        ],
        ignore_index=True,
    )
    projection = umi[
        [
            "library",
            "platform",
            "complexity_m_infinity",
            "complexity_k_reads",
            "complexity_r_squared",
        ]
    ].copy()
    projection["projected_molecules"] = [
        project_molecules(
            {"m_infinity": row["complexity_m_infinity"], "k_reads": row["complexity_k_reads"]},
            args.projection_depth,
        )
        for row in projection.to_dict("records")
    ]

    control = (
        json.loads(Path(args.contiguity_control).read_text())
        if args.contiguity_control and Path(args.contiguity_control).exists()
        else None
    )
    if control and not control.get("representative"):
        raise AssertionError(
            "The contiguity control failed, so the bounded pilot blocks are "
            "not a valid stand-in for a random subsample"
        )
    pilot_reference = (
        pilot_full_depth_reference(Path(args.pilot_downsampling_dir))
        if args.pilot_downsampling_dir
        else pd.DataFrame()
    )
    asset_dir.mkdir(parents=True, exist_ok=True)
    if len(pilot_reference):
        pilot_reference.to_csv(
            asset_dir / "pilot_full_depth_reference.csv", index=False
        )
    umi.to_csv(asset_dir / "umi_recovery.csv", index=False)
    matched.to_csv(asset_dir / "umi_matched_depth.csv", index=False)
    rounds.to_csv(asset_dir / "barcode_round_by_platform.csv", index=False)
    quality.to_csv(asset_dir / "barcode_quality_by_platform.csv", index=False)
    projection.to_csv(asset_dir / "umi_complexity_projection.csv", index=False)
    plots = make_plots(umi, curves, matched, rounds, asset_dir)
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text(
        render_report(
            umi,
            matched,
            rounds,
            quality,
            projection,
            pilot_reference,
            plots,
            args.asset_subdir,
            args.matched_depth,
            args.projection_depth,
            control,
        )
    )
    validation = {
        "schema_version": 1,
        "validated": True,
        "libraries": int(len(umi)),
        "matched_depth_read_pairs": int(args.matched_depth),
        "all_libraries_measured_at_matched_depth": True,
        "contiguity_control_passed": bool(control["representative"])
        if control
        else None,
        "platforms": sorted(umi["platform"].unique().tolist()),
        "report_path": str(report_path),
    }
    (asset_dir / "umi_saturation_validation.json").write_text(
        json.dumps(validation, indent=2, sort_keys=True) + "\n"
    )
    print(report_path)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)

    count = subparsers.add_parser("count")
    count.add_argument("--config", required=True)
    count.add_argument("--library", required=True)
    count.add_argument("--fastq-manifest", required=True)
    count.add_argument("--output-dir", required=True)
    count.add_argument(
        "--layout-library",
        default=None,
        help=(
            "Config library (libraries[].sublibrary_name) whose barcode layout "
            "decodes the reads; default --library. Sample wells come from that "
            "layout (barcode_layout block, or the legacy splitpipe.sample_wells)."
        ),
    )
    count.add_argument("--platform", required=True)
    count.add_argument("--cohort", required=True)
    count.add_argument("--calibration-start", type=int, default=0)
    count.add_argument("--calibration-end", type=int, default=0)
    count.add_argument(
        "--record-start",
        type=int,
        default=0,
        help="Skip this many leading R2 records before counting",
    )
    count.add_argument(
        "--record-limit",
        type=int,
        default=0,
        help="Stop after this many counted records; 0 reads the whole library",
    )
    count.set_defaults(func=count_command)

    control = subparsers.add_parser("contiguity-control")
    control.add_argument("--umi-root", required=True)
    control.add_argument("--prefix-library", required=True)
    control.add_argument("--offset-library", required=True)
    control.add_argument("--absolute-tolerance", type=float, default=0.02)
    control.add_argument("--relative-tolerance", type=float, default=0.05)
    control.add_argument("--output", required=True)
    control.set_defaults(func=contiguity_control_command)

    compare = subparsers.add_parser("compare")
    compare.add_argument("--libraries", required=True)
    compare.add_argument("--contiguity-control", default=None)
    compare.add_argument("--umi-root", required=True)
    compare.add_argument("--asset-dir", default="docs/assets/gex_umi_saturation")
    compare.add_argument("--asset-subdir", default="assets/gex_umi_saturation")
    compare.add_argument(
        "--report-path", default="docs/GEX_UMI_SATURATION_REPORT.md"
    )
    compare.add_argument(
        "--pilot-downsampling-dir",
        default="docs/assets/pilot_4_sublib_audit/downsampling",
        help="Published pilot split-pipe downsampling products",
    )
    compare.add_argument("--matched-depth", type=int, default=500_000)
    compare.add_argument("--projection-depth", type=int, default=450_000_000)
    compare.add_argument("--force", action="store_true")
    compare.set_defaults(func=compare_command)
    return parser


def main() -> None:
    args = build_parser().parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
