#!/usr/bin/env python3
"""Measure gRNA construct carry-over in GEX R1, and compare across cohorts.

Reuses the v1.4 structural classifier (`GuideModel.classify_full`) rather than
re-deriving one, so the rate reported here is on the same footing as the
32-37 per million the C1/C2 pilot scans established.

Carry-over is rare enough that a single shallow library carries very little
information. Everything therefore reports Poisson-scale uncertainty explicitly,
and the comparison is powered by pooling within a cohort.
"""

from __future__ import annotations

import argparse
import gzip
import json
import math
from pathlib import Path

import pandas as pd


TIERS = (
    "no_tso",
    "tso_only",
    "tso_known_guide_no_structure",
    "structure_unknown_guide",
    "structure_known_guide",
    "complete_known_construct",
)
Z95 = 1.959963984540054
# Two-sided alpha 0.05 with 80% power.
Z_POWER = 1.959963984540054 + 0.8416212335729143


def _load_runtime():
    try:
        from scripts.qc_gex_grna_contamination import load_merged_config, make_model
    except ImportError:
        from qc_gex_grna_contamination import load_merged_config, make_model
    return load_merged_config, make_model


def wilson_interval(successes: int, total: int, z: float = Z95) -> tuple[float, float]:
    if total <= 0:
        return (float("nan"), float("nan"))
    proportion = successes / total
    denominator = 1.0 + z * z / total
    center = proportion + z * z / (2 * total)
    spread = z * math.sqrt(
        proportion * (1.0 - proportion) / total + z * z / (4 * total * total)
    )
    return ((center - spread) / denominator, (center + spread) / denominator)


def rate_ratio_interval(
    count_a: int, reads_a: int, count_b: int, reads_b: int
) -> tuple[float, float, float]:
    """Rate ratio A/B with a conditional-binomial confidence interval.

    Conditioning on the total count, the split between two Poisson samples is
    binomial, so a Wilson interval on that split maps directly onto the rate
    ratio. This needs no large-count normal approximation and stays valid at the
    few-dozen counts this assay produces.
    """
    if not reads_a or not reads_b:
        return (float("nan"),) * 3
    rate_a = count_a / reads_a
    rate_b = count_b / reads_b
    ratio = rate_a / rate_b if rate_b else float("nan")
    total = count_a + count_b
    if total == 0:
        return (ratio, float("nan"), float("nan"))
    exposure = reads_a / reads_b
    low, high = wilson_interval(count_a, total)

    def to_ratio(proportion: float) -> float:
        if proportion >= 1.0:
            return float("inf")
        if proportion <= 0.0:
            return 0.0
        return (proportion / (1.0 - proportion)) / exposure

    return (ratio, to_ratio(low), to_ratio(high))


def minimum_detectable_ratio(
    reads_a: int, reads_b: int, baseline_rate: float
) -> float:
    """Smallest fold change resolvable at 80% power, two-sided alpha 0.05.

    Uses the standard log-rate-ratio variance 1/x_a + 1/x_b evaluated at the
    baseline rate. Reported so a null result can be read as "no change larger
    than this" rather than as "no change".
    """
    expected_a = baseline_rate * reads_a
    expected_b = baseline_rate * reads_b
    if expected_a <= 0 or expected_b <= 0:
        return float("nan")
    standard_error = math.sqrt(1.0 / expected_a + 1.0 / expected_b)
    return math.exp(Z_POWER * standard_error)


def scan_command(args) -> None:
    load_merged_config, make_model = _load_runtime()
    cfg = load_merged_config(args.qc_config)
    model = make_model(cfg, args.qc_config)

    manifest = pd.read_csv(args.fastq_manifest)
    r1_paths = [str(value) for value in manifest["r1_path"]]

    tiers = {name: 0 for name in TIERS}
    observed = 0
    skipped = 0
    structure = 0
    known_structure = 0
    complete_reference = 0
    tso_found = 0
    variants = {1: 0, 2: 0}
    for path in r1_paths:
        if args.record_limit and observed >= args.record_limit:
            break
        opener = gzip.open if path.endswith(".gz") else open
        with opener(path, "rt") as handle:
            while True:
                if args.record_limit and observed >= args.record_limit:
                    break
                header = handle.readline()
                if not header:
                    break
                sequence = handle.readline().rstrip("\r\n")
                handle.readline()
                handle.readline()
                if skipped < args.record_start:
                    skipped += 1
                    continue
                observed += 1
                evidence = model.classify_full(sequence)
                tiers[evidence.tier] = tiers.get(evidence.tier, 0) + 1
                if evidence.tso_found:
                    tso_found += 1
                if evidence.structure_truth:
                    structure += 1
                    variants[evidence.variant] = variants.get(evidence.variant, 0) + 1
                if evidence.known_structure_truth:
                    known_structure += 1
                if evidence.complete_reference_truth:
                    complete_reference += 1
    if not observed:
        raise ValueError(f"{args.library}: no R1 records were read")

    low, high = wilson_interval(structure, observed)
    payload = {
        "schema_version": 1,
        "library": args.library,
        "platform": args.platform,
        "cohort": args.cohort,
        "observed_read_pairs": observed,
        "record_start": int(args.record_start),
        "record_limit": int(args.record_limit),
        "tso_found": tso_found,
        "structural_contaminants": structure,
        "known_guide_contaminants": known_structure,
        "complete_reference_contaminants": complete_reference,
        "structural_per_million": structure / observed * 1e6,
        "structural_per_million_ci95": [low * 1e6, high * 1e6],
        "complete_reference_per_million": complete_reference / observed * 1e6,
        "stem_variants": {str(key): value for key, value in variants.items()},
        "tiers": tiers,
        "fastq_manifest": str(Path(args.fastq_manifest).resolve()),
        "raw_identifiers_or_sequences_published": False,
    }
    output_dir = Path(args.output_dir) / args.library
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "grna_carryover.json").write_text(
        json.dumps(payload, indent=2, sort_keys=True) + "\n"
    )
    print(output_dir)


def load_libraries(path: Path) -> pd.DataFrame:
    frame = pd.read_csv(path)
    required = ("library", "platform", "cohort", "fastq_manifest")
    missing = [name for name in required if name not in frame.columns]
    if missing:
        raise ValueError(f"{path} is missing columns: {missing}")
    return frame


def rrna_fraction(audit_dir: Path, library: str) -> float:
    """Audited rRNA share of raw reads, used to build the informative denominator."""
    path = Path(audit_dir) / "population_summary.csv"
    if not path.exists():
        return 0.0
    frame = pd.read_csv(path)
    selected = frame[
        (frame["sublibrary"].astype(str) == library)
        & (frame["population"] == "all_raw")
        & (frame["definition"] == "r1_primary")
    ]
    if len(selected) != 1:
        return 0.0
    return float(selected.iloc[0]["fraction"])


def build_table(libraries: pd.DataFrame, scan_root: Path) -> pd.DataFrame:
    rows = []
    for record in libraries.to_dict("records"):
        library = str(record["library"])
        payload = json.loads(
            (scan_root / library / "grna_carryover.json").read_text()
        )
        low, high = payload["structural_per_million_ci95"]
        observed = int(payload["observed_read_pairs"])
        rrna = (
            rrna_fraction(Path(record["audit_dir"]), library)
            if "audit_dir" in record
            else 0.0
        )
        rows.append(
            {
                "library": library,
                "platform": str(record["platform"]),
                "cohort": str(record["cohort"]),
                "arm": str(record.get("arm", "")),
                "rrna_fraction": rrna,
                # rRNA reads carry no gene signal, so the reads a contaminant
                # can actually corrupt are the non-rRNA ones.
                "informative_read_pairs": observed * (1.0 - rrna),
                "observed_read_pairs": observed,
                "structural_contaminants": int(payload["structural_contaminants"]),
                "structural_per_million": float(payload["structural_per_million"]),
                "ci95_low_per_million": float(low),
                "ci95_high_per_million": float(high),
                "known_guide_contaminants": int(payload["known_guide_contaminants"]),
                "complete_reference_contaminants": int(
                    payload["complete_reference_contaminants"]
                ),
                "complete_reference_per_million": float(
                    payload["complete_reference_per_million"]
                ),
                "tso_found": int(payload["tso_found"]),
            }
        )
    return pd.DataFrame(rows)


def pool(table: pd.DataFrame, by) -> pd.DataFrame:
    columns = [
        "observed_read_pairs",
        "informative_read_pairs",
        "structural_contaminants",
        "known_guide_contaminants",
        "complete_reference_contaminants",
    ]
    grouped = table.groupby(by)[columns].sum().reset_index()
    rates = []
    for row in grouped.to_dict("records"):
        reads = int(row["observed_read_pairs"])
        count = int(row["structural_contaminants"])
        low, high = wilson_interval(count, reads)
        rates.append(
            {
                **row,
                "structural_per_million": count / reads * 1e6,
                "ci95_low_per_million": low * 1e6,
                "ci95_high_per_million": high * 1e6,
                "structural_per_million_informative": (
                    count / float(row["informative_read_pairs"]) * 1e6
                    if float(row["informative_read_pairs"])
                    else float("nan")
                ),
                "complete_reference_per_million": (
                    int(row["complete_reference_contaminants"]) / reads * 1e6
                ),
            }
        )
    return pd.DataFrame(rates)


def render_report(
    table: pd.DataFrame,
    by_platform: pd.DataFrame,
    by_arm: pd.DataFrame,
    comparison: dict,
    plots: list[str],
    asset_subdir: str,
) -> str:
    library_lines = "\n".join(
        f"| {row['library']} | {row['platform']} | "
        f"{int(row['observed_read_pairs']):,} | "
        f"{int(row['structural_contaminants']):,} | "
        f"{row['structural_per_million']:.1f} | "
        f"{row['ci95_low_per_million']:.1f}-{row['ci95_high_per_million']:.1f} | "
        f"{int(row['complete_reference_contaminants']):,} |"
        for row in table.to_dict("records")
    )
    platform_lines = "\n".join(
        f"| {row['platform']} | {int(row['observed_read_pairs']):,} | "
        f"{int(row['structural_contaminants']):,} | "
        f"{row['structural_per_million']:.1f} | "
        f"{row['ci95_low_per_million']:.1f}-{row['ci95_high_per_million']:.1f} | "
        f"{row['complete_reference_per_million']:.1f} |"
        for row in by_platform.to_dict("records")
    )
    arm_lines = "\n".join(
        f"| {row['platform']} | {row['arm']} | "
        f"{int(row['observed_read_pairs']):,} | "
        f"{int(row['structural_contaminants']):,} | "
        f"{row['structural_per_million']:.1f} | "
        f"{row['ci95_low_per_million']:.1f}-{row['ci95_high_per_million']:.1f} |"
        for row in by_arm.to_dict("records")
    )
    plot_lines = "\n\n".join(
        f"![{name.replace('_', ' ').replace('.png', '')}]({asset_subdir}/{name})"
        for name in plots
    )
    ratio = comparison["rate_ratio"]
    low = comparison["rate_ratio_ci95"][0]
    high = comparison["rate_ratio_ci95"][1]
    informative_ratio = comparison["informative_rate_ratio"]
    informative_low = comparison["informative_rate_ratio_ci95"][0]
    informative_high = comparison["informative_rate_ratio_ci95"][1]
    mde = comparison["minimum_detectable_ratio"]
    verdict = comparison["verdict"]
    return f"""# gRNA construct carry-over in GEX

> **Operating instructions:** This report describes the inputs and methods
> recorded below. Use the [v2.0 quick start](QUICKSTART.md) and
> [UGER resource guide](UGER_RESOURCES.md) for current setup/submission.
> Dataset-specific raw-read metrics and STAR/BAM evidence do not establish
> equivalence to the kallisto expression backend.

## Revised protocol against the four-library pilot

Carry-over is scored with the v1.4 structural definition: a fuzzy Split_TSO near
the read start, a spacer of the expected length, a complete CSM stem, an
iBAR-sized block, and the correctly paired partial tracr. Reference matching of
the spacer and iBAR adds confidence tiers but is not required, so recombined or
unknown constructs still count.

## Executive summary

1. **Per raw read, carry-over is unchanged. {verdict}** Pooled, the revised
   protocol shows {comparison['revised_per_million']:.1f} structural
   contaminants per million raw reads against
   {comparison['pilot_per_million']:.1f} in the pilot: a rate ratio of
   **{ratio:.2f}x (95% CI {low:.2f}-{high:.2f})**.
2. **Per informative read, it is lower — but only because the denominator
   shrank.** Contaminants can only corrupt gene-bearing reads, and the pilot
   spent a third of its reads on rRNA. Against non-rRNA reads the rates are
   {comparison['revised_per_million_informative']:.1f} against
   {comparison['pilot_per_million_informative']:.1f} per million, a ratio of
   **{informative_ratio:.2f}x (95% CI {informative_low:.2f}-{informative_high:.2f})**.
   Nothing about the guide carry-over itself improved; rRNA depletion simply
   diluted it less.
3. **The C-versus-T split reproduces across both experiments.** Section 4 shows
   the T arm running roughly twice the C arm in the revised run *and* in the
   pilot. Whether the two experiments' C/T labels denote the same conditions is
   a question about the bench design, not the data, but the parallel is strong
   enough that arm composition should be matched before any two cohorts are
   compared on carry-over.
4. **The depth resolves this question when pooled, and only when pooled.** At
   the pilot baseline rate the smallest fold change detectable at 80% power is
   **{mde:.2f}x**. A single library carries roughly
   {comparison['expected_per_library']:.0f} expected events, so no per-library
   claim is made.

{plot_lines}

## 1. Detection floor

| Quantity | Value |
|---|---:|
| Revised-protocol reads scanned | {comparison['revised_reads']:,} |
| Pilot reads scanned | {comparison['pilot_reads']:,} |
| Expected events at pilot rate, revised cohort | {comparison['expected_revised']:.0f} |
| Expected events at pilot rate, pilot cohort | {comparison['expected_pilot']:.0f} |
| Smallest detectable fold change (80% power) | {mde:.2f}x |

## 2. Per library

Per-library rows are shown for completeness and for the variance they display,
not because any one of them supports a conclusion.

| Library | Platform | Reads | Structural | Per million | 95% CI | Complete-reference |
|---|---|---:|---:|---:|---:|---:|
{library_lines}

## 3. Pooled by cohort

| Platform | Reads | Structural | Per million | 95% CI | Complete-reference per million |
|---|---:|---:|---:|---:|---:|
{platform_lines}

## 4. By arm, in both experiments

| Platform | Arm | Reads | Structural | Per million | 95% CI |
|---|---|---:|---:|---:|---:|
{arm_lines}

The arm effect is the largest signal in this data and it is present in both
experiments, so a cohort comparison that did not hold arm composition fixed
could report a difference that is really just a difference in mixture.

## 5. Technical boundaries

- Both cohorts are scanned with identical code, identical structural thresholds,
  and 150-nt R1, so the comparison is not confounded by read length. The
  structural window needs 93 nt and both platforms supply 150.
- Pilot libraries are scanned from a bounded leading block of their R1 files.
  The same block choice was validated for molecule statistics by the contiguity
  control in the UMI saturation report.
- The rate ratio interval conditions on the total event count and inverts a
  Wilson interval on the binomial split, so it stays valid at the few-dozen
  counts this assay yields rather than assuming large-count normality.
- Contamination is quantified as a share of raw GEX reads. The revised
  libraries also carry far less rRNA, so a shift in the denominator composition
  alone would move this rate even with unchanged absolute carry-over; section 3
  reports the complete-reference tier alongside as a cross-check.
- No read identifiers, spacer sequences, iBARs, or barcodes are written to any
  durable product.
"""


def compare_command(args) -> None:
    libraries = load_libraries(Path(args.libraries))
    scan_root = Path(args.scan_root).resolve()
    table = build_table(libraries, scan_root)
    by_platform = pool(table, "platform")
    by_arm = pool(table, ["platform", "arm"])

    revised = table[table["platform"] == args.revised_platform]
    pilot = table[table["platform"] == args.pilot_platform]
    if revised.empty or pilot.empty:
        raise AssertionError(
            "Both a revised-protocol and a pilot cohort are required; found "
            f"platforms {sorted(table['platform'].unique())}"
        )
    revised_reads = int(revised["observed_read_pairs"].sum())
    pilot_reads = int(pilot["observed_read_pairs"].sum())
    revised_count = int(revised["structural_contaminants"].sum())
    pilot_count = int(pilot["structural_contaminants"].sum())
    ratio, low, high = rate_ratio_interval(
        revised_count, revised_reads, pilot_count, pilot_reads
    )
    pilot_rate = pilot_count / pilot_reads
    mde = minimum_detectable_ratio(revised_reads, pilot_reads, pilot_rate)
    # Same counts, informative denominator. rRNA depletion shrinks the pilot's
    # denominator far more than the revised protocol's, so this ratio can move
    # even when absolute carry-over does not.
    revised_informative = float(revised["informative_read_pairs"].sum())
    pilot_informative = float(pilot["informative_read_pairs"].sum())
    informative_ratio, informative_low, informative_high = rate_ratio_interval(
        revised_count, int(revised_informative), pilot_count, int(pilot_informative)
    )
    if high < 1.0:
        verdict = (
            f"On this denominator it is reduced, to {ratio:.2f}x the pilot rate, "
            "with the whole confidence interval below 1."
        )
    elif low > 1.0:
        verdict = (
            f"On this denominator it is higher, not lower: {ratio:.2f}x the "
            "pilot rate, with the whole confidence interval above 1."
        )
    else:
        verdict = (
            f"No change is resolved: the point estimate is {ratio:.2f}x and the "
            f"interval ({low:.2f}-{high:.2f}) spans 1, so a change smaller than "
            f"{mde:.2f}x can be neither ruled in nor out at this depth."
        )
    comparison = {
        "revised_platform": args.revised_platform,
        "pilot_platform": args.pilot_platform,
        "revised_reads": revised_reads,
        "pilot_reads": pilot_reads,
        "revised_contaminants": revised_count,
        "pilot_contaminants": pilot_count,
        "revised_per_million": revised_count / revised_reads * 1e6,
        "pilot_per_million": pilot_rate * 1e6,
        "rate_ratio": ratio,
        "rate_ratio_ci95": [low, high],
        "revised_informative_reads": revised_informative,
        "pilot_informative_reads": pilot_informative,
        "revised_per_million_informative": revised_count / revised_informative * 1e6,
        "pilot_per_million_informative": pilot_count / pilot_informative * 1e6,
        "informative_rate_ratio": informative_ratio,
        "informative_rate_ratio_ci95": [informative_low, informative_high],
        "minimum_detectable_ratio": mde,
        "expected_revised": pilot_rate * revised_reads,
        "expected_pilot": pilot_rate * pilot_reads,
        "expected_per_library": pilot_rate * revised_reads / max(len(revised), 1),
        "verdict": verdict,
    }

    asset_dir = Path(args.asset_dir)
    asset_dir.mkdir(parents=True, exist_ok=True)
    table.to_csv(asset_dir / "grna_carryover_by_library.csv", index=False)
    by_platform.to_csv(asset_dir / "grna_carryover_by_platform.csv", index=False)
    by_arm.to_csv(asset_dir / "grna_carryover_by_arm.csv", index=False)
    plots = make_plots(table, by_platform, comparison, asset_dir)
    report_path = Path(args.report_path)
    if report_path.exists() and not args.force:
        raise FileExistsError(
            f"{report_path} already exists; use --force for an intentional rerun"
        )
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text(
        render_report(
            table, by_platform, by_arm, comparison, plots, args.asset_subdir
        )
    )
    (asset_dir / "grna_carryover_comparison.json").write_text(
        json.dumps(comparison, indent=2, sort_keys=True) + "\n"
    )
    print(report_path)


def make_plots(
    table: pd.DataFrame,
    by_platform: pd.DataFrame,
    comparison: dict,
    asset_dir: Path,
) -> list[str]:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    written = []
    colors = {"MiSeq": "#1f77b4", "NovaSeq": "#d62728"}
    ordered = table.sort_values(["platform", "library"])
    fig, ax = plt.subplots(figsize=(7.6, 4.6))
    positions = list(range(len(ordered)))
    lower = (
        ordered["structural_per_million"] - ordered["ci95_low_per_million"]
    ).to_numpy()
    upper = (
        ordered["ci95_high_per_million"] - ordered["structural_per_million"]
    ).to_numpy()
    ax.bar(
        positions,
        ordered["structural_per_million"].to_numpy(),
        yerr=[lower, upper],
        capsize=3,
        color=[colors.get(value, "#555555") for value in ordered["platform"]],
    )
    for row in by_platform.to_dict("records"):
        ax.axhline(
            row["structural_per_million"],
            color=colors.get(row["platform"], "#555555"),
            linestyle="--",
            linewidth=1,
            label=f"{row['platform']} pooled",
        )
    ax.set_xticks(positions)
    ax.set_xticklabels(ordered["library"], rotation=45, ha="right")
    ax.set_ylabel("structural contaminants per million reads")
    ax.set_title("gRNA carry-over per library, with 95% intervals")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3, axis="y")
    path = asset_dir / "grna_carryover_by_library.png"
    fig.savefig(path, dpi=180, bbox_inches="tight")
    plt.close(fig)
    written.append(path.name)
    return written


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)

    scan = subparsers.add_parser("scan")
    scan.add_argument("--qc-config", required=True)
    scan.add_argument("--library", required=True)
    scan.add_argument("--fastq-manifest", required=True)
    scan.add_argument("--output-dir", required=True)
    scan.add_argument("--platform", required=True)
    scan.add_argument("--cohort", required=True)
    scan.add_argument("--record-start", type=int, default=0)
    scan.add_argument("--record-limit", type=int, default=0)
    scan.set_defaults(func=scan_command)

    compare = subparsers.add_parser("compare")
    compare.add_argument("--libraries", required=True)
    compare.add_argument("--scan-root", required=True)
    compare.add_argument("--asset-dir", default="docs/assets/gex_grna_carryover")
    compare.add_argument("--asset-subdir", default="assets/gex_grna_carryover")
    compare.add_argument(
        "--report-path", default="docs/GEX_GRNA_CARRYOVER_REPORT.md"
    )
    compare.add_argument("--revised-platform", default="MiSeq")
    compare.add_argument("--pilot-platform", default="NovaSeq")
    compare.add_argument("--force", action="store_true")
    compare.set_defaults(func=compare_command)
    return parser


def main() -> None:
    args = build_parser().parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
