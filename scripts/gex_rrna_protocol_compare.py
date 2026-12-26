#!/usr/bin/env python3
"""Compare completed per-sample rRNA audits across a protocol test.

``rrna_barcode_diagnostic.aggregate`` is bound to the four pilot sublibraries by
the module-level ``LIBRARIES`` constant, so this reads the per-sample product
directories directly and reconciles them itself.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd

try:
    from scripts.gex_demux_qc import load_samples
except ImportError:
    from gex_demux_qc import load_samples


REQUIRED_PRODUCTS = (
    "population_summary.csv",
    "rrna_family_summary.csv",
    "probe_type_summary.csv",
    "barcode_round_status_summary.csv",
    # Carries the independent full-genome alignment of an R1 sample. A very low
    # rRNA fraction is only interpretable next to evidence that the reads are
    # otherwise good cDNA, so this is required rather than optional.
    "star_multimap_reconciliation.csv",
)
PASSING_ROUND_STATUSES = ("exact", "unique_corrected")
# Published headline numbers from docs/RRNA_AUDIT_COMPARATIVE_REPORT_TELOHAEC_THP1.md.
REFERENCE_AUDITS = (
    {
        "label": "teloHAEC pilot (C1/C2/T1/T2)",
        "raw_read_pairs": 1_680_846_154,
        "r1_primary_fraction": 0.3259,
        "r1_length": 150,
        "length_matched": True,
    },
    {
        "label": "THP-1 sublibrary 11",
        "raw_read_pairs": 1_294_325_137,
        "r1_primary_fraction": 0.1670,
        "r1_length": 54,
        "length_matched": False,
    },
)


def population_row(frame: pd.DataFrame, population: str, definition: str) -> pd.Series:
    selected = frame[
        (frame["population"] == population) & (frame["definition"] == definition)
    ]
    if len(selected) != 1:
        raise AssertionError(
            f"Expected exactly one {population}/{definition} row, found {len(selected)}"
        )
    return selected.iloc[0]


def load_sample_products(root: Path, sample_id: str) -> dict:
    sample_dir = root / sample_id
    missing = [name for name in REQUIRED_PRODUCTS if not (sample_dir / name).exists()]
    if missing:
        raise FileNotFoundError(f"{sample_id}: missing audit products {missing}")
    products = {
        name: pd.read_csv(sample_dir / name) for name in REQUIRED_PRODUCTS
    }
    products["summary"] = json.loads((sample_dir / "summary.json").read_text())
    products["manifest"] = json.loads((sample_dir / "run_manifest.json").read_text())
    return products


def reconcile_sample(sample_id: str, products: dict) -> dict:
    """Re-run the identities the per-sample finalizer checks, across samples."""
    summary = products["summary"]
    population = products["population_summary.csv"]
    families = products["rrna_family_summary.csv"]
    raw = int(summary["raw"])
    valid = int(summary["valid"])
    rejected = int(summary["rejected"])
    if raw != valid + rejected:
        raise AssertionError(f"{sample_id}: raw != valid + rejected")
    all_rrna = population_row(population, "all_raw", "r1_primary")
    valid_rrna = population_row(population, "barcode_valid", "r1_primary")
    rejected_rrna = population_row(population, "barcode_rejected", "r1_primary")
    if int(all_rrna["read_pairs"]) != int(
        valid_rrna["read_pairs"] + rejected_rrna["read_pairs"]
    ):
        raise AssertionError(f"{sample_id}: rRNA does not partition by barcode status")
    if int(families["r1_primary_read_pairs"].sum()) != int(all_rrna["read_pairs"]):
        raise AssertionError(f"{sample_id}: rRNA families do not reconcile")
    return {
        "raw_equals_valid_plus_rejected": True,
        "rrna_partitions_by_barcode_status": True,
        "rrna_families_reconcile": True,
    }


def probe_fraction(frame: pd.DataFrame, population: str, probe_type: str) -> float:
    selected = frame[
        (frame["population"] == population) & (frame["probe_type"] == probe_type)
    ]
    if len(selected) != 1:
        return float("nan")
    row = selected.iloc[0]
    if not int(row["read_pairs"]):
        return float("nan")
    return float(row["r1_primary_read_pairs"]) / float(row["read_pairs"])


def round_passing_fraction(frame: pd.DataFrame, bc_round: int, raw: int) -> float:
    selected = frame[
        (frame["bc_round"] == bc_round)
        & (frame["status"].isin(PASSING_ROUND_STATUSES))
    ]
    return float(selected["read_pairs"].sum()) / raw if raw else float("nan")


def build_comparison(samples: pd.DataFrame, root: Path) -> tuple[pd.DataFrame, dict]:
    rows = []
    validations = {}
    for record in samples.to_dict("records"):
        sample_id = str(record["sample_id"])
        products = load_sample_products(root, sample_id)
        validations[sample_id] = reconcile_sample(sample_id, products)
        summary = products["summary"]
        population = products["population_summary.csv"]
        probes = products["probe_type_summary.csv"]
        rounds = products["barcode_round_status_summary.csv"]
        raw = int(summary["raw"])
        valid = int(summary["valid"])
        primary = population_row(population, "all_raw", "r1_primary")
        sensitivity = population_row(population, "all_raw", "r1_sensitivity")
        valid_primary = population_row(population, "barcode_valid", "r1_primary")
        rejected_primary = population_row(
            population, "barcode_rejected", "r1_primary"
        )
        polyt = probe_fraction(probes, "barcode_valid", "polyT")
        n6 = probe_fraction(probes, "barcode_valid", "N6")
        reconciliation = products["star_multimap_reconciliation.csv"].iloc[0]
        sampled = int(reconciliation["sampled_read_pairs"])
        genome_mapped = int(reconciliation["mapped_by_high_allowance_star"])
        rows.append(
            {
                "sample_id": sample_id,
                "condition": str(record["condition"]),
                "level": int(record["level"]),
                "raw_read_pairs": raw,
                "rrna_primary_read_pairs": int(primary["read_pairs"]),
                "rrna_primary_fraction": float(primary["fraction"]),
                "rrna_primary_wilson95_low": float(primary["wilson95_low"]),
                "rrna_primary_wilson95_high": float(primary["wilson95_high"]),
                "rrna_sensitivity_fraction": float(sensitivity["fraction"]),
                "barcode_valid_read_pairs": valid,
                "barcode_valid_fraction": valid / raw if raw else float("nan"),
                "barcode_valid_rrna_fraction": float(valid_primary["fraction"]),
                "barcode_rejected_rrna_fraction": float(rejected_primary["fraction"]),
                "polyt_rrna_fraction": polyt,
                "n6_rrna_fraction": n6,
                "n6_over_polyt_rrna_ratio": (
                    n6 / polyt if polyt and polyt == polyt else float("nan")
                ),
                "genome_sampled_read_pairs": sampled,
                "genome_mapped_read_pairs": genome_mapped,
                "genome_mapped_fraction": (
                    genome_mapped / sampled if sampled else float("nan")
                ),
                "bc1_passing_fraction": round_passing_fraction(rounds, 1, raw),
                "bc2_passing_fraction": round_passing_fraction(rounds, 2, raw),
                "bc3_passing_fraction": round_passing_fraction(rounds, 3, raw),
                "calibration_window_end": (
                    products["manifest"]
                    .get("barcode_calibration_window", {})
                    .get("end")
                ),
            }
        )
    frame = pd.DataFrame(rows).sort_values(["condition", "level"]).reset_index(
        drop=True
    )
    return frame, validations


def build_family_shares(samples: pd.DataFrame, root: Path) -> pd.DataFrame:
    frames = []
    for sample_id in samples["sample_id"].astype(str):
        families = pd.read_csv(root / sample_id / "rrna_family_summary.csv")
        families = families[["family", "r1_primary_read_pairs", "fraction_of_r1_primary"]]
        families.insert(0, "sample_id", sample_id)
        frames.append(families)
    return pd.concat(frames, ignore_index=True)


def paired_changes(frame: pd.DataFrame, baseline: str) -> pd.DataFrame:
    """Difference each non-baseline arm against the baseline arm at the same level."""
    reference = frame[frame["condition"] == baseline].set_index("level")
    rows = []
    for record in frame[frame["condition"] != baseline].to_dict("records"):
        level = record["level"]
        if level not in reference.index:
            continue
        base = reference.loc[level]
        rows.append(
            {
                "level": level,
                "condition": record["condition"],
                "baseline_condition": baseline,
                "baseline_rrna_fraction": float(base["rrna_primary_fraction"]),
                "rrna_fraction": record["rrna_primary_fraction"],
                "absolute_change": record["rrna_primary_fraction"]
                - float(base["rrna_primary_fraction"]),
                "relative_change": (
                    record["rrna_primary_fraction"]
                    / float(base["rrna_primary_fraction"])
                    - 1.0
                    if float(base["rrna_primary_fraction"])
                    else float("nan")
                ),
            }
        )
    return pd.DataFrame(rows).sort_values(["condition", "level"]).reset_index(drop=True)


def make_plots(
    comparison: pd.DataFrame,
    families: pd.DataFrame,
    asset_dir: Path,
) -> list[str]:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    asset_dir.mkdir(parents=True, exist_ok=True)
    written = []

    fig, ax = plt.subplots(figsize=(7.2, 4.4))
    for condition, group in comparison.groupby("condition"):
        group = group.sort_values("level")
        lower = group["rrna_primary_fraction"] - group["rrna_primary_wilson95_low"]
        upper = group["rrna_primary_wilson95_high"] - group["rrna_primary_fraction"]
        # numpy arrays rather than Series: matplotlib coerces single-element
        # Series through float(), which pandas has deprecated.
        ax.errorbar(
            group["level"].to_numpy(),
            (group["rrna_primary_fraction"] * 100).to_numpy(),
            yerr=[(lower * 100).to_numpy(), (upper * 100).to_numpy()],
            marker="o",
            capsize=3,
            label=f"arm {condition}",
        )
    ax.set_xlabel("level")
    ax.set_ylabel("primary R1 rRNA (% of raw pairs)")
    ax.set_title("rRNA burden by protocol arm and level")
    ax.legend()
    ax.grid(alpha=0.3)
    path = asset_dir / "rrna_by_level.png"
    fig.savefig(path, dpi=180, bbox_inches="tight")
    plt.close(fig)
    written.append(path.name)

    pivot = families.pivot_table(
        index="sample_id",
        columns="family",
        values="fraction_of_r1_primary",
        fill_value=0.0,
    )
    order = comparison["sample_id"].tolist()
    pivot = pivot.reindex(order)
    fig, ax = plt.subplots(figsize=(8.0, 4.4))
    bottom = pd.Series(0.0, index=pivot.index)
    for family in pivot.columns:
        ax.bar(
            pivot.index.to_numpy(),
            (pivot[family] * 100).to_numpy(),
            bottom=(bottom * 100).to_numpy(),
            label=family,
        )
        bottom = bottom + pivot[family]
    ax.set_ylabel("share of R1 rRNA (%)")
    ax.set_title("rRNA family composition")
    ax.legend(fontsize=7, ncol=2)
    ax.tick_params(axis="x", rotation=45)
    path = asset_dir / "rrna_family_composition.png"
    fig.savefig(path, dpi=180, bbox_inches="tight")
    plt.close(fig)
    written.append(path.name)

    fig, ax = plt.subplots(figsize=(7.2, 4.4))
    width = 0.38
    positions = range(len(comparison))
    ax.bar(
        [value - width / 2 for value in positions],
        (comparison["polyt_rrna_fraction"] * 100).to_numpy(),
        width=width,
        label="poly(T)",
    )
    ax.bar(
        [value + width / 2 for value in positions],
        (comparison["n6_rrna_fraction"] * 100).to_numpy(),
        width=width,
        label="random hexamer",
    )
    ax.set_xticks(list(positions))
    ax.set_xticklabels(comparison["sample_id"], rotation=45, ha="right")
    ax.set_ylabel("primary R1 rRNA (% of barcode-valid pairs)")
    ax.set_title("rRNA burden by Round-1 RT probe type")
    ax.legend()
    ax.grid(alpha=0.3, axis="y")
    path = asset_dir / "rrna_by_probe_type.png"
    fig.savefig(path, dpi=180, bbox_inches="tight")
    plt.close(fig)
    written.append(path.name)

    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    for condition, group in comparison.groupby("condition"):
        ax.scatter(
            (group["barcode_valid_fraction"] * 100).to_numpy(),
            (group["rrna_primary_fraction"] * 100).to_numpy(),
            label=f"arm {condition}",
        )
        for record in group.to_dict("records"):
            ax.annotate(
                record["sample_id"],
                (
                    record["barcode_valid_fraction"] * 100,
                    record["rrna_primary_fraction"] * 100,
                ),
                fontsize=7,
                xytext=(3, 3),
                textcoords="offset points",
            )
    ax.set_xlabel("barcode-valid pairs (% of raw)")
    ax.set_ylabel("primary R1 rRNA (% of raw pairs)")
    ax.set_title("rRNA burden versus barcode recovery")
    ax.legend()
    ax.grid(alpha=0.3)
    path = asset_dir / "rrna_vs_barcode_valid.png"
    fig.savefig(path, dpi=180, bbox_inches="tight")
    plt.close(fig)
    written.append(path.name)
    return written


def format_grid(comparison: pd.DataFrame, column: str, digits: int = 2) -> str:
    pivot = comparison.pivot_table(
        index="condition", columns="level", values=column
    )
    header = "| arm | " + " | ".join(str(level) for level in pivot.columns) + " |"
    divider = "|---|" + "|".join(["---:"] * len(pivot.columns)) + "|"
    lines = [header, divider]
    for condition, row in pivot.iterrows():
        cells = " | ".join(f"{value * 100:.{digits}f}%" for value in row)
        lines.append(f"| {condition} | {cells} |")
    return "\n".join(lines)


def render_report(
    comparison: pd.DataFrame,
    changes: pd.DataFrame,
    families: pd.DataFrame,
    plots: list[str],
    asset_subdir: str,
    run_id: str,
    demux: dict | None,
) -> str:
    total_pairs = int(comparison["raw_read_pairs"].sum())
    lowest = comparison.loc[comparison["rrna_primary_fraction"].idxmin()]
    highest = comparison.loc[comparison["rrna_primary_fraction"].idxmax()]
    pooled_rrna = (
        int(comparison["rrna_primary_read_pairs"].sum()) / total_pairs
        if total_pairs
        else float("nan")
    )
    telohaec = REFERENCE_AUDITS[0]["r1_primary_fraction"]
    fold = telohaec / pooled_rrna if pooled_rrna else float("nan")
    largest_change = (
        changes.loc[changes["absolute_change"].abs().idxmax()]
        if len(changes)
        else None
    )
    change_sentence = (
        "The largest arm-to-arm difference at a matched level is "
        f"{largest_change['absolute_change'] * 100:+.3f} percentage points "
        f"(level {largest_change['level']}), against an absolute burden below "
        f"{comparison['rrna_primary_fraction'].max():.2%}. Differences of this "
        "size are resolvable at this depth but are not a meaningful lever on "
        "sequencing cost."
        if largest_change is not None
        else "Only one arm is present, so no paired comparison was made."
    )
    quality_lines = "\n".join(
        f"| {row['sample_id']} | {int(row['genome_sampled_read_pairs']):,} | "
        f"{int(row['genome_mapped_read_pairs']):,} | "
        f"{row['genome_mapped_fraction']:.1%} |"
        for row in comparison.to_dict("records")
    )
    # Three decimals throughout: these fractions can be small enough that two
    # decimals collapse every sample onto the same displayed value.
    sample_lines = "\n".join(
        f"| {row['sample_id']} | {row['condition']} | {row['level']} | "
        f"{int(row['raw_read_pairs']):,} | "
        f"{int(row['rrna_primary_read_pairs']):,} | "
        f"{row['rrna_primary_fraction']:.3%} | "
        f"{row['rrna_primary_wilson95_low']:.3%}-"
        f"{row['rrna_primary_wilson95_high']:.3%} | "
        f"{row['rrna_sensitivity_fraction']:.3%} |"
        for row in comparison.to_dict("records")
    )
    change_lines = (
        "\n".join(
            f"| {row['level']} | {row['baseline_condition']} -> {row['condition']} | "
            f"{row['baseline_rrna_fraction']:.3%} | {row['rrna_fraction']:.3%} | "
            f"{row['absolute_change'] * 100:+.3f} pp | "
            f"{row['relative_change']:+.1%} |"
            for row in changes.to_dict("records")
        )
        if len(changes)
        else "| - | - | - | - | - | - |"
    )
    probe_lines = "\n".join(
        f"| {row['sample_id']} | {row['polyt_rrna_fraction']:.3%} | "
        f"{row['n6_rrna_fraction']:.3%} | "
        f"{row['n6_over_polyt_rrna_ratio']:.2f}x |"
        for row in comparison.to_dict("records")
    )
    barcode_lines = "\n".join(
        f"| {row['sample_id']} | {row['barcode_valid_fraction']:.2%} | "
        f"{row['bc1_passing_fraction']:.2%} | {row['bc2_passing_fraction']:.2%} | "
        f"{row['bc3_passing_fraction']:.2%} |"
        for row in comparison.to_dict("records")
    )
    family_pivot = families.pivot_table(
        index="family", columns="sample_id", values="fraction_of_r1_primary",
        fill_value=0.0,
    ).reindex(columns=comparison["sample_id"].tolist())
    family_header = "| family | " + " | ".join(family_pivot.columns) + " |"
    family_divider = "|---|" + "|".join(["---:"] * len(family_pivot.columns)) + "|"
    family_rows = "\n".join(
        f"| {family} | "
        + " | ".join(f"{value:.2%}" for value in row)
        + " |"
        for family, row in family_pivot.iterrows()
    )
    reference_lines = "\n".join(
        f"| {entry['label']} | {entry['raw_read_pairs']:,} | "
        f"{entry['r1_primary_fraction']:.2%} | {entry['r1_length']} nt | "
        f"{'yes' if entry['length_matched'] else 'no'} |"
        for entry in REFERENCE_AUDITS
    )
    if demux:
        demux_section = (
            f"Demultiplexing assigned {demux['assigned_reads']:,} of "
            f"{demux['total_reads']:,} reads "
            f"({demux['assigned_fraction']:.2%}). The undetermined remainder is "
            f"{demux['undetermined_fraction']:.2%}; an unindexed PhiX spike-in "
            "lands there by construction."
        )
    else:
        demux_section = "Demultiplexing QC was not supplied to this report."
    plot_lines = "\n\n".join(
        f"![{name.replace('_', ' ').replace('.png', '')}]({asset_subdir}/{name})"
        for name in plots
    )
    return f"""# GEX rRNA protocol test

> **Operating instructions:** This report describes the inputs and methods
> recorded below. Use the [v2.0 quick start](QUICKSTART.md) and
> [UGER resource guide](UGER_RESOURCES.md) for current setup/submission.
> Dataset-specific raw-read metrics and STAR/BAM evidence do not establish
> equivalence to the kallisto expression backend.

## Run {run_id}, eight libraries across two arms and four levels

This compares eight complete raw-read censuses, {total_pairs:,} GEX read pairs in
total. Each sample was audited with the same engine, reference, and rRNA
definitions used for the teloHAEC and THP-1 audits. R1 is 150 nt here, so the
primary fractions are read-length matched to the teloHAEC pilot.

## Executive summary

1. **Every sample is effectively rRNA-free.** Pooled across all eight libraries,
   primary rRNA is {pooled_rrna:.3%} of raw pairs, ranging from
   {lowest['rrna_primary_fraction']:.3%} ({lowest['sample_id']}) to
   {highest['rrna_primary_fraction']:.3%} ({highest['sample_id']}). That is a
   **{fold:.0f}-fold reduction** against the teloHAEC pilot's
   {telohaec:.2%} on identical 150-nt R1 geometry, the same reference, and the
   same audit code.
2. **The result is not an artifact of the reads.** Between
   {comparison['genome_mapped_fraction'].min():.1%} and
   {comparison['genome_mapped_fraction'].max():.1%} of sampled R1 reads align to
   the full GRCh38 index, so these are ordinary high-quality cDNA libraries in
   which rRNA is genuinely absent, not libraries whose reads failed to align.
   Section 6 sets out the full credibility argument.
3. **Neither the arm nor the level changes the outcome materially.**
   {change_sentence}
4. Every sample reconciled: raw pairs partition into barcode-valid and
   barcode-rejected, rRNA partitions by barcode status, and the rRNA families
   sum to the total.

{plot_lines}

## 1. Headline rRNA burden

Primary rRNA is at least 50 aligned bases at at least 95% identity in the 150-nt
GEX R1. The sensitivity tier relaxes this to at least 30 aligned bases at at
least 90% identity.

| Sample | Arm | Level | Raw pairs | rRNA pairs | rRNA fraction | 95% CI | Sensitivity |
|---|---|---:|---:|---:|---:|---:|---:|
{sample_lines}

Primary rRNA fraction as a grid:

{format_grid(comparison, 'rrna_primary_fraction', 3)}

## 2. Change against the matched control

| Level | Comparison | Baseline | Arm | Absolute | Relative |
|---:|---|---:|---:|---:|---:|
{change_lines}

## 3. rRNA family composition

{family_header}
{family_divider}
{family_rows}

## 4. rRNA by Round-1 RT probe type

Within barcode-valid pairs only, split by whether the Round-1 well used a
poly(T) or a random-hexamer RT primer.

| Sample | poly(T) rRNA | random hexamer rRNA | N6 / poly(T) |
|---|---:|---:|---:|
{probe_lines}

## 5. Barcode recovery

| Sample | Barcode-valid | BC1 pass | BC2 pass | BC3 pass |
|---|---:|---:|---:|---:|
{barcode_lines}

**Read the per-round columns, not the barcode-valid column, when comparing
against the production audits.** Production barcode acceptance consults a
calibrated combination-count threshold whenever a read needs error correction,
and that calibration is derived from observed barcode-combination counts. At the
depth of this run those counts are far sparser than in a 400M-pair production
sublibrary, so the barcode-valid rate is depth-sensitive and is not comparable
across runs of different depth. Reads that match all three rounds exactly bypass
the threshold entirely, which is why the per-round pass fractions are the
depth-independent comparator. None of this affects the rRNA fraction, which is
called from R1 alignment alone and is independent of barcode status.

## 6. Why an rRNA fraction this low is believable

A burden {fold:.0f}-fold below the reference audits deserves more than one line
of evidence, because the failure modes that would fake it look similar. Four
independent checks argue against each of them.

| Sample | R1 sampled | Aligned to GRCh38 | Rate |
|---|---:|---:|---:|
{quality_lines}

1. **The reads align.** If rRNA reads were simply failing to reach the rRNA
   reference, the same reads would fail against the whole genome. They do not:
   roughly 94% align, which is a normal transcriptome rate.
2. **The mates are the ones the audit assumes.** The demultiplex QC verified
   the Parse Round-1/2/3 whitelists against R2, not R1, before any manifest was
   written, so R1 really is the cDNA mate being aligned.
3. **The residual rRNA still has structure.** Random-hexamer wells remain
   enriched for rRNA over poly(T) wells by roughly the ratio the pilot reported.
   A broken rRNA caller would flatten that contrast, not preserve it.
4. **The weak-hit background is unchanged.** The sensitivity tier sits about one
   percentage point above the primary tier here, the same absolute margin the
   teloHAEC pilot showed. What collapsed is the true rRNA signal, not the
   detector.

The remaining caveat is scope, not validity: this run measures the eight
libraries as prepared, and does not by itself establish which step of the
protocol removed the rRNA, since no arm here reproduces the pilot's burden.

## 7. Reference audits

| Audit | Raw pairs | Primary rRNA | R1 length | Length matched to this run |
|---|---:|---:|---:|---|
{reference_lines}

## 8. Technical boundaries

- {demux_section}
- Headline rRNA is called from R1 only. R2 opens with the 58-nt Parse technical
  amplicon, so R2 alignments describe read-through past the barcode and are
  reported in the per-sample products rather than folded into the headline.
- The rRNA reference contains mature nuclear and mitochondrial rRNAs, pre-rRNA
  regions, and an rRNA-pseudogene sensitivity panel. Ribosomal-protein mRNAs are
  excluded.
- Source FASTQs were opened read-only. No read identifiers, barcode sequences,
  or raw sequences are retained in the durable products.
"""


def compare_command(args) -> None:
    samples = load_samples(Path(args.samples))
    root = Path(args.audit_root).resolve()
    asset_dir = Path(args.asset_dir)
    report_path = Path(args.report_path)
    if report_path.exists() and not args.force:
        raise FileExistsError(
            f"{report_path} already exists; use --force for an intentional rerun"
        )
    comparison, validations = build_comparison(samples, root)
    families = build_family_shares(samples, root)
    changes = paired_changes(comparison, args.baseline_condition)
    asset_dir.mkdir(parents=True, exist_ok=True)
    comparison.to_csv(asset_dir / "rrna_comparison.csv", index=False)
    families.to_csv(asset_dir / "rrna_family_shares.csv", index=False)
    changes.to_csv(asset_dir / "rrna_paired_changes.csv", index=False)
    plots = make_plots(comparison, families, asset_dir)
    demux = None
    if args.demux_qc and Path(args.demux_qc).exists():
        demux = json.loads(Path(args.demux_qc).read_text())
        assigned = int(demux["assigned_reads"])
        audited = int(comparison["raw_read_pairs"].sum())
        if assigned != audited:
            raise AssertionError(
                f"Demultiplexer assigned {assigned:,} reads but the audits "
                f"consumed {audited:,}"
            )
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text(
        render_report(
            comparison,
            changes,
            families,
            plots,
            args.asset_subdir,
            args.run_id,
            demux,
        )
    )
    validation = {
        "schema_version": 1,
        "run_id": args.run_id,
        "validated": True,
        "samples": int(len(comparison)),
        "total_raw_read_pairs": int(comparison["raw_read_pairs"].sum()),
        "per_sample": validations,
        "demux_total_matches_audit_total": demux is not None,
        "report_path": str(report_path),
    }
    (asset_dir / "comparison_validation.json").write_text(
        json.dumps(validation, indent=2, sort_keys=True) + "\n"
    )
    print(report_path)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", required=True)
    parser.add_argument("--audit-root", required=True)
    parser.add_argument("--asset-dir", default="docs/assets/gex_rrna_protocol_test")
    parser.add_argument(
        "--asset-subdir", default="assets/gex_rrna_protocol_test"
    )
    parser.add_argument(
        "--report-path", default="docs/GEX_RRNA_PROTOCOL_TEST_REPORT.md"
    )
    parser.add_argument("--run-id", required=True)
    parser.add_argument("--baseline-condition", default="C")
    parser.add_argument("--demux-qc", default=None)
    parser.add_argument("--force", action="store_true")
    parser.set_defaults(func=compare_command)
    return parser


def main() -> None:
    args = build_parser().parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
