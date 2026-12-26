#!/usr/bin/env python3
"""
Step 2: Extract cell barcodes from gRNA library R2 reads.

Decodes the cell barcodes of the gRNA library with the native decoder that the
GEX arm uses (`scripts/barcode_decoder.py`, `grna` profile of
`barcode_decoding`), against the barcode layout of the config
(`scripts/barcode_layout.py`), so barcode identifiers match between the GEX and
gRNA libraries. Before any read is decoded, the layout is checked against the
layout GEX Step 1a was made with (`barcode_contract`, check A8) and the layout
checks of `scripts/barcode_detect.py` run on the gRNA reads.

Reads are kept when their Round-1 well is a sample well or a declared excluded
well of the library (`layout.kept_round1_winds()`); reads of any other Round-1
well are counted as `reads_outside_bc1_namespace`, reads of excluded wells are
also counted as `reads_excluded_wells`.

Output: TSV file per gRNA library with columns:
  read_id | bc_wells | bc_bci | umi | r1_seq | r1_qual

Usage:
  python scripts/02_extract_grna_barcodes.py --config config.yaml
  python scripts/02_extract_grna_barcodes.py --config config.yaml --max_reads 10000

Parity with the pre-v3 Step 2 (DESIGN.md section 11.6, "Step 2 TSV identical
to the baseline") is checked with:
  python scripts/02_extract_grna_barcodes.py --compare-tsv NEW.tsv.gz BASELINE.tsv.gz
which exits 0 only when both files hold the same header and the same rows in
the same order (decompressed content; the gzip bytes may differ).
"""

import argparse
import gzip
import hashlib
import json
import os
import resource
import sys
import time
from collections import Counter
from pathlib import Path

import yaml

# Sibling imports (DESIGN.md section 14, item 10): the package name when run
# from the repository root, the bare name when run as scripts/<file>.py.
try:
    import scripts.barcode_contract as barcode_contract
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.barcode_contract"):
        raise
    import barcode_contract
try:
    import scripts.barcode_decoder as barcode_decoder
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.barcode_decoder"):
        raise
    import barcode_decoder
try:
    import scripts.barcode_layout as barcode_layout
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.barcode_layout"):
        raise
    import barcode_layout
try:
    import scripts.fastq_inputs as fastq_inputs
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.fastq_inputs"):
        raise
    import fastq_inputs
try:
    import scripts.grna_io as grna_io
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.grna_io"):
        raise
    import grna_io
try:
    import scripts.pipeline_config as pipeline_config
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.pipeline_config"):
        raise
    import pipeline_config


ARM = "grna"
TSV_HEADER = "read_id\tbc_wells\tbc_bci\tumi\tr1_seq\tr1_qual\n"
# Stats keys of the pre-v3 Step 2, unchanged, in this order.
LEGACY_STATS_KEYS = (
    "total_reads",
    "reads_too_short",
    "reads_ambig_bc",
    "bc_edit_dist_0",
    "bc_edit_dist_1",
    "bc_edit_dist_2",
    "bc_edit_dist_NA",
    "reads_no_bc",
    "reads_outside_bc1_namespace",
    "reads_valid_barcode",
)
ACCEPTED = ("exact", "corrected")
PROGRESS_EVERY = 1_000_000


class Step2Error(RuntimeError):
    """Step 2 cannot run or its result fails a post-run assertion."""


def load_config(config_path):
    """Load the YAML configuration and validate its v3 blocks."""
    return pipeline_config.load_config(config_path)


def resolve_output_root(output_dir, output_namespace=None):
    """Resolve an optional output namespace without changing default paths.

    Relative namespaces live below ``paths.output_dir``; absolute namespaces
    are used as-is.  With no namespace this returns the historical output root.
    """
    if not output_namespace:
        return Path(output_dir)
    namespace = Path(output_namespace).expanduser()
    return namespace if namespace.is_absolute() else Path(output_dir) / namespace


def barcode_detect_module():
    """``scripts/barcode_detect.py`` (DESIGN.md section 8), imported on first use."""
    try:
        import scripts.barcode_detect as module
    except ModuleNotFoundError as error:
        if error.name not in ("scripts", "scripts.barcode_detect"):
            raise
        try:
            import barcode_detect as module
        except ModuleNotFoundError as inner:
            if inner.name != "barcode_detect":
                raise
            raise Step2Error(
                "scripts/barcode_detect.py cannot be imported: Step 2 runs the layout "
                "checks and post-run assertions of docs/AUTO_DETECTION.md (auto_detect) "
                "and cannot run without them"
            ) from inner
    return module


# ---------------------------------------------------------------------------
# Checks around decoding
# ---------------------------------------------------------------------------

def _check_value(result, name, default=None):
    if isinstance(result, dict):
        return result.get(name, default)
    return getattr(result, name, default)


def blocking_problems(results, *, allow_small_input=False):
    """Messages of the post-run assertion results that stop the run.

    ``error`` always stops; ``insufficient`` stops unless
    ``auto_detect.allow_small_input``. Warnings are printed.
    """
    problems = []
    for result in results:
        status = _check_value(result, "status")
        line = (
            f"{_check_value(result, 'id', '?')} {_check_value(result, 'scope', '')}: "
            f"{_check_value(result, 'message', '')} (observed {_check_value(result, 'observed')!r}, "
            f"threshold {_check_value(result, 'threshold')!r}); {_check_value(result, 'remedy', '')}"
        )
        if status == "error" or (status == "insufficient" and not allow_small_input):
            problems.append(line)
        elif status in ("warn", "insufficient"):
            print(f"  WARNING (post-run assertion {status}): {line}")
    return problems


def _result_record(result):
    if callable(getattr(result, "to_dict", None)):
        return result.to_dict()
    return {name: _jsonable(_check_value(result, name))
            for name in ("id", "status", "scope", "observed", "threshold", "message", "remedy")}


# ---------------------------------------------------------------------------
# Decoding one library
# ---------------------------------------------------------------------------

def _round_lookup(layout, rnd):
    return {
        sequence: (row.wind, row.bci) for sequence, row in layout.rounds[rnd].by_sequence.items()
    }


def process_grna_library(pairs, fout, layout, decoder, profile, *, max_reads=0,
                         kept_round1_winds=None):
    """Decode the barcodes of one gRNA library and write the accepted reads.

    Args:
        pairs: resolved FASTQ pairs (``fastq_inputs.FastqPair``), in order.
        fout: open text handle; one TSV row is written per kept read.
        layout: the library's ``BarcodeLayout``.
        decoder: from ``barcode_decoder.make_decoder``.
        profile: the ``grna`` ``DecoderProfile``.
        max_reads: read pairs to process over all files (0 = all).
        kept_round1_winds: Round-1 well indices whose reads are kept, or None
            to keep every decoded read.
    Returns:
        (stats, decode_stats, round1_well_reads): the Step-2 statistics, the
        shared ``DecodeStats`` and the decoded reads per Round-1 well index
        (before the namespace gate).
    """
    reader = barcode_decoder.BarcodeReadDecoder(layout, decoder, profile)
    lookups = [_round_lookup(layout, rnd) for rnd in (1, 2, 3)]
    excluded = layout.excluded_round1_winds()
    cell_key = layout.cell_key
    stats = Counter({key: 0 for key in LEGACY_STATS_KEYS})
    stats["reads_excluded_wells"] = 0
    round1_well_reads = Counter()
    processed = 0
    started = time.time()
    for pair in pairs:
        if max_reads > 0 and processed >= max_reads:
            print("  Reached max_reads limit. Skipping remaining files.")
            break
        print(f"\n  Processing: {os.path.basename(pair.r1)}")
        records = fastq_inputs.open_fastq_pair_records(pair.r1, pair.r2, binary=True)
        try:
            for header1, seq1, qual1, _header2, seq2, qual2 in records:
                processed += 1
                # The quality string is used only by the quality-aware mode
                # (barcode_decoding.grna.mode: quality).
                result = reader.decode_read_bytes(len(seq1), seq2, qual2)
                if result.status in ACCEPTED:
                    bc1, bc2, bc3 = result.decision.sequences
                    w1, i1 = lookups[0][bc1]
                    w2, i2 = lookups[1][bc2]
                    w3, i3 = lookups[2][bc3]
                    round1_well_reads[w1] += 1
                    if kept_round1_winds is not None and w1 not in kept_round1_winds:
                        stats["reads_outside_bc1_namespace"] += 1
                    else:
                        stats["reads_valid_barcode"] += 1
                        if w1 in excluded:
                            stats["reads_excluded_wells"] += 1
                        read_id = header1.split()[0].lstrip(b"@").decode("latin-1")
                        fout.write(
                            f"{read_id}\t{cell_key(w1, w2, w3)}\t{i1}_{i2}_{i3}\t"
                            f"{result.umi.decode('latin-1')}\t{seq1.decode('latin-1')}\t"
                            f"{qual1.decode('latin-1')}\n"
                        )
                elif result.decision is not None:
                    stats["reads_no_bc"] += 1
                if processed % PROGRESS_EVERY == 0:
                    elapsed = max(time.time() - started, 1e-9)
                    print(
                        f"  Processed {processed:,} reads ({processed / elapsed:,.0f} reads/s, "
                        f"{stats['reads_valid_barcode'] / processed * 100:.1f}% valid barcodes)"
                    )
                if max_reads > 0 and processed >= max_reads:
                    break
        finally:
            records.close()
    decode_stats = reader.stats
    decode_stats.check_identity()
    counts = decode_stats.counts()
    stats["total_reads"] = counts["number_of_reads"]
    stats["reads_too_short"] = counts["reads_too_short"]
    stats["reads_ambig_bc"] = counts["reads_ambig_bc"]
    for label in ("0", "1", "2", "NA"):
        stats[f"bc_edit_dist_{label}"] = counts[f"bc_edit_dist_{label}"]
    accounted = (
        stats["reads_too_short"] + stats["reads_ambig_bc"] + stats["reads_no_bc"]
        + stats["reads_outside_bc1_namespace"] + stats["reads_valid_barcode"]
    )
    if accounted != stats["total_reads"]:
        raise Step2Error(
            f"library {layout.library}: Step-2 read accounting is inconsistent "
            f"({accounted} classified, {stats['total_reads']} read)"
        )
    return dict(stats), decode_stats, dict(round1_well_reads)


def peak_rss_mib():
    """Peak resident set size of this process in MiB."""
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return round(peak / (1024 * 1024 if sys.platform == "darwin" else 1024), 1)


def quality_routes(decoder):
    """Route counters of the quality-aware decoder, or None in parity mode.

    ``barcode_decoding.grna.mode: quality`` builds a
    ``barcode_decoder_quality.QualityDecoder``, which counts the route each
    decoded read took (``counter_dict()``). Step 2 decodes in one process, so
    the decoder's own counters are the library total. Parity decoders carry no
    route counters; the statistics then gain no key.
    """
    if getattr(decoder, "mode", None) != "quality":
        return None
    counter_dict = getattr(decoder, "counter_dict", None)
    if not callable(counter_dict):
        raise Step2Error(
            "config key barcode_decoding.grna.mode is 'quality' but the decoder "
            "has no route counters (counter_dict)"
        )
    return {str(name): int(value) for name, value in counter_dict().items()}


def _library_stats_record(stats, decode_stats, round1_well_reads, layout, profile,
                          calibration, pairs, ordering, detection, contract_vintage,
                          routes=None):
    """The per-library entry of the stats YAML: legacy keys first, then the v3 additions.

    ``routes`` (quality mode only) is written under ``quality_routes``; in
    parity mode the key is absent so the statistics keep their parity form.
    """
    record = {key: int(stats[key]) for key in LEGACY_STATS_KEYS}
    record["reads_excluded_wells"] = int(stats["reads_excluded_wells"])
    counts = decode_stats.counts()
    for key in (
        "reads_bc_exact",
        "reads_bc_corrected",
        "reads_bc_no_match",
        "reads_bc_ambiguous",
        "reads_bc_below_threshold",
        "reads_barcode_read_truncated",
    ):
        record[key] = int(counts[key])
    # Stamps of DESIGN.md section 7.7, copied forward by Steps 3 and 4.
    record["whitelist_identity"] = layout.whitelist_identity
    record["layout_identity"] = layout.layout_identity
    record["allowed_round1_winds_sha256"] = barcode_contract.round1_winds_sha256(
        layout.allowed_round1_winds()
    )
    record["kept_round1_winds_sha256"] = barcode_contract.round1_winds_sha256(
        layout.kept_round1_winds()
    )
    record["excluded_round1_wells"] = [
        layout.well_label(1, wind) for wind in sorted(layout.excluded_round1_winds())
    ]
    record["round1_well_reads"] = {
        layout.well_label(1, wind): int(count) for wind, count in sorted(round1_well_reads.items())
    }
    record["per_round_edit_distance"] = {
        f"round{rnd}": {label: int(value) for label, value in classes.items()}
        for rnd, classes in decode_stats.per_round().items()
    }
    record["decoder_profile"] = profile.to_dict()
    if routes is not None:
        record["quality_routes"] = dict(routes)
    record["calibration"] = dict(calibration.summary())
    record["calibration"]["perfect_fractions"] = [
        float(value) for value in calibration.perfect_fractions()
    ]
    record["calibration"]["round_q30"] = [float(value) for value in calibration.round_q30]
    record["fastq_pairs"] = [{"r1": pair.r1, "r2": pair.r2} for pair in pairs]
    record["calibration_pair"] = 0
    record["fastq_ordering"] = ordering
    record["step1a_contract"] = contract_vintage
    record["layout_detection"] = detection
    record["peak_rss_mib"] = peak_rss_mib()
    # Plain lists, dicts and scalars only, so yaml.safe_dump can write it.
    return json.loads(json.dumps(record))


def detection_stats(record, decode_stats, round1_well_reads, layout, calibration):
    """The mapping handed to ``barcode_detect.post_run_assertions`` (B1, B2)."""
    payload = dict(record)
    payload["number_of_reads"] = record["total_reads"]
    payload["decode_stats"] = decode_stats.to_dict()
    payload["round1_well_reads_by_wind"] = {int(w): int(c) for w, c in round1_well_reads.items()}
    payload["allowed_round1_winds"] = sorted(layout.allowed_round1_winds())
    payload["kept_round1_winds"] = sorted(layout.kept_round1_winds())
    payload["excluded_round1_winds"] = sorted(layout.excluded_round1_winds())
    payload["perfect_fractions"] = list(calibration.perfect_fractions())
    return payload


def _flag(block, key, default=True):
    value = block.get(key, default)
    if not isinstance(value, bool):
        raise Step2Error(f"config key barcode_extraction.{key} must be true or false, got {value!r}")
    return value


def stale_library_outputs(out_dir, lib_name):
    """Per-library files of an earlier run that a new run removes before it starts."""
    out_dir = Path(out_dir)
    return [
        out_dir / f"{lib_name}_barcodes.tsv.gz",
        out_dir / f"{lib_name}_barcode_contract_parity.csv",
        out_dir / f"{lib_name}_layout_detection.json",
        out_dir / f"{lib_name}_layout_detection.txt",
        out_dir / f"{lib_name}_barcode_calibration.tsv.gz",
        out_dir / f"{lib_name}_recovery_sample.tsv.gz",
        # grna_recovery.ReservoirWriter.save writes path.with_suffix(".json").
        (out_dir / f"{lib_name}_recovery_sample.tsv.gz").with_suffix(".json"),
    ]


def normalize_extraction_block(cfg):
    """``cfg`` with ``barcode_extraction`` checked and a bare key replaced by ``{}``.

    A ``barcode_extraction:`` line with no children loads as None; the helpers
    that read the block expect a mapping. Returns a shallow copy when it
    replaces the value, so the caller's mapping is not changed.
    """
    if "barcode_extraction" not in cfg:
        return cfg
    block = cfg["barcode_extraction"]
    if block is None:
        cfg = dict(cfg)
        cfg["barcode_extraction"] = {}
        return cfg
    if not isinstance(block, dict):
        raise Step2Error(
            f"config key barcode_extraction must be a mapping, got {type(block).__name__}"
        )
    return cfg


def run_library(cfg, config_path, lib_name, output_dir, max_reads):
    """Steps of one library; returns its stats record. Raises on any failure."""
    extraction = cfg.get("barcode_extraction") or {}
    require_contract = _flag(extraction, "require_step1a_contract")
    enforce_namespace = _flag(extraction, "enforce_step1a_bc1_namespace")
    out_dir = Path(output_dir) / "grna_barcodes"
    out_dir.mkdir(parents=True, exist_ok=True)
    output_path = out_dir / f"{lib_name}_barcodes.tsv.gz"
    # A failed run must not leave the previous run's outputs behind: Step 3
    # reads the table, and the detection report and calibration describe the
    # layout of the run that wrote them.
    for stale in stale_library_outputs(out_dir, lib_name):
        if stale.exists():
            stale.unlink()

    layout = barcode_layout.load_layout(cfg, str(config_path), lib_name)
    profile = pipeline_config.decoder_profile(cfg, ARM)

    step1a_dir = None
    contract_vintage = "not_required"
    if require_contract:
        step1a_layout = barcode_contract.load_layout_contract(cfg, config_path, lib_name)
        parity = barcode_contract.validate_step2_layout_contract(layout, step1a_layout)
        parity.to_csv(out_dir / f"{lib_name}_barcode_contract_parity.csv", index=False)
        step1a_dir = barcode_contract.resolve_step1a_process_dir(cfg, Path(config_path), lib_name)
        contract_vintage = "legacy" if step1a_layout.legacy else "native"
        print(
            f"  Step-1a barcode contract passed for {lib_name} ({contract_vintage}): "
            f"{len(layout.allowed_round1_winds())} sample Round-1 wells, "
            f"{len(layout.excluded_round1_winds())} excluded Round-1 wells"
        )

    pairs = fastq_inputs.resolve_fastq_pairs(cfg, lib_name, ARM, config_path=str(config_path))
    ordering = fastq_inputs.fastq_ordering(cfg, lib_name, ARM)
    print(f"\n--- Processing gRNA library: {lib_name} ---")
    print(f"  R1 files: {[os.path.basename(pair.r1) for pair in pairs]}")
    print(f"  R2 files: {[os.path.basename(pair.r2) for pair in pairs]}")

    # Calibration sample first: the detector's A8b (cross-arm concordance)
    # reuses it instead of reading pair 0 again.
    sample = barcode_decoder.read_calibration_sample([pair.r2 for pair in pairs], layout, profile)

    detect = barcode_detect_module()
    # A checks, including A8 and A8b against the GEX Step-1a directory.
    report = detect.run_detection(
        cfg, str(config_path), lib_name, ARM, pairs, layout,
        gex_process_dir_override=None if step1a_dir is None else str(step1a_dir),
        grna_calibration_sample=sample,
    )
    detection_json = out_dir / f"{lib_name}_layout_detection.json"
    report.write(str(detection_json), str(out_dir / f"{lib_name}_layout_detection.txt"))
    report.raise_if_blocking()

    calibration = barcode_decoder.calibrate(sample, layout, profile)
    barcode_decoder.write_calibration(
        calibration, str(out_dir / f"{lib_name}_barcode_calibration.tsv.gz")
    )
    print(
        f"  Calibration: {calibration.n_sampled:,} R2 reads sampled from pair 0, "
        f"{calibration.n_perfect:,} perfect triples, threshold {calibration.threshold}"
    )

    options = pipeline_config.auto_detect_options(cfg)
    detection = {
        "report": str(detection_json),
        "verdict": _check_value(report, "verdict"),
        "auto_detect_overrides": pipeline_config.auto_detect_overrides(cfg),
        "cross_arm": [
            _result_record(result) for result in (_check_value(report, "results") or [])
            if _check_value(result, "id") in ("A8", "A8b")
        ],
    }
    # Guide-layout checks A10-A15 (scripts/guide_layout.py): the compact record.
    guide_layout_summary = getattr(detect, "guide_layout_summary", None)
    if callable(guide_layout_summary):
        detection["guide_layout"] = guide_layout_summary(report)

    decoder = barcode_decoder.make_decoder(layout, calibration, profile)
    kept = layout.kept_round1_winds() if enforce_namespace else None

    from_recovery = _recovery_module()
    recovery_options = from_recovery.settings(cfg)
    reservoir = None
    with grna_io.deterministic_gzip_text(output_path) as fout:
        sink = fout
        if recovery_options["mode"] in ("auto", "audit"):
            reservoir = from_recovery.ReservoirWriter(
                fout, recovery_options["sample_reads"], recovery_options["seed"]
            )
            sink = reservoir
        sink.write(TSV_HEADER)
        stats, decode_stats, round1_well_reads = process_grna_library(
            pairs, sink, layout, decoder, profile,
            max_reads=max_reads, kept_round1_winds=kept,
        )
        record = _library_stats_record(
            stats, decode_stats, round1_well_reads, layout, profile, calibration,
            pairs, ordering, detection, contract_vintage,
            routes=quality_routes(decoder),
        )
        results = detect.post_run_assertions(
            detection_stats(record, decode_stats, round1_well_reads, layout, calibration),
            layout, ARM, cfg,
        )
        record["post_run_assertions"] = json.loads(json.dumps(
            [_result_record(result) for result in results]
        ))
        # Thresholds in force and code identity (DESIGN.md 18.2 items 6, 7);
        # recorded only, never compared.
        record["auto_detect_overrides"] = detection["auto_detect_overrides"]
        record["code_sha256"] = grna_io.code_sha256()
        # Peak memory so far (DESIGN.md 18.4 item 11); recorded only.
        record["peak_rss_bytes"] = grna_io.peak_rss_bytes()
        problems = blocking_problems(results, allow_small_input=options["allow_small_input"])
        if problems:
            # Raising inside the block discards the table: Step 3 must not read it.
            raise Step2Failed(record, f"library {lib_name}: post-run assertions failed: "
                              + " | ".join(problems))

    if reservoir is not None:
        reservoir.save(out_dir / f"{lib_name}_recovery_sample.tsv.gz", output_path,
                       {"r1_files": [pair.r1 for pair in pairs], "max_reads": max_reads,
                        "scope": "accepted_barcode_reads"})

    total = record["total_reads"]
    valid = record["reads_valid_barcode"]
    pct = valid / total * 100 if total > 0 else 0
    print(f"\n  Summary for {lib_name} (Combined {len(pairs)} files):")
    print(f"    Total reads:     {total:>12,}")
    print(f"    Valid barcodes:  {valid:>12,} ({pct:.1f}%)")
    print(f"    Too short:       {record['reads_too_short']:>12,}")
    print(f"    Ambiguous BC:    {record['reads_ambig_bc']:>12,}")
    print(f"    No BC match:     {record['reads_no_bc']:>12,}")
    print(f"    Outside BC1 NS:  {record['reads_outside_bc1_namespace']:>12,}")
    print(f"    Excluded wells:  {record['reads_excluded_wells']:>12,}")
    print(f"    BC edit dist 0:  {record['bc_edit_dist_0']:>12,}")
    print(f"    BC edit dist 1:  {record['bc_edit_dist_1']:>12,}")
    print(f"    Peak RSS (MiB):  {record['peak_rss_mib']:>12}")
    print(f"    Output: {output_path}")
    return record


class Step2Failed(Step2Error):
    """A library failed after decoding; carries its stats record."""

    def __init__(self, record, message):
        super().__init__(message)
        self.record = record


def _jsonable(value):
    try:
        json.dumps(value)
        return value
    except (TypeError, ValueError):
        return repr(value)


def _recovery_module():
    try:
        import scripts.grna_recovery as module
    except ModuleNotFoundError as error:
        if error.name not in ("scripts", "scripts.grna_recovery"):
            raise
        import grna_recovery as module
    return module


# ---------------------------------------------------------------------------
# Parity comparison (DESIGN.md section 11.6)
# ---------------------------------------------------------------------------

def tsv_content_sha256(path):
    """SHA-256 and line count of the decompressed content of a Step-2 table."""
    digest = hashlib.sha256()
    lines = 0
    opener = gzip.open if grna_io.is_gzip(path) else open
    with opener(path, "rb") as handle:
        for line in handle:
            digest.update(line)
            lines += 1
    return digest.hexdigest(), lines


def compare_tsv(new_path, baseline_path):
    """0 when two Step-2 tables have identical decompressed content, else 1.

    On a difference, prints the first differing line number and both lines.
    """
    new_hash, new_lines = tsv_content_sha256(new_path)
    old_hash, old_lines = tsv_content_sha256(baseline_path)
    if new_hash == old_hash:
        print(f"IDENTICAL: {new_lines} lines, content sha256 {new_hash}")
        return 0
    opener_new = gzip.open if grna_io.is_gzip(new_path) else open
    opener_old = gzip.open if grna_io.is_gzip(baseline_path) else open
    with opener_new(new_path, "rt") as new, opener_old(baseline_path, "rt") as old:
        for number, (line_new, line_old) in enumerate(zip(new, old), start=1):
            if line_new != line_old:
                print(f"DIFFERENT at line {number}:\n  new:      {line_new.rstrip()}\n"
                      f"  baseline: {line_old.rstrip()}")
                break
        else:
            print("DIFFERENT: one table is a prefix of the other")
    print(f"  new {new_lines} lines ({new_hash}); baseline {old_lines} lines ({old_hash})")
    return 1


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

def main(argv=None):
    parser = argparse.ArgumentParser(description="Extract cell barcodes from gRNA library R2 reads")
    parser.add_argument("--config", help="Path to config.yaml")
    parser.add_argument("--max_reads", type=int, default=0,
                        help="Max reads to process per library (0=all). Overrides config.")
    parser.add_argument("--library", type=str, default=None,
                        help="Process only this sublibrary name (e.g., 'C1'). Default: all.")
    parser.add_argument(
        "--output-namespace", default=None,
        help=("Output root for this source. Relative paths are below paths.output_dir; "
              "default keeps the historical output layout."),
    )
    parser.add_argument(
        "--compare-tsv", nargs=2, metavar=("NEW", "BASELINE"), default=None,
        help="Compare two Step-2 tables by decompressed content and exit (parity check).",
    )
    args = parser.parse_args(argv)

    if args.compare_tsv:
        return compare_tsv(*args.compare_tsv)
    if not args.config:
        parser.error("--config is required")

    config_path = Path(args.config).resolve()
    cfg = normalize_extraction_block(load_config(config_path))
    fastq_inputs.check_fastq_inputs(cfg, config_path=str(config_path))

    extraction = cfg.get("barcode_extraction") or {}
    configured_max = extraction.get("max_reads", 0) or 0
    if isinstance(configured_max, bool) or not isinstance(configured_max, int) or configured_max < 0:
        raise Step2Error(
            f"config key barcode_extraction.max_reads must be a non-negative integer, "
            f"got {configured_max!r}"
        )
    max_reads = args.max_reads if args.max_reads > 0 else configured_max

    names = pipeline_config.library_names(cfg)
    selected_library = args.library
    if selected_library:
        if selected_library not in names:
            raise Step2Error(
                f"library {selected_library!r} is not in config key libraries "
                f"(sublibrary_name values: {', '.join(names)})"
            )
        names = [selected_library]

    paths = cfg.get("paths")
    if not isinstance(paths, dict) or not paths.get("output_dir"):
        raise Step2Error("config key paths.output_dir is required")
    output_dir = str(resolve_output_root(paths["output_dir"], args.output_namespace))
    profile = pipeline_config.decoder_profile(cfg, ARM)

    print(f"\n{'='*60}")
    print("  Step 2: gRNA Barcode Extraction")
    print(f"{'='*60}")
    print(f"  Libraries: {names}")
    print(f"  Max reads: {'all' if max_reads == 0 else max_reads}")
    print(f"  BC max edit dist: {profile.max_distance}")
    print("")

    lib_label = selected_library or "all"
    stats_path = Path(output_dir) / "grna_barcodes" / f"{lib_label}_extraction_stats.yaml"
    stats_path.parent.mkdir(parents=True, exist_ok=True)
    if stats_path.exists():
        stats_path.unlink()
    # In all-library mode the loop stops at the first failure; remove every
    # selected library's table now so none of a later library survives it.
    for lib_name in names:
        stale = Path(output_dir) / "grna_barcodes" / f"{lib_name}_barcodes.tsv.gz"
        if stale.exists():
            stale.unlink()

    all_stats = {}
    failure = None
    for lib_name in names:
        try:
            all_stats[lib_name] = run_library(cfg, config_path, lib_name, output_dir, max_reads)
        except Step2Failed as error:
            all_stats[lib_name] = error.record
            failure = error
            break

    with grna_io.atomic_text(stats_path) as handle:
        yaml.safe_dump(all_stats, handle, default_flow_style=False)
    print(f"\n  Stats saved to {stats_path}")
    if failure is not None:
        raise failure

    print(f"\n{'='*60}")
    print("  Step 2 complete!")
    print(f"{'='*60}")
    return 0


def _is_stop(error):
    """A Step 2 stop (config, input, contract or detection), as opposed to a defect."""
    if isinstance(error, (Step2Error, ValueError, OSError)):
        return True
    detect = sys.modules.get("scripts.barcode_detect") or sys.modules.get("barcode_detect")
    detection_error = getattr(detect, "DetectionError", None)
    return isinstance(detection_error, type) and isinstance(error, detection_error)


def cli(argv=None):
    """Command-line entry: a stop prints one ERROR line (DESIGN 18.5 item 7) and exits 1."""
    try:
        return main(argv)
    except Exception as error:  # noqa: BLE001 - re-raised unless it is a stop
        if not _is_stop(error):
            raise
        print(f"[02_extract_grna_barcodes] ERROR: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(cli())
