#!/usr/bin/env python3
"""Run ordinary Step 3 on barcode evidence emitted by Step 1a.

Step 1a corrects cell barcodes against the full GEX calibration interval and
stores valid filter-positive rows in the ordinary Step-3 input schema.  Step 1c
must consume that exact evidence; recalibrating from the small rejected subset
is deliberately unsupported because it is not scientifically equivalent.
"""

import argparse
import csv
import gzip
import hashlib
import json
import math
import os
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

import yaml

try:
    import scripts.grna_io as grna_io
except ModuleNotFoundError as _error:
    if _error.name not in ("scripts", "scripts.grna_io"):
        raise
    import grna_io

# Same file name as Step 3's per-library record (grna_io.match_record_path);
# Step 1c rewrites it for the match files it installs.
STEP_RECORD_SUFFIX = grna_io.MATCH_RECORD_SUFFIX
STRICT_SETTING_KEYS = (
    "enabled", "max_guide_edit_distance", "max_ibar_edit_distance",
    "require_resolved_ibar", "reject_ibar_decoupled",
)


def sha256_file(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _manifest_fastq_path(manifest_path, payload, key):
    raw = payload.get(key)
    if not raw:
        return None
    path = Path(raw).expanduser()
    if not path.is_absolute():
        path = manifest_path.parent / path
    return path.resolve()


def warn_if_ibar_unobservable(config, manifest_path, sample_records=10_000):
    """Warn when Step-1a evidence R1s cannot contain a complete iBAR.

    This is diagnostic only. Step 1c still invokes the ordinary Step 3 code,
    which remains authoritative and will not invent a missing iBAR.
    """
    try:
        from scripts.guide_design import enabled
    except ModuleNotFoundError:
        from guide_design import enabled
    if enabled(config):
        return None
    structure = config.get("grna_structure", {}) or {}
    assignment = config.get("guide_assignment", {}) or {}
    ibar_length = int(structure.get("ibar_length", 0))
    if ibar_length <= 0 or not assignment.get("dual_guide_counting_mode", False):
        return None

    guide_lengths = [int(value) for value in structure.get("grna_lengths", [])]
    stems = [
        str(structure.get(key, ""))
        for key in ("fixed_seq_2", "fixed_seq_3")
        if structure.get(key)
    ]
    tso = str(structure.get("fixed_seq_1", ""))
    if not guide_lengths or not stems or not tso:
        return None
    full_ibar_minimum = len(tso) + min(guide_lengths) + min(map(len, stems)) + ibar_length

    payload = json.loads(Path(manifest_path).read_text())
    lengths = []
    evidence_path = _manifest_fastq_path(
        Path(manifest_path), payload, "barcode_evidence"
    )
    if evidence_path is not None and evidence_path.is_file():
        with gzip.open(evidence_path, "rt", newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                sequence = str(row.get("r1_seq", ""))
                quality = str(row.get("r1_qual", ""))
                if not sequence or len(sequence) != len(quality):
                    break
                lengths.append(len(sequence))
                if len(lengths) >= sample_records:
                    break
    if lengths and max(lengths) < full_ibar_minimum:
        message = (
            "WARNING: all sampled GEX-derived gRNA R1 reads are shorter than "
            f"the approximate full-iBAR requirement ({max(lengths)} < "
            f"{full_ibar_minimum} bp). Step 1a removal remains valid, but "
            "ordinary dual-guide Step 3 will generally reject these reads; "
            "no guide-only dual identity will be invented."
        )
        print(message, file=sys.stderr)
        return message
    return None


def output_root(config, namespace):
    root = Path(config["paths"]["output_dir"])
    candidate = Path(namespace).expanduser()
    return candidate if candidate.is_absolute() else root / candidate


def load_barcode_evidence(manifest_path, library):
    manifest_path = Path(manifest_path).expanduser().resolve()
    payload = json.loads(manifest_path.read_text())
    if payload.get("complete") is not True or payload.get("status") != "complete":
        raise ValueError(f"Step 1a manifest is not complete: {manifest_path}")
    if payload.get("schema_version") != 4:
        raise ValueError(
            "Step 1c requires Step 1a manifest schema 4 with corrected "
            "barcode evidence"
        )
    if payload.get("library") != library:
        raise ValueError(
            f"Step 1a manifest library {payload.get('library')!r} does not "
            f"match requested library {library!r}"
        )
    raw = payload.get("barcode_evidence")
    if not raw:
        raise ValueError("Step 1a manifest has no barcode_evidence artifact")
    evidence = Path(raw).expanduser()
    if not evidence.is_absolute():
        evidence = manifest_path.parent / evidence
    evidence = evidence.resolve()
    if not evidence.is_file():
        raise ValueError(f"Step 1a barcode evidence does not exist: {evidence}")
    expected_hash = payload.get("barcode_evidence_sha256")
    observed_hash = sha256_file(evidence)
    if not expected_hash or observed_hash != expected_hash:
        raise ValueError("Step 1a barcode-evidence SHA-256 mismatch")
    expected_rows = int(payload.get("barcode_evidence_rows", -1))
    stat_rows = int(
        (payload.get("statistics", {}) or {}).get(
            "csm_gex_filter_positive_valid_barcode_reads", -2
        )
    )
    if expected_rows < 0 or expected_rows != stat_rows:
        raise ValueError(
            "Step 1a barcode-evidence count does not match valid-positive statistics"
        )
    with gzip.open(evidence, "rt") as handle:
        header = handle.readline().rstrip("\n")
        if header != "read_id\tbc_wells\tbc_bci\tumi\tr1_seq\tr1_qual":
            raise ValueError("Step 1a barcode evidence has an incompatible header")
        observed_rows = sum(1 for line in handle if line.rstrip("\n"))
    if observed_rows != expected_rows:
        raise ValueError(
            f"Step 1a barcode-evidence rows {observed_rows} != {expected_rows}"
        )
    return evidence, payload


def build_commands(script_dir, python, config_path, library, manifest,
                   namespace, n_processes, max_reads=0, chunk_size=100_000):
    if max_reads:
        raise ValueError("Step 1c no longer supports truncating Step 1a evidence")
    barcode_input, evidence_manifest = load_barcode_evidence(manifest, library)
    evidence_rows = int(evidence_manifest["barcode_evidence_rows"])
    # Do not start idle worker processes for the usual ~30-CPM input. Larger
    # projects still scale by one worker per Step-3 chunk, capped by NSLOTS.
    effective_processes = min(
        max(1, int(n_processes)),
        max(1, math.ceil(evidence_rows / max(1, int(chunk_size)))),
    )
    namespace_root = output_root(yaml.safe_load(config_path.read_text()), namespace)
    step3 = [
        python, str(script_dir / "03_match_grna_ibar.py"),
        "--config", str(config_path),
        "--library", library,
        "--barcode-input", str(barcode_input),
        "--output-namespace", namespace,
        "--n_processes", str(effective_processes),
        "--chunk_size", str(chunk_size),
    ]
    return step3, namespace_root, barcode_input, effective_processes


def atomic_json(path, payload):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f".{path.name}.tmp.{os.getpid()}")
    with temporary.open("w") as handle:
        json.dump(payload, handle, indent=2, sort_keys=True)
        handle.write("\n")
        handle.flush()
        os.fsync(handle.fileno())
    os.replace(temporary, path)


def install_strict_match_product(match_output, config, library):
    """Preserve raw Step-3 matches and install a conservative merge product."""
    step1c_cfg = ((config.get("gex_decontamination", {}) or {}).get("step1c", {}) or {})
    strict = step1c_cfg.get("strict_matching", {}) or {}
    if not bool(strict.get("enabled", True)):
        return Path(match_output), None, {"enabled": False}

    raw_path = Path(match_output)
    unfiltered = raw_path.with_name(f"{library}_grna_matches_unfiltered.tsv.gz")
    if unfiltered.exists():
        raise RuntimeError(f"refusing existing Step 1c unfiltered product: {unfiltered}")
    os.replace(raw_path, unfiltered)
    max_guide = int(strict.get("max_guide_edit_distance", 1))
    max_ibar = int(strict.get("max_ibar_edit_distance", 1))
    dual_mode = bool((config.get("guide_assignment", {}) or {}).get("dual_guide_counting_mode", False))
    require_ibar = bool(strict.get("require_resolved_ibar_in_dual_mode", True))
    reject_decoupled = bool(strict.get("reject_ibar_decoupled", True))
    counts = {
        "enabled": True,
        "max_guide_edit_distance": max_guide,
        "max_ibar_edit_distance": max_ibar,
        "require_resolved_ibar": bool(dual_mode and require_ibar),
        "reject_ibar_decoupled": bool(dual_mode and reject_decoupled),
        "input_matches": 0,
        "retained_matches": 0,
        "dropped_guide_distance": 0,
        "dropped_ibar_distance": 0,
        "dropped_unresolved_ibar": 0,
        "dropped_ibar_decoupled": 0,
        "dropped_structure_conflict": 0,
    }
    # Deterministic gzip (no file name, time 0, fixed level), written to a
    # temporary name and renamed on success (B2C section 4.2).
    with gzip.open(unfiltered, "rt", newline="") as source, \
            grna_io.deterministic_gzip_text(raw_path) as destination:
        reader = csv.DictReader(source, delimiter="\t")
        required = {"grna_dist", "ibar_dist", "ibar_seq_corrected"}
        if dual_mode and reject_decoupled:
            required.add("ibar_decoupled")
        missing = required - set(reader.fieldnames or ())
        if missing:
            raise RuntimeError(f"ordinary Step 3 output lacks strict-match fields: {sorted(missing)}")
        writer = csv.DictWriter(
            destination,
            fieldnames=reader.fieldnames,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        for row in reader:
            counts["input_matches"] += 1
            if row.get('structure_status', 'concordant') != 'concordant':
                counts['dropped_structure_conflict'] += 1
                continue
            guide_distance = int(row["grna_dist"])
            if row.get('match_type') == 'relaxed_structure':
                detail = json.loads(row.get('structure_correction') or '{}')
                observed, corrected = row.get('grna_seq', ''), row.get('grna_seq_corrected', '')
                if detail.get('retained_edits') != 0 or not observed or not corrected.endswith(observed) or len(corrected)-len(observed) != guide_distance:
                    raise ValueError('Invalid relaxed spacer correction in Step 1c evidence')
                guide_distance = 0  # Accepted structural loss is not a retained-sequence mismatch.
            ibar_distance = int(row["ibar_dist"])
            resolved_ibar = str(row.get("ibar_seq_corrected", "")).strip()
            ibar_decoupled = str(row.get("ibar_decoupled", "")).strip().lower() in {
                "1", "true", "yes",
            }
            if guide_distance < 0 or guide_distance > max_guide:
                counts["dropped_guide_distance"] += 1
                continue
            absent_by_design = row.get('ibar_status') == 'absent_by_design' and row.get('structure_status') == 'concordant'
            if dual_mode and require_ibar and not resolved_ibar and not absent_by_design:
                counts["dropped_unresolved_ibar"] += 1
                continue
            if dual_mode and reject_decoupled and ibar_decoupled:
                counts["dropped_ibar_decoupled"] += 1
                continue
            if resolved_ibar and (ibar_distance < 0 or ibar_distance > max_ibar):
                counts["dropped_ibar_distance"] += 1
                continue
            writer.writerow(row)
            counts["retained_matches"] += 1
    return raw_path, unfiltered, counts


def step_record_path(match_output, library):
    """The per-library gRNA-arm step record beside a Step 1c match file."""
    return grna_io.match_record_path(match_output, library)


def read_step3_record(match_output, library):
    """Read and verify the record Step 3 wrote for its raw match file.

    Raises RuntimeError when the record is missing, is not for this library,
    or no longer matches its outputs.
    """
    path = step_record_path(match_output, library)
    problems = grna_io.verify_step_record(path)
    if problems:
        raise RuntimeError(
            f"Step 3 step record for {library} is missing or does not match its outputs "
            f"({path}): " + "; ".join(problems)
        )
    record = grna_io.read_step_record(path)
    body = record["body"]
    if body.get("step") != "step3" or body.get("library") != library:
        raise RuntimeError(
            f"{path} is not the Step 3 record of library {library} "
            f"(step {body.get('step')!r}, library {body.get('library')!r})"
        )
    if "matches" not in body.get("outputs", {}):
        raise RuntimeError(f"Step 3 step record {path} lists no match file")
    return record


def write_step1c_record(match_output, unfiltered_match_output, strict_statistics,
                        library, manifest, step3_record):
    """Write the Step 1c record for its match files (B2C section 4.2); call it last.

    The record keeps Step 3's settings (`compat`, reference fingerprint,
    matching settings) and inputs (the stamp of the Step 1a barcode evidence),
    adds the strict-matching settings and the Step 1a manifest, and lists the
    installed match file, the unfiltered Step 3 match file and Step 3's other
    outputs with their hashes.
    """
    path = step_record_path(match_output, library)
    body = step3_record["body"]
    strict_settings = {
        key: strict_statistics[key] for key in STRICT_SETTING_KEYS if key in strict_statistics
    }
    strict_counts = {
        key: value for key, value in strict_statistics.items() if key not in STRICT_SETTING_KEYS
    }
    settings = dict(body["settings"])
    settings["step1c_strict_matching"] = strict_settings
    inputs = dict(body["inputs"])
    inputs["step1a_manifest"] = {
        "path": str(Path(manifest).resolve()),
        "file_sha256": sha256_file(manifest),
    }
    outputs = {"matches": Path(match_output)}
    if unfiltered_match_output is not None:
        outputs["matches_unfiltered"] = Path(unfiltered_match_output)
    for name, stamp in body.get("outputs", {}).items():
        if name == "matches":
            continue
        stored = Path(stamp["path"])
        outputs[name] = stored if stored.is_absolute() else path.parent / stored
    extra = {
        "step3_record_sha256": step3_record["record_sha256"],
        "step3_extra": body.get("extra", {}),
        "strict_matching_counts": strict_counts,
    }
    return grna_io.write_step_record(
        path, step="step1c", library=library, settings=settings,
        inputs=inputs, outputs=outputs, extra=extra,
    )


def main():
    parser = argparse.ArgumentParser(
        description="Step 1c: conservatively identify guides in Step 1a evidence"
    )
    parser.add_argument("--config", required=True)
    parser.add_argument("--library", required=True)
    parser.add_argument("--input-manifest", required=True)
    parser.add_argument("--output-namespace", default=None)
    parser.add_argument("--n_processes", type=int, default=None)
    parser.add_argument("--max_reads", type=int, default=0)
    parser.add_argument("--chunk_size", type=int, default=100_000)
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()

    config_path = Path(args.config).expanduser().resolve()
    manifest = Path(args.input_manifest).expanduser().resolve()
    with config_path.open() as handle:
        config = yaml.safe_load(handle)
    if args.output_namespace is None:
        args.output_namespace = (config.get('gex_decontamination', {}).get('step1c', {}) or {}).get('output_namespace', 'gex_grna_identity')
    configured_libraries = {
        row["sublibrary_name"] for row in config.get("libraries", [])
    }
    if args.library not in configured_libraries:
        parser.error(f"library {args.library!r} is not present in the config")
    if not manifest.is_file():
        parser.error(f"input manifest does not exist: {manifest}")

    n_processes = args.n_processes or config["barcode_extraction"].get(
        "n_processes", 1
    )
    script_dir = Path(__file__).resolve().parent
    commands = build_commands(
        script_dir, sys.executable, config_path, args.library, manifest,
        args.output_namespace, n_processes, args.max_reads, args.chunk_size,
    )
    step3, namespace_root, barcode_input, effective_processes = commands
    completion_path = (
        namespace_root / "manifests" / f"{args.library}.step1c.complete.json"
    )

    if args.dry_run:
        print(" ".join(step3))
        return

    print(f"Step 1c source library: {args.library}")
    print(f"Step 1a evidence manifest: {manifest}")
    print(
        f"Step 1c workers: {effective_processes} effective "
        f"({n_processes} scheduler slots available)"
    )
    warn_if_ibar_unobservable(config, manifest)
    recovery = config.get('grna_recovery', {}) or {}
    shared_relaxed = config.get('grna_structure', {}).get('relaxed_structure', False) is not False
    if shared_relaxed:
        shared = Path(config['paths']['output_dir']) / 'grna_matches/relaxed_structure.json'
        if not shared.is_file():
            raise ValueError('Run shared Step 3 preflight before Step 1c')
    elif recovery.get('mode', 'off') not in ('off', False) and not recovery.get('resolved_contract'):
        frozen = Path(config['paths']['output_dir']) / 'grna_matches' / f'{args.library}_recovery.json'
        if not frozen.is_file():
            raise ValueError('Run dedicated-gRNA recovery preflight first; Step 1c must reuse its frozen policy')
        import copy
        effective_config = copy.deepcopy(config)
        frozen_metadata = json.loads(frozen.read_text())
        unavailable = str(frozen_metadata.get('status', '')).startswith('unavailable_')
        if unavailable:
            effective_config['grna_recovery']['mode'] = 'off'
            print(f"Step 1c recovery unavailable: {frozen_metadata['status']}; retaining baseline parsing")
        else:
            effective_config['grna_recovery']['resolved_contract'] = str(frozen)
        design_path = (effective_config.get('guide_design') or {}).get('resolved_contract')
        if design_path and not Path(design_path).expanduser().is_absolute():
            effective_config['guide_design']['resolved_contract'] = str(config_path.parent / design_path)
        effective_path = namespace_root / 'configs' / f'{args.library}_recovery.yaml'
        effective_path.parent.mkdir(parents=True, exist_ok=True)
        effective_path.write_text(yaml.safe_dump(effective_config, sort_keys=False))
        step3[step3.index('--config') + 1] = str(effective_path)
    # A prior interrupted attempt can have products without a completion marker.
    # Preserve those as well before rebuilding under the current config hash.
    try:
        from scripts.grna_restart import archive_step1c
    except ModuleNotFoundError:
        from grna_restart import archive_step1c
    match_output = (
        namespace_root / "grna_matches" / f"{args.library}_grna_matches.tsv.gz"
    )
    # Remove first, write last: no record certifies a partial rebuild.
    grna_io.remove_step_record(step_record_path(match_output, args.library))
    archive_step1c(namespace_root, args.library)
    subprocess.run(step3, check=True)

    barcode_output = barcode_input
    missing = [path for path in (barcode_output, match_output) if not path.is_file()]
    if missing:
        raise RuntimeError(
            "Step 1c child commands returned successfully but outputs are missing: "
            + ", ".join(str(path) for path in missing)
        )
    step3_record = read_step3_record(match_output, args.library)
    grna_io.remove_step_record(step_record_path(match_output, args.library))
    match_output, unfiltered_match_output, strict_statistics = install_strict_match_product(
        match_output, config, args.library
    )

    if shared_relaxed:
        try:
            from scripts.relaxed_structure import write_completion
        except ModuleNotFoundError:
            from relaxed_structure import write_completion
        write_completion(match_output, args.library, json.loads(shared.read_text()))
    step3_stats_path = (
        namespace_root / "grna_matches" / f"{args.library}_matching_stats.yaml"
    )
    statistics = {}
    for stage, stats_path in (("step3", step3_stats_path),):
        if stats_path.is_file():
            with stats_path.open() as handle:
                stage_stats = yaml.safe_load(handle) or {}
            statistics[stage] = stage_stats.get(args.library, stage_stats)

    completion = {
        "schema_version": 2,
        "status": "complete",
        "complete": True,
        "source": "gex_step1a_corrected_barcode_evidence",
        "source_library": args.library,
        "step1a_manifest": str(manifest),
        "config": str(config_path),
        "config_sha256": sha256_file(config_path),
        "step1a_manifest_sha256": sha256_file(manifest),
        "output_namespace": str(namespace_root.resolve()),
        "barcode_output": str(barcode_output.resolve()),
        "barcode_output_sha256": sha256_file(barcode_output),
        "barcode_evidence_rows": int(
            json.loads(manifest.read_text())["barcode_evidence_rows"]
        ),
        "scheduler_slots": int(n_processes),
        "effective_workers": int(effective_processes),
        "match_output": str(match_output.resolve()),
        "match_output_sha256": sha256_file(match_output),
        "match_output_size_bytes": match_output.stat().st_size,
        "unfiltered_match_output": (
            str(unfiltered_match_output.resolve())
            if unfiltered_match_output is not None
            else None
        ),
        "unfiltered_match_output_sha256": (
            sha256_file(unfiltered_match_output)
            if unfiltered_match_output is not None
            else None
        ),
        "strict_matching": strict_statistics,
        "step3_stats": str(step3_stats_path.resolve()),
        "statistics": statistics,
        "completed_at": datetime.now(timezone.utc).isoformat(),
    }
    atomic_json(completion_path, completion)
    print(f"Step 1c completion manifest: {completion_path}")
    record_path = step_record_path(match_output, args.library)
    write_step1c_record(match_output, unfiltered_match_output, strict_statistics,
                        args.library, manifest, step3_record)
    print(f"Step 1c step record: {record_path}")


if __name__ == "__main__":
    main()
