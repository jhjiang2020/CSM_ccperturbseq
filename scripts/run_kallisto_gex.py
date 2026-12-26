#!/usr/bin/env python3
"""Step 1a native kallisto counting (DESIGN.md sections 7.3-7.6).

Pseudoaligns the survivor FASTQ `process/barcode_head.fastq.gz` with
`kallisto bus`, counts molecules with the shared counter and publishes the
products through the run context (`gex_run_context`): sample masks, well
labels, thresholds and the native cell call. No vendor code is imported.
"""

from __future__ import annotations

import argparse
import json
import subprocess
import tempfile
import time
from pathlib import Path

try:
    from scripts.gex_alignment import (SCHEMA, atomic_json, backend_options, gene_cap, load_reference,
                                       resolve_path, settings_identity, sha256_file,
                                       star_reference_identity, tool_executable)
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.gex_alignment"):
        raise
    from gex_alignment import (SCHEMA, atomic_json, backend_options, gene_cap, load_reference,
                               resolve_path, settings_identity, sha256_file,
                               star_reference_identity, tool_executable)
try:
    from scripts.kallisto_umi import (umi_policy, prepare_fastqs,
                                      read_equivalence_classes, spool_bus)
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.kallisto_umi"):
        raise
    from kallisto_umi import (umi_policy, prepare_fastqs,
                              read_equivalence_classes, spool_bus)
# Re-export the helper API for existing callers.
try:
    from scripts.gex_counting import (TSCP_ASSIGNMENT_NAME, count_evidence, read_features,
                                      matrix_from_database, whole_molecule_totals,
                                      publish_samples, write_product)
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.gex_counting"):
        raise
    from gex_counting import (TSCP_ASSIGNMENT_NAME, count_evidence, read_features,
                              matrix_from_database, whole_molecule_totals,
                              publish_samples, write_product)
try:
    from scripts.gex_runtime import preprocessing_hashes, run_counting as run_library, seal
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.gex_runtime"):
        raise
    from gex_runtime import preprocessing_hashes, run_counting as run_library, seal
try:
    import scripts.gex_stats as gex_stats
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.gex_stats"):
        raise
    import gex_stats
try:
    import scripts.pipeline_config as pipeline_config
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.pipeline_config"):
        raise
    import pipeline_config


def count_native(bus_path, transcript_path, ec_path, reference, gene_features,
                 lookup, bc_len, umi_len, database, assignment_path, options,
                 *, min_reads=1, kernel=None, mutation_function=None, threads=1, diagnostics=None,
                 release_inputs=False):
    """Adapt native BUS evidence to the shared molecule counter.

    ``release_inputs=True``: ``lookup`` (and the equivalence classes read here)
    are emptied before the matrix build; see ``gex_counting.count_evidence``.
    """
    started = time.perf_counter()
    tx_features = read_features(reference, transcript_path)
    classes = read_equivalence_classes(ec_path, len(tx_features))
    reference_seconds = time.perf_counter() - started
    started = time.perf_counter()
    connection, aligned_reads = spool_bus(bus_path, database, lookup, classes, bc_len, umi_len)
    return count_evidence(connection, classes, tx_features, gene_features, lookup,
                          database, assignment_path, options, aligned_reads=aligned_reads,
                          min_reads=min_reads, kernel=kernel, mutation_function=mutation_function,
                          threads=threads, diagnostics=diagnostics, reference_seconds=reference_seconds,
                          spool_seconds=time.perf_counter() - started, release_inputs=release_inputs)


def remove_scratch_files(scratch, paths, protected=()):
    """Delete files this step wrote into its own scratch directory; return the bytes freed.

    Used for the uncompressed kallisto input FASTQs once ``kallisto bus`` has
    succeeded. Every path must be an existing regular file directly inside
    ``scratch``, not a symbolic link, not hard-linked elsewhere and not one of
    ``protected`` (the step's inputs); otherwise nothing is deleted and
    ``ValueError`` is raised.
    """
    scratch = Path(scratch).resolve(strict=True)
    protected = {Path(path).resolve() for path in protected}
    targets = []
    for path in map(Path, paths):
        refused = (path.is_symlink() or not path.is_file() or path.resolve().parent != scratch
                   or path.resolve() in protected or path.stat().st_nlink != 1)
        if refused:
            raise ValueError(f"refusing to delete {path}: not a file this step wrote to its scratch "
                             f"directory {scratch}")
        targets.append(path.resolve())
    freed = 0
    for path in targets:
        freed += path.stat().st_size
        path.unlink()
    return freed


def survivor_fastq(process):
    """``process/barcode_head.fastq.gz`` (or an uncompressed copy)."""
    for name in ("barcode_head.fastq.gz", "barcode_head.fastq"):
        if (Path(process) / name).is_file():
            return Path(process) / name
    raise FileNotFoundError(f"{Path(process) / 'barcode_head.fastq.gz'} is missing; run Step 1a "
                            "preprocessing before kallisto counting")


def run_counting(context, config, config_path, library, threads):
    """Count one library with kallisto (``gex_runtime.run_counting`` callback)."""
    started = time.perf_counter()
    timings = {}
    options = backend_options(config)
    options["executable"] = tool_executable(options["executable"], config_path)
    reference = resolve_path(options["reference_dir"], config_path)
    reference_manifest = load_reference(reference)
    root = Path(context.out_dir)
    process = context.process_dir
    source = survivor_fastq(process)
    before = preprocessing_hashes(process)
    version = subprocess.check_output([options["executable"], "version"], text=True).strip()
    kallisto_dir = process / "kallisto"
    kallisto_dir.mkdir(exist_ok=True)
    # Never consume stale BUS files after a failed subprocess.
    with tempfile.TemporaryDirectory(prefix="csm-kallisto-") as tmp:
        tmp = Path(tmp)
        before_prepare = time.perf_counter()
        lookup, bc_len, umi_len, preparation = prepare_fastqs(
            source, tmp / "cdna.fastq", tmp / "tags.fastq"
        )
        timings["input_format_seconds"] = time.perf_counter() - before_prepare
        command = [options["executable"], "bus", "-i", str(reference / "index.idx"),
                   "-o", str(tmp / "bus"), "-x", f"1,0,{bc_len}:1,{bc_len},{bc_len + umi_len}:0,0,0",
                   "-t", str(threads)]
        strand_flag = {"forward": "--fr-stranded", "reverse": "--rf-stranded", "unstranded": "--unstranded"}
        command += [strand_flag[options["strand"]], str(tmp / "cdna.fastq"), str(tmp / "tags.fastq")]
        with (kallisto_dir / "alignment.log").open("w") as log:
            before_alignment = time.perf_counter()
            subprocess.run(command, check=True, stdout=log, stderr=subprocess.STDOUT)
        timings["alignment_seconds"] = time.perf_counter() - before_alignment
        # The uncompressed inputs are not read again; free node scratch before counting.
        remove_scratch_files(tmp, (tmp / "cdna.fastq", tmp / "tags.fastq"), protected=(source,))
        native = tmp / "bus"
        before_count = time.perf_counter()
        count_execution = {}
        matrices = count_native(
            native / "output.bus", native / "transcripts.txt", native / "matrix.ec", reference,
            context.reference.all_genes, lookup, bc_len, umi_len,
            tmp / "counts.sqlite", process / TSCP_ASSIGNMENT_NAME, options,
            min_reads=context.thresholds.min_reads_per_molecule,
            threads=min(threads, options.get("count_threads", 0) or threads), diagnostics=count_execution,
            release_inputs=True,  # lookup is not read after counting
        )
        timings["umi_count_seconds"] = time.perf_counter() - before_count
        if matrices[-1]["pseudoaligned_reads"] > preparation["submitted_reads"]:
            raise ValueError("BUS read count exceeds submitted input count")
        # Small native artifacts retain EC membership and mapping diagnostics.
        for name in ("transcripts.txt", "matrix.ec", "run_info.json"):
            if (native / name).exists():
                (kallisto_dir / name).write_bytes((native / name).read_bytes())
    # Keep the common molecule counters usable without inventing STAR mapping
    # uniqueness or alignment-coordinate statistics for pseudoalignments.
    gex_stats.update_pre_align_stats(str(process), {
        "reads_map_transcriptome": int(matrices[-1]["assigned_read_support"]),
        "number_of_tscp": int(matrices[-1]["molecules"]),
        "reads_pseudoalign_input": int(preparation["submitted_reads"]),
        "reads_pseudoaligned": int(matrices[-1]["pseudoaligned_reads"]),
        "reads_multigene_excluded": int(matrices[-1]["discarded_multigene_reads"]),
    })
    kallisto_reference = sha256_file(reference / "reference.json")
    provenance = {
        "backend": "kallisto", "kallisto_version": version,
        "umi_correction": options["umi_correction"], "umi_policy": umi_policy(options["umi_correction"]),
        "gene_assignment": options["gene_assignment"], "transcript_assignment": options["transcript_assignment"],
        "output_level": options["output_level"], "reference_sha256": kallisto_reference,
        "reference_workflow": reference_manifest["workflow"], "matrix_units": "UMI_molecules",
        "cell_umi_total_policy": "whole_molecule_totals_v1",
        "fractional_gene_counts": options["gene_assignment"] == "fractional",
    }
    if gene_cap(options):
        # Recorded only while the cap is in force: an uncapped run keeps today's bytes.
        provenance["max_genes_per_molecule"] = gene_cap(options)
    before_publish = time.perf_counter()
    publish_samples(context, root, matrices, options, provenance)
    timings["publish_seconds"] = time.perf_counter() - before_publish
    timings["count_callback_seconds"] = time.perf_counter() - started
    qc_path = process / "kallisto_qc.json"
    qc = json.loads(qc_path.read_text())
    qc["timing"] = timings
    qc["counting_execution"] = count_execution
    atomic_json(qc_path, qc)
    atomic_json(kallisto_dir / "input.json", dict(preparation, survivor_fastq_sha256=sha256_file(source),
                                                 command=command, **provenance))
    atomic_json(process / "kallisto.pending.json", {
        "schema_version": SCHEMA, "backend": "kallisto", "library": library,
        "settings_sha256": settings_identity(config, config_path, library),
        "reference_sha256": star_reference_identity(config, config_path),
        "kallisto_reference_sha256": kallisto_reference,
        "preprocessing_before": before, "provenance": provenance,
    })
    return True


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True)
    parser.add_argument("--library", required=True)
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("--threads must be positive")
    config_path = Path(args.config).resolve()
    config = pipeline_config.load_config(config_path)
    if backend_options(config)["backend"] != "kallisto":
        parser.error("gex_alignment.backend must be kallisto")
    run_library(config, config_path, args.library, args.threads, run_counting)


if __name__ == "__main__":
    main()
