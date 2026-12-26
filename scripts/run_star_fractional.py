#!/usr/bin/env python3
"""STAR counting adapter of the shared molecule counter (DESIGN.md section 7.3).

Input is the name-sorted BAM `process/barcode_headAligned_sorted.bam` written
by `gex_star.py`. Two modes over the shared counter:

* ``unique`` (default): a read is counted iff it has exactly one mapped record,
  primary, MAPQ 255 (and NH = 1 when the tag is present). It is assigned to a
  same-strand gene whose span contains the aligned span (introns count),
  candidates in stored bin-list order (`GexReference.ordered_candidates`).
  Several containing genes are resolved by
  ``4*(protein_coding) + 2*(name without "." or "-") + 1*(exonic fraction > 0.5)``,
  first maximum wins; the exonic fraction is computed only for several
  candidates. Reads with no containing gene are not counted. UMIs collapse per
  (cell, gene, effective barcode-index triple), so the poly(T) and
  random-hexamer barcodes of one well are separate UMI namespaces.
* ``fractional``: every containing gene of every alignment of a read within
  ``star.max_multimaps`` loci forms its compatibility set (unchanged rule;
  the NH-completeness check applies to this mode only).

Parse's chunk-boundary read drops, its off-by-one ``number_of_tscp`` and its
misaligned ``rt_type`` column are not reproduced.
"""
from __future__ import annotations

import argparse
import itertools
import json
import os
import shutil
import sqlite3
import tempfile
import time
from collections import Counter
from pathlib import Path

import pysam

try:
    from scripts.gex_alignment import (SCHEMA, atomic_json, backend_options, resolve_path,
                                       settings_identity, sha256_file, star_reference_identity)
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.gex_alignment"):
        raise
    from gex_alignment import (SCHEMA, atomic_json, backend_options, resolve_path,
                               settings_identity, sha256_file, star_reference_identity)
try:
    from scripts.gex_counting import TSCP_ASSIGNMENT_NAME, count_evidence, publish_samples
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.gex_counting"):
        raise
    from gex_counting import TSCP_ASSIGNMENT_NAME, count_evidence, publish_samples
try:
    from scripts.gex_runtime import preprocessing_hashes, run_counting as run_library
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.gex_runtime"):
        raise
    from gex_runtime import preprocessing_hashes, run_counting as run_library
try:
    from scripts.kallisto_umi import umi_policy
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.kallisto_umi"):
        raise
    from kallisto_umi import umi_policy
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


SORTED_BAM = "barcode_headAligned_sorted.bam"
ALIGNMENT_RECORD = "star_alignment.json"
UNIQUE_MAPQ = 255
UNIQUE_POLICY = "parse_stranded_gene_span_best_gene_v1"
FRACTIONAL_POLICY = "parse_stranded_gene_span_all_candidates_v1"
SPOOL_BATCH = 100_000


def candidate_genes(read, gene_info):
    """Retain every gene satisfying Parse's strand and containment geometry."""
    positions = read.get_reference_positions()
    if not positions:
        return set()
    step = gene_info["gtf_dict_stepsize"]
    strand = "-" if read.is_reverse else "+"
    key = f"{read.reference_name}:{positions[0] // step * step}:{strand}"
    return {gene for gene in gene_info["gene_bins"].get(key, ())
            if gene_info["gene_starts"][gene] <= positions[0]
            and positions[-1] <= gene_info["gene_ends"][gene]}


def gene_names(reference):
    """``{gene_id: name}`` with quotes stripped; the id stands in for an empty name."""
    table = reference.all_genes
    return {gene: (str(name).strip('"') or gene) for gene, name in zip(table["gene_id"], table["gene_name"])}


def gene_score(reference, names, gene, read):
    """``4*protein_coding + 2*(name without "." or "-") + 1*(exonic fraction > 0.5)``."""
    name = names[gene]
    score = 4 * (reference.gene_biotype.get(gene) == "protein_coding")
    score += 2 * ("." not in name and "-" not in name)
    score += 1 * (reference.exonic_fraction(gene, read.get_blocks()) > 0.5)
    return score


def best_gene(reference, names, read):
    """The single gene of a uniquely mapped record (DESIGN.md 7.3).

    Returns ``(gene or None, number of containing genes)``. Candidates come in
    stored bin-list order and the first maximum of `gene_score` wins; the
    exonic fraction is computed only when there is more than one candidate.
    """
    if read.reference_end is None:
        return None, 0
    strand = "-" if read.is_reverse else "+"
    candidates = reference.ordered_candidates(read.reference_name, strand, read.reference_start,
                                              read.reference_end - 1)
    if len(candidates) <= 1:
        return (candidates[0] if candidates else None), len(candidates)
    best, best_score = None, -1
    for gene in candidates:
        score = gene_score(reference, names, gene, read)
        if score > best_score:  # strict: the first maximum wins
            best, best_score = gene, score
    return best, len(candidates)


def _identity(qname):
    parts = qname.split("__")
    if len(parts) < 6:
        raise ValueError(f"Malformed barcode_head read name {qname!r}")
    wells, primer, bcis, barcode_parts, umi = parts[:5]
    if any(len(value.split("_")) != 3 for value in (wells, bcis, barcode_parts)):
        raise ValueError(f"Malformed barcode identity in read name {qname!r}")
    return wells, primer, bcis, barcode_parts, umi


def _open_spool(database):
    connection = sqlite3.connect(database)
    connection.execute("PRAGMA journal_mode=OFF")
    connection.execute("PRAGMA synchronous=OFF")
    connection.execute("PRAGMA temp_store=FILE")
    connection.execute("CREATE TABLE reads (barcode TEXT, umi TEXT, ec INTEGER, n INTEGER)")
    return connection


def _check_header(bam):
    if bam.header.to_dict().get("HD", {}).get("SO") != "queryname":
        raise ValueError("STAR counting requires a queryname-sorted BAM (samtools sort -n)")


def _groups(bam):
    for qname, records in itertools.groupby(bam, key=lambda read: read.query_name):
        records = list(records)
        if "__OH_" not in qname:
            raise ValueError("STAR counting requires read names carrying the original header (__OH_)")
        if any(read.is_paired or read.is_supplementary for read in records):
            raise ValueError("Expected single-end cDNA alignments without supplementary records")
        primary = [read for read in records if not read.is_secondary]
        if len(primary) != 1:
            raise ValueError("BAM lacks one primary record per original read; check duplicate QNAMEs")
        yield qname, records


class _Spooler:
    """Insert rows, aggregating adjacent records with the same (barcode, UMI, class)."""

    def __init__(self, connection):
        self.connection = connection
        self.batch = []
        self.last = None

    def add(self, barcode, umi, ec):
        key = (barcode, umi, ec)
        if self.last is not None and tuple(self.last[:3]) == key:
            self.last[3] += 1
            return
        self._push()
        self.last = [barcode, umi, ec, 1]

    def _push(self):
        if self.last is not None:
            self.batch.append(tuple(self.last))
            self.last = None
        if len(self.batch) >= SPOOL_BATCH:
            self.connection.executemany("INSERT INTO reads VALUES (?,?,?,?)", self.batch)
            self.batch.clear()

    def finish(self):
        self._push()
        self.connection.executemany("INSERT INTO reads VALUES (?,?,?,?)", self.batch)
        self.batch.clear()
        self.connection.execute("CREATE INDEX reads_order ON reads(barcode,umi,ec)")
        self.connection.commit()


def _register(lookup, barcode, identity):
    if barcode in lookup and lookup[barcode] != identity:
        raise ValueError("One corrected barcode maps to conflicting barcode identities")
    lookup[barcode] = identity


def _gene_features(gene_info):
    features = gene_info["all_genes"].reset_index(drop=True).copy()
    # Synthetic gene-level compatibility targets stay internal. They never
    # become transcript output; no isoform identity can be inferred here.
    features["transcript_id"] = features["gene_id"]
    features["feature_type"] = "gene"
    return features


def spool_bam_unique(path, database, reference, *, gene_contigs=None):
    """Spool the uniquely mapped, gene-assigned reads of a name-sorted BAM.

    ``reference`` is a ``gex_reference.GexReference``. Returns the open spool,
    the single-gene classes, the synthetic features, the barcode lookup and the
    read statistics (`input_reads`, `mapped_reads`, `non_unique_reads`,
    `nongenic_reads`, `multi_candidate_reads`, `gene_assigned_reads`,
    `mapped_reads_on_gene_contigs`).
    """
    connection = _open_spool(database)
    lookup, classes = {}, {}
    features = _gene_features(reference)
    gene_index = {gene: index for index, gene in enumerate(features["gene_id"])}
    contigs = set(reference.gene_chrom.values()) if gene_contigs is None else set(gene_contigs)
    names = gene_names(reference)
    stats = Counter(input_reads=0, mapped_reads=0, non_unique_reads=0, nongenic_reads=0,
                    multi_candidate_reads=0, gene_assigned_reads=0, mapped_reads_on_gene_contigs=0)
    spooler = _Spooler(connection)
    try:
        with pysam.AlignmentFile(path, "rb", check_sq=False) as bam:
            _check_header(bam)
            for qname, records in _groups(bam):
                stats["input_reads"] += 1
                mapped = [read for read in records if not read.is_unmapped]
                if not mapped:
                    continue
                stats["mapped_reads"] += 1
                stats["mapped_reads_on_gene_contigs"] += mapped[0].reference_name in contigs
                read = mapped[0]
                if (len(mapped) != 1 or read.is_secondary or read.mapping_quality != UNIQUE_MAPQ
                        or (read.has_tag("NH") and read.get_tag("NH") != 1)):
                    stats["non_unique_reads"] += 1
                    continue
                gene, n_candidates = best_gene(reference, names, read)
                if gene is None:
                    stats["nongenic_reads"] += 1
                    continue
                stats["multi_candidate_reads"] += n_candidates > 1
                wells, primer, bcis, barcode_parts, umi = _identity(qname)
                barcode = barcode_parts.replace("_", "")
                _register(lookup, barcode, (wells, bcis, primer, barcode_parts))
                ec = gene_index[gene]
                classes.setdefault(ec, (ec,))
                spooler.add(barcode, umi, ec)
                stats["gene_assigned_reads"] += 1
        spooler.finish()
    except BaseException:
        connection.close()
        raise
    return connection, classes, features, lookup, dict(stats)


def spool_bam(path, database, gene_info, *, max_multimaps=3, gene_contigs=None):
    """Fractional mode: one read contributes one compatibility record.

    NH and primary-record checks reject BAMs missing alternative alignments.
    Unique original read identifiers are required to distinguish PCR reads from
    multiple alignments of the same read. No BAM index or full-file RAM load.
    """
    connection = _open_spool(database)
    lookup, classes, class_ids = {}, {}, {}
    features = _gene_features(gene_info)
    gene_index = {gene: index for index, gene in enumerate(features["gene_id"])}
    stats = Counter(input_reads=0, mapped_reads=0, gene_compatible_reads=0,
                    invalid_umi_reads=0, nongenic_reads=0, over_multimap_limit_reads=0,
                    mapped_reads_on_gene_contigs=0)
    spooler = _Spooler(connection)
    try:
        with pysam.AlignmentFile(path, "rb", check_sq=False) as bam:
            _check_header(bam)
            for qname, records in _groups(bam):
                stats["input_reads"] += 1
                mapped = [read for read in records if not read.is_unmapped]
                if not mapped:
                    continue
                nh = {read.get_tag("NH") if read.has_tag("NH") else None for read in mapped}
                if nh != {len(mapped)}:
                    raise ValueError("Incomplete STAR alignment set (NH mismatch); use the complete name-sorted BAM")
                stats["mapped_reads"] += 1
                if gene_contigs is not None:
                    primary = next(read for read in mapped if not read.is_secondary)
                    stats["mapped_reads_on_gene_contigs"] += primary.reference_name in gene_contigs
                if len(mapped) > max_multimaps:
                    stats["over_multimap_limit_reads"] += 1
                    continue
                # STAR MAPQ 3/1/0 denotes multi-mapping, not bad alignment.
                # NH completeness replaces the unique-only MAPQ 255 gate.
                genes = set().union(*(candidate_genes(read, gene_info) for read in mapped))
                if not genes:
                    stats["nongenic_reads"] += 1
                    continue
                if genes.difference(gene_index):
                    raise ValueError("STAR annotation gene absent from the reference gene table")
                wells, primer, bcis, barcode_parts, umi = _identity(qname)
                # Match BUS representability for harmonized UMI evidence.
                if not umi or any(base not in "ACGT" for base in umi):
                    stats["invalid_umi_reads"] += 1
                    continue
                barcode = barcode_parts.replace("_", "")
                _register(lookup, barcode, (wells, bcis, primer, barcode_parts))
                targets = tuple(sorted(gene_index[gene] for gene in genes))
                if targets not in class_ids:
                    class_ids[targets] = len(classes)
                    classes[class_ids[targets]] = targets
                spooler.add(barcode, umi, class_ids[targets])
                stats["gene_compatible_reads"] += 1
        spooler.finish()
    except BaseException:
        connection.close()
        raise
    return connection, classes, features, lookup, dict(stats)


def scratch_directory(config, config_path, required_bytes):
    """``paths.scratch_dir`` (default ``$TMPDIR``) after a free-space check."""
    configured = (config.get("paths") or {}).get("scratch_dir")
    if configured:
        directory, key = resolve_path(configured, config_path), "paths.scratch_dir"
    else:
        directory, key = Path(os.environ.get("TMPDIR") or tempfile.gettempdir()), "$TMPDIR (paths.scratch_dir unset)"
    if not directory.is_dir():
        raise ValueError(f"scratch directory {directory} ({key}) does not exist")
    free = shutil.disk_usage(directory).free
    if free < required_bytes:
        raise ValueError(
            f"scratch directory {directory} ({key}) has {free / 1e9:.1f} GB free; the read spool "
            f"needs about {required_bytes / 1e9:.1f} GB. Set paths.scratch_dir to a larger disk")
    return directory


def check_contig_fraction(stats, auto_detect):
    """Check B6 again at counting: mapped reads on contigs of the gene table.

    Error below ``auto_detect.min_contig_fraction``, warning below
    ``auto_detect.warn_contig_fraction`` (DESIGN.md 18.2 item 1); the STAR
    driver's record names the contigs outside the gene table.
    """
    mapped = stats.get("mapped_reads", 0)
    on_genes = stats.get("mapped_reads_on_gene_contigs", 0)
    fraction = on_genes / mapped if mapped else 1.0
    level, warn = auto_detect["min_contig_fraction"], auto_detect["warn_contig_fraction"]
    status = "error" if fraction < level else "warn" if fraction < warn else "ok"
    result = {"id": "B6_gene_contigs", "observed": fraction, "threshold": [level, warn],
              "status": status}
    if status == "error":
        raise ValueError(
            f"check B6: only {fraction:.3f} of mapped reads lie on contigs of the gene table "
            f"(auto_detect.min_contig_fraction {level:g}); paths.genome_dir and the STAR index "
            "do not belong together")
    if status == "warn":
        print(f"[run_star_fractional] warning: check B6: {fraction:.4f} of mapped reads lie on "
              f"contigs of the gene table (auto_detect.warn_contig_fraction {warn:g}); reads on "
              "contigs without genes are commonly rRNA on unplaced scaffolds, see the rRNA QC")
    return result


def check_alignment_record(process, bam):
    """Check B6 at counting: the STAR driver finished and its checks passed.

    ``process/star_alignment.json`` is written by ``gex_star.py`` only after
    the sorted BAM passed ``samtools quickcheck`` and was renamed into place.
    Refuses a missing record, a record with any check in status error, and a
    BAM whose name or size differs from the record. Returns the record.
    """
    path = Path(process) / ALIGNMENT_RECORD
    rerun = "rerun the STAR driver (scripts/gex_star.py) for this library"
    if not path.is_file():
        raise ValueError(f"{path} is missing: the STAR driver did not finish for {bam}; {rerun}")
    try:
        record = json.loads(path.read_text())
    except ValueError as error:
        raise ValueError(f"{path} is unreadable ({error}); {rerun}") from None
    failed = [check.get("id") for check in record.get("checks", []) if check.get("status") == "error"]
    if failed or record.get("status", "ok") != "ok":
        raise ValueError(f"{path} records failed alignment check(s) {', '.join(map(str, failed)) or '?'} "
                         f"(check B6); the alignment is not counted. Fix the cause and {rerun}")
    sorted_bam = record.get("sorted_bam") or {}
    statistics = record.get("statistics") or {}
    if (sorted_bam.get("file") != Path(bam).name or "reads_align_unique" not in statistics
            or "reads_align_multimap" not in statistics):
        raise ValueError(f"{path} does not describe {bam} (sorted_bam or statistics missing); {rerun}")
    if Path(bam).stat().st_size != sorted_bam.get("size_bytes"):
        raise ValueError(f"{bam} has {Path(bam).stat().st_size} bytes but {path} records "
                         f"{sorted_bam.get('size_bytes')}; the BAM is truncated or was replaced. {rerun}")
    return record


def check_read_groups(stats, record, bam):
    """The BAM pass must see every aligned read STAR reported (unique plus multimap)."""
    expected = int(record["statistics"]["reads_align_unique"]) + int(record["statistics"]["reads_align_multimap"])
    if stats["input_reads"] != expected:
        raise ValueError(
            f"{bam} holds {stats['input_reads']} read groups but {ALIGNMENT_RECORD} records {expected} "
            "uniquely plus multiply mapped reads (Log.final.out); the BAM is incomplete. Rerun the "
            "STAR driver (scripts/gex_star.py)")


def run_counting(context, config, config_path, library, threads):
    """Count one library's STAR alignments (``gex_runtime.run_counting`` callback)."""
    options = backend_options(config)
    mode = options["gene_assignment"]
    process = context.process_dir
    root = Path(context.out_dir)
    bam = process / SORTED_BAM
    if not bam.is_file():
        raise FileNotFoundError(f"{bam} is missing; run the STAR driver (scripts/gex_star.py) first")
    alignment_record = check_alignment_record(process, bam)
    before_preprocessing = preprocessing_hashes(process)
    before_bam = sha256_file(bam)
    reference_hash = star_reference_identity(config, config_path)
    started = time.perf_counter()
    execution = {}
    scratch = scratch_directory(config, config_path, bam.stat().st_size)
    with tempfile.TemporaryDirectory(prefix="csm-star-count-", dir=scratch) as temporary:
        database = Path(temporary) / "reads.sqlite"
        if mode == "unique":
            connection, classes, features, lookup, stats = spool_bam_unique(bam, database, context.reference)
            aligned = stats["gene_assigned_reads"]
        else:
            connection, classes, features, lookup, stats = spool_bam(
                bam, database, context.reference, max_multimaps=options["max_multimaps"],
                gene_contigs=set(context.reference.gene_chrom.values()))
            aligned = stats["gene_compatible_reads"]
        check_read_groups(stats, alignment_record, bam)
        contig_check = check_contig_fraction(stats, context.auto_detect)
        spool_seconds = time.perf_counter() - started
        matrices = count_evidence(
            connection, classes, features, context.reference.all_genes, lookup,
            database, process / TSCP_ASSIGNMENT_NAME, options, aligned_reads=aligned,
            min_reads=context.thresholds.min_reads_per_molecule,
            threads=min(threads, options["count_threads"] or threads), diagnostics=execution,
            spool_seconds=spool_seconds)
    counters = matrices[-1]
    counters.pop("pseudoaligned_reads")
    counters.update(stats)
    gex_stats.update_pre_align_stats(str(process), {
        "reads_map_transcriptome": int(counters["assigned_read_support"]),
        "number_of_tscp": int(counters["molecules"]),
    })
    provenance = {"backend": "star", "gene_assignment": mode, "output_level": "gene",
                  "umi_correction": options["umi_correction"], "umi_policy": umi_policy(options["umi_correction"]),
                  "fractional_gene_counts": mode == "fractional", "matrix_units": "UMI_molecules",
                  "cell_umi_total_policy": "whole_molecule_totals_v1",
                  "annotation_policy": UNIQUE_POLICY if mode == "unique" else FRACTIONAL_POLICY,
                  "reference_sha256": reference_hash, "max_multimaps": options["max_multimaps"]}
    publish_samples(context, root, matrices, options, provenance)
    # Hash before and after counting: never seal an input changed mid-run.
    if before_bam != sha256_file(bam):
        raise ValueError("STAR BAM changed during counting")
    qc_path = process / "star_qc.json"
    qc = json.loads(qc_path.read_text())
    qc.update(counting_execution=execution, count_callback_seconds=time.perf_counter() - started,
              gene_contig_check=contig_check, annotation_policy=provenance["annotation_policy"])
    atomic_json(qc_path, qc)
    atomic_json(process / "star.pending.json", {
        "schema_version": SCHEMA, "backend": "star", "library": library,
        "settings_sha256": settings_identity(config, config_path, library),
        "reference_sha256": reference_hash, "preprocessing_before": before_preprocessing,
        "provenance": provenance,
        "inputs": {bam.name: before_bam, ALIGNMENT_RECORD: sha256_file(process / ALIGNMENT_RECORD)}})
    return True


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True)
    parser.add_argument("--library", required=True)
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args()
    path = Path(args.config).resolve()
    config = pipeline_config.load_config(path)
    if backend_options(config)["backend"] != "star":
        parser.error("gex_alignment.backend must be star")
    run_library(config, path, args.library, args.threads, run_counting)


if __name__ == "__main__":
    main()
