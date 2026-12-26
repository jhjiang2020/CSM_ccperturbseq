#!/usr/bin/env python3
"""STAR driver of GEX Step 1a (DESIGN.md section 7.2).

Aligns `process/barcode_head.fastq.gz` with STAR, name-sorts the BAM with
samtools and records the alignment statistics:

    STAR --genomeDir G --runThreadN N --readFilesIn process/barcode_head.fastq.gz
         --outFileNamePrefix OUT/process/barcode_head --outSAMtype BAM Unsorted
         --outFilterMultimapNmax {max_multimaps} --readFilesCommand zcat
         --clip3pAdapterSeq {read_structure.star_clip3p} --outSAMmultNmax -1
         --outSAMmapqUnique 255
    samtools sort -n --threads N -T OUT/process/barcode_headAligned_sorted
         -o OUT/process/barcode_headAligned_sorted.bam OUT/process/barcode_headAligned.out.bam

Unmapped reads are not kept. The unsorted BAM is deleted once the sorted BAM is
verified; `barcode_head.fastq.gz` is kept. STAR's empty `barcode_head_STARtmp/`
is removed and `barcode_headSJ.out.tab` is kept gzip-compressed
(`barcode_headSJ.out.tab.gz`, mtime 0). `Log.final.out` gives the
`reads_align_*` rows of `pre_align_stats.csv` (written through `gex_stats`).
STAR and samtools are resolved from the active environment and their versions
recorded in `process/star_alignment.json`, together with check B6 (unique-map
fraction, valid-barcode reads and the share of mapped reads on contigs of the
gene table, ``reads_align_gene_contigs``, counted with
``samtools view -c -F 0x904 -L <gene contigs>`` over the sorted BAM; the
counter checks the share again while it streams the BAM). Per ruling 18.2
item 1 a gene-table contig missing from the BAM header is an error, the share
is an error below ``auto_detect.min_contig_fraction`` (0.50) and a warning
below ``auto_detect.warn_contig_fraction`` (0.90), and both messages name the
five contigs outside the gene table that hold the most reads. Check B5 (`process/preprocess.complete.json`)
runs before STAR. The sorted BAM gets its final name only after quickcheck
and B6 passed without an error (a warning does not hold the BAM back); the
counter requires `star_alignment.json` with status ok and
compares its read groups with the recorded unique plus multimap rows.

    python scripts/gex_star.py --config CONFIG --library LIB [--threads N]
"""
from __future__ import annotations

import argparse
import collections
import gzip
import json
import shutil
import subprocess
import sys
import tempfile
import time
from collections.abc import Mapping
from pathlib import Path

try:
    from scripts.gex_alignment import (atomic_json, backend_options, check_run_definition_genome,
                                       genome_dir, library_output_dir)
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.gex_alignment"):
        raise
    from gex_alignment import (atomic_json, backend_options, check_run_definition_genome,
                               genome_dir, library_output_dir)
try:
    import scripts.barcode_layout as barcode_layout
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.barcode_layout"):
        raise
    import barcode_layout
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
try:
    import scripts.grna_io as grna_io
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.grna_io"):
        raise
    import grna_io
try:
    from scripts.gex_run_context import build_run_context, reject_existing_alignment
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.gex_run_context"):
        raise
    from gex_run_context import build_run_context, reject_existing_alignment


PREFIX = "barcode_head"
INPUT_FASTQ = "barcode_head.fastq.gz"
UNSORTED_BAM = "barcode_headAligned.out.bam"
SORTED_BAM = "barcode_headAligned_sorted.bam"
# samtools sort writes here; renamed to SORTED_BAM only after quickcheck and B6.
SORTED_BAM_PARTIAL = "barcode_headAligned_sorted.partial.bam"
# A verified BAM whose alignment failed check B6 is kept under this name for
# inspection; the counter never reads it.
SORTED_BAM_FAILED = "barcode_headAligned_sorted.B6_failed.bam"
SORT_TEMP_PREFIX = "barcode_headAligned_sorted"
LOG_FINAL = "barcode_headLog.final.out"
STDOUT_LOG = "STAR_align_stdout.txt"
RECORD = "star_alignment.json"
# STAR by-products (DESIGN.md 18.2 item 9): the empty temporary directory is
# removed; the splice-junction table is kept gzip-compressed.
STAR_TMP_DIR = "barcode_head_STARtmp"
SJ_TABLE = "barcode_headSJ.out.tab"
SJ_TABLE_GZ = "barcode_headSJ.out.tab.gz"

# Log.final.out line -> pre_align_stats.csv row (substring match on the label).
LOG_ROWS = (
    ("Number of input reads", "reads_align_input", int),
    ("Uniquely mapped reads number", "reads_align_unique", int),
    ("Number of reads mapped to multiple loci", "reads_align_multimap", int),
    ("Number of reads mapped to too many loci", "reads_align_too_many_loci", int),
    ("Average input read length", "reads_align_mean_rlen", float),
    ("Average mapped length", "reads_align_mean_mlen", float),
)


class StarDriverError(RuntimeError):
    """STAR, samtools or a post-alignment check failed."""


def star_command(star, genome, threads, fastq, prefix, max_multimaps, clip3p):
    return [str(star), "--genomeDir", str(genome), "--runThreadN", str(threads),
            "--readFilesIn", str(fastq), "--outFileNamePrefix", str(prefix),
            "--outSAMtype", "BAM", "Unsorted", "--outFilterMultimapNmax", str(max_multimaps),
            "--readFilesCommand", "zcat", "--clip3pAdapterSeq", str(clip3p),
            "--outSAMmultNmax", "-1", "--outSAMmapqUnique", "255"]


def sort_command(samtools, threads, temp_prefix, output, source):
    return [str(samtools), "sort", "-n", "--threads", str(threads), "-T", str(temp_prefix),
            "-o", str(output), str(source)]


def parse_log_final(path):
    """The ``reads_align_*`` rows of a STAR ``Log.final.out``."""
    path = Path(path)
    if not path.is_file():
        raise StarDriverError(f"{path} is missing; STAR did not finish")
    rows = {}
    for line in path.read_text().splitlines():
        label, separator, value = line.partition("|")
        if not separator:
            continue
        for text, key, kind in LOG_ROWS:
            if text in label and key not in rows:
                try:
                    rows[key] = kind(value.strip())
                except ValueError:
                    raise StarDriverError(f"{path}: cannot read {text!r} from {value.strip()!r}") from None
    missing = [key for _, key, _ in LOG_ROWS if key not in rows]
    if missing:
        raise StarDriverError(f"{path} lacks {', '.join(missing)}; STAR did not finish")
    return rows


GENE_CONTIG_BED = "barcode_head.gene_contigs.bed"


TOP_CONTIGS = 5


def gene_contig_share(rows, reads_align_gene_contigs):
    """Share of mapped reads (unique plus multimap) on gene-table contigs."""
    mapped = rows["reads_align_unique"] + rows.get("reads_align_multimap", 0)
    return reads_align_gene_contigs / mapped if mapped else 1.0


def _top_contigs_text(off_gene_contigs):
    if not off_gene_contigs:
        return "no mapped read lies on a contig outside the gene table"
    return ("contigs outside the gene table holding the most reads: "
            + ", ".join(f"{name} ({count} reads)" for name, count in off_gene_contigs))


def alignment_checks(rows, reads_valid_barcode, auto_detect, *, reads_align_gene_contigs=None,
                     missing_gene_contigs=None, off_gene_contigs=None, genome_dir=None):
    """Check B6 on the alignment statistics (DESIGN.md section 8, ruling 18.2 item 1).

    ``missing_gene_contigs`` (contigs named in the gene table but absent from
    the alignment header) adds ``B6_gene_contigs_present``: any is an error
    naming up to five of them and ``paths.genome_dir``.
    ``reads_align_gene_contigs`` (mapped reads whose primary alignment lies on
    a contig of the gene table) adds ``B6_gene_contigs``: the share of mapped
    reads (``reads_align_unique + reads_align_multimap``) on gene contigs is an
    error below ``auto_detect.min_contig_fraction`` and a warning below
    ``auto_detect.warn_contig_fraction``. ``off_gene_contigs`` (``[(contig,
    reads)]``, the five contigs outside the gene table that hold the most
    reads) is named in both messages. None leaves a check out (the driver
    always supplies them).
    """
    checks = []
    total = rows["reads_align_input"]
    fraction = rows["reads_align_unique"] / total if total else 0.0
    status = ("error" if fraction < auto_detect["min_unique_map_fraction"]
              else "warn" if fraction < auto_detect["warn_unique_map_fraction"] else "ok")
    checks.append({"id": "B6_unique_map_fraction", "status": status, "observed": fraction,
                   "threshold": [auto_detect["min_unique_map_fraction"],
                                 auto_detect["warn_unique_map_fraction"]],
                   "remedy": "check paths.genome_dir (species, build) and the read structure"})
    if missing_gene_contigs is not None:
        # DESIGN.md 18.4 item 13: a mapping {contig: gene-table genes} lists the
        # contigs with the most genes first (ties by name); a plain list by name.
        if isinstance(missing_gene_contigs, Mapping):
            missing = sorted(missing_gene_contigs, key=lambda contig: (-missing_gene_contigs[contig], contig))
            labels = [f"{contig} ({missing_gene_contigs[contig]} genes)" for contig in missing]
        else:
            missing = sorted(missing_gene_contigs)
            labels = missing
        shown = ", ".join(labels[:TOP_CONTIGS]) + (f" and {len(missing) - TOP_CONTIGS} more"
                                                   if len(missing) > TOP_CONTIGS else "")
        checks.append({"id": "B6_gene_contigs_present", "status": "error" if missing else "ok",
                       "observed": len(missing), "threshold": 0,
                       "missing_contigs": missing[:TOP_CONTIGS],
                       "remedy": (f"contigs named in the gene table are absent from the alignment "
                                  f"header: {shown}; the STAR index and the gene table of "
                                  f"paths.genome_dir ({genome_dir}) do not belong together"
                                  if missing else "")})
    if reads_align_gene_contigs is not None:
        share = gene_contig_share(rows, reads_align_gene_contigs)
        error_level = auto_detect["min_contig_fraction"]
        warn_level = auto_detect["warn_contig_fraction"]
        status = "error" if share < error_level else "warn" if share < warn_level else "ok"
        top = [[name, int(count)] for name, count in (off_gene_contigs or [])]
        listing = _top_contigs_text(top)
        if status == "error":
            remedy = (f"only {share:.4f} of mapped reads lie on contigs of the gene table "
                      f"(auto_detect.min_contig_fraction {error_level:g}); {listing}. The STAR "
                      f"index and the gene table of paths.genome_dir ({genome_dir}) do not match")
        elif status == "warn":
            remedy = (f"{share:.4f} of mapped reads lie on contigs of the gene table "
                      f"(auto_detect.warn_contig_fraction {warn_level:g}); {listing}. Reads on "
                      "contigs without genes are commonly rRNA on unplaced scaffolds: see the "
                      "rRNA QC (scripts/rrna_barcode_diagnostic.py)")
        else:
            remedy = ""
        check = {"id": "B6_gene_contigs", "status": status, "observed": share,
                 "threshold": [error_level, warn_level], "remedy": remedy}
        if status != "ok":
            check["top_off_gene_contigs"] = top
        checks.append(check)
    if reads_valid_barcode is None:
        # Never skipped silently: a missing statistic is itself an error.
        checks.append({"id": "B6_valid_barcode_reads", "status": "error", "observed": None,
                       "threshold": auto_detect["min_valid_barcode_reads"],
                       "remedy": "reads_valid_barcode is missing from process/pre_align_stats.csv and "
                                 "process/preprocess.complete.json; rerun Step 1a preprocessing"})
        return checks
    small = reads_valid_barcode < auto_detect["min_valid_barcode_reads"]
    status = "ok" if not small else ("warn" if auto_detect["allow_small_input"] else "error")
    checks.append({"id": "B6_valid_barcode_reads", "status": status, "observed": reads_valid_barcode,
                   "threshold": auto_detect["min_valid_barcode_reads"],
                   "remedy": "too few valid-barcode reads to count; set auto_detect.allow_small_input "
                             "for test inputs"})
    return checks


def tool_path(name):
    path = shutil.which(name)
    if path is None:
        raise StarDriverError(f"{name} is not on PATH; activate the pipeline environment "
                              "(STAR and samtools are direct requirements)")
    return path


def tool_version(executable, argument):
    result = subprocess.run([executable, argument], capture_output=True, text=True)
    text = (result.stdout or result.stderr).strip().splitlines()
    return text[0] if text else ""


def _run(command, log, label):
    log.write("$ " + " ".join(command) + "\n")
    log.flush()
    result = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT)
    if result.returncode != 0:
        raise StarDriverError(f"{label} exited with status {result.returncode}: {' '.join(command)}")


def bam_reference_lengths(samtools, path):
    """``{contig: length}`` from the ``@SQ`` lines of a BAM header."""
    header = subprocess.run([samtools, "view", "-H", str(path)], capture_output=True, text=True)
    if header.returncode != 0:
        raise StarDriverError(f"samtools view -H failed for {path}: {header.stderr.strip()}")
    lengths = {}
    for line in header.stdout.splitlines():
        if not line.startswith("@SQ"):
            continue
        fields = dict(field.split(":", 1) for field in line.split("\t")[1:] if ":" in field)
        if "SN" in fields and "LN" in fields:
            lengths[fields["SN"]] = int(fields["LN"])
    return lengths


def count_gene_contig_reads(samtools, path, gene_contigs, threads, bed_path):
    """Mapped reads whose primary alignment lies on a gene-table contig (check B6).

    One pass of ``samtools view -c -F 0x904 -L BED`` over the BAM (no index
    needed): flag 0x904 drops unmapped, secondary and supplementary records,
    so each mapped read is counted once, by its primary alignment. The BED
    file lists every header contig that the gene table uses, over its whole
    length; it is removed afterwards.
    """
    lengths = bam_reference_lengths(samtools, path)
    contigs = [name for name in lengths if name in set(gene_contigs)]
    if not contigs:
        return 0
    bed_path = Path(bed_path)
    try:
        bed_path.write_text("".join(f"{name}\t0\t{lengths[name]}\n" for name in contigs))
        result = subprocess.run(
            [samtools, "view", "-c", "-F", "0x904", "--threads", str(threads), "-L", str(bed_path),
             str(path)],
            capture_output=True, text=True)
    finally:
        bed_path.unlink(missing_ok=True)
    if result.returncode != 0:
        raise StarDriverError(f"samtools view -c failed for {path}: {result.stderr.strip()}")
    try:
        return int(result.stdout.strip().splitlines()[-1])
    except (ValueError, IndexError):
        raise StarDriverError(
            f"samtools view -c gave no count for {path}: {result.stdout.strip()!r}") from None


def top_off_gene_contigs(samtools, path, lengths, gene_contigs, threads, bed_path, top=TOP_CONTIGS):
    """``[(contig, reads)]``: the ``top`` contigs outside the gene table with the
    most mapped reads (primary alignments), most reads first, ties by name.

    One pass of ``samtools view -F 0x904 -L BED`` over the BAM, the BED file
    listing every header contig the gene table does not use; only the
    reference-name column is read. Run only when check B6 will report the
    share (below ``auto_detect.warn_contig_fraction``).
    """
    gene_contigs = set(gene_contigs)
    others = [name for name in lengths if name not in gene_contigs]
    if not others:
        return []
    bed_path = Path(bed_path)
    counts = {}
    try:
        bed_path.write_text("".join(f"{name}\t0\t{lengths[name]}\n" for name in others))
        with tempfile.TemporaryFile(mode="w+") as errors, subprocess.Popen(
                [samtools, "view", "-F", "0x904", "--threads", str(threads), "-L", str(bed_path),
                 str(path)], stdout=subprocess.PIPE, stderr=errors, text=True) as process:
            for line in process.stdout:
                fields = line.split("\t", 3)
                if len(fields) > 2:
                    counts[fields[2]] = counts.get(fields[2], 0) + 1
            status = process.wait()
            errors.seek(0)
            error = errors.read()
    finally:
        bed_path.unlink(missing_ok=True)
    if status != 0:
        raise StarDriverError(f"samtools view failed for {path}: {error.strip()}")
    return sorted(counts.items(), key=lambda item: (-item[1], item[0]))[:top]


def compress_splice_junctions(process):
    """``barcode_headSJ.out.tab`` -> ``barcode_headSJ.out.tab.gz`` (gzip, mtime 0).

    The splice-junction table is a STAR by-product no step reads; it is kept
    compressed beside ``Log.final.out`` (DESIGN.md 18.2 item 9). Returns the
    compressed path, or None when STAR wrote no table.
    """
    source = Path(process) / SJ_TABLE
    if not source.is_file():
        return None
    target = Path(process) / SJ_TABLE_GZ
    partial = target.with_name(target.name + ".partial")
    with source.open("rb") as handle, partial.open("wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as stream:
            shutil.copyfileobj(handle, stream)
    partial.replace(target)
    source.unlink()
    return target


def remove_star_temporary(process):
    """Remove STAR's ``barcode_head_STARtmp/`` when it is empty (DESIGN.md 18.2
    item 9); a non-empty directory is left for inspection. True when removed."""
    directory = Path(process) / STAR_TMP_DIR
    if not directory.is_dir():
        return False
    try:
        directory.rmdir()
    except OSError:
        print(f"[gex_star] {directory} is not empty; left in place")
        return False
    return True


def verify_sorted_bam(samtools, path):
    """``samtools quickcheck`` plus a queryname sort order in the header."""
    result = subprocess.run([samtools, "quickcheck", "-v", str(path)], capture_output=True, text=True)
    if result.returncode != 0:
        raise StarDriverError(f"samtools quickcheck failed for {path}: {result.stdout}{result.stderr}")
    header = subprocess.run([samtools, "view", "-H", str(path)], capture_output=True, text=True)
    if header.returncode != 0 or "SO:queryname" not in header.stdout.split("\n", 1)[0]:
        raise StarDriverError(f"{path} is not queryname-sorted (@HD SO:queryname missing)")


def run_alignment(config, config_path, library, threads):
    """Align, sort and record one library; return the alignment record.

    Before STAR starts: check B5 (``process/preprocess.complete.json`` complete,
    for the current settings, with an unchanged ``barcode_head.fastq.gz``), the
    gene-name style and the cell-bound sources, all through
    ``gex_run_context.build_run_context``. ``samtools sort`` writes a temporary
    name that becomes ``barcode_headAligned_sorted.bam`` only after quickcheck
    and check B6 passed, and ``star_alignment.json`` is written after that, so
    the counter (which requires the record) never counts a truncated BAM or an
    alignment that failed B6.
    """
    if isinstance(threads, bool) or not isinstance(threads, int) or threads < 1:
        raise ValueError("--threads must be a positive integer")
    reject_existing_alignment(config)
    options = backend_options(config)
    if options["backend"] != "star":
        raise StarDriverError("gex_alignment.backend is not star; the STAR driver does not apply")
    process = library_output_dir(config, config_path, library) / "process"
    if barcode_layout.process_vintage(process) != "native":
        raise StarDriverError(f"{process} was written by the Parse-based pipeline; use a new "
                              "paths.output_dir for native runs")
    fastq = process / INPUT_FASTQ
    if not fastq.is_file():
        raise StarDriverError(f"{fastq} is missing; run Step 1a preprocessing first")
    context = build_run_context(config, config_path, library, head_sha256=True)
    check_run_definition_genome(config, config_path, process)
    layout = context.layout
    star, samtools = tool_path("STAR"), tool_path("samtools")
    versions = {"STAR": tool_version(star, "--version"), "samtools": tool_version(samtools, "--version")}
    for name in (RECORD, "star.complete.json", "star.pending.json", SORTED_BAM, SORTED_BAM_PARTIAL,
                 SORTED_BAM_FAILED, UNSORTED_BAM, LOG_FINAL, GENE_CONTIG_BED, SJ_TABLE, SJ_TABLE_GZ):
        (process / name).unlink(missing_ok=True)
    genome = genome_dir(config, config_path)
    align = star_command(star, genome, threads, fastq, process / PREFIX, options["max_multimaps"],
                         layout.read_structure.star_clip3p)
    sort = sort_command(samtools, threads, process / SORT_TEMP_PREFIX, process / SORTED_BAM_PARTIAL,
                        process / UNSORTED_BAM)
    started = time.perf_counter()
    with (process / STDOUT_LOG).open("w") as log:
        _run(align, log, "STAR")
        rows = parse_log_final(process / LOG_FINAL)
        compress_splice_junctions(process)
        remove_star_temporary(process)
        aligned = time.perf_counter()
        _run(sort, log, "samtools sort")
    verify_sorted_bam(samtools, process / SORTED_BAM_PARTIAL)
    (process / UNSORTED_BAM).unlink()
    genes_per_contig = collections.Counter(context.reference.gene_chrom.values())
    gene_contigs = set(genes_per_contig)
    lengths = bam_reference_lengths(samtools, process / SORTED_BAM_PARTIAL)
    # {missing contig: gene-table genes on it}; the message lists the most-used first.
    missing = {contig: genes_per_contig[contig] for contig in sorted(gene_contigs - set(lengths))}
    rows["reads_align_gene_contigs"] = count_gene_contig_reads(
        samtools, process / SORTED_BAM_PARTIAL, gene_contigs, threads, process / GENE_CONTIG_BED)
    auto_detect = pipeline_config.auto_detect_options(config)
    off_gene = []
    if gene_contig_share(rows, rows["reads_align_gene_contigs"]) < auto_detect["warn_contig_fraction"]:
        off_gene = top_off_gene_contigs(samtools, process / SORTED_BAM_PARTIAL, lengths, gene_contigs,
                                        threads, process / GENE_CONTIG_BED)
    gex_stats.update_pre_align_stats(str(process), rows)
    stats = gex_stats.read_pre_align_stats(str(process))
    valid = stats.get("reads_valid_barcode")
    if valid is None:
        valid = (context.preprocess_record.get("statistics") or {}).get("reads_valid_barcode")
    checks = alignment_checks(rows, valid, auto_detect,
                              reads_align_gene_contigs=rows["reads_align_gene_contigs"],
                              missing_gene_contigs=missing, off_gene_contigs=off_gene,
                              genome_dir=genome)
    # Only an error keeps the BAM under the B6_failed name; a warning does not.
    errors = [check for check in checks if check["status"] == "error"]
    final = process / (SORTED_BAM_FAILED if errors else SORTED_BAM)
    (process / SORTED_BAM_PARTIAL).replace(final)
    record = {"library": library, "commands": {"star": align, "sort": sort}, "versions": versions,
              "statistics": rows, "checks": checks,
              "status": "error" if errors else "ok",
              "sorted_bam": {"file": final.name, "size_bytes": final.stat().st_size,
                             "expected_read_groups": rows["reads_align_unique"] + rows["reads_align_multimap"]},
              "seconds": {"align": aligned - started, "sort": time.perf_counter() - aligned},
              # Thresholds in force (DESIGN.md 18.2 item 6); recorded only.
              "auto_detect_overrides": pipeline_config.auto_detect_overrides(config),
              "code_sha256": grna_io.code_sha256(),
              # Peak memory, STAR and sort included as children (DESIGN.md 18.4 item 11).
              "peak_rss_bytes": grna_io.peak_rss_bytes()}
    atomic_json(process / RECORD, record)
    for check in checks:
        if check["status"] != "ok":
            print(f"[gex_star] {library}: {check['status']}: {check['id']} observed "
                  f"{check['observed']} (threshold {check['threshold']}); {check['remedy']}")
    if errors:
        raise StarDriverError(
            f"check B6 failed for {library} (sorted BAM kept as {final} for inspection; it is not "
            "counted): " + "; ".join(
                f"{check['id']} observed {check['observed']} (threshold {check['threshold']})"
                for check in errors))
    return record


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--config", required=True)
    parser.add_argument("--library", required=True)
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args(argv)
    path = Path(args.config).resolve()
    config = pipeline_config.load_config(path)
    try:
        record = run_alignment(config, path, args.library, args.threads)
    except (StarDriverError, pipeline_config.ConfigError, ValueError, FileNotFoundError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 1
    print(json.dumps(record["statistics"], sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
