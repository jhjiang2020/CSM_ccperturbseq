#!/usr/bin/env python3
"""Build a GEX reference directory from FASTA and GTF (DESIGN.md section 7.1).

The directory has the layout ``scripts/gex_reference.py`` reads and STAR aligns
against::

    <output-dir>/all_genes.csv                 gene_id,gene_name,genome (names in literal quotes)
    <output-dir>/gene_info.json                spans, bins, biotype, strand, contig, exons
    <output-dir>/gex_reference_manifest.json   sources with SHA-256, parameters, STAR version
    <output-dir>/process/genes.gtf.gz          gene records, contigs prefixed <genome>_
    <output-dir>/process/exons.gtf.gz          exon records, contigs prefixed (STAR --sjdbGTFfile)
    <output-dir>/process/genome.fas.gz         concatenated FASTA, contigs prefixed
    <output-dir>/<STAR index files>

Annotation conventions (chosen so that the source annotation of the reference
the pilot was processed with gives the same tables again):

- a gene is a GTF record with feature ``gene``; its span is the minimum start
  and maximum end over its records, stored 0-based and inclusive;
- the gene name comes from ``gene_name`` or ``Name`` and the biotype from
  ``gene_biotype``, ``gene_type`` or ``biotype``, whichever key most gene
  records carry; a missing name becomes the gene id, a missing biotype ``NA``;
  characters outside ``A-Za-z0-9_-.:`` in a name become ``_``;
- exons are records with feature ``exon``, grouped by ``gene_id`` and keyed by
  start; of two exons of one gene with the same start, the later record wins;
- a gene is listed in every bin of width 10,000 from ``floor(start / 10000)``
  to ``ceil(end / 10000)``, and each bin lists genes in ascending gene id.

Run it on a compute node (``submit/submit_build_gex_reference.sh``). Repeat
``--genome-name/--gtf/--fasta`` once per genome for a mixed-species reference.
``--tables-only`` writes everything except the FASTA and the STAR index.
``--compare-to DIR`` diffs the new tables against an existing reference
directory and exits 1 when they differ. Exit code 2 is a build error.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import time
import traceback
from dataclasses import dataclass
from pathlib import Path
from typing import Any, BinaryIO, Mapping, Sequence, TextIO

try:
    from scripts.gex_reference import (ALL_GENES_COLUMNS, ALL_GENES_FILE, GENE_INFO_FILE, GexReference,
                                       GexReferenceError, load_gex_reference, read_exon_maps)
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.gex_reference"):
        raise
    from gex_reference import (ALL_GENES_COLUMNS, ALL_GENES_FILE, GENE_INFO_FILE, GexReference,
                               GexReferenceError, load_gex_reference, read_exon_maps)

MANIFEST_FILE = "gex_reference_manifest.json"
MANIFEST_SCHEMA = 1
GTF_DICT_STEPSIZE = 10_000
NAME_KEYS = ("gene_name", "Name")
BIOTYPE_KEYS = ("gene_biotype", "gene_type", "biotype")
STAR_LOG = "STAR_genomeGenerate.log"
STAR_INDEX_FILES = ("Genome", "SA", "SAindex", "genomeParameters.txt", "chrName.txt")
_GENOME_NAME = re.compile(r"[A-Za-z0-9-]+")
_GENE_ID = re.compile(r'[^\s,"]+')
_UNSAFE_NAME_CHARACTER = re.compile(r"[^A-Za-z0-9_\-.:]")


class ReferenceBuildError(ValueError):
    """The inputs cannot be turned into a consistent reference."""


@dataclass(frozen=True)
class GenomeSource:
    """One ``--genome-name/--gtf/--fasta`` triplet."""

    name: str
    gtf: Path
    fasta: Path | None


@dataclass
class GeneRecord:
    """One gene; ``start`` and ``end`` are 0-based and inclusive, ``chrom`` is prefixed."""

    genome: str
    chrom: str
    strand: str
    start: int
    end: int
    name: str
    biotype: str


@dataclass
class GenomeAnnotation:
    """Genes and unmerged exons (``{gene_id: {start: end}}``) parsed from one GTF."""

    genome: str
    genes: dict[str, GeneRecord]
    exons: dict[str, dict[int, int]]
    exon_contigs: set[str]
    summary: dict[str, Any]


def _is_gzip(path: Path) -> bool:
    with path.open("rb") as handle:
        return handle.read(2) == b"\x1f\x8b"


def _open_binary(path: Path) -> BinaryIO:
    return gzip.open(path, "rb") if _is_gzip(path) else path.open("rb")


def _open_text(path: Path) -> TextIO:
    if _is_gzip(path):
        return gzip.open(path, "rt", encoding="utf-8", newline="")
    return path.open("rt", encoding="utf-8", newline="")


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


# One whole attribute, up to and including the semicolon that ends it. A quoted
# value is consumed as a unit, so semicolons, spaces and key-like text inside it
# are never read as attribute boundaries. A quote without a later partner is an
# ordinary character.
_WHOLE_ATTRIBUTE = r'(?:"[^"]*"|[^";]|"(?![^"]*"))*;'


def _attribute_pattern(key: str) -> re.Pattern[str]:
    """Pattern for the first attribute whose key is ``key``; use it with ``match``.

    Anchored at the start of the attribute column: whole attributes are skipped
    one at a time until one starts with the key, so the key is only ever matched
    at the start of an attribute, never inside a quoted value. The value is group
    1 (quoted) or group 2 (unquoted).
    """
    return re.compile(r'\A(?:' + _WHOLE_ATTRIBUTE + r')*?\s*' + re.escape(key) + r'\s+(?:"([^"]*)"|([^\s;"]+))')


def _attribute(pattern: re.Pattern[str] | None, attributes: str) -> str | None:
    """Value of the first matching attribute; ``None`` without a pattern or a match."""
    match = None if pattern is None else pattern.match(attributes)
    if match is None:
        return None
    return match.group(1) if match.group(1) is not None else match.group(2)


def _dominant_key(attribute_texts: Sequence[str], keys: Sequence[str]) -> str | None:
    """The key most records carry; earlier keys win ties; ``None`` when no record has any."""
    counts = [sum(pattern.match(text) is not None for text in attribute_texts)
              for pattern in map(_attribute_pattern, keys)]
    return keys[counts.index(max(counts))] if max(counts) else None


def clean_gene_name(name: str) -> str:
    """Replace characters outside ``A-Za-z0-9_-.:`` by ``_`` and trim ``_`` at both ends."""
    return _UNSAFE_NAME_CHARACTER.sub("_", name).strip("_")


def parse_gtf(source: GenomeSource, genes_out: TextIO, exons_out: TextIO) -> GenomeAnnotation:
    """Read one GTF; copy its gene and exon records, contig-prefixed, to the two handles."""
    path, prefix = source.gtf, f"{source.name}_"
    gene_id_pattern = _attribute_pattern("gene_id")
    gene_rows: list[tuple[int, str, int, int, str, str, str]] = []
    exons: dict[str, dict[int, int]] = {}
    exon_contigs: set[str] = set()
    records = exon_rows = genes_without_id = exons_without_id = 0
    with _open_text(path) as handle:
        for number, raw in enumerate(handle, 1):
            if raw.startswith("#"):
                continue
            line = raw.rstrip("\r\n")
            if not line:
                continue
            fields = line.split("\t")
            if len(fields) != 9:
                raise ReferenceBuildError(
                    f"{path}, line {number}: expected 9 tab-separated GTF columns, found {len(fields)}. "
                    "Pass an uncorrupted GTF file to --gtf.")
            records += 1
            feature = fields[2]
            if feature != "gene" and feature != "exon":
                continue
            if not (fields[3].isdecimal() and fields[4].isdecimal()) or not 1 <= int(fields[3]) <= int(fields[4]):
                raise ReferenceBuildError(
                    f"{path}, line {number}: start {fields[3]!r} and end {fields[4]!r} are not a 1-based "
                    "interval with start <= end.")
            start, end = int(fields[3]) - 1, int(fields[4]) - 1
            gene_id = _attribute(gene_id_pattern, fields[8])
            if not gene_id:
                if feature == "gene":
                    genes_without_id += 1
                else:
                    exons_without_id += 1
                continue
            chrom = prefix + fields[0]
            if feature == "gene":
                gene_rows.append((number, chrom, start, end, fields[6], gene_id, fields[8]))
                genes_out.write(prefix + line + "\n")
            else:
                exon_rows += 1
                exons.setdefault(gene_id, {})[start] = end
                exon_contigs.add(chrom)
                exons_out.write(prefix + line + "\n")
    if not gene_rows:
        raise ReferenceBuildError(
            f"{path} has no record with feature 'gene' and a gene_id attribute. --gtf needs a GTF with gene "
            "records (GFF3 is not supported; convert it to GTF first).")
    if not exon_rows:
        raise ReferenceBuildError(f"{path} has no record with feature 'exon' and a gene_id attribute; "
                                  "--gtf needs a GTF with exon records.")

    attribute_texts = [row[6] for row in gene_rows]
    name_key, biotype_key = _dominant_key(attribute_texts, NAME_KEYS), _dominant_key(attribute_texts, BIOTYPE_KEYS)
    name_pattern = _attribute_pattern(name_key) if name_key else None
    biotype_pattern = _attribute_pattern(biotype_key) if biotype_key else None
    genes: dict[str, GeneRecord] = {}
    for number, chrom, start, end, strand, gene_id, attributes in gene_rows:
        if _GENE_ID.fullmatch(gene_id) is None:
            raise ReferenceBuildError(
                f"{path}, line {number}: gene_id {gene_id!r} contains whitespace, a comma or a quote, which "
                f"{ALL_GENES_FILE} cannot hold. Rename the gene in the GTF.")
        if strand not in ("+", "-"):
            raise ReferenceBuildError(
                f"{path}, line {number}: gene {gene_id} has strand {strand!r}; every gene record needs + or -.")
        name = clean_gene_name(_attribute(name_pattern, attributes) or gene_id)
        biotype = _attribute(biotype_pattern, attributes) or "NA"
        known = genes.get(gene_id)
        if known is None:
            genes[gene_id] = GeneRecord(source.name, chrom, strand, start, end, name, biotype)
        elif (known.chrom, known.strand) != (chrom, strand):
            raise ReferenceBuildError(
                f"{path}, line {number}: gene {gene_id} was already defined on {known.chrom} ({known.strand}) "
                f"and appears again on {chrom} ({strand}). Give the two loci different gene ids.")
        else:
            known.start, known.end = min(known.start, start), max(known.end, end)
            known.name, known.biotype = name, biotype
    summary = {
        "gtf_records": records, "gene_rows": len(gene_rows), "genes": len(genes), "exon_rows": exon_rows,
        "gene_rows_without_gene_id": genes_without_id, "exon_rows_without_gene_id": exons_without_id,
        "genes_without_exons": sum(gene not in exons for gene in genes),
        "exon_gene_ids_without_gene_row": sum(gene not in genes for gene in exons),
        "name_key": name_key, "biotype_key": biotype_key,
    }
    return GenomeAnnotation(source.name, genes, exons, exon_contigs, summary)


def read_fasta(source: GenomeSource, out: BinaryIO | None) -> dict[str, int]:
    """Contig lengths of one FASTA, keyed by prefixed name; with ``out``, also write it prefixed."""
    path, lengths = source.fasta, {}
    current: str | None = None
    length = 0
    with _open_binary(path) as handle:
        for raw in handle:
            if raw[:1] == b">":
                if current is not None:
                    lengths[current] = length
                words = raw[1:].split(None, 1)
                if not words:
                    raise ReferenceBuildError(f"{path} has a FASTA header without a contig name.")
                current, length = f"{source.name}_{words[0].decode('utf-8')}", 0
                if current in lengths:
                    raise ReferenceBuildError(f"{path} defines the contig {words[0].decode('utf-8')} twice.")
                if out is not None:
                    description = words[1].strip() if len(words) > 1 else b""
                    out.write(b">" + current.encode() + (b" " + description if description else b"") + b"\n")
                continue
            sequence = raw.strip()
            if not sequence:
                continue
            if current is None:
                raise ReferenceBuildError(f"{path} does not start with a FASTA header line ('>name').")
            length += len(sequence)
            if out is not None:
                out.write(sequence + b"\n")
    if current is None:
        raise ReferenceBuildError(f"{path} holds no FASTA record; check the file given to --fasta.")
    lengths[current] = length
    empty = [contig for contig, size in lengths.items() if size == 0]
    if empty:
        raise ReferenceBuildError(f"{path}: contig {empty[0]} has no sequence.")
    return lengths


def check_contigs(annotation: GenomeAnnotation, lengths: Mapping[str, int], source: GenomeSource) -> None:
    """Every annotated contig must exist in the FASTA and hold its genes."""
    annotated = {gene.chrom for gene in annotation.genes.values()} | annotation.exon_contigs
    prefix = len(source.name) + 1
    absent = sorted(contig[prefix:] for contig in annotated if contig not in lengths)
    if absent:
        raise ReferenceBuildError(
            f"{source.gtf} annotates contig(s) that {source.fasta} does not have: {', '.join(absent[:5])}"
            f"{f' … ({len(absent)} in total)' if len(absent) > 5 else ''}. Use the FASTA and GTF of one "
            "assembly release, with identical contig names.")
    for gene_id, gene in annotation.genes.items():
        if gene.end >= lengths[gene.chrom]:
            raise ReferenceBuildError(
                f"{source.gtf}: gene {gene_id} ends at position {gene.end + 1} of {gene.chrom[prefix:]}, which "
                f"is {lengths[gene.chrom]} bases long in {source.fasta}. Use the FASTA and GTF of one assembly "
                "release.")


def gene_tables(annotations: Sequence[GenomeAnnotation],
                step: int = GTF_DICT_STEPSIZE) -> tuple[list[tuple[str, str, str]], dict[str, Any]]:
    """Rows of ``all_genes.csv`` (ascending gene id) and the ``gene_info.json`` object."""
    genes: dict[str, GeneRecord] = {}
    exons: dict[str, dict[int, int]] = {}
    for annotation in annotations:
        shared = sorted((annotation.genes.keys() | annotation.exons.keys()) & (genes.keys() | exons.keys()))
        if shared:
            raise ReferenceBuildError(
                f"Gene id {shared[0]} occurs in genome {annotation.genome} and in an earlier genome "
                f"({len(shared)} shared id(s)). Gene ids must be unique across genomes; prefix them in one GTF.")
        genes.update(annotation.genes)
        exons.update(annotation.exons)
    order = sorted(genes)
    bins: dict[str, list[str]] = {}
    for gene_id in order:
        gene = genes[gene_id]
        for bin_start in range(gene.start // step * step, -(-gene.end // step) * step + step, step):
            # Existing references also hold an empty strand-less entry per bin, ahead of the
            # stranded one; it is written so that the same annotation gives the same file.
            bins.setdefault(f"{gene.chrom}:{bin_start}", [])
            bins.setdefault(f"{gene.chrom}:{bin_start}:{gene.strand}", []).append(gene_id)
    # Spans are keyed in ascending gene id; the other per-gene objects keep annotation order.
    gene_info = {
        "gene_bins": bins,
        "genes_to_exons": {gene_id: {str(start): end for start, end in gene_exons.items()}
                           for gene_id, gene_exons in exons.items()},
        "gene_starts": {gene_id: genes[gene_id].start for gene_id in order},
        "gene_ends": {gene_id: genes[gene_id].end for gene_id in order},
        "gtf_dict_stepsize": step,
        "gene_id_to_name": {gene_id: f'"{gene.name}"' for gene_id, gene in genes.items()},
        "gene_id_to_genome": {gene_id: gene.genome for gene_id, gene in genes.items()},
        "gene_id_to_chrom": {gene_id: gene.chrom for gene_id, gene in genes.items()},
        "gene_id_to_strand": {gene_id: gene.strand for gene_id, gene in genes.items()},
        "gene_id_to_biotype": {gene_id: gene.biotype for gene_id, gene in genes.items()},
    }
    return [(gene_id, genes[gene_id].name, genes[gene_id].genome) for gene_id in order], gene_info


def write_tables(directory: Path, rows: Sequence[tuple[str, str, str]], gene_info: Mapping[str, Any]) -> None:
    with (directory / ALL_GENES_FILE).open("w", encoding="utf-8", newline="") as handle:
        handle.write(",".join(ALL_GENES_COLUMNS) + "\n")
        handle.writelines(f'{gene_id},"{name}",{genome}\n' for gene_id, name, genome in rows)
    with (directory / GENE_INFO_FILE).open("w", encoding="utf-8") as handle:
        json.dump(gene_info, handle)


def star_command(star: str, genome_dir: Path, threads: int, *, sa_index_nbases: int, sa_sparse_d: int,
                 limit_ram: int) -> list[str]:
    """The ``STAR --runMode genomeGenerate`` call for a staged reference directory."""
    process = genome_dir / "process"
    return [star, "--runMode", "genomeGenerate", "--runThreadN", str(threads),
            "--genomeDir", str(genome_dir), "--genomeFastaFiles", str(process / "genome.fas"),
            "--sjdbGTFfile", str(process / "exons.gtf"),
            "--genomeSAindexNbases", str(sa_index_nbases), "--genomeSAsparseD", str(sa_sparse_d),
            "--limitGenomeGenerateRAM", str(limit_ram),
            "--outFileNamePrefix", str(process / "STAR_genomeGenerate_")]


def run_star(command: Sequence[str], genome_dir: Path, threads: int, contigs: Sequence[str]) -> str:
    """Run genomeGenerate, check the index names exactly ``contigs``, return the STAR version."""
    version = subprocess.run([command[0], "--version"], capture_output=True, text=True, check=True).stdout.strip()
    log = genome_dir / "process" / STAR_LOG
    with log.open("w") as handle:
        handle.write(f"# STAR {version}\n# {shlex.join(command)}\n")
        handle.flush()
        # STAR sizes its own pools from --runThreadN; the job-wide single-thread pin is for Python.
        result = subprocess.run(command, stdout=handle, stderr=subprocess.STDOUT,
                                env=dict(os.environ, OMP_NUM_THREADS=str(threads)))
    if result.returncode:
        raise ReferenceBuildError(f"STAR genomeGenerate exited with code {result.returncode}.")
    missing = [name for name in STAR_INDEX_FILES if not (genome_dir / name).is_file()]
    if missing:
        raise ReferenceBuildError(f"STAR genomeGenerate finished without writing {', '.join(missing)}.")
    indexed = (genome_dir / "chrName.txt").read_text().split()
    if indexed != list(contigs):
        raise ReferenceBuildError(
            f"The STAR index names {len(indexed)} contig(s) and the FASTA input {len(contigs)}, or their order "
            "differs; the index is not usable with these gene tables.")
    return version


def compress(path: Path, threads: int) -> None:
    """Replace ``path`` by ``path.gz`` (pigz when the environment has it)."""
    pigz = shutil.which("pigz")
    if pigz:
        subprocess.run([pigz, "-n", "-p", str(threads), str(path)], check=True)
        return
    with path.open("rb") as source, path.with_name(path.name + ".gz").open("wb") as target:
        with gzip.GzipFile(filename="", mode="wb", fileobj=target, mtime=0) as packed:
            shutil.copyfileobj(source, packed, 1024 * 1024)
    path.unlink()


def compare_references(built_dir: Path, existing_dir: Path, max_examples: int = 5) -> dict[str, Any]:
    """Diff the gene tables of two reference directories.

    Compared: gene ids, names, genome labels, contig, strand, span, biotype, bin
    width, bins (keys and ordered members), unmerged exon maps and merged exons.
    ``identical`` is about this content; ``files_byte_identical`` additionally
    reports whether both table files have the same bytes (equal identity).
    """
    built, existing = load_gex_reference(built_dir), load_gex_reference(existing_dir)
    found: dict[str, list[str]] = {}

    def note(category: str, text: str) -> None:
        found.setdefault(category, []).append(text)

    def per_gene(reference: GexReference) -> dict[str, dict[str, Any]]:
        frame = reference.all_genes
        return {
            "gene_name": dict(zip(frame["gene_id"], frame["gene_name"])),
            "genome": dict(zip(frame["gene_id"], frame["genome"])),
            "chrom": reference.gene_chrom, "strand": reference.gene_strand,
            "start": reference.gene_starts, "end": reference.gene_ends,
            "biotype": reference.gene_biotype, "merged_exons": reference.merged_exons,
        }

    built_fields, existing_fields = per_gene(built), per_gene(existing)
    built_ids, existing_ids = set(built.gene_starts), set(existing.gene_starts)
    for gene in sorted(built_ids - existing_ids):
        note("gene_ids_only_in_built", gene)
    for gene in sorted(existing_ids - built_ids):
        note("gene_ids_only_in_existing", gene)
    common = sorted(built_ids & existing_ids)
    for field in built_fields:
        for gene in common:
            if built_fields[field][gene] != existing_fields[field][gene]:
                note(field, f"{gene}: built {built_fields[field][gene]!r}, existing {existing_fields[field][gene]!r}")
    if built.gtf_dict_stepsize != existing.gtf_dict_stepsize:
        note("gtf_dict_stepsize", f"built {built.gtf_dict_stepsize}, existing {existing.gtf_dict_stepsize}")
    for key in sorted(built.gene_bins.keys() - existing.gene_bins.keys()):
        note("bins_only_in_built", key)
    for key in sorted(existing.gene_bins.keys() - built.gene_bins.keys()):
        note("bins_only_in_existing", key)
    for key in sorted(built.gene_bins.keys() & existing.gene_bins.keys()):
        if built.gene_bins[key] != existing.gene_bins[key]:
            note("bin_members", f"{key}: built {built.gene_bins[key]}, existing {existing.gene_bins[key]}")
    built_exons, existing_exons = read_exon_maps(built_dir), read_exon_maps(existing_dir)
    for gene in sorted(built_exons.keys() | existing_exons.keys()):
        ours, theirs = built_exons.get(gene, {}), existing_exons.get(gene, {})
        if ours != theirs:
            start = min(start for start in ours.keys() | theirs.keys() if ours.get(start) != theirs.get(start))
            note("exons", f"{gene}: {len(ours)} built and {len(theirs)} existing exon starts; first difference at "
                          f"start {start}: built end {ours.get(start)}, existing end {theirs.get(start)}")
    return {"identical": not found, "built": str(built_dir), "existing": str(existing_dir),
            "genes_built": len(built_ids), "genes_existing": len(existing_ids),
            "files_byte_identical": built.identity == existing.identity,
            "differences": {category: {"count": len(items), "examples": items[:max_examples]}
                            for category, items in found.items()}}


def format_comparison(result: Mapping[str, Any]) -> str:
    lines = [f"Reference comparison: {'IDENTICAL' if result['identical'] else 'DIFFERENT'}",
             f"  built    {result['built']} ({result['genes_built']} genes)",
             f"  existing {result['existing']} ({result['genes_existing']} genes)",
             f"  table files byte-identical: {'yes' if result['files_byte_identical'] else 'no'}"]
    for category, entry in result["differences"].items():
        lines.append(f"  {category}: {entry['count']}")
        lines.extend(f"    {example}" for example in entry["examples"])
    return "\n".join(lines)


def _say(message: str) -> None:
    print(f"[build_gex_reference {time.strftime('%H:%M:%S')}] {message}", flush=True)


def build(sources: Sequence[GenomeSource], output_dir: Path, *, threads: int, tables_only: bool,
          compare_to: Path | None, sa_index_nbases: int, sa_sparse_d: int, limit_ram: int) -> dict[str, Any]:
    """Stage the reference beside ``output_dir`` and move it into place once complete.

    Returns the manifest. A failed build leaves no ``output_dir``; the STAR log,
    when there is one, is kept as ``<output_dir>.failed.log``.
    """
    if output_dir.exists():
        raise ReferenceBuildError(f"--output-dir {output_dir} already exists; a reference directory is never "
                                  "overwritten. Choose a new path or remove the old directory first.")
    for source in sources:
        for option, path in (("--gtf", source.gtf), ("--fasta", source.fasta)):
            if path is not None and not path.is_file():
                raise ReferenceBuildError(f"{option} {path} is not a file.")
        if source.fasta is None and not tables_only:
            raise ReferenceBuildError(f"Genome {source.name} has no --fasta; a STAR index needs one "
                                      "(only --tables-only may leave it out).")
    if compare_to is not None and not (compare_to / GENE_INFO_FILE).is_file():
        raise ReferenceBuildError(f"--compare-to {compare_to} is not a reference directory: it has no "
                                  f"{GENE_INFO_FILE}.")
    star = None if tables_only else shutil.which("STAR")
    if not tables_only and star is None:
        raise ReferenceBuildError("STAR is not on PATH. Activate the pipeline environment "
                                  "(environment.conda_env in the config), or pass --tables-only.")
    output_dir.parent.mkdir(parents=True, exist_ok=True)
    stage = output_dir.with_name(f".{output_dir.name}.building-{os.getpid()}-{time.time_ns()}")
    process = stage / "process"
    process.mkdir(parents=True)
    try:
        annotations, genome_entries, contigs = [], [], []
        fasta_out = None if tables_only else (process / "genome.fas").open("wb")
        try:
            with (process / "genes.gtf").open("w", encoding="utf-8", newline="") as genes_out, \
                    (process / "exons.gtf").open("w", encoding="utf-8", newline="") as exons_out:
                for source in sources:
                    _say(f"{source.name}: reading {source.gtf}")
                    annotation = parse_gtf(source, genes_out, exons_out)
                    entry = {"genome": source.name, "gtf": str(source.gtf), "gtf_sha256": sha256_file(source.gtf),
                             "fasta": None, "fasta_sha256": None, "contigs": None, "genome_length": None,
                             **annotation.summary}
                    if source.fasta is not None:
                        _say(f"{source.name}: reading {source.fasta}")
                        lengths = read_fasta(source, fasta_out)
                        check_contigs(annotation, lengths, source)
                        contigs.extend(lengths)
                        entry.update(fasta=str(source.fasta), fasta_sha256=sha256_file(source.fasta),
                                     contigs=len(lengths), genome_length=sum(lengths.values()))
                    _say(f"{source.name}: {entry['genes']} genes, {entry['exon_rows']} exon records, "
                         f"{entry['genes_without_exons']} gene(s) without exons, name key {entry['name_key']}, "
                         f"biotype key {entry['biotype_key']}")
                    annotations.append(annotation)
                    genome_entries.append(entry)
        finally:
            if fasta_out is not None:
                fasta_out.close()
        rows, gene_info = gene_tables(annotations)
        write_tables(stage, rows, gene_info)
        comparison = None
        if compare_to is not None:
            comparison = compare_references(stage, compare_to)
            comparison["built"] = str(output_dir)
            print(format_comparison(comparison), flush=True)
        star_entry = None
        if star is not None:
            command = star_command(star, stage, threads, sa_index_nbases=sa_index_nbases,
                                   sa_sparse_d=sa_sparse_d, limit_ram=limit_ram)
            _say("running " + shlex.join(command))
            version = run_star(command, stage, threads, contigs)
            star_entry = {"executable": star, "version": version, "command": command, "staging_dir": str(stage)}
            compress(process / "genome.fas", threads)
        compress(process / "genes.gtf", threads)
        compress(process / "exons.gtf", threads)
        reference = load_gex_reference(stage)
        manifest = {
            "schema_version": MANIFEST_SCHEMA, "format": "csm-gex-reference", "complete": True,
            "builder": "scripts/build_gex_reference.py",
            "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "tables_only": tables_only, "gtf_dict_stepsize": GTF_DICT_STEPSIZE,
            "genomes": genome_entries, "genes": len(rows), "star": star_entry,
            "artifacts": {name: sha256_file(stage / name) for name in (ALL_GENES_FILE, GENE_INFO_FILE)},
            "reference_identity": reference.identity, "comparison": comparison,
        }
        with (stage / MANIFEST_FILE).open("w", encoding="utf-8") as handle:
            json.dump(manifest, handle, indent=2, sort_keys=True)
            handle.write("\n")
        stage.rename(output_dir)
    except BaseException:
        if (process / STAR_LOG).is_file():
            shutil.copyfile(process / STAR_LOG, output_dir.with_name(output_dir.name + ".failed.log"))
        shutil.rmtree(stage, ignore_errors=True)
        raise
    _say(f"wrote {output_dir} ({len(rows)} genes, identity {reference.identity})")
    return manifest


def parse_arguments(argv: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--genome-name", action="append", required=True, metavar="NAME",
                        help="Genome label, letters, digits and dashes (for example hg38); once per genome")
    parser.add_argument("--gtf", action="append", required=True, metavar="GTF",
                        help="Annotation of that genome (plain or gzip); once per genome")
    parser.add_argument("--fasta", action="append", default=[], metavar="FASTA",
                        help="Sequence of that genome (plain or gzip); once per genome, optional with --tables-only")
    parser.add_argument("--output-dir", required=True, help="Reference directory to create; must not exist")
    parser.add_argument("--threads", type=int, default=1, help="Threads for STAR and pigz (default 1)")
    parser.add_argument("--tables-only", action="store_true",
                        help="Write the gene tables and annotation copies; skip the FASTA and the STAR index")
    parser.add_argument("--compare-to", metavar="GENOME_DIR",
                        help="Existing reference directory to diff the new tables against (exit 1 on difference)")
    parser.add_argument("--genome-sa-index-nbases", type=int, default=14, help="STAR --genomeSAindexNbases")
    parser.add_argument("--genome-sa-sparse-d", type=int, default=2, help="STAR --genomeSAsparseD")
    parser.add_argument("--limit-genome-generate-ram", type=int, default=24_000_000_000,
                        help="STAR --limitGenomeGenerateRAM, bytes")
    args = parser.parse_args(argv)
    if args.threads < 1:
        parser.error("--threads must be positive")
    if len(args.gtf) != len(args.genome_name):
        parser.error(f"--genome-name was given {len(args.genome_name)} time(s) and --gtf {len(args.gtf)}; "
                     "give one --gtf per --genome-name")
    if len(args.fasta) != len(args.genome_name) and not (args.tables_only and not args.fasta):
        parser.error(f"--genome-name was given {len(args.genome_name)} time(s) and --fasta {len(args.fasta)}; "
                     "give one --fasta per --genome-name (it may be left out only with --tables-only)")
    for name in args.genome_name:
        if _GENOME_NAME.fullmatch(name) is None:
            parser.error(f"--genome-name {name!r} may hold only letters, digits and dashes (no underscore: the "
                         "name is joined to contig names with one)")
    if len(set(args.genome_name)) != len(args.genome_name):
        parser.error("each --genome-name must be given once; merge the inputs of one genome into one FASTA and GTF")
    return args


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_arguments(argv)
    fastas = args.fasta or [None] * len(args.genome_name)
    sources = [GenomeSource(name, Path(gtf).expanduser().resolve(),
                            None if fasta is None else Path(fasta).expanduser().resolve())
               for name, gtf, fasta in zip(args.genome_name, args.gtf, fastas)]
    try:
        manifest = build(
            sources, Path(args.output_dir).expanduser().resolve(), threads=args.threads,
            tables_only=args.tables_only,
            compare_to=None if args.compare_to is None else Path(args.compare_to).expanduser().resolve(),
            sa_index_nbases=args.genome_sa_index_nbases, sa_sparse_d=args.genome_sa_sparse_d,
            limit_ram=args.limit_genome_generate_ram)
    except (ReferenceBuildError, GexReferenceError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2
    except Exception:
        # Exit code 1 is reserved for "tables differ"; every failure is 2.
        traceback.print_exc()
        return 2
    return 1 if manifest["comparison"] is not None and not manifest["comparison"]["identical"] else 0


if __name__ == "__main__":
    sys.exit(main())
