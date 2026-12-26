"""Read a GEX reference directory as plain data (DESIGN.md section 7.1).

A reference directory (``paths.genome_dir``) holds a STAR index plus two tables:

``all_genes.csv``
    Header ``gene_id,gene_name,genome``; gene names may carry literal double
    quotes, which are stripped on load.
``gene_info.json``
    One JSON object with the keys in ``GENE_INFO_KEYS``:

    - ``gene_starts`` / ``gene_ends``: ``{gene_id: int}``, 0-based, inclusive on
      both ends;
    - ``gene_id_to_chrom`` / ``_strand`` / ``_name`` / ``_genome`` / ``_biotype``:
      ``{gene_id: str}`` (contig names carry the ``<genome>_`` prefix of the
      STAR index);
    - ``gtf_dict_stepsize``: bin width of the spatial index;
    - ``gene_bins``: ``{"<chrom>:<bin_start>:<strand>": [gene_id, ...]}``; the
      stored list order is the tie-break order of gene assignment (files also
      hold an empty ``"<chrom>:<bin_start>"`` entry per bin, which is ignored);
    - ``genes_to_exons``: ``{gene_id: {"<exon_start>": exon_end}}``, 0-based
      inclusive.

Directories written by ``scripts/build_gex_reference.py`` and by Parse's
``mkref`` both follow this layout, and this module opens either one without
importing any vendor code.

The loader is strict: the two tables must describe the same genes, and a
malformed directory raises ``GexReferenceError`` instead of yielding a
reference that would silently drop reads.
"""
from __future__ import annotations

import hashlib
import io
import json
from bisect import bisect_left
from collections import Counter
from dataclasses import dataclass
from operator import itemgetter
from pathlib import Path
from typing import Any, Iterable, Mapping

import pandas as pd

ALL_GENES_FILE = "all_genes.csv"
GENE_INFO_FILE = "gene_info.json"
ALL_GENES_COLUMNS = ("gene_id", "gene_name", "genome")
GENE_INFO_KEYS = (
    "gene_bins", "genes_to_exons", "gene_starts", "gene_ends", "gtf_dict_stepsize",
    "gene_id_to_name", "gene_id_to_genome", "gene_id_to_chrom", "gene_id_to_strand",
    "gene_id_to_biotype",
)
_PER_GENE_KEYS = (
    "gene_starts", "gene_ends", "gene_id_to_name", "gene_id_to_genome", "gene_id_to_chrom",
    "gene_id_to_strand", "gene_id_to_biotype",
)
_REMEDY = ("paths.genome_dir must name a reference directory holding gene_info.json and "
           "all_genes.csv; build one with scripts/build_gex_reference.py")
_EXON_END = itemgetter(1)


class GexReferenceError(ValueError):
    """The reference directory is missing, incomplete or internally inconsistent."""


@dataclass(frozen=True, eq=False)
class GexReference:
    """Gene tables of one reference directory.

    Coordinates are 0-based and inclusive on both ends. ``all_genes`` is sorted
    by ``gene_id`` in code-point order, which is the matrix column order; its
    three columns hold Python strings (``object`` dtype) and ``gene_name`` has
    no quote characters. Every per-gene dict, ``merged_exons`` included, has
    exactly the gene ids of ``all_genes`` (a gene without exons maps to an
    empty list). ``gene_bins`` keeps only non-empty bins.
    """

    genome_dir: str
    identity: str
    all_genes: pd.DataFrame
    genomes: list[str]
    gene_biotype: dict[str, str]
    gene_strand: dict[str, str]
    gene_chrom: dict[str, str]
    gene_starts: dict[str, int]
    gene_ends: dict[str, int]
    gene_bins: dict[str, list[str]]
    gtf_dict_stepsize: int
    merged_exons: dict[str, list[tuple[int, int]]]

    def __getitem__(self, key: str) -> Any:
        """Dict-style access to a field, as ``run_star_fractional.candidate_genes`` uses it."""
        if key not in self.__dataclass_fields__:
            raise KeyError(key)
        return getattr(self, key)

    def ordered_candidates(self, chrom: str, strand: str, first: int, last: int) -> list[str]:
        """Genes on ``strand`` of ``chrom`` whose span contains ``first`` … ``last``.

        ``first`` and ``last`` are the first and last aligned reference
        positions of a record (0-based, inclusive): ``reference_start`` and
        ``reference_end - 1``. The result keeps the stored bin-list order, so
        "first maximum wins" in the caller reproduces the reference's
        tie-break. An unknown contig or an empty bin gives an empty list.
        """
        step = self.gtf_dict_stepsize
        starts, ends = self.gene_starts, self.gene_ends
        return [gene for gene in self.gene_bins.get(f"{chrom}:{first // step * step}:{strand}", ())
                if starts[gene] <= first and last <= ends[gene]]

    def exonic_fraction(self, gene_id: str, blocks: Iterable[tuple[int, int]]) -> float:
        """Fraction of aligned reference positions inside the gene's merged exons.

        ``blocks`` are the gapless aligned blocks of one record as
        ``pysam.AlignedSegment.get_blocks()`` returns them: 0-based
        ``(start, end)`` pairs with ``end`` exclusive, not overlapping each
        other. Deletions and introns contribute no positions. No positions, or
        a gene without exons, give 0.0.
        """
        exons = self.merged_exons[gene_id]
        total = inside = 0
        for start, end in blocks:
            total += end - start
            index = bisect_left(exons, start, key=_EXON_END)
            while index < len(exons) and exons[index][0] < end:
                exon_start, exon_end = exons[index]
                inside += min(end, exon_end + 1) - max(start, exon_start)
                index += 1
        return inside / total if total else 0.0


def merge_exons(exons: Mapping[int, int]) -> list[tuple[int, int]]:
    """Sort ``{start: end}`` exons by start and merge overlapping or adjacent ones.

    Coordinates are 0-based inclusive; two intervals merge when the next start
    is at most one past the previous end.
    """
    merged: list[tuple[int, int]] = []
    for start, end in sorted(exons.items()):
        if merged and start <= merged[-1][1] + 1:
            if end > merged[-1][1]:
                merged[-1] = (merged[-1][0], end)
        else:
            merged.append((start, end))
    return merged


def _read_bytes(path: Path) -> bytes:
    if not path.is_file():
        raise GexReferenceError(f"GEX reference file is missing: {path}. {_REMEDY}.")
    return path.read_bytes()


def _identity(all_genes: bytes, gene_info: bytes) -> str:
    artifacts = {ALL_GENES_FILE: hashlib.sha256(all_genes).hexdigest(),
                 GENE_INFO_FILE: hashlib.sha256(gene_info).hexdigest()}
    return hashlib.sha256(json.dumps(artifacts, sort_keys=True).encode()).hexdigest()


def reference_identity(genome_dir: str | Path) -> str:
    """SHA-256 over the hashes of ``gene_info.json`` and ``all_genes.csv``.

    Equal to ``gex_alignment.star_reference_identity`` for the same directory.
    """
    root = Path(genome_dir).expanduser()
    return _identity(_read_bytes(root / ALL_GENES_FILE), _read_bytes(root / GENE_INFO_FILE))


def _integer(value: Any, path: Path, what: str) -> int:
    if isinstance(value, bool) or not isinstance(value, int):
        raise GexReferenceError(f"{path}: {what} must be an integer, found {value!r}.")
    return value


def parse_gene_info(payload: bytes, path: Path) -> dict[str, Any]:
    """Decode ``gene_info.json`` and check that every documented key is present."""
    try:
        info = json.loads(payload)
    except json.JSONDecodeError as error:
        raise GexReferenceError(f"{path} is not valid JSON ({error}). {_REMEDY}.") from error
    if not isinstance(info, dict):
        raise GexReferenceError(f"{path} must hold one JSON object. {_REMEDY}.")
    missing = [key for key in GENE_INFO_KEYS if key not in info]
    if missing:
        raise GexReferenceError(f"{path} lacks the key(s) {', '.join(missing)}. {_REMEDY}.")
    for key in GENE_INFO_KEYS:
        if key != "gtf_dict_stepsize" and not isinstance(info[key], dict):
            raise GexReferenceError(f"{path}: {key} must be a JSON object.")
    return info


def read_exon_maps(genome_dir: str | Path) -> dict[str, dict[int, int]]:
    """Unmerged ``{gene_id: {exon_start: exon_end}}`` of a reference directory."""
    path = Path(genome_dir).expanduser() / GENE_INFO_FILE
    return _exon_maps(parse_gene_info(_read_bytes(path), path), path)


def _exon_maps(info: Mapping[str, Any], path: Path) -> dict[str, dict[int, int]]:
    maps: dict[str, dict[int, int]] = {}
    for gene, exons in info["genes_to_exons"].items():
        if not isinstance(exons, dict):
            raise GexReferenceError(f"{path}: genes_to_exons[{gene!r}] must be a JSON object.")
        parsed: dict[int, int] = {}
        for start_text, end in exons.items():
            if not start_text.isdecimal():
                raise GexReferenceError(f"{path}: exon start {start_text!r} of {gene} is not a non-negative "
                                        "integer.")
            start = int(start_text)
            if _integer(end, path, f"exon end of {gene}") < start:
                raise GexReferenceError(f"{path}: exon {start}-{end} of {gene} ends before it starts.")
            parsed[start] = end
        maps[gene] = parsed
    return maps


def _examples(values: Iterable[str]) -> str:
    listed = sorted(values)
    return ", ".join(listed[:5]) + (f" … ({len(listed)} in total)" if len(listed) > 5 else "")


def _read_all_genes(payload: bytes, path: Path) -> tuple[list[str], list[str], list[str]]:
    try:
        table = pd.read_csv(io.BytesIO(payload), dtype=str, keep_default_na=False)
    except (pd.errors.ParserError, pd.errors.EmptyDataError, UnicodeDecodeError) as error:
        raise GexReferenceError(f"{path} is not a readable CSV table ({error}). {_REMEDY}.") from error
    missing = [column for column in ALL_GENES_COLUMNS if column not in table.columns]
    if missing:
        raise GexReferenceError(f"{path} lacks the column(s) {', '.join(missing)}; expected the header "
                                f"{','.join(ALL_GENES_COLUMNS)}. {_REMEDY}.")
    gene_ids = table["gene_id"].tolist()
    names = [name.strip('"') for name in table["gene_name"].tolist()]
    genomes = table["genome"].tolist()
    if not gene_ids:
        raise GexReferenceError(f"{path} lists no genes. {_REMEDY}.")
    if "" in gene_ids:
        raise GexReferenceError(f"{path} has a row with an empty gene_id.")
    repeated = [gene for gene, count in Counter(gene_ids).items() if count > 1]
    if repeated:
        raise GexReferenceError(f"{path} repeats gene_id {_examples(repeated)}; gene ids must be unique "
                                "across genomes.")
    order = sorted(range(len(gene_ids)), key=gene_ids.__getitem__)
    return ([gene_ids[index] for index in order], [names[index] for index in order],
            [genomes[index] for index in order])


def load_gex_reference(genome_dir: str | Path) -> GexReference:
    """Load ``all_genes.csv`` and ``gene_info.json`` of ``genome_dir``.

    Raises ``GexReferenceError`` when a file is missing or malformed, when the
    two tables disagree on gene ids, names or genome labels, or when the
    spatial index names a gene the tables do not have.
    """
    root = Path(genome_dir).expanduser()
    if not root.is_dir():
        raise GexReferenceError(f"GEX reference directory does not exist: {root}. {_REMEDY}.")
    genes_path, info_path = root / ALL_GENES_FILE, root / GENE_INFO_FILE
    genes_bytes, info_bytes = _read_bytes(genes_path), _read_bytes(info_path)
    gene_ids, names, genome_labels = _read_all_genes(genes_bytes, genes_path)
    info = parse_gene_info(info_bytes, info_path)

    known = set(gene_ids)
    for key in _PER_GENE_KEYS:
        if info[key].keys() != known:
            absent, extra = known - info[key].keys(), info[key].keys() - known
            detail = "; ".join(text for text in (
                f"missing from {key}: {_examples(absent)}" if absent else "",
                f"only in {key}: {_examples(extra)}" if extra else "") if text)
            raise GexReferenceError(f"{info_path} ({key}) and {genes_path} list different genes ({detail}). "
                                    "Both files must come from one build; rebuild the reference with "
                                    "scripts/build_gex_reference.py.")
    for label, column, key in (("gene_name", names, "gene_id_to_name"), ("genome", genome_labels, "gene_id_to_genome")):
        stored = info[key]
        differing = [gene for gene, value in zip(gene_ids, column)
                     if not isinstance(stored[gene], str) or stored[gene].strip('"') != value]
        if differing:
            raise GexReferenceError(f"{genes_path} and {info_path} disagree on {label} for {_examples(differing)}. "
                                    "Both files must come from one build; rebuild the reference with "
                                    "scripts/build_gex_reference.py.")

    step = _integer(info["gtf_dict_stepsize"], info_path, "gtf_dict_stepsize")
    if step < 1:
        raise GexReferenceError(f"{info_path}: gtf_dict_stepsize must be positive, found {step}.")
    starts = {gene: _integer(info["gene_starts"][gene], info_path, f"gene_starts[{gene}]") for gene in gene_ids}
    ends = {gene: _integer(info["gene_ends"][gene], info_path, f"gene_ends[{gene}]") for gene in gene_ids}
    strands, chroms, biotypes = ({gene: info[key][gene] for gene in gene_ids}
                                 for key in ("gene_id_to_strand", "gene_id_to_chrom", "gene_id_to_biotype"))
    for gene in gene_ids:
        if ends[gene] < starts[gene] or starts[gene] < 0:
            raise GexReferenceError(f"{info_path}: gene {gene} has the span {starts[gene]}-{ends[gene]}.")
        if strands[gene] not in ("+", "-"):
            raise GexReferenceError(f"{info_path}: gene {gene} has strand {strands[gene]!r}; expected + or -.")
        if not isinstance(chroms[gene], str) or not chroms[gene]:
            raise GexReferenceError(f"{info_path}: gene {gene} has no contig in gene_id_to_chrom.")
        if not isinstance(biotypes[gene], str):
            raise GexReferenceError(f"{info_path}: gene {gene} has a non-string biotype {biotypes[gene]!r}.")

    bins: dict[str, list[str]] = {}
    for key, members in info["gene_bins"].items():
        if not isinstance(members, list):
            raise GexReferenceError(f"{info_path}: gene_bins[{key!r}] must be a list of gene ids.")
        if not members:
            continue
        unknown = [gene for gene in members if not isinstance(gene, str) or gene not in known]
        if unknown:
            raise GexReferenceError(f"{info_path}: gene_bins[{key!r}] names {unknown[0]!r}, which {genes_path} "
                                    "does not list. Rebuild the reference with scripts/build_gex_reference.py.")
        bins[key] = list(members)

    exon_maps = _exon_maps(info, info_path)
    merged = {gene: merge_exons(exon_maps.get(gene, {})) for gene in gene_ids}
    all_genes = pd.DataFrame({column: pd.Series(values, dtype=object) for column, values in
                              zip(ALL_GENES_COLUMNS, (gene_ids, names, genome_labels))})
    return GexReference(
        genome_dir=str(root), identity=_identity(genes_bytes, info_bytes), all_genes=all_genes,
        genomes=sorted(set(genome_labels)), gene_biotype=biotypes, gene_strand=strands, gene_chrom=chroms,
        gene_starts=starts, gene_ends=ends, gene_bins=bins, gtf_dict_stepsize=step, merged_exons=merged)
