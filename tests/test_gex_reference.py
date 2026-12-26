"""Reference loader and native builder (DESIGN.md section 7.1) on a synthetic mini genome.

Run from the repository root:
``python -m unittest discover -s tests -p 'test_gex_reference.py' -v``.
Nothing here needs STAR: the index step is exercised with a stand-in executable.
"""
import contextlib
import gzip
import hashlib
import io
import itertools
import json
import os
import random
import stat
import subprocess
import sys
import tempfile
import time
import types
import unittest
from pathlib import Path
from unittest.mock import patch

from scripts import build_gex_reference as builder
from scripts import gex_reference
from scripts.gex_reference import GexReferenceError, load_gex_reference, merge_exons, reference_identity


def gtf_line(chrom, feature, start, end, strand, attributes):
    return "\t".join([chrom, "synthetic", feature, str(start), str(end), ".", strand, ".", attributes])


def attributes(gene_id, name=None, biotype=None, transcript=None):
    text = f'gene_id "{gene_id}";'
    if transcript:
        text += f' transcript_id "{transcript}";'
    if biotype:
        text += f' gene_type "{biotype}";'
    if name:
        text += f' gene_name "{name}";'
    return text + " level 2;"


# 1-based GTF coordinates; records are deliberately not in gene-id order.
HUMAN_GTF_LINES = [
    "##description: synthetic annotation",
    gtf_line("chr1", "gene", 2001, 8000, "-", attributes("G0003", "GAMMA", "protein_coding")),
    gtf_line("chr1", "exon", 2001, 8000, "-", attributes("G0003", "GAMMA", "protein_coding", "T3")),
    gtf_line("chr1", "gene", 1001, 9000, "+", attributes("G0001", "ALPHA", "protein_coding")),
    gtf_line("chr1", "transcript", 1001, 9000, "+", attributes("G0001", "ALPHA", "protein_coding", "T1a")),
    gtf_line("chr1", "exon", 1001, 2000, "+", attributes("G0001", "ALPHA", "protein_coding", "T1a")),
    gtf_line("chr1", "CDS", 1101, 1900, "+", attributes("G0001", "ALPHA", "protein_coding", "T1a")),
    gtf_line("chr1", "exon", 3001, 4000, "+", attributes("G0001", "ALPHA", "protein_coding", "T1a")),
    # Same start as the first exon and later in the file: this record wins.
    gtf_line("chr1", "exon", 1001, 1500, "+", attributes("G0001", "ALPHA", "protein_coding", "T1b")),
    # Adjacent to the winning exon: merged with it.
    gtf_line("chr1", "exon", 1501, 1800, "+", attributes("G0001", "ALPHA", "protein_coding", "T1b")),
    gtf_line("chr1", "gene", 5001, 25000, "+", attributes("G0002", "BETA-AS1", "lncRNA")),
    gtf_line("chr1", "exon", 5001, 6000, "+", attributes("G0002", "BETA-AS1", "lncRNA", "T2")),
    gtf_line("chr1", "exon", 5501, 7000, "+", attributes("G0002", "BETA-AS1", "lncRNA", "T2b")),
    gtf_line("chr1", "exon", 24001, 25000, "+", attributes("G0002", "BETA-AS1", "lncRNA", "T2")),
    # No gene_name and no exon.
    gtf_line("chr1", "gene", 3001, 3500, "+", attributes("G0004", None, "protein_coding")),
    # End on a bin boundary (0-based 9000-10000).
    gtf_line("chr1", "gene", 9001, 10001, "-", attributes("G0009", "EDGE.1", "protein_coding")),
    gtf_line("chr1", "exon", 9001, 10001, "-", attributes("G0009", "EDGE.1", "protein_coding", "T9")),
    # Two genes sharing one symbol.
    gtf_line("chr2", "gene", 2001, 2600, "-", attributes("G0006", "DUP", "protein_coding")),
    gtf_line("chr2", "exon", 2001, 2600, "-", attributes("G0006", "DUP", "protein_coding", "T6")),
    gtf_line("chr2", "gene", 101, 600, "+", attributes("G0005", "DUP", "protein_coding")),
    gtf_line("chr2", "exon", 101, 600, "+", attributes("G0005", "DUP", "protein_coding", "T5")),
    # Unsafe characters in the name, no biotype attribute.
    gtf_line("chr2", "gene", 10001, 12000, "+", attributes("G0007", "ZETA (1)/x")),
    gtf_line("chr2", "exon", 10001, 10500, "+", attributes("G0007", "ZETA (1)/x", None, "T7")),
    gtf_line("chrM", "gene", 1, 500, "+", attributes("G0008", "MT-RNR1", "Mt_rRNA")),
    gtf_line("chrM", "exon", 1, 500, "+", attributes("G0008", "MT-RNR1", "Mt_rRNA", "T8")),
    # Dropped: records without a gene id. Kept in the raw exon map only: an exon of an undeclared gene.
    gtf_line("chr2", "gene", 5001, 5100, "+", 'gene_id ""; gene_name "NOID";'),
    gtf_line("chr2", "exon", 5001, 5100, "+", 'transcript_id "T0";'),
    gtf_line("chr2", "exon", 7001, 7100, "+", attributes("G9999", None, None, "T9999")),
    "",
]
HUMAN_CONTIGS = {"chr1": 30000, "chr2": 12000, "chrM": 500}

EXPECTED_BINS = {
    "hsA_chr1:0:+": ["G0001", "G0002", "G0004"],
    "hsA_chr1:10000:+": ["G0001", "G0002", "G0004"],
    "hsA_chr1:20000:+": ["G0002"],
    "hsA_chr1:30000:+": ["G0002"],
    "hsA_chr1:0:-": ["G0003", "G0009"],
    "hsA_chr1:10000:-": ["G0003", "G0009"],
    "hsA_chr2:0:+": ["G0005"],
    "hsA_chr2:10000:+": ["G0005", "G0007"],
    "hsA_chr2:20000:+": ["G0007"],
    "hsA_chr2:0:-": ["G0006"],
    "hsA_chr2:10000:-": ["G0006"],
    "hsA_chrM:0:+": ["G0008"],
    "hsA_chrM:10000:+": ["G0008"],
}
EXPECTED_GENES = {  # gene_id: (name, chrom, strand, start, end, biotype), 0-based inclusive
    "G0001": ("ALPHA", "hsA_chr1", "+", 1000, 8999, "protein_coding"),
    "G0002": ("BETA-AS1", "hsA_chr1", "+", 5000, 24999, "lncRNA"),
    "G0003": ("GAMMA", "hsA_chr1", "-", 2000, 7999, "protein_coding"),
    "G0004": ("G0004", "hsA_chr1", "+", 3000, 3499, "protein_coding"),
    "G0005": ("DUP", "hsA_chr2", "+", 100, 599, "protein_coding"),
    "G0006": ("DUP", "hsA_chr2", "-", 2000, 2599, "protein_coding"),
    "G0007": ("ZETA__1__x", "hsA_chr2", "+", 10000, 11999, "NA"),
    "G0008": ("MT-RNR1", "hsA_chrM", "+", 0, 499, "Mt_rRNA"),
    "G0009": ("EDGE.1", "hsA_chr1", "-", 9000, 10000, "protein_coding"),
}
EXPECTED_MERGED_EXONS = {
    "G0001": [(1000, 1799), (3000, 3999)],
    "G0002": [(5000, 6999), (24000, 24999)],
    "G0003": [(2000, 7999)],
    "G0004": [],
    "G0005": [(100, 599)],
    "G0006": [(2000, 2599)],
    "G0007": [(10000, 10499)],
    "G0008": [(0, 499)],
    "G0009": [(9000, 10000)],
}

MOUSE_GTF_LINES = [
    gtf_line("chr1", "gene", 101, 900, "+", attributes("G0001b", "Alpha", "protein_coding")),
    gtf_line("chr1", "exon", 101, 900, "+", attributes("G0001b", "Alpha", "protein_coding", "M1")),
    gtf_line("chr1", "gene", 2001, 2500, "-", attributes("A0001", "Early", "lncRNA")),
    gtf_line("chr1", "exon", 2001, 2500, "-", attributes("A0001", "Early", "lncRNA", "M2")),
]
MOUSE_CONTIGS = {"chr1": 4000}


def write_text(path, lines, compressed=False):
    payload = "\n".join(lines) + ("\n" if lines and lines[-1] else "")
    if compressed:
        with gzip.open(path, "wt") as handle:
            handle.write(payload)
    else:
        Path(path).write_text(payload)
    return Path(path)


def write_fasta(path, contigs, compressed=False):
    lines = []
    for name, length in contigs.items():
        lines.append(f">{name} synthetic contig")
        sequence = ("ACGT" * (length // 4 + 1))[:length]
        lines.extend(sequence[index:index + 60] for index in range(0, length, 60))
        lines.append("")  # blank lines are dropped
    return write_text(path, lines, compressed)


def run_builder(*arguments):
    """Call the CLI in process; return (exit code, stdout, stderr)."""
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        try:
            code = builder.main([str(argument) for argument in arguments])
        except SystemExit as stop:  # argparse usage errors
            code = stop.code
    return code, out.getvalue(), err.getvalue()


FAKE_STAR = '''#!{python}
"""Stand-in for STAR: records its call and writes placeholder index files."""
import json, os, sys
arguments = sys.argv[1:]
if arguments == ["--version"]:
    print("2.7.11b")
    sys.exit(0)
options = dict(zip(arguments[::2], arguments[1::2]))
genome_dir = options["--genomeDir"]
if os.environ.get("FAKE_STAR_FAIL"):
    print("EXITING because of a simulated failure")
    sys.exit(104)
names = [line[1:].split()[0] for line in open(options["--genomeFastaFiles"]) if line.startswith(">")]
with open(os.path.join(genome_dir, "chrName.txt"), "w") as handle:
    handle.write("".join(name + "\\n" for name in names))
for name in ("Genome", "SA", "SAindex", "genomeParameters.txt"):
    with open(os.path.join(genome_dir, name), "w") as handle:
        handle.write("placeholder\\n")
exon_lines = sum(1 for _ in open(options["--sjdbGTFfile"]))
with open(os.path.join(genome_dir, "fake_star_call.json"), "w") as handle:
    json.dump({{"argv": arguments, "omp": os.environ.get("OMP_NUM_THREADS"), "exon_lines": exon_lines}}, handle)
print("finished successfully")
'''


class SyntheticGenome(unittest.TestCase):
    """Shared temporary inputs: a human-like and a mouse-like mini genome."""

    @classmethod
    def setUpClass(cls):
        cls._directory = tempfile.TemporaryDirectory(prefix="gex-reference-test-")
        cls.root = Path(cls._directory.name).resolve()
        cls._serial = itertools.count()
        cls.human_gtf = write_text(cls.root / "human.gtf", HUMAN_GTF_LINES)
        cls.human_fasta = write_fasta(cls.root / "human.fa", HUMAN_CONTIGS)
        cls.mouse_gtf = write_text(cls.root / "mouse.gtf", MOUSE_GTF_LINES)
        cls.mouse_fasta = write_fasta(cls.root / "mouse.fa", MOUSE_CONTIGS)
        cls.tables = cls.root / "tables_reference"
        code, cls.build_stdout, cls.build_stderr = run_builder(
            "--genome-name", "hsA", "--gtf", cls.human_gtf, "--fasta", cls.human_fasta,
            "--output-dir", cls.tables, "--tables-only")
        if code != 0:
            raise AssertionError(f"tables-only build failed ({code}): {cls.build_stderr}")
        cls.reference = load_gex_reference(cls.tables)

    @classmethod
    def tearDownClass(cls):
        cls._directory.cleanup()

    def scratch(self, name):
        """A fresh path under the shared temporary directory."""
        return self.root / f"{self.id().rsplit('.', 1)[-1]}_{next(self._serial)}_{name}"


class TablesOnlyBuild(SyntheticGenome):
    def test_layout_of_a_tables_only_build(self):
        files = sorted(str(path.relative_to(self.tables)) for path in self.tables.rglob("*") if path.is_file())
        self.assertEqual(files, ["all_genes.csv", "gene_info.json", "gex_reference_manifest.json",
                                 "process/exons.gtf.gz", "process/genes.gtf.gz"])
        self.assertEqual([path.name for path in self.root.iterdir() if ".building-" in path.name], [])

    def test_all_genes_file_is_sorted_and_literally_quoted(self):
        lines = (self.tables / "all_genes.csv").read_text().splitlines()
        self.assertEqual(lines[0], "gene_id,gene_name,genome")
        self.assertEqual(lines[1:], [f'{gene},"{EXPECTED_GENES[gene][0]}",hsA' for gene in sorted(EXPECTED_GENES)])

    def test_gene_info_file_follows_the_documented_format(self):
        text = (self.tables / "gene_info.json").read_text()
        self.assertNotIn("\n", text)
        info = json.loads(text)
        self.assertEqual(list(info), list(gex_reference.GENE_INFO_KEYS))
        self.assertEqual(info["gtf_dict_stepsize"], 10000)
        self.assertEqual({key: members for key, members in info["gene_bins"].items() if members}, EXPECTED_BINS)
        # As in existing references: an empty strand-less entry per bin, ahead of the stranded one.
        self.assertEqual({key for key, members in info["gene_bins"].items() if not members},
                         {key.rsplit(":", 1)[0] for key in EXPECTED_BINS})
        self.assertEqual(list(info["gene_bins"])[:6], ["hsA_chr1:0", "hsA_chr1:0:+", "hsA_chr1:10000",
                                                       "hsA_chr1:10000:+", "hsA_chr1:20000", "hsA_chr1:20000:+"])
        # Spans are keyed in ascending gene id, the other objects in annotation order.
        self.assertEqual(list(info["gene_starts"]), sorted(EXPECTED_GENES))
        self.assertEqual(list(info["gene_ends"]), sorted(EXPECTED_GENES))
        annotation_order = ["G0003", "G0001", "G0002", "G0004", "G0009", "G0006", "G0005", "G0007", "G0008"]
        for key in ("gene_id_to_name", "gene_id_to_genome", "gene_id_to_chrom", "gene_id_to_strand",
                    "gene_id_to_biotype"):
            self.assertEqual(list(info[key]), annotation_order)
        self.assertEqual(list(info["genes_to_exons"]),
                         ["G0003", "G0001", "G0002", "G0009", "G0006", "G0005", "G0007", "G0008", "G9999"])
        self.assertEqual(info["gene_id_to_name"]["G0001"], '"ALPHA"')
        self.assertEqual(info["gene_id_to_name"]["G0004"], '"G0004"')
        self.assertEqual(info["gene_id_to_genome"], {gene: "hsA" for gene in EXPECTED_GENES})
        # Exon keys are strings; of two exons with one start the later record wins.
        self.assertEqual(info["genes_to_exons"]["G0001"], {"1000": 1499, "3000": 3999, "1500": 1799})
        self.assertEqual(list(info["genes_to_exons"]["G0001"]), ["1000", "3000", "1500"])
        self.assertEqual(info["genes_to_exons"]["G0002"], {"5000": 5999, "5500": 6999, "24000": 24999})
        self.assertNotIn("G0004", info["genes_to_exons"])
        self.assertEqual(info["genes_to_exons"]["G9999"], {"7000": 7099})

    def test_every_loaded_field(self):
        reference = self.reference
        genes = sorted(EXPECTED_GENES)
        self.assertEqual(reference.genome_dir, str(self.tables))
        self.assertEqual(list(reference.all_genes.columns), ["gene_id", "gene_name", "genome"])
        self.assertEqual(reference.all_genes["gene_id"].tolist(), genes)
        self.assertEqual(reference.all_genes["gene_name"].tolist(), [EXPECTED_GENES[gene][0] for gene in genes])
        self.assertEqual(reference.all_genes["genome"].tolist(), ["hsA"] * len(genes))
        self.assertEqual(reference.all_genes.index.tolist(), list(range(len(genes))))
        self.assertEqual(reference.genomes, ["hsA"])
        self.assertEqual(reference.gene_chrom, {gene: EXPECTED_GENES[gene][1] for gene in genes})
        self.assertEqual(reference.gene_strand, {gene: EXPECTED_GENES[gene][2] for gene in genes})
        self.assertEqual(reference.gene_starts, {gene: EXPECTED_GENES[gene][3] for gene in genes})
        self.assertEqual(reference.gene_ends, {gene: EXPECTED_GENES[gene][4] for gene in genes})
        self.assertEqual(reference.gene_biotype, {gene: EXPECTED_GENES[gene][5] for gene in genes})
        self.assertEqual(reference.gene_bins, EXPECTED_BINS)
        self.assertEqual(reference.gtf_dict_stepsize, 10000)
        self.assertEqual(reference.merged_exons, EXPECTED_MERGED_EXONS)
        for values in (reference.gene_starts, reference.gene_ends):
            self.assertTrue(all(type(value) is int for value in values.values()))

    def test_all_genes_columns_hold_plain_strings(self):
        for column in self.reference.all_genes.columns:
            self.assertEqual(self.reference.all_genes[column].dtype, object)
            self.assertTrue(all(type(value) is str for value in self.reference.all_genes[column]))

    def test_identity_is_the_pinned_formula(self):
        artifacts = {name: hashlib.sha256((self.tables / name).read_bytes()).hexdigest()
                     for name in ("gene_info.json", "all_genes.csv")}
        expected = hashlib.sha256(json.dumps(artifacts, sort_keys=True).encode()).hexdigest()
        self.assertEqual(self.reference.identity, expected)
        self.assertEqual(reference_identity(self.tables), expected)

    def test_identity_equals_star_reference_identity(self):
        try:
            from scripts.gex_alignment import star_reference_identity
        except ImportError as error:
            self.skipTest(f"scripts.gex_alignment.star_reference_identity is not importable here: {error}")
        config = {"paths": {"genome_dir": str(self.tables)}}
        try:
            current = star_reference_identity(config, self.root / "config.yaml")
        except TypeError as error:
            self.skipTest(f"star_reference_identity no longer takes (config, config_path): {error}")
        self.assertEqual(self.reference.identity, current)

    def test_manifest_records_sources_and_identity(self):
        manifest = json.loads((self.tables / "gex_reference_manifest.json").read_text())
        self.assertTrue(manifest["complete"])
        self.assertTrue(manifest["tables_only"])
        self.assertIsNone(manifest["star"])
        self.assertIsNone(manifest["comparison"])
        self.assertEqual(manifest["genes"], 9)
        self.assertEqual(manifest["gtf_dict_stepsize"], 10000)
        self.assertEqual(manifest["reference_identity"], self.reference.identity)
        self.assertEqual(manifest["artifacts"]["all_genes.csv"],
                         hashlib.sha256((self.tables / "all_genes.csv").read_bytes()).hexdigest())
        (genome,) = manifest["genomes"]
        self.assertEqual(genome["genome"], "hsA")
        self.assertEqual(genome["gtf_sha256"], hashlib.sha256(self.human_gtf.read_bytes()).hexdigest())
        self.assertEqual(genome["fasta_sha256"], hashlib.sha256(self.human_fasta.read_bytes()).hexdigest())
        self.assertEqual((genome["contigs"], genome["genome_length"]), (3, 42500))
        self.assertEqual((genome["name_key"], genome["biotype_key"]), ("gene_name", "gene_type"))
        self.assertEqual(genome["gtf_records"], 27)
        self.assertEqual((genome["gene_rows"], genome["genes"], genome["exon_rows"]), (9, 9, 14))
        self.assertEqual((genome["gene_rows_without_gene_id"], genome["exon_rows_without_gene_id"]), (1, 1))
        self.assertEqual((genome["genes_without_exons"], genome["exon_gene_ids_without_gene_row"]), (1, 1))

    def test_annotation_copies_carry_prefixed_contigs(self):
        with gzip.open(self.tables / "process" / "genes.gtf.gz", "rt") as handle:
            genes = [line.rstrip("\n").split("\t") for line in handle]
        with gzip.open(self.tables / "process" / "exons.gtf.gz", "rt") as handle:
            exons = [line.rstrip("\n").split("\t") for line in handle]
        self.assertEqual(len(genes), 9)
        self.assertEqual(len(exons), 14)
        for fields in genes + exons:
            self.assertEqual(len(fields), 9)
            self.assertTrue(fields[0].startswith("hsA_chr"))
        self.assertEqual({fields[2] for fields in genes}, {"gene"})
        self.assertEqual({fields[2] for fields in exons}, {"exon"})
        # Coordinates stay 1-based in the annotation copies.
        self.assertEqual(genes[0][:5], ["hsA_chr1", "synthetic", "gene", "2001", "8000"])
        self.assertIn('transcript_id "T3"', exons[0][8])

    def test_gzip_inputs_give_the_same_tables(self):
        gtf = write_text(self.root / "human_copy.gtf.gz", HUMAN_GTF_LINES, compressed=True)
        fasta = write_fasta(self.root / "human_copy.fa.gz", HUMAN_CONTIGS, compressed=True)
        output = self.scratch("reference")
        code, _, err = run_builder("--genome-name", "hsA", "--gtf", gtf, "--fasta", fasta,
                                   "--output-dir", output, "--tables-only")
        self.assertEqual(code, 0, err)
        self.assertEqual(load_gex_reference(output).identity, self.reference.identity)

    def test_tables_only_does_not_need_a_fasta(self):
        output = self.scratch("reference")
        code, _, err = run_builder("--genome-name", "hsA", "--gtf", self.human_gtf,
                                   "--output-dir", output, "--tables-only")
        self.assertEqual(code, 0, err)
        self.assertEqual(load_gex_reference(output).identity, self.reference.identity)
        (genome,) = json.loads((output / "gex_reference_manifest.json").read_text())["genomes"]
        self.assertEqual((genome["fasta"], genome["fasta_sha256"], genome["contigs"]), (None, None, None))

    def test_two_genomes_share_one_sorted_table(self):
        output = self.scratch("reference")
        code, _, err = run_builder(
            "--genome-name", "hsA", "--gtf", self.human_gtf, "--fasta", self.human_fasta,
            "--genome-name", "mmB", "--gtf", self.mouse_gtf, "--fasta", self.mouse_fasta,
            "--output-dir", output, "--tables-only")
        self.assertEqual(code, 0, err)
        reference = load_gex_reference(output)
        self.assertEqual(reference.genomes, ["hsA", "mmB"])
        self.assertEqual(reference.all_genes["gene_id"].tolist(),
                         ["A0001", "G0001", "G0001b", "G0002", "G0003", "G0004", "G0005", "G0006", "G0007",
                          "G0008", "G0009"])
        self.assertEqual(reference.all_genes["genome"].tolist()[:3], ["mmB", "hsA", "mmB"])
        self.assertEqual(reference.gene_chrom["A0001"], "mmB_chr1")
        self.assertEqual(reference.gene_bins["mmB_chr1:0:-"], ["A0001"])
        self.assertEqual(reference.gene_bins["mmB_chr1:0:+"], ["G0001b"])
        self.assertEqual(reference.gene_bins["hsA_chr1:0:+"], EXPECTED_BINS["hsA_chr1:0:+"])
        self.assertEqual(reference.ordered_candidates("mmB_chr1", "+", 150, 200), ["G0001b"])
        self.assertEqual(reference.ordered_candidates("hsA_chr1", "+", 150, 200), [])

    def test_gene_rows_of_one_id_are_merged(self):
        gtf = write_text(self.root / "multirow.gtf", [
            gtf_line("chr2", "gene", 3001, 3500, "+", attributes("G0010", "FIRST", "lncRNA")),
            gtf_line("chr2", "gene", 3401, 4000, "+", attributes("G0010", "LAST", "protein_coding")),
            gtf_line("chr2", "exon", 3001, 4000, "+", attributes("G0010", "LAST", "protein_coding", "T")),
        ])
        output = self.scratch("reference")
        code, _, err = run_builder("--genome-name", "hsA", "--gtf", gtf, "--output-dir", output, "--tables-only")
        self.assertEqual(code, 0, err)
        reference = load_gex_reference(output)
        self.assertEqual((reference.gene_starts["G0010"], reference.gene_ends["G0010"]), (3000, 3999))
        self.assertEqual(reference.all_genes["gene_name"].tolist(), ["LAST"])
        self.assertEqual(reference.gene_biotype["G0010"], "protein_coding")


class AnnotationConventions(unittest.TestCase):
    def test_name_and_biotype_keys_follow_the_majority(self):
        ensembl = ['gene_id "E1"; gene_biotype "lncRNA"; gene_name "X";',
                   'gene_id "E2"; gene_biotype "protein_coding";']
        self.assertEqual(builder._dominant_key(ensembl, builder.BIOTYPE_KEYS), "gene_biotype")
        self.assertEqual(builder._dominant_key(ensembl, builder.NAME_KEYS), "gene_name")
        mixed = ['gene_id "E1"; gene_type "a"; Name "n1";', 'gene_id "E2"; gene_type "b"; Name "n2";',
                 'gene_id "E3"; gene_biotype "c"; gene_name "n3";']
        self.assertEqual(builder._dominant_key(mixed, builder.BIOTYPE_KEYS), "gene_type")
        self.assertEqual(builder._dominant_key(mixed, builder.NAME_KEYS), "Name")
        self.assertIsNone(builder._dominant_key(['gene_id "E1";'], builder.BIOTYPE_KEYS))
        # A tie goes to the key listed first.
        tie = ['gene_id "E1"; gene_type "a";', 'gene_id "E2"; gene_biotype "b";']
        self.assertEqual(builder._dominant_key(tie, builder.BIOTYPE_KEYS), "gene_biotype")

    def test_attribute_lookup_matches_whole_keys(self):
        biotype = builder._attribute_pattern("biotype")
        self.assertIsNone(builder._attribute(biotype, 'gene_id "E1"; gene_biotype "lncRNA";'))
        self.assertEqual(builder._attribute(biotype, 'gene_id "E1"; gene_biotype "x"; biotype "y";'), "y")
        gene_id = builder._attribute_pattern("gene_id")
        self.assertEqual(builder._attribute(gene_id, 'gene_id "ENSG1"; gene_version "5";'), "ENSG1")
        self.assertEqual(builder._attribute(gene_id, "gene_id ENSG2; level 2;"), "ENSG2")
        self.assertEqual(builder._attribute(gene_id, 'transcript_id "T"; gene_id "ENSG3"'), "ENSG3")
        self.assertEqual(builder._attribute(gene_id, 'gene_id "";'), "")
        self.assertIsNone(builder._attribute(None, 'gene_id "ENSG1";'))

    def test_attribute_lookup_is_quote_aware(self):
        """A quoted value may hold semicolons, spaces and text that looks like another attribute."""
        name = builder._attribute_pattern("gene_name")
        gene_id = builder._attribute_pattern("gene_id")
        decoy = 'gene_id "G1"; note "x; gene_name DECOY"; gene_name "REAL";'
        self.assertEqual(builder._attribute(name, decoy), "REAL")
        self.assertEqual(builder._attribute(gene_id, decoy), "G1")
        self.assertEqual(builder._attribute(builder._attribute_pattern("note"), decoy), "x; gene_name DECOY")
        # Quoted decoys, a decoy at the very start of a value, and a key that exists only inside a value.
        self.assertEqual(builder._attribute(name, 'gene_id "G1"; note "a; gene_name \'D\'; b"; gene_name REAL;'), "REAL")
        self.assertEqual(builder._attribute(name, 'note "gene_name DECOY"; gene_name "REAL"'), "REAL")
        self.assertEqual(builder._attribute(name, 'note ";gene_name DECOY;"; gene_name "REAL";'), "REAL")
        self.assertIsNone(builder._attribute(name, 'gene_id "G1"; note "x; gene_name DECOY";'))
        self.assertIsNone(builder._attribute(gene_id, 'note "; gene_id DECOY";'))
        # Several values in one attribute, and attributes without a value or without a key.
        self.assertEqual(builder._attribute(name, 'tag "a; gene_name D1" "b; gene_name D2"; gene_name "REAL";'), "REAL")
        self.assertEqual(builder._attribute(name, 'gene_id "G1";; flag ; gene_name "REAL";'), "REAL")
        # First occurrence wins; unquoted values and whole keys as before.
        self.assertEqual(builder._attribute(name, 'gene_name "ONE"; note "x; y"; gene_name "TWO";'), "ONE")
        self.assertEqual(builder._attribute(name, 'gene_id G1; note "x; y"; gene_name TWO; level 2'), "TWO")
        self.assertEqual(builder._attribute(name, '  gene_id "G1";\tgene_name\t"TAB NAME" ;'), "TAB NAME")
        self.assertIsNone(builder._attribute(name, 'gene_id "G1"; xgene_name "NO"; gene_name_x "NO";'))
        # A name attribute without a value is passed over for a later one, as before.
        self.assertEqual(builder._attribute(name, 'gene_name ; gene_name "LATER";'), "LATER")
        # The dominant key counts attributes, not text inside values.
        hidden = ['gene_id "E1"; note "x; gene_name D"; Name "n1";', 'gene_id "E2"; note "; gene_name D"; Name "n2";']
        self.assertEqual(builder._dominant_key(hidden, builder.NAME_KEYS), "Name")
        self.assertIsNone(builder._dominant_key(['gene_id "E1"; note "x; gene_type D";'], builder.BIOTYPE_KEYS))

    def test_attribute_lookup_is_linear_on_long_attribute_text(self):
        many = "".join(f'tag{number} "v; {number}"; ' for number in range(20000))
        name = builder._attribute_pattern("gene_name")
        started = time.monotonic()
        self.assertEqual(builder._attribute(name, many + 'gene_name "END";'), "END")
        self.assertIsNone(builder._attribute(name, many))
        self.assertIsNone(builder._attribute(name, many + 'note "unterminated'))
        self.assertLess(time.monotonic() - started, 5)

    def test_quoted_decoy_does_not_reach_the_tables(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            decoy = 'gene_id "G1"; note "x; gene_name DECOY; gene_type DECOYTYPE; gene_id DECOYID"; gene_type "lncRNA"; gene_name "REAL";'
            gtf = write_text(root / "decoy.gtf", [
                gtf_line("chr1", "gene", 101, 600, "+", decoy),
                gtf_line("chr1", "exon", 101, 600, "+", 'note "; gene_id DECOYID"; gene_id "G1"; transcript_id "T1";'),
            ])
            output = root / "reference"
            code, _, err = run_builder("--genome-name", "hsA", "--gtf", gtf, "--output-dir", output, "--tables-only")
            self.assertEqual(code, 0, err)
            reference = load_gex_reference(output)
        self.assertEqual(reference.all_genes["gene_id"].tolist(), ["G1"])
        self.assertEqual(reference.all_genes["gene_name"].tolist(), ["REAL"])
        self.assertEqual(reference.gene_biotype["G1"], "lncRNA")
        self.assertEqual(reference.exonic_fraction("G1", [(100, 600)]), 1.0)

    def test_gene_names_are_cleaned(self):
        self.assertEqual(builder.clean_gene_name("ZETA (1)/x"), "ZETA__1__x")
        self.assertEqual(builder.clean_gene_name("_HLA-A*01:01_"), "HLA-A_01:01")
        self.assertEqual(builder.clean_gene_name("RP11-34P13.7"), "RP11-34P13.7")

    def test_exon_merging(self):
        self.assertEqual(merge_exons({}), [])
        self.assertEqual(merge_exons({10: 19, 20: 29, 31: 40, 5: 12}), [(5, 29), (31, 40)])
        # A contained exon does not shorten the interval that holds it.
        self.assertEqual(merge_exons({0: 100, 10: 20, 101: 105}), [(0, 105)])


class CandidatesAndExons(SyntheticGenome):
    def test_candidates_need_full_containment_on_the_read_strand(self):
        find = self.reference.ordered_candidates
        self.assertEqual(find("hsA_chr1", "+", 5000, 8999), ["G0001", "G0002"])
        self.assertEqual(find("hsA_chr1", "+", 5000, 9000), ["G0002"])
        self.assertEqual(find("hsA_chr1", "+", 4999, 8999), ["G0001"])
        self.assertEqual(find("hsA_chr1", "+", 3100, 3200), ["G0001", "G0004"])
        self.assertEqual(find("hsA_chr1", "+", 12000, 12100), ["G0002"])
        self.assertEqual(find("hsA_chr1", "+", 24990, 25000), [])
        self.assertEqual(find("hsA_chr1", "-", 5000, 7999), ["G0003"])
        self.assertEqual(find("hsA_chr1", "-", 9000, 10000), ["G0009"])
        self.assertEqual(find("hsA_chr1", "-", 10000, 10000), ["G0009"])
        self.assertEqual(find("hsA_chr1", "-", 9000, 10001), [])
        self.assertEqual(find("hsA_chrM", "+", 0, 499), ["G0008"])
        self.assertEqual(find("hsA_chrM", "-", 0, 499), [])
        self.assertEqual(find("chr1", "+", 5000, 8999), [])
        self.assertEqual(find("hsA_chrUn", "+", 5000, 8999), [])

    def test_dict_style_access(self):
        reference = self.reference
        for key in ("gtf_dict_stepsize", "gene_bins", "gene_starts", "gene_ends", "all_genes", "merged_exons"):
            self.assertIs(reference[key], getattr(reference, key))
        with self.assertRaises(KeyError):
            reference["gene_id_to_name"]
        with self.assertRaises(KeyError):
            reference["ordered_candidates"]

    def test_existing_candidate_genes_accepts_the_reference(self):
        try:
            from scripts.run_star_fractional import candidate_genes
        except ImportError as error:
            self.skipTest(f"scripts.run_star_fractional is not importable in this environment: {error}")
        cases = [("hsA_chr1", False, 5000, 8999), ("hsA_chr1", False, 3100, 3200), ("hsA_chr1", True, 9000, 10000),
                 ("hsA_chr2", False, 10000, 10400), ("hsA_chr2", True, 2000, 2599), ("hsA_chr1", True, 100, 200)]
        for chrom, reverse, first, last in cases:
            read = types.SimpleNamespace(reference_name=chrom, is_reverse=reverse,
                                         get_reference_positions=lambda first=first, last=last: [first, last])
            ordered = self.reference.ordered_candidates(chrom, "-" if reverse else "+", first, last)
            self.assertEqual(candidate_genes(read, self.reference), set(ordered))

    def test_exonic_fraction(self):
        fraction = self.reference.exonic_fraction
        self.assertEqual(fraction("G0001", [(1000, 1100)]), 1.0)
        self.assertEqual(fraction("G0001", [(1750, 1850)]), 0.5)
        self.assertEqual(fraction("G0001", [(1790, 1800), (3000, 3030)]), 1.0)
        self.assertEqual(fraction("G0001", [(1799, 1801)]), 0.5)
        self.assertEqual(fraction("G0001", [(2000, 2100)]), 0.0)
        self.assertEqual(fraction("G0001", [(900, 4100)]), 1800 / 3200)
        self.assertEqual(fraction("G0001", [(3999, 4000)]), 1.0)
        self.assertEqual(fraction("G0001", [(4000, 4001)]), 0.0)
        self.assertEqual(fraction("G0001", iter([(1000, 1010), (1010, 1020)])), 1.0)
        self.assertEqual(fraction("G0004", [(3000, 3100)]), 0.0)
        self.assertEqual(fraction("G0001", []), 0.0)
        with self.assertRaises(KeyError):
            fraction("G9999", [(7000, 7050)])

    def test_exonic_fraction_matches_position_counting(self):
        generator = random.Random(20261224)
        exons = self.reference.merged_exons["G0002"]
        exonic = {position for start, end in exons for position in range(start, end + 1)}
        for _ in range(300):
            blocks, cursor = [], generator.randrange(4500, 25500)
            for _ in range(generator.randrange(1, 4)):
                length = generator.randrange(1, 120)
                blocks.append((cursor, cursor + length))
                cursor += length + generator.choice([0, 1, 50, 900, 17500])
            positions = [position for start, end in blocks for position in range(start, end)]
            expected = sum(position in exonic for position in positions) / len(positions)
            self.assertEqual(self.reference.exonic_fraction("G0002", blocks), expected)


HAND_ALL_GENES = '''gene_id,gene_name,genome
ENSG02,"NA",hg38
ENSG01,"TSPAN6",hg38
ENSG03,"ENSG03",hg38
'''
HAND_GENE_INFO = {
    "gene_bins": {"hg38_chr1:0:+": ["ENSG02", "ENSG01"], "hg38_chr1:0": [], "hg38_chr1:100:+": ["ENSG02"],
                  "hg38_chr1:100": [], "hg38_chrX:0:-": ["ENSG03"], "hg38_chrX:0": [], "hg38_chrX:100:-": ["ENSG03"]},
    "gene_starts": {"ENSG01": 10, "ENSG02": 0, "ENSG03": 5},
    "gene_ends": {"ENSG01": 60, "ENSG02": 99, "ENSG03": 80},
    "genes_to_exons": {"ENSG01": {"10": 20, "40": 60, "21": 25}, "ENSG02": {"0": 9}},
    "gtf_dict_stepsize": 100,
    "gene_id_to_name": {"ENSG01": '"TSPAN6"', "ENSG02": '"NA"', "ENSG03": '"ENSG03"'},
    "gene_id_to_genome": {"ENSG01": "hg38", "ENSG02": "hg38", "ENSG03": "hg38"},
    "gene_id_to_chrom": {"ENSG01": "hg38_chr1", "ENSG02": "hg38_chr1", "ENSG03": "hg38_chrX"},
    "gene_id_to_strand": {"ENSG01": "+", "ENSG02": "+", "ENSG03": "-"},
    "gene_id_to_biotype": {"ENSG01": "protein_coding", "ENSG02": "lncRNA", "ENSG03": "NA"},
}


class HandWrittenReference(unittest.TestCase):
    """Loader round trip on files typed in the documented format."""

    def setUp(self):
        directory = tempfile.TemporaryDirectory(prefix="gex-reference-hand-")
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name).resolve() / "reference"
        self.root.mkdir()
        self.write()

    def write(self, all_genes=HAND_ALL_GENES, **changes):
        info = json.loads(json.dumps(HAND_GENE_INFO))
        for key, value in changes.items():
            if value is None:
                info.pop(key)
            else:
                info[key] = value
        (self.root / "all_genes.csv").write_text(all_genes)
        (self.root / "gene_info.json").write_text(json.dumps(info))

    def test_round_trip(self):
        reference = load_gex_reference(self.root)
        self.assertEqual(reference.all_genes["gene_id"].tolist(), ["ENSG01", "ENSG02", "ENSG03"])
        # Quotes are stripped and the symbol "NA" stays a string.
        self.assertEqual(reference.all_genes["gene_name"].tolist(), ["TSPAN6", "NA", "ENSG03"])
        self.assertEqual(reference.all_genes["genome"].tolist(), ["hg38"] * 3)
        self.assertFalse(reference.all_genes.isna().any().any())
        self.assertEqual(reference.genomes, ["hg38"])
        self.assertEqual(reference.gtf_dict_stepsize, 100)
        self.assertEqual(reference.gene_starts, {"ENSG01": 10, "ENSG02": 0, "ENSG03": 5})
        self.assertEqual(reference.gene_ends, {"ENSG01": 60, "ENSG02": 99, "ENSG03": 80})
        self.assertEqual(reference.gene_strand, {"ENSG01": "+", "ENSG02": "+", "ENSG03": "-"})
        self.assertEqual(reference.gene_chrom["ENSG03"], "hg38_chrX")
        self.assertEqual(reference.gene_biotype, {"ENSG01": "protein_coding", "ENSG02": "lncRNA", "ENSG03": "NA"})
        # Strand-less empty bins are dropped; the stored member order is kept, not re-sorted.
        self.assertEqual(reference.gene_bins, {
            "hg38_chr1:0:+": ["ENSG02", "ENSG01"], "hg38_chr1:100:+": ["ENSG02"],
            "hg38_chrX:0:-": ["ENSG03"], "hg38_chrX:100:-": ["ENSG03"]})
        self.assertEqual(reference.merged_exons, {"ENSG01": [(10, 25), (40, 60)], "ENSG02": [(0, 9)], "ENSG03": []})
        self.assertEqual(reference.ordered_candidates("hg38_chr1", "+", 15, 50), ["ENSG02", "ENSG01"])
        self.assertEqual(reference.ordered_candidates("hg38_chr1", "+", 5, 50), ["ENSG02"])
        self.assertEqual(reference.exonic_fraction("ENSG01", [(20, 30)]), 0.6)
        self.assertEqual(gex_reference.read_exon_maps(self.root),
                         {"ENSG01": {10: 20, 40: 60, 21: 25}, "ENSG02": {0: 9}})

    def test_unquoted_and_triple_quoted_names_load_alike(self):
        expected = load_gex_reference(self.root).all_genes
        for form in ('{}', '"""{}"""'):
            rows = ["gene_id,gene_name,genome"] + [f"{gene},{form.format(name)},hg38" for gene, name in
                                                   (("ENSG02", "NA"), ("ENSG01", "TSPAN6"), ("ENSG03", "ENSG03"))]
            self.write(all_genes="\n".join(rows) + "\n")
            self.assertEqual(load_gex_reference(self.root).all_genes.to_dict("list"), expected.to_dict("list"))

    def test_numeric_looking_ids_and_na_like_names_stay_strings(self):
        rows = (("007", "nan"), ("12", "N/A"), ("1e5", "null"), ("2", ""), ("ENSG1", "NA"), ("ENSG9", "None"))
        ids = [gene for gene, _ in rows]
        self.write(
            all_genes="gene_id,gene_name,genome\n" + "".join(f'{gene},"{name}",hg38\n' for gene, name in reversed(rows)),
            gene_bins={"hg38_chr1:0:+": ["2", "12", "007"]}, genes_to_exons={"12": {"3": 7}},
            gene_starts={gene: 0 for gene in ids}, gene_ends={gene: 9 for gene in ids},
            gene_id_to_name={gene: f'"{name}"' for gene, name in rows},
            gene_id_to_genome={gene: "hg38" for gene in ids}, gene_id_to_chrom={gene: "hg38_chr1" for gene in ids},
            gene_id_to_strand={gene: "+" for gene in ids}, gene_id_to_biotype={gene: "NA" for gene in ids})
        reference = load_gex_reference(self.root)
        # Code-point order of the id text, not numeric order; nothing becomes a number or a missing value.
        self.assertEqual(reference.all_genes["gene_id"].tolist(), ids)
        self.assertEqual(reference.all_genes["gene_name"].tolist(), [name for _, name in rows])
        self.assertFalse(reference.all_genes.isna().any().any())
        for column in reference.all_genes.columns:
            self.assertTrue(all(type(value) is str for value in reference.all_genes[column]))
        self.assertEqual(list(reference.gene_starts), ids)
        self.assertEqual(reference.ordered_candidates("hg38_chr1", "+", 2, 8), ["2", "12", "007"])
        self.assertEqual(reference.merged_exons["12"], [(3, 7)])
        self.assertEqual(reference.gene_biotype["007"], "NA")

    def test_identity_changes_with_either_file(self):
        first = load_gex_reference(self.root).identity
        self.write(gtf_dict_stepsize=200)
        second = load_gex_reference(self.root).identity
        self.assertNotEqual(first, second)
        self.assertEqual(second, reference_identity(self.root))

    def assert_rejected(self, pattern):
        with self.assertRaisesRegex(GexReferenceError, pattern):
            load_gex_reference(self.root)

    def test_missing_directory_or_file_names_the_config_key(self):
        with self.assertRaisesRegex(GexReferenceError, r"paths\.genome_dir.*build_gex_reference\.py"):
            load_gex_reference(self.root / "absent")
        (self.root / "gene_info.json").unlink()
        self.assert_rejected(r"gene_info\.json.*paths\.genome_dir")

    def test_malformed_gene_info_is_rejected(self):
        (self.root / "gene_info.json").write_text("{not json")
        self.assert_rejected("not valid JSON")
        self.write(genes_to_exons=None, gene_id_to_biotype=None)
        self.assert_rejected("lacks the key.*genes_to_exons, gene_id_to_biotype")
        self.write(gtf_dict_stepsize="100")
        self.assert_rejected("gtf_dict_stepsize must be an integer")
        self.write(gtf_dict_stepsize=0)
        self.assert_rejected("gtf_dict_stepsize must be positive")
        self.write(gene_id_to_strand={"ENSG01": "+", "ENSG02": ".", "ENSG03": "-"})
        self.assert_rejected("ENSG02 has strand")
        self.write(gene_ends={"ENSG01": 5, "ENSG02": 99, "ENSG03": 80})
        self.assert_rejected("ENSG01 has the span 10-5")
        self.write(genes_to_exons={"ENSG01": {"ten": 20}})
        self.assert_rejected("exon start 'ten'")
        self.write(genes_to_exons={"ENSG01": {"30": 20}})
        self.assert_rejected("exon 30-20 of ENSG01")

    def test_tables_that_disagree_are_rejected(self):
        self.write(all_genes=HAND_ALL_GENES + 'ENSG04,"EXTRA",hg38\n')
        self.assert_rejected("list different genes.*missing from gene_starts: ENSG04")
        self.write(all_genes=HAND_ALL_GENES.replace("TSPAN6", "TSPAN7"))
        self.assert_rejected("disagree on gene_name for ENSG01")
        self.write(all_genes=HAND_ALL_GENES.replace('"NA",hg38', '"NA",mm39'))
        self.assert_rejected("disagree on genome for ENSG02")
        self.write(all_genes=HAND_ALL_GENES + 'ENSG01,"TSPAN6",hg38\n')
        self.assert_rejected("repeats gene_id ENSG01")
        self.write(all_genes="gene_id,gene_name\nENSG01,TSPAN6\n")
        self.assert_rejected("lacks the column.*genome")
        self.write(gene_bins={"hg38_chr1:0:+": ["ENSG01", "ENSG99"]})
        self.assert_rejected("names 'ENSG99'")


class FullBuildWithStandInStar(SyntheticGenome):
    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls.tools = cls.root / "tools"
        cls.tools.mkdir()
        star = cls.tools / "STAR"
        star.write_text(FAKE_STAR.format(python=sys.executable))
        star.chmod(star.stat().st_mode | stat.S_IXUSR)

    def with_tools(self, **extra):
        return patch.dict(os.environ, {"PATH": f"{self.tools}{os.pathsep}{os.environ.get('PATH', '')}", **extra})

    def test_full_build_writes_the_layout_and_calls_star_as_pinned(self):
        output = self.scratch("reference")
        with self.with_tools():
            code, out, err = run_builder(
                "--genome-name", "hsA", "--gtf", self.human_gtf, "--fasta", self.human_fasta,
                "--genome-name", "mmB", "--gtf", self.mouse_gtf, "--fasta", self.mouse_fasta,
                "--output-dir", output, "--threads", 3)
        self.assertEqual(code, 0, err)
        for name in ("all_genes.csv", "gene_info.json", "gex_reference_manifest.json", "Genome", "SA", "SAindex",
                     "chrName.txt", "process/genome.fas.gz", "process/genes.gtf.gz", "process/exons.gtf.gz",
                     "process/STAR_genomeGenerate.log"):
            self.assertTrue((output / name).is_file(), name)
        for name in ("genome.fas", "genes.gtf", "exons.gtf"):
            self.assertFalse((output / "process" / name).exists(), name)
        self.assertEqual((output / "chrName.txt").read_text().split(),
                         ["hsA_chr1", "hsA_chr2", "hsA_chrM", "mmB_chr1"])
        with gzip.open(output / "process" / "genome.fas.gz", "rt") as handle:
            fasta = handle.read().splitlines()
        headers = [line for line in fasta if line.startswith(">")]
        self.assertEqual(headers, [">hsA_chr1 synthetic contig", ">hsA_chr2 synthetic contig",
                                   ">hsA_chrM synthetic contig", ">mmB_chr1 synthetic contig"])
        self.assertNotIn("", fasta)
        self.assertEqual(sum(len(line) for line in fasta if not line.startswith(">")), 46500)

        call = json.loads((output / "fake_star_call.json").read_text())
        argv = call["argv"]
        stage = Path(argv[argv.index("--genomeDir") + 1])
        self.assertEqual(stage.parent, output.parent)
        self.assertFalse(stage.exists())
        self.assertEqual(argv, [
            "--runMode", "genomeGenerate", "--runThreadN", "3", "--genomeDir", str(stage),
            "--genomeFastaFiles", str(stage / "process" / "genome.fas"),
            "--sjdbGTFfile", str(stage / "process" / "exons.gtf"),
            "--genomeSAindexNbases", "14", "--genomeSAsparseD", "2", "--limitGenomeGenerateRAM", "24000000000",
            "--outFileNamePrefix", str(stage / "process" / "STAR_genomeGenerate_")])
        self.assertEqual(call["omp"], "3")
        self.assertEqual(call["exon_lines"], 16)

        manifest = json.loads((output / "gex_reference_manifest.json").read_text())
        self.assertFalse(manifest["tables_only"])
        self.assertEqual(manifest["star"]["version"], "2.7.11b")
        self.assertEqual(manifest["star"]["executable"], str(self.tools / "STAR"))
        self.assertEqual(manifest["star"]["command"][1:], argv)
        self.assertEqual([entry["genome"] for entry in manifest["genomes"]], ["hsA", "mmB"])
        reference = load_gex_reference(output)
        self.assertEqual(manifest["reference_identity"], reference.identity)
        self.assertEqual(reference.genomes, ["hsA", "mmB"])
        self.assertIn("identity " + reference.identity, out)

    def test_star_parameters_can_be_overridden(self):
        command = builder.star_command("STAR", Path("/ref"), 16, sa_index_nbases=8, sa_sparse_d=1, limit_ram=10 ** 9)
        self.assertEqual(command[:5], ["STAR", "--runMode", "genomeGenerate", "--runThreadN", "16"])
        self.assertEqual(command[command.index("--genomeSAindexNbases") + 1], "8")
        self.assertEqual(command[command.index("--genomeSAsparseD") + 1], "1")
        self.assertEqual(command[command.index("--limitGenomeGenerateRAM") + 1], "1000000000")
        output = self.scratch("reference")
        with self.with_tools():
            code, _, err = run_builder(
                "--genome-name", "hsA", "--gtf", self.human_gtf, "--fasta", self.human_fasta,
                "--output-dir", output, "--genome-sa-index-nbases", 6, "--genome-sa-sparse-d", 1,
                "--limit-genome-generate-ram", 2000000000)
        self.assertEqual(code, 0, err)
        argv = json.loads((output / "fake_star_call.json").read_text())["argv"]
        self.assertEqual(argv[argv.index("--genomeSAindexNbases") + 1], "6")
        self.assertEqual(argv[argv.index("--genomeSAsparseD") + 1], "1")
        self.assertEqual(argv[argv.index("--limitGenomeGenerateRAM") + 1], "2000000000")
        self.assertEqual(argv[argv.index("--runThreadN") + 1], "1")

    def test_failed_star_leaves_no_reference_and_keeps_the_log(self):
        output = self.scratch("reference")
        with self.with_tools(FAKE_STAR_FAIL="1"):
            code, _, err = run_builder("--genome-name", "hsA", "--gtf", self.human_gtf, "--fasta",
                                       self.human_fasta, "--output-dir", output)
        self.assertEqual(code, 2)
        self.assertIn("STAR genomeGenerate exited with code 104", err)
        self.assertFalse(output.exists())
        self.assertEqual([path.name for path in self.root.iterdir() if ".building-" in path.name], [])
        log = output.with_name(output.name + ".failed.log").read_text()
        self.assertIn("--runMode genomeGenerate", log)
        self.assertIn("simulated failure", log)

    def test_missing_star_is_reported_before_any_work(self):
        output = self.scratch("reference")
        with patch.object(builder.shutil, "which", return_value=None):
            code, _, err = run_builder("--genome-name", "hsA", "--gtf", self.human_gtf, "--fasta",
                                       self.human_fasta, "--output-dir", output)
        self.assertEqual(code, 2)
        self.assertIn("STAR is not on PATH", err)
        self.assertIn("--tables-only", err)
        self.assertFalse(output.exists())


class CompareTo(SyntheticGenome):
    def test_identical_tables_exit_zero(self):
        output = self.scratch("reference")
        code, out, err = run_builder("--genome-name", "hsA", "--gtf", self.human_gtf, "--output-dir", output,
                                     "--tables-only", "--compare-to", self.tables)
        self.assertEqual(code, 0, err)
        self.assertIn("Reference comparison: IDENTICAL", out)
        comparison = json.loads((output / "gex_reference_manifest.json").read_text())["comparison"]
        self.assertEqual(comparison["identical"], True)
        self.assertEqual(comparison["files_byte_identical"], True)
        self.assertIn("table files byte-identical: yes", out)
        self.assertEqual(comparison["differences"], {})
        self.assertEqual((comparison["built"], comparison["existing"]), (str(output), str(self.tables)))
        self.assertEqual((comparison["genes_built"], comparison["genes_existing"]), (9, 9))

    def test_each_kind_of_difference_is_reported_and_exits_one(self):
        lines = list(HUMAN_GTF_LINES)

        def change(index, old, new):
            self.assertIn(old, lines[index])
            lines[index] = lines[index].replace(old, new)

        change(1, "\t8000\t", "\t8500\t")                 # G0003 span end
        change(2, "\t8000\t", "\t7000\t")                 # G0003 exon end
        change(3, '"ALPHA"', '"ALPHA2"')                  # G0001 name
        change(8, "\t1500\t", "\t1400\t")                 # G0001 exon end (opens a gap to the next exon)
        change(10, '"lncRNA"', '"protein_coding"')        # G0002 biotype
        change(10, "\t25000\t", "\t15000\t")              # G0002 leaves two bins
        change(14, "\t+\t", "\t-\t")                      # G0004 strand
        change(17, "chr2\t", "chr1\t")                    # G0006 contig
        del lines[23:25]                                  # G0008 removed
        lines.append(gtf_line("chrM", "gene", 1, 400, "-", attributes("G0011", "NEW", "protein_coding")))
        lines.append(gtf_line("chrM", "exon", 1, 400, "-", attributes("G0011", "NEW", "protein_coding", "T11")))
        gtf = write_text(self.root / "changed.gtf", lines)
        output = self.scratch("reference")
        code, out, err = run_builder("--genome-name", "hsA", "--gtf", gtf, "--output-dir", output,
                                     "--tables-only", "--compare-to", self.tables)
        self.assertEqual(code, 1, err)
        self.assertIn("Reference comparison: DIFFERENT", out)
        self.assertTrue((output / "gex_reference_manifest.json").is_file())
        found = json.loads((output / "gex_reference_manifest.json").read_text())["comparison"]["differences"]
        self.assertEqual({category: entry["count"] for category, entry in found.items()}, {
            "gene_ids_only_in_built": 1, "gene_ids_only_in_existing": 1, "gene_name": 1, "chrom": 1, "strand": 1,
            "end": 2, "biotype": 1, "merged_exons": 2, "bins_only_in_built": 2, "bins_only_in_existing": 5,
            "bin_members": 4, "exons": 4})
        self.assertEqual(found["gene_ids_only_in_built"]["examples"], ["G0011"])
        self.assertEqual(found["gene_ids_only_in_existing"]["examples"], ["G0008"])
        self.assertEqual(found["gene_name"]["examples"], ["G0001: built 'ALPHA2', existing 'ALPHA'"])
        self.assertEqual(found["biotype"]["examples"], ["G0002: built 'protein_coding', existing 'lncRNA'"])
        self.assertIn("G0001: 3 built and 3 existing exon starts; first difference at start 1000: "
                      "built end 1399, existing end 1499", found["exons"]["examples"])
        for category in found:
            self.assertIn(f"  {category}: {found[category]['count']}", out)

    def test_bin_width_and_bin_order_differences(self):
        other = self.scratch("existing")
        other.mkdir()
        info = json.loads((self.tables / "gene_info.json").read_text())
        info["gtf_dict_stepsize"] = 5000
        info["gene_bins"]["hsA_chr1:0:+"] = ["G0002", "G0001", "G0004"]
        (other / "gene_info.json").write_text(json.dumps(info))
        (other / "all_genes.csv").write_bytes((self.tables / "all_genes.csv").read_bytes())
        result = builder.compare_references(self.tables, other)
        self.assertFalse(result["identical"])
        self.assertFalse(result["files_byte_identical"])
        self.assertEqual(set(result["differences"]), {"gtf_dict_stepsize", "bin_members"})
        self.assertEqual(result["differences"]["bin_members"]["examples"],
                         ["hsA_chr1:0:+: built ['G0001', 'G0002', 'G0004'], existing ['G0002', 'G0001', 'G0004']"])
        self.assertTrue(builder.compare_references(self.tables, self.tables)["identical"])

    def test_same_content_in_different_bytes_is_identical(self):
        other = self.scratch("existing")
        other.mkdir()
        info = json.loads((self.tables / "gene_info.json").read_text())
        info["gene_bins"] = {key: members for key, members in sorted(info["gene_bins"].items()) if members}
        (other / "gene_info.json").write_text(json.dumps(info, indent=1))
        (other / "all_genes.csv").write_text((self.tables / "all_genes.csv").read_text().replace('"', ""))
        result = builder.compare_references(self.tables, other)
        self.assertTrue(result["identical"])
        self.assertFalse(result["files_byte_identical"])
        self.assertIn("table files byte-identical: no", builder.format_comparison(result))

    def test_examples_are_capped(self):
        other = self.scratch("existing")
        other.mkdir()
        info = json.loads((self.tables / "gene_info.json").read_text())
        info["gene_id_to_biotype"] = {gene: "changed" for gene in info["gene_id_to_biotype"]}
        (other / "gene_info.json").write_text(json.dumps(info))
        (other / "all_genes.csv").write_bytes((self.tables / "all_genes.csv").read_bytes())
        entry = builder.compare_references(self.tables, other, max_examples=2)["differences"]["biotype"]
        self.assertEqual((entry["count"], len(entry["examples"])), (9, 2))

    def test_compare_target_must_be_a_reference(self):
        output = self.scratch("reference")
        code, _, err = run_builder("--genome-name", "hsA", "--gtf", self.human_gtf, "--output-dir", output,
                                   "--tables-only", "--compare-to", self.root / "absent")
        self.assertEqual(code, 2)
        self.assertIn("--compare-to", err)
        self.assertFalse(output.exists())


class BuildErrors(SyntheticGenome):
    def build_gtf(self, lines, *extra, fasta=True):
        gtf = write_text(self.scratch("input.gtf"), lines)
        output = self.scratch("reference")
        arguments = ["--genome-name", "hsA", "--gtf", gtf, "--output-dir", output, "--tables-only", *extra]
        if fasta:
            arguments += ["--fasta", self.human_fasta]
        code, _, err = run_builder(*arguments)
        self.assertFalse(output.exists())
        self.assertEqual([path.name for path in self.root.iterdir() if ".building-" in path.name], [])
        return code, err

    def test_usage_errors(self):
        output = self.scratch("reference")
        base = ["--output-dir", output, "--tables-only"]
        for arguments, message in (
                (["--genome-name", "hsA", "--genome-name", "mmB", "--gtf", self.human_gtf], "one --gtf per"),
                (["--genome-name", "hsA", "--genome-name", "mmB", "--gtf", self.human_gtf, "--gtf", self.mouse_gtf,
                  "--fasta", self.human_fasta], "one --fasta per"),
                (["--genome-name", "hs_A", "--gtf", self.human_gtf], "letters, digits and dashes"),
                (["--genome-name", "hsA", "--genome-name", "hsA", "--gtf", self.human_gtf, "--gtf",
                  self.mouse_gtf], "must be given once"),
                (["--genome-name", "hsA", "--gtf", self.human_gtf, "--threads", "0"], "--threads must be positive")):
            code, _, err = run_builder(*arguments, *base)
            self.assertEqual(code, 2, arguments)
            self.assertIn(message, err)
        code, _, err = run_builder("--genome-name", "hsA", "--gtf", self.human_gtf, "--output-dir", output)
        self.assertEqual(code, 2)
        self.assertIn("left out only with --tables-only", err)
        self.assertFalse(output.exists())

    def test_existing_output_directory_is_never_overwritten(self):
        code, _, err = run_builder("--genome-name", "hsA", "--gtf", self.human_gtf, "--output-dir", self.tables,
                                   "--tables-only")
        self.assertEqual(code, 2)
        self.assertIn("already exists", err)
        self.assertEqual(load_gex_reference(self.tables).identity, self.reference.identity)

    def test_missing_input_file(self):
        output = self.scratch("reference")
        code, _, err = run_builder("--genome-name", "hsA", "--gtf", self.root / "absent.gtf", "--output-dir",
                                   output, "--tables-only")
        self.assertEqual(code, 2)
        self.assertIn("--gtf", err)
        self.assertIn("is not a file", err)

    def test_annotation_and_sequence_must_match(self):
        code, err = self.build_gtf(HUMAN_GTF_LINES + [
            gtf_line("chr7", "gene", 1, 50, "+", attributes("G0012", "LOST", "lncRNA")),
            gtf_line("chr7", "exon", 1, 50, "+", attributes("G0012", "LOST", "lncRNA", "T12"))])
        self.assertEqual(code, 2)
        self.assertRegex(err, r"annotates contig\(s\) that .*human\.fa does not have: chr7")
        code, err = self.build_gtf(HUMAN_GTF_LINES + [
            gtf_line("chrM", "gene", 400, 501, "+", attributes("G0012", "LONG", "lncRNA"))])
        self.assertEqual(code, 2)
        self.assertRegex(err, "gene G0012 ends at position 501 of chrM, which is 500 bases long")

    def test_malformed_annotation(self):
        gene = gtf_line("chr1", "gene", 1, 50, "+", attributes("G1", "A", "lncRNA"))
        exon = gtf_line("chr1", "exon", 1, 50, "+", attributes("G1", "A", "lncRNA", "T"))
        cases = (
            ([gene, exon, "chr1\tsynthetic\tgene\t1\t50\t.\t+\t."], "line 3: expected 9 tab-separated GTF columns"),
            ([gene, exon, gtf_line("chr1", "gene", 60, 90, ".", attributes("G2"))], "line 3: gene G2 has strand"),
            ([gene, exon, gtf_line("chr1", "gene", 90, 60, "+", attributes("G2"))], "line 3: start '90' and end '60'"),
            ([gene, exon, gtf_line("chr1", "exon", "x", 60, "+", attributes("G2"))], "line 3: start 'x'"),
            ([gene, exon, gtf_line("chr2", "gene", 1, 50, "+", attributes("G1", "A", "lncRNA"))],
             r"line 3: gene G1 was already defined on hsA_chr1 \(\+\) and appears again on hsA_chr2"),
            ([gene, exon, gtf_line("chr1", "gene", 60, 90, "+", 'gene_id "G 2";')], "gene_id 'G 2' contains"),
            ([gtf_line("chr1", "gene", 1, 50, "+", "ID=gene1;Name=A"), exon], "GFF3 is not supported"),
            ([gene], "no record with feature 'exon'"),
        )
        for lines, message in cases:
            code, err = self.build_gtf(lines)
            self.assertEqual(code, 2, lines)
            self.assertRegex(err, message)

    def test_gene_ids_must_be_unique_across_genomes(self):
        clash = write_text(self.scratch("clash.gtf"), [
            gtf_line("chr1", "gene", 1, 50, "+", attributes("G0005", "Clash", "lncRNA")),
            gtf_line("chr1", "exon", 1, 50, "+", attributes("G0005", "Clash", "lncRNA", "T"))])
        output = self.scratch("reference")
        code, _, err = run_builder("--genome-name", "hsA", "--gtf", self.human_gtf, "--genome-name", "mmB",
                                   "--gtf", clash, "--output-dir", output, "--tables-only")
        self.assertEqual(code, 2)
        self.assertIn("Gene id G0005 occurs in genome mmB and in an earlier genome", err)
        self.assertFalse(output.exists())

    def test_malformed_fasta(self):
        for name, text, message in (
                ("headless.fa", "ACGT\n>chr1\nACGT\n", "does not start with a FASTA header"),
                ("twice.fa", ">chr1\nACGT\n>chr1\nACGT\n", "defines the contig chr1 twice"),
                ("empty_contig.fa", ">chr1\n>chr2\nACGT\n", "contig hsA_chr1 has no sequence"),
                ("empty.fa", "\n", "holds no FASTA record")):
            fasta = self.scratch(name)
            fasta.write_text(text)
            output = self.scratch("reference_" + name)
            code, _, err = run_builder("--genome-name", "hsA", "--gtf", self.human_gtf, "--fasta", fasta,
                                       "--output-dir", output, "--tables-only")
            self.assertEqual(code, 2, name)
            self.assertIn(message, err)
            self.assertFalse(output.exists())


class SubmitScript(unittest.TestCase):
    path = Path(__file__).resolve().parents[1] / "submit" / "submit_build_gex_reference.sh"

    def test_resource_directives(self):
        text = self.path.read_text()
        directives = [line[2:].strip() for line in text.splitlines() if line.startswith("#$")]
        for directive in ("-pe smp 16", "-binding linear:16", "-l h_vmem=8G", "-l h_rt=12:00:00", "-l os=RedHat8",
                          "-q broad", "-j y"):
            self.assertIn(directive, directives)
        self.assertIn("OMP_NUM_THREADS=1", text)
        self.assertIn('scripts/build_gex_reference.py" --threads "${NSLOTS:-16}" "$@"', text)
        self.assertNotIn("uger_resources", text)
        self.assertNotIn("csm_qsub", text)
        self.assertNotIn("/Volumes/", text)

    def test_shell_syntax(self):
        result = subprocess.run(["bash", "-n", str(self.path)], capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)


if __name__ == "__main__":
    unittest.main()
