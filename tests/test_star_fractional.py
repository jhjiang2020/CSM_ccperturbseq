"""STAR counting: unique gene assignment, fractional evidence, native products and seals.

Unique mode follows DESIGN.md section 7.3 (Parse's rules without its
artefacts); the hand-built alignments below pin each rule. Fractional mode
keeps its v2 behaviour. The end-to-end tests run the native route
(`gex_runtime.run_counting`) on a small native Step 1a directory.
"""
import contextlib
import copy
import gzip
import io
import json
import os
import random
import sqlite3
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

from scripts import gex_alignment as contract
from scripts import gex_reference
from scripts.combine_kallisto_gex import combine
from scripts.gex_counting import count_evidence, read_cell_metadata
from scripts.gex_runtime import run_counting as run_library
from scripts.run_star_fractional import (best_gene, candidate_genes, gene_names, run_counting,
                                        spool_bam, spool_bam_unique)

try:
    from tests.test_gex_run_context import (NativeCase, anndata_module, layout_config,
                                            make_native_library, write_config, write_reference)
except ImportError:
    from test_gex_run_context import (NativeCase, anndata_module, layout_config,
                                      make_native_library, write_config, write_reference)


def gene_info():
    return dict(all_genes=pd.DataFrame({"gene_id": ["A", "B"], "gene_name": ["Alpha", "Beta"],
                                       "genome": ["human", "human"]}),
                gtf_dict_stepsize=100, gene_bins={"chr1:0:+": ["A", "B"], "chr1:100:+": ["B"]},
                gene_starts={"A": 0, "B": 40}, gene_ends={"A": 89, "B": 199})


def bam_fixture(path, records=None, sort_order="queryname"):
    """Records are (UMI, barcode, original ID, [(position, flag, NH), ...])."""
    if records is None:
        records = [(umi, "AA_CC_GG", f"r{i}_{umi}", [(10, 0, 1)])
                   for umi, count in (("AAAA", 5), ("AAAT", 4)) for i in range(count)]
        records += [("CCCC", "AA_CC_GG", f"multi{i}", [(10, 0, 2), (110, 256, 2)]) for i in range(3)]
        records += [("GGGG", "AA_CC_GG", "beta", [(110, 0, 1)]),
                    ("TTTT", "AA_CC_GG", "same_gene", [(10, 0, 2), (20, 256, 2)]),
                    ("AAAA", "TT_CC_GG", "other_primer", [(10, 0, 1)])]
    with pysam.AlignmentFile(path, "wb", header={"HD": {"VN": "1.6", "SO": sort_order},
                                                 "SQ": [{"SN": "chr1", "LN": 1000}]}) as bam:
        for umi, barcode, original, hits in sorted(records, key=lambda r: (r[1], r[0], r[2])):
            bci, primer = ("1_2_3", "T") if barcode == "AA_CC_GG" else ("4_2_3", "R")
            for position, flag, nh in hits:
                read = pysam.AlignedSegment(bam.header)
                read.query_name = f"01_02_03__{primer}__{bci}__{barcode}__{umi}__stamp__OH_@{original}"
                read.query_sequence = "A" * 10
                read.query_qualities = pysam.qualitystring_to_array("I" * 10)
                read.flag = flag
                if not flag & 4:
                    read.reference_id = 0
                    read.reference_start = position
                    read.cigarstring = "10M"
                    read.mapping_quality = 255 if nh == 1 else 3
                    read.set_tag("NH", nh)
                bam.write(read)
    return path


def write_bam(path, reads, contig="human_chr1"):
    """Reads: (wells, primer, bcis, barcode, umi, original, [hit, ...]); a hit is
    (position, flag, NH or None, MAPQ, CIGAR). Written in read-name order."""
    header = {"HD": {"VN": "1.6", "SO": "queryname"}, "SQ": [{"SN": contig, "LN": 5000},
                                                           {"SN": "other_contig", "LN": 5000}]}
    named = sorted((f"{w}__{p}__{b}__{bc}__{u}__tok__OH_@{o}", hits)
                   for w, p, b, bc, u, o, hits in reads)
    with pysam.AlignmentFile(path, "wb", header=header) as bam:
        for name, hits in named:
            for position, flag, nh, mapq, cigar in hits:
                read = pysam.AlignedSegment(bam.header)
                read.query_name = name
                read.query_sequence = "A" * 20
                read.query_qualities = pysam.qualitystring_to_array("I" * 20)
                read.flag = flag
                if not flag & 4:
                    read.reference_id = 1 if position >= 10_000 else 0
                    read.reference_start = position % 10_000
                    read.cigarstring = cigar
                    read.mapping_quality = mapq
                    if nh is not None:
                        read.set_tag("NH", nh)
                bam.write(read)
    return path


def write_alignment_record(process, *, groups=None, status="ok", checks=None):
    """``star_alignment.json`` as scripts/gex_star.py writes it after a passing run.

    ``groups`` defaults to the read groups (QNAMEs) of the sorted BAM, recorded
    as unique-mapped reads.
    """
    process = Path(process)
    bam = process / "barcode_headAligned_sorted.bam"
    if groups is None:
        with pysam.AlignmentFile(bam, "rb", check_sq=False) as handle:
            groups = len({read.query_name for read in handle})
    record = {"library": process.parent.name[len("gex_"):], "status": status,
              "checks": checks or [{"id": "B6_unique_map_fraction", "status": "ok"}],
              "statistics": {"reads_align_input": groups, "reads_align_unique": groups,
                             "reads_align_multimap": 0},
              "sorted_bam": {"file": bam.name, "size_bytes": bam.stat().st_size,
                             "expected_read_groups": groups}}
    (process / "star_alignment.json").write_text(json.dumps(record))
    return record


def unique_reads():
    """Two cells: 01_02_03 (sample ctrl, T and R barcodes) and 07_02_03 (sample drug)."""
    ctrl_t = ("01_02_03", "T", "1_2_3", "AA_CC_GG")
    ctrl_r = ("01_02_03", "R", "97_2_3", "TT_CC_GG")
    drug_t = ("07_02_03", "T", "7_2_3", "GG_CC_GG")
    reads = []
    reads += [ctrl_t + ("AAAAAAAAAA", f"a{i}", [(10, 0, 1, 255, "20M")]) for i in range(5)]
    reads += [ctrl_t + ("AAAAAAAAAT", f"b{i}", [(10, 0, 1, 255, "20M")]) for i in range(2)]
    reads += [ctrl_r + ("AAAAAAAAAA", "c0", [(10, 0, 1, 255, "20M")])]           # other namespace
    reads += [ctrl_t + ("CCCCCCCCCC", "d0", [(610, 0, 1, 255, "20M")])]           # G3
    reads += [ctrl_t + ("GGGGGGGGGG", "e0", [(10, 0, 2, 3, "20M"), (610, 256, 2, 3, "20M")])]  # multi
    reads += [ctrl_t + ("TTTTTTTTTT", "f0", [(490, 0, 1, 255, "20M")])]           # past gene end
    reads += [ctrl_t + ("ACACACACAC", "g0", [(-1, 4, None, 0, "")])]               # unmapped
    reads += [drug_t + ("GGGGGGGGGG", f"h{i}", [(810, 0, 1, 255, "20M")]) for i in range(3)]  # G4
    reads += [drug_t + ("TTTTTTTTTT", "i0", [(10, 16, 1, 255, "20M")])]           # reverse: G5
    return reads


def count_fixture(root, flavor="parse", threads=1, min_reads=1):
    options = contract.backend_options({"gex_alignment": {"backend": "star", "gene_assignment": "fractional",
                                                          "umi_correction": flavor}})
    bam = bam_fixture(root / "reads.bam")
    database = root / "reads.sqlite"
    conn, classes, features, lookup, stats = spool_bam(bam, database, gene_info())
    matrices = count_evidence(conn, classes, features, gene_info()["all_genes"], lookup,
                              database, root / "tscp_assignment.csv", options,
                              aligned_reads=stats["gene_compatible_reads"], threads=threads, min_reads=min_reads)
    return matrices, options


class SharedPolicyTests(unittest.TestCase):
    def test_all_twelve_gene_policy_combinations_and_legacy_keys(self):
        for backend in ("star", "kallisto"):
            for assignment in ("unique", "fractional"):
                for correction in ("parse", "directional", "none"):
                    cfg = {"gex_alignment": {"backend": backend, "gene_assignment": assignment,
                                             "umi_correction": correction, "kallisto": {"reference_dir": "ref"}}}
                    options = contract.backend_options(cfg)
                    self.assertEqual((options["backend"], options["gene_assignment"], options["umi_correction"]),
                                     (backend, assignment, correction))
        old = {"gex_alignment": {"backend": "kallisto", "kallisto": {
            "reference_dir": "ref", "gene_assignment": "fractional", "output_level": "both"}}}
        self.assertEqual(contract.backend_options(old)["output_level"], "both")
        old["gex_alignment"]["gene_assignment"] = "unique"
        with self.assertRaisesRegex(ValueError, "Conflicting"):
            contract.backend_options(old)

    def test_star_rejects_transcript_output_and_invalid_policies(self):
        for level in ("transcript", "both"):
            with self.assertRaisesRegex(ValueError, "STAR supports gene"):
                contract.backend_options({"gex_alignment": {"output_level": level}})
        for maximum in (True, 0, -1, 1.5):
            with self.assertRaisesRegex(ValueError, "max_multimaps"):
                contract.backend_options({"gex_alignment": {"star": {"max_multimaps": maximum}}})

    def test_sealed_policy_must_match_the_config(self):
        with tempfile.TemporaryDirectory() as tmp:
            process = Path(tmp)
            contract.atomic_json(process / "star.complete.json", {"provenance": {
                "gene_assignment": "unique", "umi_correction": "parse", "max_multimaps": 3}})
            contract.check_output_backend(contract.backend_options({}), process)
            for change, message in ((dict(star={"max_multimaps": 10}), "mapping limit changed"),
                                    (dict(gene_assignment="fractional"), "another gene assignment"),
                                    (dict(umi_correction="none"), "another UMI correction")):
                with self.subTest(change=change), self.assertRaisesRegex(ValueError, message):
                    contract.check_output_backend(contract.backend_options({"gex_alignment": change}), process)

    def test_legacy_backend_guard_is_frozen(self):
        with tempfile.TemporaryDirectory() as tmp:
            process = Path(tmp)
            (process / "aw_uf_count_matrix.mtx").write_text("historical matrix")
            options = contract.backend_options({"gex_alignment": {"star": {"max_multimaps": 10}}})
            with self.assertRaisesRegex(ValueError, "mapping limit changed"):
                contract.legacy_check_output_backend(options, process)


class UniqueAssignmentTests(NativeCase):
    """Parse's unique-read rules on hand-built alignments (DESIGN.md section 7.3)."""

    def setUp(self):
        super().setUp()
        self.reference = gex_reference.load_gex_reference(self.root / "reference")
        self.names = gene_names(self.reference)
        self.header = pysam.AlignmentHeader.from_dict({"SQ": [{"SN": "human_chr1", "LN": 5000}]})

    def segment(self, start, cigar="20M", reverse=False):
        read = pysam.AlignedSegment(self.header)
        read.query_name = "r"
        read.query_sequence = "A" * 20  # every CIGAR used here consumes 20 query bases
        read.flag = 16 if reverse else 0
        read.reference_id = 0
        read.reference_start = start
        read.cigarstring = cigar
        read.mapping_quality = 255
        return read

    def gene(self, start, cigar="20M", reverse=False):
        return best_gene(self.reference, self.names, self.segment(start, cigar, reverse))

    def test_single_candidate_strand_and_containment(self):
        self.assertEqual(self.gene(10, reverse=True), ("G5", 1))
        self.assertEqual(self.gene(950), (None, 0))           # intergenic
        self.assertEqual(self.gene(490), (None, 0))           # ends one gene past G1/G2
        self.assertEqual(self.gene(480), ("G1", 2))           # last base inside: still counted

    def test_score_protein_coding_simple_name_then_exonic(self):
        self.assertEqual(self.gene(10), ("G1", 2))     # G1 7 (exonic) beats G2 4
        self.assertEqual(self.gene(210), ("G1", 2))    # simple name (6) beats exonic (5)
        self.assertEqual(self.gene(610), ("G3", 2))    # lncRNAs: exonic decides
        self.assertEqual(self.gene(810), ("G4", 2))
        self.assertEqual(self.gene(750), ("G3", 2))    # tie: first gene in bin order

    def test_introns_count_and_exonic_fraction_needs_more_than_half(self):
        # 10M300N10M from 10: span 10-329 inside G1/G2; 10 of 20 positions exonic in G1.
        self.assertEqual(self.gene(10, "10M300N10M"), ("G1", 2))
        self.assertEqual(self.reference.exonic_fraction("G1", self.segment(10, "10M300N10M").get_blocks()), 0.5)
        # Clipped bases do not count for the span.
        self.assertEqual(self.gene(485, "15M5S"), ("G1", 2))

    def test_spool_rules_statistics_and_namespaces(self):
        bam = write_bam(self.root / "reads.bam", unique_reads())
        conn, classes, features, lookup, stats = spool_bam_unique(bam, self.root / "spool.sqlite", self.reference)
        try:
            self.assertEqual(stats["input_reads"], 16)
            self.assertEqual(stats["mapped_reads"], 15)
            self.assertEqual(stats["non_unique_reads"], 1)
            self.assertEqual(stats["nongenic_reads"], 1)
            self.assertEqual(stats["gene_assigned_reads"], 13)
            self.assertEqual(stats["multi_candidate_reads"], 12)
            self.assertEqual(stats["mapped_reads_on_gene_contigs"], 15)
            # Adjacent records with the same (barcode, UMI, gene) are one spool row.
            self.assertEqual(conn.execute("SELECT COUNT(*), SUM(n) FROM reads").fetchone(), (6, 13))
            self.assertEqual(set(classes.values()), {(0,), (2,), (3,), (4,)})
            self.assertEqual(lookup["TTCCGG"], ("01_02_03", "97_2_3", "R", "TT_CC_GG"))
            options = contract.backend_options({})
            database = self.root / "spool.sqlite"
        except BaseException:
            conn.close()
            raise
        matrices = count_evidence(conn, classes, features, self.reference.all_genes, lookup,
                                  database, self.root / "tscp_assignment.csv.gz", options,
                                  aligned_reads=stats["gene_assigned_reads"])
        matrix, genes, _, _, obs, counters = matrices
        self.assertEqual(obs.index.tolist(), ["01_02_03", "07_02_03"])
        # G1 in cell 01_02_03: AAAA(5) absorbs AAAT(2) under T; the same UMI under R is its own molecule.
        np.testing.assert_array_equal(matrix.toarray(), [[2, 0, 1, 0, 0], [0, 0, 0, 1, 1]])
        self.assertEqual(matrix.dtype, np.int64)
        self.assertEqual(genes["gene_name"].tolist(), ["Alpha", "Alpha-AS1", "Beta", "Gamma", "Delta"])
        self.assertEqual(counters["molecules"], 5)
        self.assertEqual(counters["assigned_read_support"], 13)
        with gzip.open(self.root / "tscp_assignment.csv.gz", "rt") as handle:
            table = pd.read_csv(handle, dtype=str, keep_default_na=False)
        self.assertEqual(table["gene_name"].tolist()[0], "Alpha")
        self.assertEqual(set(table["exonic"]), {""})
        self.assertEqual(sorted(table["count"].astype(int)), [1, 1, 1, 3, 7])
        self.assertEqual(table.loc[table["rt_type"] == "R", "bc_bcis"].tolist(), ["97_2_3"])
        header = (self.root / "tscp_assignment.csv.gz").read_bytes()[:10]
        self.assertEqual(header[4:8], b"\x00\x00\x00\x00")   # gzip modification time 0
        self.assertEqual(header[3] & 0x08, 0)                # no file name

    def test_multimapped_and_low_mapq_records_are_not_unique(self):
        reads = [("01_02_03", "T", "1_2_3", "AA_CC_GG", "AAAAAAAAAA", "x", [(10, 0, None, 255, "20M")]),
                 ("01_02_03", "T", "1_2_3", "AA_CC_GG", "CCCCCCCCCC", "y", [(10, 0, 1, 3, "20M")]),
                 ("01_02_03", "T", "1_2_3", "AA_CC_GG", "GGGGGGGGGG", "z", [(10, 0, 2, 255, "20M")]),
                 ("01_02_03", "T", "1_2_3", "AA_CC_GG", "TTTTTTTTTT", "w", [(10_010, 0, 1, 255, "20M")])]
        bam = write_bam(self.root / "rules.bam", reads)
        conn, _, _, _, stats = spool_bam_unique(bam, self.root / "rules.sqlite", self.reference)
        conn.close()
        # NH absent and MAPQ 255: counted. MAPQ 3, or NH 2: not unique.
        self.assertEqual((stats["gene_assigned_reads"], stats["non_unique_reads"]), (1, 2))
        # Off the gene-table contigs: mapped, not on a gene contig, nongenic.
        self.assertEqual((stats["mapped_reads"], stats["mapped_reads_on_gene_contigs"]), (4, 3))


class StarEvidenceTests(unittest.TestCase):
    def test_input_spool_closes_on_reference_validation_failure(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            database = root / "reads.sqlite"
            conn, classes, features, lookup, stats = spool_bam(
                bam_fixture(root / "reads.bam"), database, gene_info())
            features["gene_id"] = "missing-from-reference"
            options = contract.backend_options({"gex_alignment": {"gene_assignment": "fractional"}})
            with self.assertRaisesRegex(ValueError, "absent from the GEX reference"):
                count_evidence(conn, classes, features, gene_info()["all_genes"], lookup,
                               database, root / "assignments.csv", options,
                               aligned_reads=stats["gene_compatible_reads"])
            with self.assertRaises(sqlite3.ProgrammingError):
                conn.execute("SELECT COUNT(*) FROM reads")

    def test_stranded_containment_retains_overlap_and_spliced_reads(self):
        with tempfile.TemporaryDirectory() as tmp:
            bam = bam_fixture(Path(tmp) / "one.bam", [("AAAA", "AA_CC_GG", "a", [(50, 0, 1)])])
            with pysam.AlignmentFile(bam) as handle:
                read = next(handle)
                self.assertEqual(candidate_genes(read, gene_info()), {"A", "B"})
                read.flag = 16
                self.assertEqual(candidate_genes(read, gene_info()), set())
                read.flag = 0
                read.reference_start = 80
                self.assertEqual(candidate_genes(read, gene_info()), {"A", "B"})
                read.reference_start = 85
                self.assertEqual(candidate_genes(read, gene_info()), {"B"})
                read.reference_start = 50
                read.cigarstring = "5M100N5M"
                self.assertEqual(candidate_genes(read, gene_info()), {"B"})

    def test_multilocus_same_gene_overlap_and_read_accounting(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = [("AAAA", "AA_CC_GG", "overlap", [(50, 0, 1)]),
                       ("CCCC", "AA_CC_GG", "same", [(10, 0, 2), (20, 256, 2)]),
                       ("GGGG", "AA_CC_GG", "reverse", [(10, 16, 1)]),
                       ("TTTT", "AA_CC_GG", "unmapped", [(-1, 4, 0)]),
                       ("NNNN", "AA_CC_GG", "invalid", [(10, 0, 1)])]
            conn, classes, features, lookup, stats = spool_bam(bam_fixture(root / "reads.bam", records),
                                                             root / "reads.sqlite", gene_info())
            self.assertEqual(set(classes.values()), {(0,), (0, 1)})
            self.assertEqual(conn.execute("SELECT SUM(n) FROM reads").fetchone()[0], 2)
            self.assertEqual((stats["input_reads"], stats["mapped_reads"], stats["invalid_umi_reads"]), (5, 4, 1))
            conn.close()

    def test_incomplete_or_invalid_bams_fail_before_counting(self):
        cases = [([(10, 0, 2)], "NH mismatch"),
                 ([(10, 0, 2), (110, 0, 2)], "one primary"),
                 ([(10, 0, 1), (110, 2048, 1)], "supplementary")]
        for hits, error in cases:
            with self.subTest(hits=hits), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                bam = bam_fixture(root / "reads.bam", [("AAAA", "AA_CC_GG", "bad", hits)])
                with self.assertRaisesRegex(ValueError, error):
                    spool_bam(bam, root / "reads.sqlite", gene_info())
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            bam = bam_fixture(root / "reads.bam", sort_order="coordinate")
            with self.assertRaisesRegex(ValueError, "queryname-sorted"):
                spool_bam(bam, root / "reads.sqlite", gene_info())

    def test_multimap_limit_excludes_entire_reads(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            conn, _, _, _, stats = spool_bam(bam_fixture(root / "reads.bam"),
                                            root / "reads.sqlite", gene_info(), max_multimaps=1)
            self.assertEqual(stats["over_multimap_limit_reads"], 4)
            self.assertEqual(conn.execute("SELECT SUM(n) FROM reads").fetchone()[0], 11)
            conn.close()

    def test_all_umi_policies_conserve_fractional_counts_and_parallel_equality(self):
        for flavor, expected in (("parse", [3.5, 1.5]), ("directional", [4.5, 1.5]), ("none", [4.5, 1.5])):
            outputs = []
            for threads in (1, 2):
                with self.subTest(flavor=flavor, threads=threads), tempfile.TemporaryDirectory() as tmp:
                    root = Path(tmp)
                    matrices, _ = count_fixture(root, flavor, threads)
                    np.testing.assert_array_equal(matrices[0].toarray(), [expected])
                    self.assertEqual(matrices[4]["tscp_count"].iloc[0], sum(expected))
                    outputs.append((matrices[0].toarray(), (root / "tscp_assignment.csv").read_bytes()))
            np.testing.assert_array_equal(outputs[0][0], outputs[1][0])
            self.assertEqual(outputs[0][1], outputs[1][1])

    def test_read_cutoff_follows_umi_correction(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            matrices, _ = count_fixture(root, min_reads=6)
            np.testing.assert_array_equal(matrices[0].toarray(), [[1, 0]])
            assignments = pd.read_csv(root / "tscp_assignment.csv")
            self.assertTrue((assignments["count"] < 6).any())


@unittest.skipUnless(os.environ.get("CSM_TEST_STAR"), "Set CSM_TEST_STAR for real alignment smoke test")
class RealStarTests(unittest.TestCase):
    def test_real_secondary_alignments_feed_all_three_umi_policies(self):
        executable = os.environ["CSM_TEST_STAR"]
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            rng = random.Random(43129)
            genome = list("".join(rng.choices("ACGT", k=2000)))
            shared = "".join(rng.choices("ACGT", k=100))
            genome[100:200] = shared
            genome[700:800] = shared
            genome = "".join(genome)
            fasta = root / "genome.fa"
            fasta.write_text(f">chr1\n{genome}\n")
            index = root / "index"
            index.mkdir()
            subprocess.run([executable, "--runMode", "genomeGenerate", "--runThreadN", "1",
                            "--genomeDir", str(index), "--genomeFastaFiles", str(fasta),
                            "--genomeSAindexNbases", "3", "--genomeChrBinNbits", "8",
                            "--outFileNamePrefix", str(root / "build-")],
                           check=True, capture_output=True, text=True)
            fastq = root / "cdna.fastq"
            with fastq.open("w") as handle:
                for umi, sequence, count in (("AAAA", shared[10:90], 5),
                                             ("AAAT", shared[10:90], 4),
                                             ("CCCC", genome[230:310], 1)):
                    for read_index in range(count):
                        name = f"01_02_03__T__1_2_3__AA_CC_GG__{umi}__stamp__OH_@{umi}_{read_index}"
                        handle.write(f"@{name}\n{sequence}\n+\n{'I' * len(sequence)}\n")
            prefix = str(root / "align-")
            subprocess.run([executable, "--genomeDir", str(index), "--runThreadN", "1",
                            "--readFilesIn", str(fastq), "--outFileNamePrefix", prefix,
                            "--outSAMtype", "BAM", "Unsorted", "--outFilterMultimapNmax", "3",
                            "--outSAMmultNmax", "-1", "--outSAMmapqUnique", "255"],
                           check=True, capture_output=True, text=True)
            bam = root / "sorted.bam"
            pysam.sort("-n", "-o", str(bam), prefix + "Aligned.out.bam")
            with pysam.AlignmentFile(bam) as handle:
                alignments = list(handle)
            self.assertEqual(len(alignments), 19)
            self.assertEqual(sum(read.is_secondary for read in alignments), 9)
            self.assertEqual({read.get_tag("NH") for read in alignments}, {1, 2})
            info = gene_info()
            info.update(gene_starts={"A": 100, "B": 700}, gene_ends={"A": 399, "B": 999},
                        gene_bins={"chr1:100:+": ["A"], "chr1:200:+": ["A"], "chr1:700:+": ["B"]})
            for flavor, expected in (("parse", [1.5, 0.5]), ("directional", [2.0, 1.0]), ("none", [2.0, 1.0])):
                with self.subTest(flavor=flavor):
                    database = root / f"{flavor}.sqlite"
                    conn, classes, features, lookup, stats = spool_bam(bam, database, info)
                    self.assertEqual(stats["gene_compatible_reads"], 10)
                    options = contract.backend_options({"gex_alignment": {
                        "gene_assignment": "fractional", "umi_correction": flavor}})
                    matrices = count_evidence(conn, classes, features, info["all_genes"], lookup,
                                              database, root / f"{flavor}.csv", options,
                                              aligned_reads=stats["gene_compatible_reads"])
                    np.testing.assert_array_equal(matrices[0].toarray(), [expected])
            # Parse's native molinfo drops secondaries. Such a BAM must fail,
            # rather than silently treating all ambiguous reads as gene A.
            incomplete = root / "primary-only.bam"
            with pysam.AlignmentFile(bam) as source, pysam.AlignmentFile(incomplete, "wb", template=source) as target:
                for read in source:
                    if not read.is_secondary:
                        target.write(read)
            with self.assertRaisesRegex(ValueError, "NH mismatch"):
                spool_bam(incomplete, root / "incomplete.sqlite", info)


class NativeStarRouteTests(NativeCase):
    """gex_runtime.run_counting + both STAR modes + seal + Step 1b on a native directory."""

    def run_route(self, mode, **config_extra):
        config = layout_config(self.root, cell_calling={"cell_umi_threshold": 1},
                               gex_alignment={"backend": "star", "gene_assignment": mode}, **config_extra)
        path = self.build(config)
        for library in ("S1", "S2"):
            process = self.root / "output" / f"gex_{library}" / "process"
            write_bam(process / "barcode_headAligned_sorted.bam", unique_reads())
            write_alignment_record(process)
            with anndata_module(), contextlib.redirect_stdout(io.StringIO()):
                run_library(config, path, library, 1, run_counting)
        return config, path

    def test_unique_route_seals_validates_and_combines(self):
        config, path = self.run_route("unique")
        process = self.root / "output/gex_S1/process"
        payload = contract.validate_completion(config, path, "S1")
        self.assertEqual(payload["provenance"]["gene_assignment"], "unique")
        self.assertEqual(payload["provenance"]["annotation_policy"], "parse_stranded_gene_span_best_gene_v1")
        self.assertEqual(set(payload["preprocessing"]), {"barcode_data.csv", "run_definition.json"})
        self.assertIn("tscp_assignment.csv.gz", [Path(name).name for name in payload["artifacts"]])
        self.assertIn("agg_sample_summary.csv", payload["artifacts"])
        self.assertFalse((process / "star.pending.json").exists())
        qc = json.loads((process / "star_qc.json").read_text())
        for key in ("input_reads", "mapped_reads", "non_unique_reads", "nongenic_reads", "multi_candidate_reads"):
            self.assertIn(key, qc)
        stats = pd.read_csv(process / "pre_align_stats.csv", index_col="statistic")["value"]
        self.assertEqual((int(stats["number_of_tscp"]), int(stats["reads_map_transcriptome"])), (5, 13))
        metadata = read_cell_metadata(self.root / "output/gex_S1/ctrl/DGE_filtered/cell_metadata.csv")
        self.assertEqual(metadata.index.tolist(), ["01_02_03"])
        self.assertEqual(int(metadata.loc["01_02_03", "tscp_count"]), 3)
        with anndata_module():
            destination = combine(config, path)
            contract.validate_combined(config, path)
        marker = json.loads((destination / "star.complete.json").read_text())
        self.assertEqual(marker["sublibraries"], [[0, "S1"], [1, "S2"]])
        # DESIGN.md 18.2 item 7: Step 1b and the sealed library record the code identity.
        self.assertRegex(marker["code_sha256"], r"^[0-9a-f]{64}$")
        sealed = json.loads((self.root / "output/gex_S1/process/star.complete.json").read_text())
        self.assertRegex(sealed["code_sha256"], r"^[0-9a-f]{64}$")
        # Peak memory, process and children (DESIGN.md 18.4 item 11).
        self.assertEqual(sorted(marker["peak_rss_bytes"]), ["children", "process"])
        self.assertGreater(marker["peak_rss_bytes"]["process"], 0)
        # Peak memory, process and children (DESIGN.md 18.4 item 11).
        self.assertEqual(sorted(sealed["peak_rss_bytes"]), ["children", "process"])
        self.assertGreater(sealed["peak_rss_bytes"]["process"], 0)
        self.assertEqual(marker["gex_output"], {"gene_names": "symbol"})
        combined = read_cell_metadata(destination / "ctrl/DGE_filtered/cell_metadata.csv")
        self.assertEqual(combined.index.tolist(), ["01_02_03__s1", "01_02_03__s2"])
        self.assertEqual(combined["sublibrary"].tolist(), ["S1", "S2"])
        summary = pd.read_csv(destination / "agg_sample_summary.csv")
        self.assertEqual(list(zip(summary["sublibrary"], summary["sample"])),
                         [("S1", "ctrl"), ("S1", "drug"), ("S2", "ctrl"), ("S2", "drug")])
        # Stale inputs and changed settings are caught.
        changed = copy.deepcopy(config)
        changed["gex_output"] = {"gene_names": "symbol_genome"}
        with self.assertRaisesRegex(ValueError, "gex_output.gene_names changed"):
            contract.validate_combined(changed, path)
        changed = copy.deepcopy(config)
        changed["gex_alignment"]["gene_assignment"] = "fractional"
        with self.assertRaisesRegex(ValueError, "another gene assignment"):
            contract.check_output_backend(contract.backend_options(changed), process)
        with self.assertRaisesRegex(ValueError, "counting settings changed"):
            contract.check_counting_settings(changed, path, "S1", process)
        with (process / "barcode_headAligned_sorted.bam").open("ab") as handle:
            handle.write(b"changed")
        with self.assertRaisesRegex(ValueError, "Changed STAR alignment input"):
            contract.validate_completion(config, path, "S1")
        with anndata_module(), self.assertRaisesRegex(ValueError, "Changed STAR alignment"):
            combine(config, path)

    def test_sealed_completion_records_the_thresholds_in_force(self):
        """DESIGN.md 18.2 item 6: the sealed library record carries auto_detect_overrides."""
        config, path = self.run_route("unique", auto_detect={"min_overlap_fraction": 0.2})
        sealed = json.loads((self.root / "output/gex_S1/process/star.complete.json").read_text())
        self.assertEqual(sealed["auto_detect_overrides"], {"min_overlap_fraction": 0.2})
        contract.validate_completion(config, path, "S1")   # the field is recorded only

    def test_fractional_route_uses_the_same_contract(self):
        config, path = self.run_route("fractional")
        payload = contract.validate_completion(config, path, "S2")
        self.assertEqual(payload["provenance"]["annotation_policy"], "parse_stranded_gene_span_all_candidates_v1")
        self.assertTrue(payload["provenance"]["fractional_gene_counts"])

    def test_failed_cell_call_leaves_the_library_unsealed(self):
        config = layout_config(self.root, cell_calling={"cell_umi_threshold": 50},
                               gex_alignment={"backend": "star", "gene_assignment": "unique"})
        path = self.build(config, ["S1"])
        process = self.root / "output/gex_S1/process"
        write_bam(process / "barcode_headAligned_sorted.bam", unique_reads())
        write_alignment_record(process)
        with anndata_module(), contextlib.redirect_stdout(io.StringIO()):
            with self.assertRaisesRegex(RuntimeError, "cell calling failed"):
                run_library(config, path, "S1", 1, run_counting)
        self.assertFalse((process / "star.complete.json").exists())
        self.assertTrue((process / "cell_calling_qc.json").is_file())

    def test_counting_requires_a_passing_alignment_record(self):
        """Check B6 at counting: no record, a B6 error, a truncated or short BAM all stop."""
        config = layout_config(self.root, cell_calling={"cell_umi_threshold": 1},
                               gex_alignment={"backend": "star", "gene_assignment": "unique"})
        path = self.build(config, ["S1"])
        process = self.root / "output/gex_S1/process"
        write_bam(process / "barcode_headAligned_sorted.bam", unique_reads())
        groups = len(unique_reads())

        def attempt(pattern):
            with anndata_module(), contextlib.redirect_stdout(io.StringIO()):
                with self.assertRaisesRegex(ValueError, pattern):
                    run_library(config, path, "S1", 1, run_counting)
            self.assertFalse((process / "star.complete.json").exists())

        attempt("star_alignment.json is missing")
        write_alignment_record(process, status="error",
                               checks=[{"id": "B6_unique_map_fraction", "status": "error"}])
        attempt("B6_unique_map_fraction")
        write_alignment_record(process, groups=groups + 5)
        attempt(f"holds {groups} read groups but star_alignment.json records {groups + 5}")
        write_alignment_record(process)
        with (process / "barcode_headAligned_sorted.bam").open("ab") as handle:
            handle.write(b"x")
        attempt("truncated or was replaced")
        write_bam(process / "barcode_headAligned_sorted.bam", unique_reads())
        write_alignment_record(process)
        with anndata_module(), contextlib.redirect_stdout(io.StringIO()):
            payload = run_library(config, path, "S1", 1, run_counting)
        self.assertIn("star_alignment.json", payload["inputs"])

    def test_legacy_and_native_libraries_do_not_mix(self):
        config, path = self.run_route("unique")
        legacy = self.root / "output/gex_S2/process"
        (legacy / "run_definition.json").rename(legacy / "run_proc_def.json")
        with self.assertRaisesRegex(ValueError, "mixes legacy"):
            contract.validate_combined(config, path)


class ContigCheckTests(unittest.TestCase):
    """Check B6 again at counting (DESIGN.md 18.2 item 1): error below 0.50, warning below 0.90."""

    def test_levels(self):
        from scripts import pipeline_config
        from scripts.run_star_fractional import check_contig_fraction
        auto = pipeline_config.auto_detect_options({})
        self.assertEqual(check_contig_fraction({"mapped_reads": 100, "mapped_reads_on_gene_contigs": 99},
                                               auto)["status"], "ok")
        with contextlib.redirect_stdout(io.StringIO()) as out:
            warn = check_contig_fraction({"mapped_reads": 100, "mapped_reads_on_gene_contigs": 80}, auto)
        self.assertEqual((warn["status"], warn["threshold"]), ("warn", [0.5, 0.9]))
        self.assertIn("auto_detect.warn_contig_fraction", out.getvalue())
        with self.assertRaisesRegex(ValueError, "auto_detect.min_contig_fraction 0.5"):
            check_contig_fraction({"mapped_reads": 100, "mapped_reads_on_gene_contigs": 40}, auto)


if __name__ == "__main__":
    unittest.main()
