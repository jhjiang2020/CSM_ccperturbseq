"""Tests of scripts/gex_star.py (DESIGN.md section 7.2 and check B6).

STAR and samtools are replaced by small shell scripts on PATH that record their
arguments and write the files the real tools write, so the driver's command
lines, file handling and statistics are checked without the tools.
"""
import contextlib
import io
import json
import os
import stat
import unittest
from pathlib import Path
from unittest import mock

import pandas as pd

from scripts import gex_star
from scripts import gex_stats

try:
    from tests.test_gex_run_context import NativeCase, layout_config
except ImportError:
    from test_gex_run_context import NativeCase, layout_config


LOG_FINAL = """                                 Started job on |\tDec 25 01:00:00
                          Number of input reads |\t{input}
                      Average input read length |\t87
                                    UNIQUE READS:
                   Uniquely mapped reads number |\t{unique}
                        Uniquely mapped reads % |\t70.00%
                          Average mapped length |\t85.31
                                MULTI-MAPPING READS:
        Number of reads mapped to multiple loci |\t{multi}
             % of reads mapped to multiple loci |\t5.00%
        Number of reads mapped to too many loci |\t7
"""

FAKE_STAR = """#!/bin/sh
echo "STAR $@" >> "{calls}"
if [ "$1" = "--version" ]; then echo 2.7.11b; exit 0; fi
prefix=""
while [ $# -gt 0 ]; do
  if [ "$1" = "--outFileNamePrefix" ]; then prefix="$2"; fi
  shift
done
printf 'BAM' > "${{prefix}}Aligned.out.bam"
cat "{log}" > "${{prefix}}Log.final.out"
printf 'human_chr1\t10\t20\t1\t1\t0\t3\t0\t30\n' > "${{prefix}}SJ.out.tab"
mkdir -p "${{prefix}}_STARtmp"
exit {status}
"""

FAKE_SAMTOOLS = """#!/bin/sh
echo "samtools $@" >> "{calls}"
case "$1" in
  --version) echo "samtools 1.23"; exit 0;;
  sort) out=""; last=""
        while [ $# -gt 0 ]; do if [ "$1" = "-o" ]; then out="$2"; fi; last="$1"; shift; done
        cp "$last" "$out"; exit 0;;
  quickcheck) exit {quickcheck};;
  view) if [ "$2" = "-c" ]; then
          while [ $# -gt 0 ]; do if [ "$1" = "-L" ]; then cat "$2" >> "{calls}"; fi; shift; done
          echo {gene_contig_reads}; exit 0
        fi
        if [ "$2" = "-F" ]; then
          while [ $# -gt 0 ]; do if [ "$1" = "-L" ]; then cat "$2" >> "{calls}"; fi; shift; done
          cat "{off_gene_records}"; exit 0
        fi
        printf '@HD\\tVN:1.6\\tSO:queryname\\n'
        for contig in {header_contigs}; do printf '@SQ\\tSN:%s\\tLN:5000\\n' "$contig"; done
        exit 0;;
esac
exit 1
"""


class CommandTests(unittest.TestCase):
    def test_star_command_follows_the_design(self):
        command = gex_star.star_command("STAR", "/g", 8, "p/barcode_head.fastq.gz", "p/barcode_head", 3,
                                        "GAGGTGGTTGGA")
        self.assertEqual(command, [
            "STAR", "--genomeDir", "/g", "--runThreadN", "8", "--readFilesIn", "p/barcode_head.fastq.gz",
            "--outFileNamePrefix", "p/barcode_head", "--outSAMtype", "BAM", "Unsorted",
            "--outFilterMultimapNmax", "3", "--readFilesCommand", "zcat",
            "--clip3pAdapterSeq", "GAGGTGGTTGGA", "--outSAMmultNmax", "-1", "--outSAMmapqUnique", "255"])
        self.assertNotIn("--outSAMunmapped", command)
        self.assertEqual(gex_star.sort_command("samtools", 8, "p/barcode_headAligned_sorted",
                                               "p/barcode_headAligned_sorted.bam", "p/barcode_headAligned.out.bam"),
                         ["samtools", "sort", "-n", "--threads", "8", "-T", "p/barcode_headAligned_sorted",
                          "-o", "p/barcode_headAligned_sorted.bam", "p/barcode_headAligned.out.bam"])

    def test_log_final_rows(self):
        with self.subTest("complete"), mock.patch("pathlib.Path.is_file", return_value=True), \
                mock.patch("pathlib.Path.read_text",
                           return_value=LOG_FINAL.format(input=1000, unique=700, multi=50)):
            rows = gex_star.parse_log_final("x")
        self.assertEqual(rows, {"reads_align_input": 1000, "reads_align_unique": 700,
                                "reads_align_multimap": 50, "reads_align_too_many_loci": 7,
                                "reads_align_mean_rlen": 87.0, "reads_align_mean_mlen": 85.31})
        self.assertIsInstance(rows["reads_align_input"], int)
        with mock.patch("pathlib.Path.is_file", return_value=True), \
                mock.patch("pathlib.Path.read_text", return_value="Number of input reads |\t10\n"):
            with self.assertRaisesRegex(gex_star.StarDriverError, "lacks reads_align_unique"):
                gex_star.parse_log_final("x")

    def test_check_b6_levels(self):
        auto = {"min_unique_map_fraction": 0.10, "warn_unique_map_fraction": 0.33,
                "min_valid_barcode_reads": 50_000, "allow_small_input": False}
        rows = {"reads_align_input": 1000, "reads_align_unique": 700}
        self.assertEqual([c["status"] for c in gex_star.alignment_checks(rows, 60_000, auto)], ["ok", "ok"])
        rows["reads_align_unique"] = 200
        self.assertEqual(gex_star.alignment_checks(rows, 60_000, auto)[0]["status"], "warn")
        rows["reads_align_unique"] = 50
        self.assertEqual(gex_star.alignment_checks(rows, 60_000, auto)[0]["status"], "error")
        self.assertEqual(gex_star.alignment_checks(rows, 100, auto)[1]["status"], "error")
        self.assertEqual(gex_star.alignment_checks(rows, 100, dict(auto, allow_small_input=True))[1]["status"], "warn")
        # The gene-contig share (mapped = unique + multimap): error below
        # min_contig_fraction, warning below warn_contig_fraction (DESIGN.md 18.2 item 1).
        auto.update(min_contig_fraction=0.50, warn_contig_fraction=0.90)
        rows.update(reads_align_unique=700, reads_align_multimap=50)
        contigs = gex_star.alignment_checks(rows, 60_000, auto, reads_align_gene_contigs=750)
        self.assertEqual([c["id"] for c in contigs],
                         ["B6_unique_map_fraction", "B6_gene_contigs", "B6_valid_barcode_reads"])
        self.assertEqual(contigs[1]["status"], "ok")
        self.assertEqual(contigs[1]["remedy"], "")
        # The T1 case of the first validation round: 0.98542 passes.
        t1 = gex_star.alignment_checks(rows, 60_000, auto, reads_align_gene_contigs=round(0.98542 * 750))
        self.assertEqual(t1[1]["status"], "ok")
        top = [("chrUn_KI270742v1", 9), ("chrUn_GL000220v1", 4)]
        warn = gex_star.alignment_checks(rows, 60_000, auto, reads_align_gene_contigs=600,
                                         off_gene_contigs=top)[1]
        self.assertEqual(warn["status"], "warn")
        self.assertIn("chrUn_KI270742v1 (9 reads), chrUn_GL000220v1 (4 reads)", warn["remedy"])
        self.assertIn("rRNA", warn["remedy"])
        self.assertNotIn("do not match", warn["remedy"])
        low = gex_star.alignment_checks(rows, 60_000, auto, reads_align_gene_contigs=370,
                                        off_gene_contigs=top, genome_dir="/g")[1]
        self.assertEqual(low["status"], "error")
        self.assertIn("chrUn_KI270742v1 (9 reads)", low["remedy"])
        self.assertIn("paths.genome_dir (/g) do not match", low["remedy"])
        # A gene-table contig missing from the header: error naming at most five.
        missing = gex_star.alignment_checks(rows, 60_000, auto, missing_gene_contigs=[f"c{i}" for i in range(7)],
                                            genome_dir="/g")[1]
        self.assertEqual((missing["id"], missing["status"]), ("B6_gene_contigs_present", "error"))
        self.assertEqual(missing["missing_contigs"], ["c0", "c1", "c2", "c3", "c4"])
        self.assertIn("c4 and 2 more", missing["remedy"])
        self.assertIn("paths.genome_dir (/g)", missing["remedy"])
        present = gex_star.alignment_checks(rows, 60_000, auto, missing_gene_contigs=[])[1]
        self.assertEqual(present["status"], "ok")
        # DESIGN.md 18.4 item 13: with gene counts the most-used contigs come first (ties by name).
        counted = {"chrUn_a": 1, "chr2": 1200, "chr10": 700, "chrM": 13, "chr1": 2000, "chrUn_b": 1, "chrY": 60}
        ranked = gex_star.alignment_checks(rows, 60_000, auto, missing_gene_contigs=counted, genome_dir="/g")[1]
        self.assertEqual(ranked["missing_contigs"], ["chr1", "chr2", "chr10", "chrY", "chrM"])
        self.assertEqual(ranked["observed"], 7)
        self.assertIn("chr1 (2000 genes), chr2 (1200 genes), chr10 (700 genes), chrY (60 genes), "
                      "chrM (13 genes) and 2 more", ranked["remedy"])
        rows["reads_align_unique"] = 50
        # A missing statistic is recorded as an error, never skipped.
        missing = gex_star.alignment_checks(rows, None, dict(auto, allow_small_input=True))[1]
        self.assertEqual((missing["id"], missing["status"]), ("B6_valid_barcode_reads", "error"))
        self.assertIn("pre_align_stats.csv", missing["remedy"])


class DriverTests(NativeCase):
    def setUp(self):
        super().setUp()
        self.bin = self.root / "bin"
        self.bin.mkdir()
        self.calls = self.root / "calls.txt"
        self.log = self.root / "log_final.txt"
        self.config = layout_config(self.root, cell_calling={"max_cells_per_sublibrary": 500},
                                    auto_detect={"allow_small_input": True})
        self.path = self.build(self.config, ["S1"])
        self.process = self.root / "output/gex_S1/process"

    def tools(self, unique=700, status=0, quickcheck=0, gene_contig_reads=None,
              header_contigs="human_chr1 chrUn_decoy", off_gene=None):
        self.log.write_text(LOG_FINAL.format(input=1000, unique=unique, multi=50))
        if gene_contig_reads is None:
            gene_contig_reads = unique + 50  # every mapped read on a gene contig
        # SAM records of the off-gene pass: {contig: reads}.
        records = self.root / "off_gene.sam"
        records.write_text("".join(f"r{contig}{i}\t0\t{contig}\t1\t255\t10M\t*\t0\t0\tA\tI\n"
                                   for contig, count in (off_gene or {}).items() for i in range(count)))
        for name, text in (("STAR", FAKE_STAR.format(calls=self.calls, log=self.log, status=status)),
                           ("samtools", FAKE_SAMTOOLS.format(calls=self.calls, quickcheck=quickcheck,
                                                             gene_contig_reads=gene_contig_reads,
                                                             header_contigs=header_contigs,
                                                             off_gene_records=records))):
            path = self.bin / name
            path.write_text(text)
            path.chmod(path.stat().st_mode | stat.S_IEXEC)
        return mock.patch.dict(os.environ, {"PATH": f"{self.bin}:{os.environ['PATH']}"})

    def test_alignment_sorts_records_and_updates_statistics(self):
        with self.tools(), contextlib.redirect_stdout(io.StringIO()):
            record = gex_star.run_alignment(self.config, self.path, "S1", 4)
        calls = self.calls.read_text()
        self.assertIn("--clip3pAdapterSeq GAGGTGGTTGGA", calls)
        self.assertIn(f"--genomeDir {self.root / 'reference'}", calls)
        self.assertIn(f"--readFilesIn {self.process / 'barcode_head.fastq.gz'}", calls)
        self.assertIn("--outFilterMultimapNmax 3", calls)
        self.assertIn("samtools sort -n --threads 4", calls)
        # samtools writes a temporary name; the final name appears only after the checks.
        self.assertIn(f"-o {self.process / 'barcode_headAligned_sorted.partial.bam'}", calls)
        self.assertFalse((self.process / "barcode_headAligned_sorted.partial.bam").exists())
        self.assertTrue((self.process / "barcode_headAligned_sorted.bam").is_file())
        self.assertFalse((self.process / "barcode_headAligned.out.bam").exists())
        self.assertTrue((self.process / "barcode_head.fastq.gz").is_file())
        stats = gex_stats.read_pre_align_stats(str(self.process))
        self.assertEqual(stats["reads_align_input"], 1000)
        self.assertEqual(stats["reads_align_unique"], 700)
        self.assertEqual(stats["number_of_reads"], 200_000)      # preprocess rows are kept
        written = json.loads((self.process / "star_alignment.json").read_text())
        self.assertEqual(written["versions"], {"STAR": "2.7.11b", "samtools": "samtools 1.23"})
        self.assertEqual(record["statistics"]["reads_align_multimap"], 50)
        self.assertEqual(written["status"], "ok")
        self.assertEqual(written["sorted_bam"], {"file": "barcode_headAligned_sorted.bam", "size_bytes": 3,
                                                 "expected_read_groups": 750})
        # Check B6 receives reads_align_gene_contigs, counted over the gene contigs only.
        self.assertIn("samtools view -c -F 0x904", calls)
        self.assertIn("human_chr1\t0\t5000\n", calls)
        self.assertNotIn("chrUn_decoy", calls)
        self.assertFalse((self.process / gex_star.GENE_CONTIG_BED).exists())
        self.assertEqual(stats["reads_align_gene_contigs"], 750)
        self.assertEqual(written["statistics"]["reads_align_gene_contigs"], 750)
        contig = next(check for check in written["checks"] if check["id"] == "B6_gene_contigs")
        self.assertEqual((contig["status"], contig["observed"]), ("ok", 1.0))

    def test_reads_off_the_gene_contigs_fail_check_b6(self):
        # DESIGN.md 18.2 item 1: below min_contig_fraction (0.50) is an error that
        # names the busiest contigs outside the gene table and blames the index.
        with self.tools(gene_contig_reads=300, off_gene={"chrUn_decoy": 450}), \
                contextlib.redirect_stdout(io.StringIO()):
            with self.assertRaisesRegex(gex_star.StarDriverError, "B6_gene_contigs"):
                gex_star.run_alignment(self.config, self.path, "S1", 1)
        written = json.loads((self.process / "star_alignment.json").read_text())
        self.assertEqual(written["status"], "error")
        contig = next(check for check in written["checks"] if check["id"] == "B6_gene_contigs")
        self.assertAlmostEqual(contig["observed"], 300 / 750)
        self.assertEqual(contig["threshold"], [0.5, 0.9])
        self.assertIn("auto_detect.min_contig_fraction", contig["remedy"])
        self.assertIn("chrUn_decoy (450 reads)", contig["remedy"])
        self.assertIn("do not match", contig["remedy"])
        self.assertEqual(contig["top_off_gene_contigs"], [["chrUn_decoy", 450]])
        # The off-gene pass reads only contigs outside the gene table.
        self.assertIn("chrUn_decoy\t0\t5000\n", self.calls.read_text())
        self.assertFalse((self.process / "barcode_headAligned_sorted.bam").exists())
        self.assertTrue((self.process / "barcode_headAligned_sorted.B6_failed.bam").is_file())

    def test_reads_off_the_gene_contigs_below_the_warning_level_warn_only(self):
        # 600 / 750 = 0.80: between 0.50 and 0.90, a warning; the BAM keeps its
        # countable name (only an error renames it B6_failed) and the record is ok.
        with self.tools(gene_contig_reads=600, header_contigs="human_chr1 chrUn_a chrUn_b",
                        off_gene={"chrUn_a": 100, "chrUn_b": 50}), \
                contextlib.redirect_stdout(io.StringIO()) as out:
            record = gex_star.run_alignment(self.config, self.path, "S1", 1)
        self.assertEqual(record["status"], "ok")
        contig = next(check for check in record["checks"] if check["id"] == "B6_gene_contigs")
        self.assertEqual(contig["status"], "warn")
        self.assertEqual(contig["top_off_gene_contigs"], [["chrUn_a", 100], ["chrUn_b", 50]])
        self.assertIn("auto_detect.warn_contig_fraction", contig["remedy"])
        self.assertIn("rRNA on unplaced scaffolds", contig["remedy"])
        self.assertNotIn("do not match", contig["remedy"])
        self.assertIn("warn: B6_gene_contigs", out.getvalue())
        self.assertTrue((self.process / "barcode_headAligned_sorted.bam").is_file())
        self.assertFalse((self.process / "barcode_headAligned_sorted.B6_failed.bam").exists())

    def test_gene_table_contig_missing_from_the_header_is_an_error(self):
        with self.tools(header_contigs="chr1 chrUn_decoy"), contextlib.redirect_stdout(io.StringIO()):
            with self.assertRaisesRegex(gex_star.StarDriverError, "B6_gene_contigs_present"):
                gex_star.run_alignment(self.config, self.path, "S1", 1)
        written = json.loads((self.process / "star_alignment.json").read_text())
        present = next(check for check in written["checks"] if check["id"] == "B6_gene_contigs_present")
        self.assertEqual((present["status"], present["observed"]), ("error", 1))
        self.assertEqual(present["missing_contigs"], ["human_chr1"])
        self.assertRegex(present["remedy"], r"human_chr1 \(\d+ genes\)")
        self.assertIn(f"paths.genome_dir ({self.root / 'reference'})", present["remedy"])

    def test_star_temporary_directory_and_splice_junctions(self):
        # DESIGN.md 18.2 item 9: the empty _STARtmp/ goes; SJ.out.tab is kept gzipped (mtime 0).
        import gzip
        with self.tools(), contextlib.redirect_stdout(io.StringIO()):
            record = gex_star.run_alignment(self.config, self.path, "S1", 1)
        self.assertFalse((self.process / "barcode_head_STARtmp").exists())
        self.assertFalse((self.process / "barcode_headSJ.out.tab").exists())
        compressed = self.process / "barcode_headSJ.out.tab.gz"
        self.assertTrue(gzip.decompress(compressed.read_bytes()).startswith(b"human_chr1\t10\t20"))
        self.assertEqual(compressed.read_bytes()[4:8], b"\x00\x00\x00\x00")
        # Code identity is recorded (DESIGN.md 18.2 item 7).
        self.assertRegex(record["code_sha256"], r"^[0-9a-f]{64}$")
        # Peak memory, process and children (DESIGN.md 18.4 item 11).
        self.assertEqual(sorted(record["peak_rss_bytes"]), ["children", "process"])
        self.assertGreater(record["peak_rss_bytes"]["process"], 0)
        # Thresholds in force (DESIGN.md 18.2 item 6): the setUp config sets allow_small_input.
        self.assertEqual(record["auto_detect_overrides"], {"allow_small_input": True})
        self.assertEqual(json.loads((self.process / "star_alignment.json").read_text())["auto_detect_overrides"],
                         {"allow_small_input": True})
        # A non-empty temporary directory is left for inspection.
        (self.process / "barcode_head_STARtmp").mkdir()
        (self.process / "barcode_head_STARtmp" / "x").write_text("x")
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertFalse(gex_star.remove_star_temporary(self.process))
        self.assertTrue((self.process / "barcode_head_STARtmp" / "x").is_file())

    def test_check_b5_runs_before_star(self):
        (self.process / "preprocess.complete.json").unlink()
        with self.tools(), self.assertRaisesRegex(ValueError, "preprocess.complete.json is missing"):
            gex_star.run_alignment(self.config, self.path, "S1", 1)
        self.assertFalse(self.calls.exists() and "--genomeDir" in self.calls.read_text())
        # The driver re-hashes the head FASTQ (same size, other content).
        try:
            from tests.test_gex_run_context import write_preprocess_complete
        except ImportError:
            from test_gex_run_context import write_preprocess_complete
        from scripts import barcode_layout
        layout = barcode_layout.layout_from_run_definition(self.process)
        write_preprocess_complete(self.process, "S1", layout,
                                  barcode_layout.read_run_definition(self.process)["settings_identity"])
        head = self.process / "barcode_head.fastq.gz"
        content = head.read_bytes()
        head.write_bytes(bytes([content[0] ^ 1]) + content[1:])
        with self.tools(), self.assertRaisesRegex(ValueError, "SHA-256 differs"):
            gex_star.run_alignment(self.config, self.path, "S1", 1)
        self.assertFalse(self.calls.exists() and "--genomeDir" in self.calls.read_text())

    def test_failed_quickcheck_leaves_no_countable_bam(self):
        with self.tools(quickcheck=1), self.assertRaisesRegex(gex_star.StarDriverError, "quickcheck failed"):
            gex_star.run_alignment(self.config, self.path, "S1", 1)
        self.assertFalse((self.process / "barcode_headAligned_sorted.bam").exists())
        self.assertFalse((self.process / "star_alignment.json").exists())

    def test_missing_valid_barcode_statistic_is_an_error(self):
        stats = self.process / "pre_align_stats.csv"
        frame = pd.read_csv(stats)
        frame[frame["statistic"] != "reads_valid_barcode"].to_csv(stats, index=False)
        marker_path = self.process / "preprocess.complete.json"
        marker = json.loads(marker_path.read_text())
        marker["statistics"].pop("reads_valid_barcode")
        marker_path.write_text(json.dumps(marker))
        with self.tools(), contextlib.redirect_stdout(io.StringIO()):
            with self.assertRaisesRegex(gex_star.StarDriverError, "B6_valid_barcode_reads observed None"):
                gex_star.run_alignment(self.config, self.path, "S1", 1)
        # Falls back to the statistics of preprocess.complete.json when the CSV row is absent.
        marker["statistics"]["reads_valid_barcode"] = 150_000
        marker_path.write_text(json.dumps(marker))
        with self.tools(), contextlib.redirect_stdout(io.StringIO()):
            record = gex_star.run_alignment(self.config, self.path, "S1", 1)
        valid = next(check for check in record["checks"] if check["id"] == "B6_valid_barcode_reads")
        self.assertEqual(valid["observed"], 150_000)

    def test_low_unique_fraction_stops_the_step(self):
        with self.tools(unique=50), contextlib.redirect_stdout(io.StringIO()):
            with self.assertRaisesRegex(gex_star.StarDriverError, "B6_unique_map_fraction"):
                gex_star.run_alignment(self.config, self.path, "S1", 1)
        written = json.loads((self.process / "star_alignment.json").read_text())
        self.assertEqual(written["status"], "error")
        # The verified BAM is kept for inspection under a name the counter never reads.
        self.assertFalse((self.process / "barcode_headAligned_sorted.bam").exists())
        self.assertTrue((self.process / "barcode_headAligned_sorted.B6_failed.bam").is_file())
        self.assertEqual(written["sorted_bam"]["file"], "barcode_headAligned_sorted.B6_failed.bam")

    def test_failing_star_and_cli_exit_status(self):
        with self.tools(status=3), contextlib.redirect_stderr(io.StringIO()) as errors:
            status = gex_star.main(["--config", str(self.path), "--library", "S1"])
        self.assertEqual(status, 1)
        self.assertIn("STAR exited with status 3", errors.getvalue())

    def test_missing_input_and_existing_alignment_route(self):
        (self.process / "barcode_head.fastq.gz").unlink()
        with self.tools(), self.assertRaisesRegex(gex_star.StarDriverError, "barcode_head.fastq.gz is missing"):
            gex_star.run_alignment(self.config, self.path, "S1", 1)
        self.config["gex_decontamination"]["existing_alignment"] = {"enabled": True}
        with self.assertRaisesRegex(ValueError, "existing_alignment"):
            gex_star.run_alignment(self.config, self.path, "S1", 1)


if __name__ == "__main__":
    unittest.main()
