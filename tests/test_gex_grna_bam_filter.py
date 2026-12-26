import gzip
import importlib.util
import json
import os
import subprocess
import sys
import tempfile
import unittest
from io import StringIO
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts/gex_grna_bam_filter.py"
SPEC = importlib.util.spec_from_file_location("gex_grna_bam_filter", SCRIPT)
bam_filter = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = bam_filter
SPEC.loader.exec_module(bam_filter)


def sam_record(qname, flag=0, pos=1, tags="GX:Z:GENE1"):
    return (
        f"{qname}\t{flag}\tchr1\t{pos}\t255\t10M\t*\t0\t0\t"
        f"ACGTACGTAC\tFFFFFFFFFF\t{tags}\n"
    )


def write_stats(path, values):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        "statistic,value\n"
        + "".join(f"{key},{value}\n" for key, value in values.items())
    )


class BamFilterUnitTests(unittest.TestCase):
    def test_register_fresh_harmonized_bam_is_idempotent_and_checksummed(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            sandbox = root / "gex_C1"
            source = sandbox / "process/barcode_headAligned_sorted.bam"
            source.parent.mkdir(parents=True)
            source.write_bytes(b"fresh-bam-fixture")
            filter_manifest = root / "rejected_pairs.complete.json"
            filter_manifest.write_text(json.dumps({
                "schema_version": 4,
                "complete": True,
                "library": "C1",
                "run_id": "run1",
                "reference_sha256": "reference",
                "filter_settings_sha256": "settings",
                "survivor_tso_trim_policy": "full_tso_endpoint_then_parse_exact_17mer",
                "statistics": {
                    "csm_gex_filter_positive_reads": 4,
                    "csm_gex_filter_positive_valid_barcode_reads": 3,
                },
            }))
            payload, completion = bam_filter.register_fresh_harmonized_bam(
                source, sandbox, filter_manifest, library="C1"
            )
            self.assertFalse(payload["alignment_reused"])
            self.assertEqual(payload["valid_barcode_reads_removed_before_star"], 3)
            self.assertEqual(
                payload["survivor_tso_trim_policy"],
                "full_tso_endpoint_then_parse_exact_17mer",
            )
            self.assertTrue(completion.is_file())
            same, _ = bam_filter.register_fresh_harmonized_bam(
                source, sandbox, filter_manifest, library="C1"
            )
            self.assertEqual(same["output_bam_sha256"], payload["output_bam_sha256"])

    def _fresh_fixture(self, root):
        sandbox = root / "gex_C1"
        source = sandbox / "process/barcode_headAligned_sorted.bam"
        source.parent.mkdir(parents=True)
        source.write_bytes(b"fresh-native-bam")
        filter_manifest = root / "rejected_pairs.complete.json"
        filter_manifest.write_text(json.dumps({
            "schema_version": 4, "complete": True, "library": "C1", "run_id": "run1",
            "reference_sha256": "reference", "filter_settings_sha256": "settings",
            "survivor_tso_trim_policy": "full_tso_endpoint_then_parse_exact_17mer",
            "statistics": {"csm_gex_filter_positive_reads": 1,
                           "csm_gex_filter_positive_valid_barcode_reads": 1},
        }))
        return sandbox, source, filter_manifest

    def test_native_register_fresh_requires_the_star_driver_record(self):
        with tempfile.TemporaryDirectory() as tmp:
            sandbox, source, filter_manifest = self._fresh_fixture(Path(tmp))
            process = sandbox / "process"
            (process / "run_definition.json").write_text("{}")
            with self.assertRaisesRegex(ValueError, "star_alignment.json is missing"):
                bam_filter.register_fresh_harmonized_bam(source, sandbox, filter_manifest, library="C1")
            record = process / "star_alignment.json"
            body = {"status": "error",
                    "sorted_bam": {"file": source.name, "size_bytes": source.stat().st_size}}
            record.write_text(json.dumps(body))
            with self.assertRaisesRegex(ValueError, "check B6"):
                bam_filter.register_fresh_harmonized_bam(source, sandbox, filter_manifest, library="C1")
            body["status"] = "ok"
            body["sorted_bam"]["size_bytes"] += 1
            record.write_text(json.dumps(body))
            with self.assertRaisesRegex(ValueError, "is not the BAM recorded"):
                bam_filter.register_fresh_harmonized_bam(source, sandbox, filter_manifest, library="C1")
            self.assertFalse((process / "csm_harmonized_bam.complete.json").exists())
            body["sorted_bam"]["size_bytes"] -= 1
            record.write_text(json.dumps(body))
            payload, completion = bam_filter.register_fresh_harmonized_bam(
                source, sandbox, filter_manifest, library="C1")
            self.assertTrue(completion.is_file())
            self.assertFalse(payload["alignment_reused"])
            self.assertEqual(payload["alignment_record"], str(record.resolve()))
            self.assertRegex(payload["alignment_record_sha256"], r"^[0-9a-f]{64}$")

    def test_register_fresh_refuses_another_bam_name(self):
        with tempfile.TemporaryDirectory() as tmp:
            sandbox, source, filter_manifest = self._fresh_fixture(Path(tmp))
            other = source.with_name("barcode_headAligned_sorted.B6_failed.bam")
            other.write_bytes(b"failed")
            with self.assertRaisesRegex(ValueError, "Step 1a sorted-BAM contract"):
                bam_filter.register_fresh_harmonized_bam(other, sandbox, filter_manifest, library="C1")

    def test_cli_rejects_an_existing_alignment_config(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            sandbox, source, filter_manifest = self._fresh_fixture(root)
            config = root / "config.yaml"
            config.write_text(json.dumps({"gex_decontamination": {
                "enabled": True, "existing_alignment": {"enabled": True}}}))
            command = [sys.executable, "-B", str(SCRIPT), "--register-fresh", "--config", str(config),
                       "--source-bam", str(source), "--output-dir", str(sandbox),
                       "--filter-manifest", str(filter_manifest), "--library", "C1"]
            refused = subprocess.run(command, capture_output=True, text=True,
                                     env={**os.environ, "PYTHONDONTWRITEBYTECODE": "1"})
            self.assertEqual(refused.returncode, 1)
            self.assertIn("gex_decontamination.existing_alignment.enabled", refused.stderr)
            self.assertFalse((sandbox / "process/csm_harmonized_bam.complete.json").exists())
            config.write_text(json.dumps({"gex_decontamination": {
                "enabled": True, "existing_alignment": {"enabled": False}}}))
            accepted = subprocess.run(command, capture_output=True, text=True,
                                      env={**os.environ, "PYTHONDONTWRITEBYTECODE": "1"})
            self.assertEqual(accepted.returncode, 0, accepted.stderr)
            self.assertTrue((sandbox / "process/csm_harmonized_bam.complete.json").is_file())

    def test_raw_header_and_splitpipe_qname_normalize_to_same_id(self):
        raw = "@A00488:1:FC:1:1101:1000:2000 1:N:0:INDEX"
        qname = "01_02_03__T__1_2_3__AAA_CCC_GGG__UMI__STAMP__OH_@A00488:1:FC:1:1101:1000:2000"
        self.assertEqual(
            bam_filter.normalize_raw_cluster_id(raw),
            bam_filter.raw_cluster_from_splitpipe_qname(qname),
        )

    def test_stream_removes_every_record_and_preserves_survivors(self):
        qa = "01_01_01__T__1_1_1__A_C_G__U1__STAMP__OH_@readA"
        qb = "02_01_01__T__2_1_1__A_C_G__U2__STAMP__OH_@readB"
        lines = [
            "@HD\tVN:1.6\tSO:queryname\n",
            "@SQ\tSN:chr1\tLN:1000\n",
            sam_record(qa, 0, 10),
            sam_record(qa, 256, 20),
            sam_record(qa, 2048, 30),
            sam_record(qb, 0, 40, "GX:Z:GENE2\tCB:Z:CELL"),
        ]
        output = StringIO()
        stats, header = bam_filter.filter_sam_lines(
            lines, output, frozenset({"readA"})
        )
        self.assertEqual(stats.records_before, 4)
        self.assertEqual(stats.records_removed, 3)
        self.assertEqual(stats.records_after, 1)
        self.assertEqual(stats.qnames_removed, 1)
        self.assertEqual(stats.positive_qnames_seen, 1)
        self.assertEqual(stats.source_unique_qnames, 2)
        self.assertEqual(stats.removed_unique_qnames, 1)
        self.assertEqual(header, "".join(lines[:2]))
        self.assertEqual(output.getvalue(), "".join(lines[:2] + [lines[-1]]))

    def test_alignment_class_prefers_nh_and_falls_back_to_parse_mapq(self):
        self.assertEqual(bam_filter.alignment_class(mapq=255), "unique")
        self.assertEqual(bam_filter.alignment_class(mapq=3), "multimap")
        self.assertEqual(bam_filter.alignment_class(mapq=255, nh=2), "multimap")
        with self.assertRaisesRegex(ValueError, "invalid STAR NH"):
            bam_filter.alignment_class(mapq=255, nh=0)

    def test_unsorted_source_is_rejected(self):
        output = StringIO()
        with self.assertRaisesRegex(ValueError, "not query-name sorted"):
            bam_filter.filter_sam_lines(
                ["@HD\tSO:queryname\n", sam_record("read10"), sam_record("read2")],
                output, frozenset(),
            )

    def test_source_without_original_header_qnames_is_rejected(self):
        output = StringIO()
        with self.assertRaisesRegex(ValueError, "do not retain.*__OH_"):
            bam_filter.filter_sam_lines(
                ["@HD\tSO:queryname\n", sam_record("encoded_without_original")],
                output, frozenset({"readA"}),
            )

    def test_manifest_generates_ids_from_rejected_fastq(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            r1 = root / "rejected_R1.fastq.gz"
            with gzip.open(r1, "wt") as handle:
                handle.write("@readA 1:N:0:I\nACGT\n+\nFFFF\n")
            manifest = root / "rejected_pairs.complete.json"
            manifest.write_text(json.dumps({
                "status": "complete", "complete": True,
                "rejected_pair_count": 1, "rejected_r1": str(r1),
            }))
            evidence = bam_filter.ids_from_filter_manifest(manifest)
            self.assertEqual(evidence.ids, frozenset({"readA"}))
            self.assertEqual(evidence.record_count, 1)

    def test_manifest_errors_when_positive_ids_are_unavailable(self):
        with tempfile.TemporaryDirectory() as tmp:
            manifest = Path(tmp) / "rejected_pairs.complete.json"
            manifest.write_text(json.dumps({
                "status": "complete", "complete": True,
                "rejected_pair_count": 3,
            }))
            with self.assertRaisesRegex(ValueError, "does not provide positive IDs"):
                bam_filter.ids_from_filter_manifest(manifest)

            # rejected_pair_count may be zero solely because rejected FASTQ
            # output was disabled; positive filter statistics take priority.
            manifest.write_text(json.dumps({
                "status": "complete", "complete": True,
                "rejected_pair_count": 0,
                "statistics": {"csm_gex_filter_positive_reads": 3},
            }))
            with self.assertRaisesRegex(ValueError, "does not provide positive IDs"):
                bam_filter.ids_from_filter_manifest(manifest)

    def test_completed_zero_positive_manifest_is_valid(self):
        with tempfile.TemporaryDirectory() as tmp:
            manifest = Path(tmp) / "rejected_pairs.complete.json"
            manifest.write_text(json.dumps({
                "status": "complete", "complete": True,
                "library": "C1", "rejected_pair_count": 0,
            }))
            evidence = bam_filter.ids_from_filter_manifest(manifest)
            self.assertEqual(evidence.ids, frozenset())
            self.assertEqual(evidence.library, "C1")

    def test_alignment_stats_handoff_rejects_mismatched_source_counts(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source_stats = root / "source/process/pre_align_stats.csv"
            sandbox = root / "sandbox"
            write_stats(source_stats, {
                "number_of_reads": 10,
                "reads_valid_barcode": 8,
                "reads_align_input": 8,
                "reads_align_unique": 5,
                "reads_align_multimap": 1,
            })
            write_stats(sandbox / "process/pre_align_stats.csv", {
                "number_of_reads": 10,
                "reads_valid_barcode": 7,
            })
            evidence = bam_filter.PositiveEvidence(
                frozenset({"positive"}), 1, "fixture", "fixture",
                valid_positive_records=1,
            )
            stats = bam_filter.FilterStats(
                qnames_before=6,
                qnames_removed=1,
                qnames_after=5,
                source_unique_qnames=4,
                source_multimap_qnames=2,
                removed_unique_qnames=1,
            )
            with self.assertRaisesRegex(ValueError, "NH/MAPQ.*disagree"):
                bam_filter.install_existing_alignment_stats(
                    source_stats, sandbox, evidence, stats
                )


class SamtoolsFallbackIntegrationTest(unittest.TestCase):
    def test_cli_writes_new_bam_and_completion_manifest(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fake_samtools = root / "samtools"
            fake_samtools.write_text("""#!/usr/bin/env python3
import pathlib, sys
args = sys.argv[1:]
if '-o' in args:
    out = pathlib.Path(args[args.index('-o') + 1])
    out.write_text(sys.stdin.read())
elif '-H' in args:
    for line in pathlib.Path(args[-1]).read_text().splitlines(True):
        if line.startswith('@'):
            sys.stdout.write(line)
elif '-c' in args:
    print(sum(not line.startswith('@') and bool(line.strip()) for line in pathlib.Path(args[-1]).read_text().splitlines()))
elif '-h' in args:
    sys.stdout.write(pathlib.Path(args[-1]).read_text())
else:
    raise SystemExit(2)
""")
            fake_samtools.chmod(0o755)

            qa = "01_01_01__T__1_1_1__A_C_G__U1__STAMP__OH_@readA"
            qb = "02_01_01__T__2_1_1__A_C_G__U2__STAMP__OH_@readB"
            source = root / "barcode_headAligned_anno.bam"
            source_text = (
                "@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:chr1\tLN:1000\n"
                + sam_record(qa, 0, 10)
                + sam_record(qa, 256, 20)
                + sam_record(qb, 0, 30, "GX:Z:GENE2\tGN:Z:G2")
            )
            source.write_text(source_text)
            source_hash = bam_filter._sha256(source)

            r1 = root / "rejected_R1.fastq.gz"
            with gzip.open(r1, "wt") as handle:
                handle.write("@readA 1:N:0:I\nACGT\n+\nFFFF\n")
                handle.write("@readMissing 1:N:0:I\nACGT\n+\nFFFF\n")
            manifest = root / "rejected_pairs.complete.json"
            manifest.write_text(json.dumps({
                "status": "complete", "complete": True, "library": "C1",
                "rejected_pair_count": 2, "rejected_r1": str(r1),
                "statistics": {
                    "csm_gex_filter_positive_reads": 2,
                    "csm_gex_filter_positive_valid_barcode_reads": 2,
                },
            }))
            sandbox = root / "sandbox"
            source_stats = root / "pre_align_stats.csv"
            write_stats(source_stats, {
                "number_of_reads": 3,
                "reads_valid_barcode": 3,
                "reads_align_input": 3,
                "reads_align_unique": 2,
                "reads_align_multimap": 0,
                "reads_align_mean_rlen": 100,
            })
            write_stats(sandbox / "process/pre_align_stats.csv", {
                "number_of_reads": 3,
                "reads_valid_barcode": 1,
            })

            subprocess.run([
                sys.executable, str(SCRIPT),
                "--source-bam", str(source),
                "--source-pre-align-stats", str(source_stats),
                "--output-dir", str(sandbox),
                "--filter-manifest", str(manifest),
                "--backend", "samtools", "--samtools", str(fake_samtools),
            ], check=True, text=True, capture_output=True)

            output = sandbox / "process/barcode_headAligned_sorted.bam"
            expected = (
                "@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:chr1\tLN:1000\n"
                + sam_record(qb, 0, 30, "GX:Z:GENE2\tGN:Z:G2")
            )
            self.assertEqual(output.read_text(), expected)
            self.assertEqual(bam_filter._sha256(source), source_hash)
            completion = json.loads(
                (sandbox / "process/csm_harmonized_bam.complete.json").read_text()
            )
            self.assertTrue(completion["complete"])
            self.assertTrue(completion["alignment_reused"])
            self.assertEqual(completion["schema_version"], 2)
            self.assertEqual(completion["source_bam_kind"], "annotated")
            self.assertEqual(completion["records_before"], 3)
            self.assertEqual(completion["records_removed"], 2)
            self.assertEqual(completion["records_after"], 1)
            self.assertEqual(completion["positive_qnames_seen"], 1)
            self.assertEqual(completion["positive_ids_missing_from_bam"], 1)
            handoff = completion["alignment_stats_contract"]
            self.assertEqual(handoff["source_reads_align_unique"], 2)
            self.assertEqual(handoff["removed_unique_qnames"], 1)
            self.assertEqual(handoff["filtered_reads_align_unique"], 1)
            installed_stats = dict(
                line.rstrip().split(",", 1)
                for line in (sandbox / "process/pre_align_stats.csv")
                .read_text().splitlines()[1:]
            )
            self.assertEqual(installed_stats["reads_align_input"], "3")
            self.assertEqual(installed_stats["reads_align_unique"], "1")
            self.assertEqual(installed_stats["reads_align_multimap"], "0")

            # Safe reruns never overwrite the installed output.
            rerun = subprocess.run([
                sys.executable, str(SCRIPT),
                "--source-bam", str(source), "--output-dir", str(sandbox),
                "--source-pre-align-stats", str(source_stats),
                "--filter-manifest", str(manifest),
                "--backend", "samtools", "--samtools", str(fake_samtools),
            ], text=True, capture_output=True)
            self.assertNotEqual(rerun.returncode, 0)
            self.assertIn("choose a new output directory", rerun.stderr)


if __name__ == "__main__":
    unittest.main()
