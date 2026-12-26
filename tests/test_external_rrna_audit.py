import gzip
import json
import tempfile
import unittest
from pathlib import Path

import pandas as pd

from scripts.external_rrna_audit import (
    aggregate_preflight,
    finalize_command,
    preflight_pair,
)


def _finalize_inputs(
    output: Path,
    *,
    kit: str,
    wells: int,
    r2_mode: str,
    r1_length: int,
    well_range: str | None = "A1-B12",
) -> None:
    """Write the products finalize reconciles, for one small library."""
    output.mkdir(parents=True, exist_ok=True)
    raw, valid, rejected = 1_000, 700, 300
    valid_rrna, rejected_rrna = 210, 120
    rrna = valid_rrna + rejected_rrna
    (output / "fastq_summary.json").write_text(
        json.dumps(
            {
                "total_paired_records": raw,
                "fastq_pair_count": 1,
                "r1_length": r1_length,
                "r2_length": 150,
            }
        )
    )
    (output / "summary.json").write_text(
        json.dumps({"raw": raw, "valid": valid, "rejected": rejected})
    )
    (output / "run_manifest.json").write_text(
        json.dumps(
            {
                "r2_rrna_analysis": r2_mode,
                "barcode_contract": {
                    "kit": kit,
                    "chemistry": 3,
                    "physical_sample_wells": wells,
                    **({"sample_well_range": well_range} if well_range else {}),
                    "round_sequence_counts": {"1": 96, "2": 96, "3": 96},
                },
            }
        )
    )
    pd.DataFrame(
        [
            {
                "population": population,
                "definition": "r1_primary",
                "read_pairs": pairs,
                "fraction": pairs / denominator,
            }
            for population, pairs, denominator in (
                ("all_raw", rrna, raw),
                ("barcode_valid", valid_rrna, valid),
                ("barcode_rejected", rejected_rrna, rejected),
            )
        ]
    ).to_csv(output / "population_summary.csv", index=False)
    pd.DataFrame(
        [
            {
                "family": "18S",
                "r1_primary_read_pairs": rrna,
                "fraction_of_r1_primary": 1.0,
            }
        ]
    ).to_csv(output / "rrna_family_summary.csv", index=False)
    pd.DataFrame(
        [
            {"bc_round": bc_round, "status": status, "read_pairs": pairs}
            for bc_round in (1, 2, 3)
            for status, pairs in (("exact", 600), ("unique_corrected", 100))
        ]
    ).to_csv(output / "barcode_round_status_summary.csv", index=False)
    pd.DataFrame(
        [
            {
                "population": "barcode_valid",
                "probe_type": "polyT",
                "read_pairs": 350,
                "r1_primary_read_pairs": 60,
                "r1_primary_fraction": 60 / 350,
            },
            {
                "population": "barcode_valid",
                "probe_type": "N6",
                "read_pairs": 350,
                "r1_primary_read_pairs": 150,
                "r1_primary_fraction": 150 / 350,
            },
        ]
    ).to_csv(output / "probe_type_summary.csv", index=False)


def _finalize_args(output: Path, **overrides):
    values = {
        "project": "TEST",
        "output_dir": str(output),
        "title": "THP-1 Sublibrary 11 Full rRNA Audit",
        "expected_kit": "WT_mega",
        "expected_sample_wells": 96,
        "expected_r2_mode": "disabled-short-read",
    }
    values.update(overrides)
    return type("Args", (), values)()


def _write_fastq(path: Path, mate: int, lengths: list[int]) -> None:
    with gzip.open(path, "wt") as handle:
        for index, length in enumerate(lengths):
            handle.write(f"@read{index}/{mate}\n")
            handle.write("A" * length + "\n+\n")
            handle.write("I" * length + "\n")


class ExternalRrnaAuditTest(unittest.TestCase):
    def test_preflight_checks_integrity_names_lengths_and_preserves_sources(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            r1 = tmp_path / "lane_R1_001.fastq.gz"
            r2 = tmp_path / "lane_R2_001.fastq.gz"
            _write_fastq(r1, 1, [54, 54])
            _write_fastq(r2, 2, [61, 61])
            before = (r1.stat().st_size, r1.stat().st_mtime_ns)
            result = preflight_pair(
                r1,
                r2,
                threads=1,
                expected_r1_length=54,
                expected_r2_length=61,
            )
            self.assertEqual(result["paired_records"], 2)
            self.assertTrue(result["gzip_integrity"])
            self.assertTrue(result["record_name_parity"])
            self.assertTrue(result["source_metadata_unchanged"])
            self.assertEqual(
                (r1.stat().st_size, r1.stat().st_mtime_ns), before
            )

    def test_aggregate_preflight_produces_manifest_driven_exact_total(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            manifest_path = tmp_path / "pairs.csv"
            rows = []
            preflight_dir = tmp_path / "preflight"
            preflight_dir.mkdir()
            for index in (1, 2):
                r1 = tmp_path / f"lane{index}_R1.fastq.gz"
                r2 = tmp_path / f"lane{index}_R2.fastq.gz"
                _write_fastq(r1, 1, [54] * index)
                _write_fastq(r2, 2, [61] * index)
                rows.append(
                    {
                        "lane_id": f"L{index}",
                        "r1_path": str(r1),
                        "r2_path": str(r2),
                    }
                )
            pd.DataFrame(rows).to_csv(manifest_path, index=False)
            from scripts.rrna_barcode_diagnostic import sha256_file

            for index, row in enumerate(rows, start=1):
                r1 = Path(row["r1_path"])
                r2 = Path(row["r2_path"])
                payload = {
                    "schema_version": 1,
                    "task_index": index,
                    "lane_id": row["lane_id"],
                    "r1_path": str(r1.resolve()),
                    "r2_path": str(r2.resolve()),
                    "fastq_manifest_sha256": sha256_file(manifest_path),
                    "paired_records": index,
                    "r1_length": 54,
                    "r2_length": 61,
                    "gzip_integrity": True,
                    "record_name_parity": True,
                    "source_metadata_unchanged": True,
                    "r1_device": r1.stat().st_dev,
                    "r2_device": r2.stat().st_dev,
                    "r1_inode": r1.stat().st_ino,
                    "r2_inode": r2.stat().st_ino,
                }
                (preflight_dir / f"lane_{index:02d}.json").write_text(
                    json.dumps(payload)
                )
            output = tmp_path / "output"
            args = type(
                "Args",
                (),
                {
                    "project": "test",
                    "fastq_manifest": str(manifest_path),
                    "preflight_dir": str(preflight_dir),
                    "output_dir": str(output),
                    "expected_pairs": 2,
                    "expected_r1_length": 54,
                    "expected_r2_length": 61,
                },
            )()
            aggregate_preflight(args)
            summary = json.loads((output / "fastq_summary.json").read_text())
            self.assertTrue(summary["validated"])
            self.assertEqual(summary["total_paired_records"], 3)
            self.assertEqual(len(summary["fastq_pairs"]), 2)

    def test_finalize_defaults_still_describe_the_thp1_external_audit(self):
        with tempfile.TemporaryDirectory() as tmp:
            output = Path(tmp)
            _finalize_inputs(
                output,
                kit="WT_mega",
                wells=96,
                r2_mode="disabled-short-read",
                r1_length=54,
            )
            finalize_command(_finalize_args(output))
            report = (output / "TEST_RRNA_AUDIT.md").read_text()
            validation = json.loads((output / "validation.json").read_text())
        self.assertIn("# THP-1 Sublibrary 11 Full rRNA Audit", report)
        self.assertIn("`WT_mega` v3", report)
        self.assertIn("all 96 A1-B12 physical wells", report)
        self.assertIn("54-nt GEX R1", report)
        self.assertIn("were disabled rather than reported as zero", report)
        self.assertTrue(validation["validated"])
        self.assertTrue(validation["barcode_contract_matches_expected"])

    def test_finalize_accepts_a_different_kit_well_count_and_r2_mode(self):
        with tempfile.TemporaryDirectory() as tmp:
            output = Path(tmp)
            _finalize_inputs(
                output,
                kit="WT",
                wells=24,
                r2_mode="enabled",
                r1_length=150,
            )
            finalize_command(
                _finalize_args(
                    output,
                    title="GEX_5C full rRNA audit",
                    expected_kit="WT",
                    expected_sample_wells=24,
                    expected_r2_mode="enabled",
                )
            )
            report = (output / "TEST_RRNA_AUDIT.md").read_text()
            validation = json.loads((output / "validation.json").read_text())
        self.assertIn("# GEX_5C full rRNA audit", report)
        self.assertIn("`WT` v3", report)
        self.assertIn("all 24 A1-B12 physical wells", report)
        self.assertIn("150-nt GEX R1", report)
        # The R2 boundary paragraph must describe what actually ran.
        self.assertIn("read-through past the barcode", report)
        self.assertNotIn("were disabled rather than reported as zero", report)
        self.assertEqual(validation["physical_sample_wells"], 24)
        self.assertEqual(validation["r2_rrna_analysis"], "enabled")

    def test_finalize_names_the_explicit_wells_of_a_library_with_an_excluded_well(self):
        # legacy_sample_well_spec gives the explicit well list when an excluded
        # Round-1 well falls inside splitpipe.sample_wells: the sentence must
        # not claim the whole A1-B12 range.
        explicit = "A2,A3,A4,A5,A6,A7,A8,A9,A10,A11,A12," + ",".join(
            f"B{column}" for column in range(1, 13)
        )
        with tempfile.TemporaryDirectory() as tmp:
            output = Path(tmp)
            _finalize_inputs(
                output,
                kit="WT",
                wells=23,
                r2_mode="enabled",
                r1_length=150,
                well_range=explicit,
            )
            finalize_command(
                _finalize_args(
                    output,
                    expected_kit="WT",
                    expected_sample_wells=23,
                    expected_r2_mode="enabled",
                )
            )
            report = (output / "TEST_RRNA_AUDIT.md").read_text()
        self.assertIn(f"all 23 physical wells ({explicit})", report)
        self.assertNotIn("A1-B12", report)

    def test_finalize_without_a_well_range_names_only_the_count(self):
        with tempfile.TemporaryDirectory() as tmp:
            output = Path(tmp)
            _finalize_inputs(
                output,
                kit="WT",
                wells=24,
                r2_mode="enabled",
                r1_length=150,
                well_range=None,
            )
            finalize_command(
                _finalize_args(
                    output,
                    expected_kit="WT",
                    expected_sample_wells=24,
                    expected_r2_mode="enabled",
                )
            )
            report = (output / "TEST_RRNA_AUDIT.md").read_text()
        self.assertIn("all 24 physical wells,", report)

    def test_finalize_rejects_an_audit_that_used_the_wrong_contract(self):
        with tempfile.TemporaryDirectory() as tmp:
            output = Path(tmp)
            _finalize_inputs(
                output,
                kit="WT",
                wells=24,
                r2_mode="enabled",
                r1_length=150,
            )
            with self.assertRaises(AssertionError):
                finalize_command(
                    _finalize_args(
                        output,
                        expected_kit="WT",
                        expected_sample_wells=96,
                        expected_r2_mode="enabled",
                    )
                )
