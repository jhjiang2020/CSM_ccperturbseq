import json
import tempfile
import unittest
from pathlib import Path

import pandas as pd

from scripts.gex_rrna_protocol_compare import (
    build_comparison,
    compare_command,
    paired_changes,
    reconcile_sample,
)


SAMPLES = pd.DataFrame(
    [
        {
            "sample_id": "GEX_5C",
            "condition": "C",
            "level": 5,
            "index": "GAACTGAGCG",
            "index2": "TACGTTCATT",
        },
        {
            "sample_id": "GEX_5T",
            "condition": "T",
            "level": 5,
            "index": "GAACTGAGCG",
            "index2": "TGCCTGGTGG",
        },
    ]
)


def _write_sample(
    root: Path,
    sample_id: str,
    *,
    raw: int,
    valid: int,
    valid_rrna: int,
    rejected_rrna: int,
    family_split: tuple[int, int] | None = None,
) -> None:
    directory = root / sample_id
    directory.mkdir(parents=True)
    rejected = raw - valid
    rrna = valid_rrna + rejected_rrna
    populations = [
        ("all_raw", "r1_primary", rrna, raw),
        ("all_raw", "r1_sensitivity", rrna + 10, raw),
        ("barcode_valid", "r1_primary", valid_rrna, valid),
        ("barcode_rejected", "r1_primary", rejected_rrna, rejected),
    ]
    pd.DataFrame(
        [
            {
                "sublibrary": sample_id,
                "population": population,
                "definition": definition,
                "read_pairs": pairs,
                "denominator_read_pairs": denominator,
                "fraction": pairs / denominator,
                "wilson95_low": pairs / denominator - 0.001,
                "wilson95_high": pairs / denominator + 0.001,
                "r2_sampling_status": "not_applicable",
            }
            for population, definition, pairs, denominator in populations
        ]
    ).to_csv(directory / "population_summary.csv", index=False)
    split = family_split or (rrna - rrna // 4, rrna // 4)
    pd.DataFrame(
        [
            {
                "sublibrary": sample_id,
                "family": family,
                "r1_primary_read_pairs": pairs,
                "fraction_of_r1_primary": pairs / rrna,
            }
            for family, pairs in zip(("18S", "28S"), split)
        ]
    ).to_csv(directory / "rrna_family_summary.csv", index=False)
    pd.DataFrame(
        [
            {
                "sublibrary": sample_id,
                "population": "barcode_valid",
                "probe_type": "polyT",
                "read_pairs": valid // 2,
                "r1_primary_read_pairs": valid_rrna // 4,
                "r1_primary_fraction": (valid_rrna // 4) / (valid // 2),
            },
            {
                "sublibrary": sample_id,
                "population": "barcode_valid",
                "probe_type": "N6",
                "read_pairs": valid // 2,
                "r1_primary_read_pairs": valid_rrna - valid_rrna // 4,
                "r1_primary_fraction": (valid_rrna - valid_rrna // 4) / (valid // 2),
            },
        ]
    ).to_csv(directory / "probe_type_summary.csv", index=False)
    pd.DataFrame(
        [
            {
                "sublibrary": sample_id,
                "bc_round": bc_round,
                "status": status,
                "read_pairs": pairs,
                "r1_primary_read_pairs": pairs // 3,
            }
            for bc_round in (1, 2, 3)
            for status, pairs in (
                ("exact", valid),
                ("unique_corrected", 100),
                ("unmatched", raw - valid - 100),
            )
        ]
    ).to_csv(directory / "barcode_round_status_summary.csv", index=False)
    pd.DataFrame(
        [
            {
                "population": "deterministic barcode-valid R1 sample",
                "sampled_read_pairs": valid,
                "mapped_by_high_allowance_star": int(valid * 0.94),
                "r1_rrna_read_pairs": valid_rrna,
            }
        ]
    ).to_csv(directory / "star_multimap_reconciliation.csv", index=False)
    (directory / "summary.json").write_text(
        json.dumps({"raw": raw, "valid": valid, "rejected": rejected})
    )
    (directory / "run_manifest.json").write_text(
        json.dumps(
            {
                "sublibrary": sample_id,
                "barcode_calibration_window": {"start": 0, "end": 0},
            }
        )
    )


class GexRrnaProtocolCompareTest(unittest.TestCase):
    def _tree(self, tmp: Path) -> Path:
        root = tmp / "audits"
        _write_sample(
            root, "GEX_5C", raw=10_000, valid=7_000, valid_rrna=2_100,
            rejected_rrna=1_200,
        )
        _write_sample(
            root, "GEX_5T", raw=12_000, valid=8_400, valid_rrna=1_260,
            rejected_rrna=540,
        )
        return root

    def test_build_comparison_extracts_matched_fractions(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = self._tree(Path(tmp))
            comparison, validations = build_comparison(SAMPLES, root)
        self.assertEqual(list(comparison["sample_id"]), ["GEX_5C", "GEX_5T"])
        # 3,300 of 10,000 and 1,800 of 12,000.
        self.assertAlmostEqual(
            comparison.loc[0, "rrna_primary_fraction"], 0.33
        )
        self.assertAlmostEqual(
            comparison.loc[1, "rrna_primary_fraction"], 0.15
        )
        self.assertAlmostEqual(comparison.loc[0, "barcode_valid_fraction"], 0.70)
        self.assertAlmostEqual(
            comparison.loc[0, "genome_mapped_fraction"], 0.94, places=2
        )
        self.assertTrue(
            all(entry["rrna_families_reconcile"] for entry in validations.values())
        )

    def test_paired_changes_differences_against_the_baseline_arm(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = self._tree(Path(tmp))
            comparison, _ = build_comparison(SAMPLES, root)
        changes = paired_changes(comparison, "C")
        self.assertEqual(len(changes), 1)
        self.assertAlmostEqual(changes.loc[0, "absolute_change"], -0.18)
        self.assertAlmostEqual(
            changes.loc[0, "relative_change"], 0.15 / 0.33 - 1.0
        )

    def test_reconcile_rejects_a_raw_count_that_does_not_partition(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = self._tree(Path(tmp))
            summary_path = root / "GEX_5C" / "summary.json"
            summary = json.loads(summary_path.read_text())
            summary["rejected"] += 1
            summary_path.write_text(json.dumps(summary))
            with self.assertRaises(AssertionError):
                build_comparison(SAMPLES, root)

    def test_reconcile_rejects_families_that_do_not_sum_to_total_rrna(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = self._tree(Path(tmp))
            families_path = root / "GEX_5C" / "rrna_family_summary.csv"
            families = pd.read_csv(families_path)
            families.loc[0, "r1_primary_read_pairs"] -= 5
            families.to_csv(families_path, index=False)
            products = {
                "summary": json.loads(
                    (root / "GEX_5C" / "summary.json").read_text()
                ),
                "population_summary.csv": pd.read_csv(
                    root / "GEX_5C" / "population_summary.csv"
                ),
                "rrna_family_summary.csv": families,
            }
            with self.assertRaises(AssertionError):
                reconcile_sample("GEX_5C", products)

    def test_compare_command_writes_report_assets_and_validation(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            root = self._tree(tmp_path)
            samples_path = tmp_path / "samples.csv"
            SAMPLES.to_csv(samples_path, index=False)
            demux_path = tmp_path / "demux_qc.json"
            demux_path.write_text(
                json.dumps(
                    {
                        "assigned_reads": 22_000,
                        "total_reads": 24_000,
                        "assigned_fraction": 22_000 / 24_000,
                        "undetermined_fraction": 2_000 / 24_000,
                    }
                )
            )
            asset_dir = tmp_path / "assets"
            report_path = tmp_path / "report.md"
            args = type(
                "Args",
                (),
                {
                    "samples": str(samples_path),
                    "audit_root": str(root),
                    "asset_dir": str(asset_dir),
                    "asset_subdir": "assets",
                    "report_path": str(report_path),
                    "run_id": "TESTRUN",
                    "baseline_condition": "C",
                    "demux_qc": str(demux_path),
                    "force": True,
                },
            )()
            compare_command(args)
            report = report_path.read_text()
            validation = json.loads(
                (asset_dir / "comparison_validation.json").read_text()
            )
            for name in (
                "rrna_comparison.csv",
                "rrna_family_shares.csv",
                "rrna_paired_changes.csv",
                "rrna_by_level.png",
                "rrna_family_composition.png",
                "rrna_by_probe_type.png",
                "rrna_vs_barcode_valid.png",
            ):
                self.assertTrue((asset_dir / name).exists(), name)
        self.assertTrue(validation["validated"])
        self.assertEqual(validation["samples"], 2)
        self.assertEqual(validation["total_raw_read_pairs"], 22_000)
        self.assertIn("GEX_5C", report)
        self.assertIn("33.000%", report)
        self.assertIn("15.000%", report)
        # The depth-sensitivity caveat must survive any future report edit.
        self.assertIn("depth-sensitive", report)
        # So must the genome-alignment evidence: an extreme rRNA fraction is
        # only interpretable alongside proof the reads are otherwise good.
        self.assertIn("94.0%", report)
        self.assertIn("Aligned to GRCh38", report)

    def test_compare_command_rejects_a_demux_total_that_disagrees(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            root = self._tree(tmp_path)
            samples_path = tmp_path / "samples.csv"
            SAMPLES.to_csv(samples_path, index=False)
            demux_path = tmp_path / "demux_qc.json"
            demux_path.write_text(
                json.dumps(
                    {
                        "assigned_reads": 21_000,
                        "total_reads": 24_000,
                        "assigned_fraction": 0.875,
                        "undetermined_fraction": 0.125,
                    }
                )
            )
            args = type(
                "Args",
                (),
                {
                    "samples": str(samples_path),
                    "audit_root": str(root),
                    "asset_dir": str(tmp_path / "assets"),
                    "asset_subdir": "assets",
                    "report_path": str(tmp_path / "report.md"),
                    "run_id": "TESTRUN",
                    "baseline_condition": "C",
                    "demux_qc": str(demux_path),
                    "force": True,
                },
            )()
            with self.assertRaises(AssertionError):
                compare_command(args)


if __name__ == "__main__":
    unittest.main()
