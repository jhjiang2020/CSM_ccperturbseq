import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from scripts.gex_umi_saturation import (
    barcode_quality_profile,
    barcode_round_profile,
    compare_command,
    contiguity_control_command,
    fit_saturating_complexity,
    frequency_histogram,
    molecules_at_fraction,
    molecules_at_observed_reads,
    project_molecules,
    rarefaction_curve,
)


class RarefactionMathTest(unittest.TestCase):
    def test_frequency_histogram_counts_molecules_by_read_support(self):
        # Three molecules seen once, one seen three times.
        counts = np.array([1, 1, 1, 3])
        histogram = frequency_histogram(counts)
        self.assertEqual(list(histogram), [0, 3, 0, 1])

    def test_molecules_at_full_fraction_returns_every_molecule(self):
        histogram = np.array([0, 10, 5], dtype=np.int64)
        self.assertAlmostEqual(molecules_at_fraction(histogram, 1.0), 15.0)

    def test_molecules_at_half_fraction_matches_the_closed_form(self):
        histogram = np.array([0, 10, 5], dtype=np.int64)
        # 10*(1-0.5) + 5*(1-0.5**2) = 5 + 3.75
        self.assertAlmostEqual(molecules_at_fraction(histogram, 0.5), 8.75)

    def test_deeply_supported_molecules_survive_subsampling(self):
        singletons = np.array([0, 100], dtype=np.int64)
        deep = np.array([0] * 11 + [100], dtype=np.int64)
        # At 10% depth, singletons mostly vanish; 11-read molecules mostly do not.
        self.assertAlmostEqual(molecules_at_fraction(singletons, 0.1), 10.0)
        self.assertGreater(molecules_at_fraction(deep, 0.1), 60.0)

    def test_rarefaction_curve_is_monotone_with_bounded_saturation(self):
        histogram = np.array([0, 400, 200, 50], dtype=np.int64)
        curve = rarefaction_curve(histogram, valid_reads=1_000, observed_reads=1_400)
        molecules = curve["expected_molecules"].to_numpy()
        self.assertTrue(np.all(np.diff(molecules) > 0))
        self.assertAlmostEqual(molecules[-1], 650.0)
        self.assertTrue(np.all(curve["saturation"] < 1.0))
        self.assertAlmostEqual(curve["observed_read_pairs"].iloc[-1], 1_400)

    def test_matched_depth_refuses_to_extrapolate(self):
        histogram = np.array([0, 100], dtype=np.int64)
        value, status = molecules_at_observed_reads(histogram, 1_000, 500)
        self.assertEqual(status, "measured")
        self.assertAlmostEqual(value, 50.0)
        value, status = molecules_at_observed_reads(histogram, 1_000, 5_000)
        self.assertEqual(status, "beyond_measured_depth")
        self.assertTrue(np.isnan(value))

    def test_complexity_fit_recovers_a_known_hyperbola(self):
        reads = np.array([1e4, 2e4, 5e4, 1e5, 2e5, 5e5])
        curve = pd.DataFrame(
            {
                "observed_read_pairs": reads,
                "expected_molecules": 1_000_000 * reads / (reads + 250_000),
            }
        )
        fit = fit_saturating_complexity(curve)
        self.assertAlmostEqual(fit["m_infinity"] / 1_000_000, 1.0, places=4)
        self.assertAlmostEqual(fit["k_reads"] / 250_000, 1.0, places=4)
        self.assertGreater(fit["r_squared"], 0.999)
        self.assertAlmostEqual(
            project_molecules(fit, 250_000) / 500_000, 1.0, places=4
        )


def _write_audit_dir(directory: Path, library: str, *, rrna_share: float) -> None:
    """Audit products where rRNA reads fail barcodes more often than others."""
    directory.mkdir(parents=True, exist_ok=True)
    rows = []
    total = 1_000_000
    rrna_total = int(total * rrna_share)
    for bc_round in (1, 2, 3):
        # rRNA reads are deliberately concentrated in the failing statuses.
        for status, share, rrna_weight in (
            ("exact", 0.70, 0.2),
            ("unique_corrected", 0.10, 0.1),
            ("ambiguous", 0.07, 0.3),
            ("unmatched", 0.13, 0.4),
            ("contains_N", 0.0, 0.0),
            ("too_short", 0.0, 0.0),
        ):
            rows.append(
                {
                    "sublibrary": library,
                    "bc_round": bc_round,
                    "status": status,
                    "read_pairs": int(total * share),
                    "r1_primary_read_pairs": int(rrna_total * rrna_weight),
                }
            )
    pd.DataFrame(rows).to_csv(
        directory / "barcode_round_status_summary.csv", index=False
    )
    pd.DataFrame(
        [
            {
                "sublibrary": library,
                "bc_round": bc_round,
                "status": "exact",
                "cycle_within_barcode": cycle,
                "segments": 1000,
                "bases": 8000,
                "q30_fraction": 0.95,
                "mean_phred": 37.0,
                "n_fraction": 0.0,
            }
            for bc_round in (1, 2, 3)
            for cycle in range(2)
        ]
    ).to_csv(directory / "barcode_quality_summary.csv", index=False)
    pd.DataFrame(
        [
            {
                "sublibrary": library,
                "population": "all_raw",
                "definition": "r1_primary",
                "read_pairs": rrna_total,
                "fraction": rrna_share,
            }
        ]
    ).to_csv(directory / "population_summary.csv", index=False)


def _write_umi_dir(
    root: Path, library: str, *, observed: int, valid: int, histogram: dict[int, int]
) -> None:
    directory = root / library
    directory.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(
        {
            "reads_per_molecule": list(histogram),
            "molecules": [histogram[key] for key in histogram],
        }
    ).to_csv(directory / "molecule_frequency_histogram.csv", index=False)
    array = np.zeros(max(histogram) + 1, dtype=np.int64)
    for key, value in histogram.items():
        array[key] = value
    curve = rarefaction_curve(array, valid, observed)
    curve.to_csv(directory / "umi_rarefaction.csv", index=False)
    distinct = int(sum(histogram.values()))
    (directory / "umi_summary.json").write_text(
        json.dumps(
            {
                "library": library,
                "observed_read_pairs": observed,
                "barcode_valid_read_pairs": valid,
                "barcode_valid_fraction": valid / observed,
                "distinct_molecules": distinct,
                "distinct_cells": 1_000,
                "reads_per_molecule": valid / distinct,
                "molecules_per_observed_read": distinct / observed,
                "saturation_at_full_depth": 1.0 - distinct / valid,
                "median_molecules_per_cell": 12.0,
                "complexity_fit": fit_saturating_complexity(curve),
            }
        )
    )


class PlatformProfileTest(unittest.TestCase):
    def test_round_profile_controls_for_rrna_enrichment(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp) / "audit"
            _write_audit_dir(directory, "LIB", rrna_share=0.30)
            profile = barcode_round_profile(directory, "LIB")
        row = profile[profile["bc_round"] == 1].iloc[0]
        # Uncontrolled, exact is 70% of all reads.
        self.assertAlmostEqual(row["exact_fraction"], 0.70, places=3)
        # rRNA reads are enriched in the failing statuses, so removing them
        # must raise the exact share rather than leave it unchanged.
        self.assertGreater(row["exact_fraction_non_rrna"], row["exact_fraction"])
        self.assertAlmostEqual(
            row["passing_fraction"],
            row["exact_fraction"] + row["unique_corrected_fraction"],
        )

    def test_round_profile_is_unchanged_when_there_is_no_rrna(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp) / "audit"
            _write_audit_dir(directory, "LIB", rrna_share=0.0)
            profile = barcode_round_profile(directory, "LIB")
        row = profile[profile["bc_round"] == 1].iloc[0]
        self.assertAlmostEqual(
            row["exact_fraction"], row["exact_fraction_non_rrna"], places=9
        )

    def test_quality_profile_weights_by_bases(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp) / "audit"
            _write_audit_dir(directory, "LIB", rrna_share=0.1)
            profile = barcode_quality_profile(directory, "LIB")
        self.assertEqual(len(profile), 3)
        self.assertAlmostEqual(profile["q30_fraction"].iloc[0], 0.95)
        self.assertAlmostEqual(profile["mean_phred"].iloc[0], 37.0)


class ContiguityControlTest(unittest.TestCase):
    def _run(self, tmp: Path, prefix: dict, offset: dict, **overrides):
        for label, payload in (("PRE", prefix), ("OFF", offset)):
            directory = tmp / label
            directory.mkdir(parents=True, exist_ok=True)
            (directory / "umi_summary.json").write_text(json.dumps(payload))
        values = {
            "umi_root": str(tmp),
            "prefix_library": "PRE",
            "offset_library": "OFF",
            "absolute_tolerance": 0.02,
            "relative_tolerance": 0.05,
            "output": str(tmp / "control.json"),
        }
        values.update(overrides)
        contiguity_control_command(type("Args", (), values)())
        return json.loads((tmp / "control.json").read_text())

    @staticmethod
    def _payload(valid, molecules_per_read, reads_per_molecule, saturation):
        return {
            "record_start": 0,
            "barcode_valid_fraction": valid,
            "molecules_per_observed_read": molecules_per_read,
            "reads_per_molecule": reads_per_molecule,
            "saturation_at_full_depth": saturation,
        }

    def test_small_proportions_are_judged_on_percentage_points(self):
        # The real C1 control: every rate agrees to ~1%, and saturation differs
        # by one percentage point, which is a 17% relative difference. Judging a
        # proportion on relative error would reject a representative block.
        with tempfile.TemporaryDirectory() as tmp:
            payload = self._run(
                Path(tmp),
                self._payload(0.67646, 0.64363, 1.05102, 0.04854),
                self._payload(0.67823, 0.63859, 1.06207, 0.05845),
            )
        self.assertTrue(payload["representative"])
        self.assertEqual(payload["metrics_exceeding_tolerance"], [])
        self.assertEqual(
            payload["metrics"]["saturation_at_full_depth"]["scale"], "absolute"
        )
        self.assertEqual(
            payload["metrics"]["reads_per_molecule"]["scale"], "relative"
        )

    def test_a_genuinely_divergent_block_still_fails(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(SystemExit):
                self._run(
                    Path(tmp),
                    self._payload(0.676, 0.644, 1.051, 0.049),
                    self._payload(0.676, 0.400, 1.610, 0.380),
                )
            payload = json.loads((Path(tmp) / "control.json").read_text())
        self.assertFalse(payload["representative"])
        self.assertIn(
            "molecules_per_observed_read", payload["metrics_exceeding_tolerance"]
        )
        self.assertIn(
            "saturation_at_full_depth", payload["metrics_exceeding_tolerance"]
        )


class CompareCommandTest(unittest.TestCase):
    def _tree(self, tmp: Path) -> Path:
        umi_root = tmp / "umi"
        rows = []
        for library, platform, rrna, histogram, observed, valid in (
            ("GEX_5C", "MiSeq", 0.0009, {1: 300_000, 2: 20_000}, 500_000, 350_000),
            ("C1", "NovaSeq", 0.33, {1: 150_000, 2: 10_000}, 500_000, 340_000),
        ):
            audit_dir = tmp / "audits" / library
            _write_audit_dir(audit_dir, library, rrna_share=rrna)
            _write_umi_dir(
                umi_root, library, observed=observed, valid=valid, histogram=histogram
            )
            rows.append(
                {
                    "library": library,
                    "platform": platform,
                    "cohort": "test",
                    "audit_dir": str(audit_dir),
                    "fastq_manifest": "unused.csv",
                }
            )
        pd.DataFrame(rows).to_csv(tmp / "libraries.csv", index=False)
        return umi_root

    def _args(self, tmp: Path, umi_root: Path, **overrides):
        values = {
            "libraries": str(tmp / "libraries.csv"),
            "umi_root": str(umi_root),
            "asset_dir": str(tmp / "assets"),
            "asset_subdir": "assets",
            "report_path": str(tmp / "report.md"),
            "matched_depth": 400_000,
            "projection_depth": 450_000_000,
            "contiguity_control": None,
            "pilot_downsampling_dir": None,
            "force": True,
        }
        values.update(overrides)
        return type("Args", (), values)()

    def test_compare_writes_matched_depth_products_and_report(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            umi_root = self._tree(tmp_path)
            compare_command(self._args(tmp_path, umi_root))
            report = (tmp_path / "report.md").read_text()
            matched = pd.read_csv(tmp_path / "assets" / "umi_matched_depth.csv")
            validation = json.loads(
                (tmp_path / "assets" / "umi_saturation_validation.json").read_text()
            )
            for name in (
                "umi_recovery.csv",
                "umi_matched_depth.csv",
                "barcode_round_by_platform.csv",
                "barcode_quality_by_platform.csv",
                "umi_complexity_projection.csv",
                "umi_rarefaction.png",
                "umi_matched_depth.png",
                "barcode_recovery_by_platform.png",
            ):
                self.assertTrue((tmp_path / "assets" / name).exists(), name)
        self.assertTrue(validation["validated"])
        self.assertEqual(sorted(validation["platforms"]), ["MiSeq", "NovaSeq"])
        self.assertTrue((matched["status"] == "measured").all())
        # The MiSeq library carries twice the molecules at the same depth.
        miseq = matched.loc[
            matched["platform"] == "MiSeq", "molecules_per_read_at_matched_depth"
        ].iloc[0]
        nova = matched.loc[
            matched["platform"] == "NovaSeq", "molecules_per_read_at_matched_depth"
        ].iloc[0]
        self.assertGreater(miseq / nova, 1.8)
        self.assertIn("matched depth", report)
        # Projections must stay labelled as model output, not measurement.
        self.assertIn("model-based projections, not measurements", report)

    def test_compare_refuses_a_failed_contiguity_control(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            umi_root = self._tree(tmp_path)
            control = tmp_path / "control.json"
            control.write_text(
                json.dumps(
                    {
                        "representative": False,
                        "worst_relative_difference": 0.4,
                        "offset_record_start": 20_000_000,
                    }
                )
            )
            with self.assertRaises(AssertionError):
                compare_command(
                    self._args(
                        tmp_path, umi_root, contiguity_control=str(control)
                    )
                )

    def test_compare_reports_a_passing_contiguity_control(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            umi_root = self._tree(tmp_path)
            control = tmp_path / "control.json"
            control.write_text(
                json.dumps(
                    {
                        "representative": True,
                        "offset_record_start": 20_000_000,
                        "metrics": {
                            "molecules_per_observed_read": {
                                "scale": "relative",
                                "difference": 0.0078,
                            },
                            "reads_per_molecule": {
                                "scale": "relative",
                                "difference": 0.0104,
                            },
                            "saturation_at_full_depth": {
                                "scale": "absolute",
                                "difference": 0.0099,
                            },
                        },
                    }
                )
            )
            compare_command(
                self._args(tmp_path, umi_root, contiguity_control=str(control))
            )
            report = (tmp_path / "report.md").read_text()
            validation = json.loads(
                (tmp_path / "assets" / "umi_saturation_validation.json").read_text()
            )
        self.assertIn("20,000,000", report)
        # The report must quote each scale on its own terms.
        self.assertIn("1.04%", report)
        self.assertIn("0.010", report)
        self.assertTrue(validation["contiguity_control_passed"])

    def test_compare_refuses_a_depth_beyond_a_library(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            umi_root = self._tree(tmp_path)
            with self.assertRaises(AssertionError):
                compare_command(
                    self._args(tmp_path, umi_root, matched_depth=900_000)
                )


if __name__ == "__main__":
    unittest.main()
