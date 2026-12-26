import json
import tempfile
import unittest
from pathlib import Path

import pandas as pd

from scripts.gex_grna_carryover_rate import (
    compare_command,
    minimum_detectable_ratio,
    pool,
    rate_ratio_interval,
    wilson_interval,
)


class RateStatisticsTest(unittest.TestCase):
    def test_wilson_interval_brackets_the_point_estimate(self):
        low, high = wilson_interval(150, 4_500_000)
        self.assertLess(low, 150 / 4_500_000)
        self.assertGreater(high, 150 / 4_500_000)
        # A rare-event interval must stay strictly positive.
        self.assertGreater(low, 0.0)

    def test_equal_rates_give_a_ratio_of_one_spanning_interval(self):
        ratio, low, high = rate_ratio_interval(100, 1_000_000, 100, 1_000_000)
        self.assertAlmostEqual(ratio, 1.0)
        self.assertLess(low, 1.0)
        self.assertGreater(high, 1.0)

    def test_exposure_imbalance_is_carried_by_the_interval(self):
        # Same underlying rate, twice the reads on side A.
        ratio, low, high = rate_ratio_interval(200, 2_000_000, 100, 1_000_000)
        self.assertAlmostEqual(ratio, 1.0)
        self.assertLess(low, 1.0)
        self.assertGreater(high, 1.0)

    def test_a_large_true_reduction_excludes_one(self):
        ratio, low, high = rate_ratio_interval(10, 1_000_000, 150, 1_000_000)
        self.assertAlmostEqual(ratio, 10 / 150)
        self.assertLess(high, 1.0)

    def test_zero_events_yields_a_finite_upper_bound(self):
        ratio, low, high = rate_ratio_interval(0, 1_000_000, 150, 1_000_000)
        self.assertEqual(ratio, 0.0)
        # Wilson's lower bound at zero successes is zero up to rounding.
        self.assertAlmostEqual(low, 0.0, places=12)
        self.assertLess(high, 1.0)
        self.assertGreater(high, 0.0)

    def test_detection_floor_tightens_with_depth(self):
        shallow = minimum_detectable_ratio(500_000, 500_000, 34e-6)
        deep = minimum_detectable_ratio(50_000_000, 50_000_000, 34e-6)
        self.assertGreater(shallow, deep)
        self.assertGreater(shallow, 1.0)
        self.assertLess(deep, shallow)

    def test_detection_floor_at_this_studys_scale_is_stated_honestly(self):
        # ~4.5M revised reads against ~4M pilot reads at the pilot rate.
        floor = minimum_detectable_ratio(4_464_730, 4_000_000, 34e-6)
        # Enough to resolve a two-fold change, nowhere near a 10% change.
        self.assertLess(floor, 2.0)
        self.assertGreater(floor, 1.2)


class PoolingTest(unittest.TestCase):
    def test_pooling_by_two_keys_gives_the_platform_by_arm_grid(self):
        table = pd.DataFrame(
            [
                {
                    "library": name,
                    "platform": platform,
                    "cohort": "x",
                    "arm": arm,
                    "observed_read_pairs": 1_000_000,
                    "informative_read_pairs": 1_000_000.0,
                    "structural_contaminants": count,
                    "known_guide_contaminants": count,
                    "complete_reference_contaminants": count,
                }
                for name, platform, arm, count in (
                    ("a", "MiSeq", "C", 35),
                    ("b", "MiSeq", "T", 70),
                    ("c", "NovaSeq", "C", 39),
                    ("d", "NovaSeq", "T", 75),
                )
            ]
        )
        pooled = pool(table, ["platform", "arm"]).set_index(["platform", "arm"])
        self.assertEqual(len(pooled), 4)
        # The arm effect must survive pooling on both platforms.
        self.assertGreater(
            pooled.loc[("MiSeq", "T"), "structural_per_million"],
            pooled.loc[("MiSeq", "C"), "structural_per_million"],
        )
        self.assertGreater(
            pooled.loc[("NovaSeq", "T"), "structural_per_million"],
            pooled.loc[("NovaSeq", "C"), "structural_per_million"],
        )

    def test_pooling_sums_counts_and_recomputes_the_rate(self):
        table = pd.DataFrame(
            [
                {
                    "library": "A",
                    "platform": "MiSeq",
                    "cohort": "x",
                    "arm": "C",
                    "observed_read_pairs": 1_000_000,
                    "informative_read_pairs": 500_000.0,
                    "structural_contaminants": 10,
                    "known_guide_contaminants": 8,
                    "complete_reference_contaminants": 6,
                },
                {
                    "library": "B",
                    "platform": "MiSeq",
                    "cohort": "x",
                    "arm": "T",
                    "observed_read_pairs": 1_000_000,
                    "informative_read_pairs": 500_000.0,
                    "structural_contaminants": 30,
                    "known_guide_contaminants": 20,
                    "complete_reference_contaminants": 14,
                },
            ]
        )
        pooled = pool(table, "platform")
        self.assertEqual(len(pooled), 1)
        row = pooled.iloc[0]
        self.assertEqual(row["structural_contaminants"], 40)
        self.assertAlmostEqual(row["structural_per_million"], 20.0)
        # Halving the denominator must double the informative-basis rate.
        self.assertAlmostEqual(row["structural_per_million_informative"], 40.0)
        # Pooling must tighten the interval relative to either library alone.
        self.assertLess(
            row["ci95_high_per_million"] - row["ci95_low_per_million"], 30.0
        )


def _write_scan(
    root: Path, library: str, platform: str, cohort: str, reads: int, count: int
) -> None:
    directory = root / library
    directory.mkdir(parents=True, exist_ok=True)
    low, high = wilson_interval(count, reads)
    (directory / "grna_carryover.json").write_text(
        json.dumps(
            {
                "library": library,
                "platform": platform,
                "cohort": cohort,
                "observed_read_pairs": reads,
                "structural_contaminants": count,
                "known_guide_contaminants": int(count * 0.7),
                "complete_reference_contaminants": int(count * 0.5),
                "structural_per_million": count / reads * 1e6,
                "structural_per_million_ci95": [low * 1e6, high * 1e6],
                "complete_reference_per_million": int(count * 0.5) / reads * 1e6,
                "tso_found": count * 20,
            }
        )
    )


class CompareCommandTest(unittest.TestCase):
    def _tree(self, tmp: Path, revised_count_each: int) -> Path:
        root = tmp / "scans"
        rows = []
        for index in range(8):
            library = f"GEX_{index}"
            _write_scan(
                root, library, "MiSeq", "C" if index < 4 else "T",
                560_000, revised_count_each,
            )
            rows.append(
                {
                    "library": library,
                    "platform": "MiSeq",
                    "cohort": "protocol_test",
                    "arm": "C" if index < 4 else "T",
                    "fastq_manifest": "unused.csv",
                }
            )
        for library in ("C1", "C2", "T1", "T2"):
            _write_scan(root, library, "NovaSeq", "pilot", 1_000_000, 34)
            rows.append(
                {
                    "library": library,
                    "platform": "NovaSeq",
                    "cohort": "pilot",
                    "arm": "C" if library.startswith("C") else "T",
                    "fastq_manifest": "unused.csv",
                }
            )
        pd.DataFrame(rows).to_csv(tmp / "libraries.csv", index=False)
        return root

    def _args(self, tmp: Path, root: Path):
        return type(
            "Args",
            (),
            {
                "libraries": str(tmp / "libraries.csv"),
                "scan_root": str(root),
                "asset_dir": str(tmp / "assets"),
                "asset_subdir": "assets",
                "report_path": str(tmp / "report.md"),
                "revised_platform": "MiSeq",
                "pilot_platform": "NovaSeq",
                "force": True,
            },
        )()

    def test_a_real_reduction_is_called_reduced(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            root = self._tree(tmp_path, revised_count_each=3)
            compare_command(self._args(tmp_path, root))
            comparison = json.loads(
                (tmp_path / "assets" / "grna_carryover_comparison.json").read_text()
            )
            report = (tmp_path / "report.md").read_text()
        self.assertLess(comparison["rate_ratio_ci95"][1], 1.0)
        self.assertIn("reduced", comparison["verdict"])
        self.assertIn("Detection floor", report)

    def test_an_unchanged_rate_is_reported_as_unresolved_with_a_floor(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            # 34 per million on both sides.
            root = self._tree(tmp_path, revised_count_each=19)
            compare_command(self._args(tmp_path, root))
            comparison = json.loads(
                (tmp_path / "assets" / "grna_carryover_comparison.json").read_text()
            )
        self.assertLess(comparison["rate_ratio_ci95"][0], 1.0)
        self.assertGreater(comparison["rate_ratio_ci95"][1], 1.0)
        self.assertIn("No change is resolved", comparison["verdict"])
        # A null must always be paired with what it could have detected.
        self.assertGreater(comparison["minimum_detectable_ratio"], 1.0)

    def test_compare_requires_both_cohorts(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            root = self._tree(tmp_path, revised_count_each=3)
            args = self._args(tmp_path, root)
            args.pilot_platform = "HiSeq"
            with self.assertRaises(AssertionError):
                compare_command(args)


if __name__ == "__main__":
    unittest.main()
