import contextlib
import gzip
import io
import json
import os
import random
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import numpy as np
import pandas as pd
import yaml

from scripts import barcode_layout as bl
from scripts.gex_umi_saturation import (
    CountError,
    NATIVE_DECODER,
    barcode_quality_profile,
    barcode_round_profile,
    build_parser,
    build_umi_table,
    compare_command,
    decoding_sentence,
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



CUSTOM_DIR = Path(__file__).resolve().parents[1] / "references" / "barcode_sets" / "custom"


class SyntheticCount:
    """A v3 config over the tracked custom sets and one R2 FASTQ (count stage)."""

    def __init__(self, root: Path, seed: int = 11):
        self.root = root
        self.rng = random.Random(seed)
        self.cfg = {
            "paths": {
                "output_dir": str(root / "output"),
                "fastq_dir": str(root / "fastq"),
                "barcode_set_dirs": [str(CUSTOM_DIR)],
            },
            "barcode_layout": {
                "schema": 1,
                "read_structure": "v3",
                "round1": {"sets": ["csm-B-R1-rank2"]},
                "round2": {"sets": ["csm-B-L-rank2"]},
                "round3": {"sets": ["csm-B-L-rank3"]},
                # Well A1 (wind 1) is in no sample.
                "samples": {"ctrl": "A2:A12,B1:B12"},
            },
            "libraries": [{"sublibrary_name": "S1", "gex_prefix": "GEX_S1"}],
        }
        self.config_path = root / "config.yaml"
        self.config_path.write_text(yaml.safe_dump(self.cfg))
        self.layout = bl.load_layout(self.cfg, str(self.config_path), "S1", quiet=True)
        self.reads = []

    def sequence(self, rnd, wind):
        rows = [row for row in self.layout.rounds[rnd].barcode_rows if row.wind == wind]
        if rnd == 1:
            rows = [row for row in rows if row.stype == "T"] or rows
        return rows[0].sequence

    def read(self, umi, bc1, bc2, bc3):
        structure = self.layout.read_structure
        read = ["A"] * structure.length
        for linker in structure.linkers:
            start, end = linker.span
            read[start:end] = linker.sequence
        for (start, end), value in zip(
            (structure.umi, structure.rounds[1], structure.rounds[2], structure.rounds[3]),
            (umi, bc1, bc2, bc3),
        ):
            read[start:end] = value
        return "".join(read)

    def umi(self):
        return "".join(self.rng.choice("ACGT") for _ in range(10))

    def add(self, w1, w2, w3, umi=None, mutate_round=None):
        sequences = [self.sequence(1, w1), self.sequence(2, w2), self.sequence(3, w3)]
        if mutate_round is not None:
            original = sequences[mutate_round - 1]
            sequences[mutate_round - 1] = original[:3] + ("A" if original[3] != "A" else "C") + original[4:]
        self.reads.append(self.read(umi or self.umi(), *sequences))

    def write(self):
        fastq = self.root / "GEX_S1_R2_001.fastq.gz"
        with gzip.open(fastq, "wt") as handle:
            for index, read in enumerate(self.reads):
                handle.write(f"@r{index}\n{read}\n+\n{'F' * len(read)}\n")
        manifest = self.root / "manifest.csv"
        pd.DataFrame(
            {"lane_id": ["L001"], "r1_path": ["unused_R1.fastq.gz"], "r2_path": [str(fastq)]}
        ).to_csv(manifest, index=False)
        return manifest

    def run(self, manifest, *extra):
        args = build_parser().parse_args(
            [
                "count",
                "--config", str(self.config_path),
                "--library", "S1",
                "--fastq-manifest", str(manifest),
                "--output-dir", str(self.root / "umi"),
                "--platform", "MiSeq",
                "--cohort", "test",
                *extra,
            ]
        )
        with mock.patch.dict(os.environ, {"PYTHONHASHSEED": "0"}):
            args.func(args)
        label = args.library
        return json.loads((self.root / "umi" / label / "umi_summary.json").read_text())


def standard_count_reads(run):
    """Dominant cell: 100 molecules x 2 reads plus 2 corrected singletons;
    nine minor cells: 10 singleton molecules each; noise that is never valid."""
    for _ in range(100):
        umi = run.umi()
        run.add(2, 5, 7, umi=umi)
        run.add(2, 5, 7, umi=umi)
    for index in range(9):
        for _ in range(10):
            run.add(3 + index, 10 + index, 20 + index)
    run.add(2, 5, 7, mutate_round=2)
    run.add(2, 5, 7, mutate_round=3)
    for _ in range(5):
        run.add(1, 5, 7)  # Round-1 well A1: in no sample
    run.reads.append(run.read(run.umi(), "GGGGGGGG", "CCCCCCCC", "TTTTTTTT"))  # no match
    run.reads.append(run.read("NNNNNAAAAA", run.sequence(1, 2), run.sequence(2, 5), run.sequence(3, 7)))
    run.reads.append(run.read(run.umi(), run.sequence(1, 2), run.sequence(2, 5), run.sequence(3, 7))[:40])


class CountCommandTest(unittest.TestCase):
    """The count stage decodes with the native layout/decoder API (no Parse)."""

    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.run_ = SyntheticCount(Path(self.temporary.name))
        standard_count_reads(self.run_)
        self.manifest = self.run_.write()

    def test_counts_molecules_cells_and_valid_reads(self):
        summary = self.run_.run(self.manifest)
        total = len(self.run_.reads)
        self.assertEqual(summary["observed_read_pairs"], total)
        self.assertEqual(summary["barcode_valid_read_pairs"], 200 + 90 + 2)
        self.assertEqual(summary["distinct_molecules"], 100 + 90 + 2)
        self.assertEqual(summary["distinct_cells"], 10)
        self.assertEqual(summary["singleton_molecules"], 92)
        decoding = summary["barcode_decoding"]
        self.assertEqual(decoding["decoder"], NATIVE_DECODER)
        self.assertEqual(decoding["layout_library"], "S1")
        self.assertEqual(decoding["whitelist_identity"], self.run_.layout.whitelist_identity)
        self.assertEqual(decoding["sample_round1_wells"], 23)
        self.assertEqual(decoding["calibration"]["first_record"], 0)
        self.assertEqual(decoding["calibration"]["n_sampled"], total)
        self.assertFalse(decoding["cdna_length_gate_applied"])
        histogram = pd.read_csv(self.run_.root / "umi" / "S1" / "molecule_frequency_histogram.csv")
        self.assertEqual(
            dict(zip(histogram["reads_per_molecule"], histogram["molecules"])), {1: 92, 2: 100}
        )
        self.assertNotIn("barcode_contract", summary)

    def test_record_window_and_calibration_window(self):
        summary = self.run_.run(
            self.manifest,
            "--record-start", "10",
            "--record-limit", "100",
            "--calibration-start", "10",
            "--calibration-end", "110",
        )
        self.assertEqual(summary["observed_read_pairs"], 100)
        self.assertEqual(summary["record_start"], 10)
        calibration = summary["barcode_decoding"]["calibration"]
        self.assertEqual((calibration["first_record"], calibration["n_sampled"]), (10, 100))
        self.assertEqual(calibration["window_used"], "primary")

    def test_layout_library_must_be_a_config_library(self):
        with self.assertRaisesRegex(CountError, "--layout-library"):
            self.run_.run(self.manifest, "--library", "C1_offset_block")
        args = ("--library", "C1_offset_block", "--layout-library", "S1")
        summary = self.run_.run(self.manifest, *args)
        self.assertEqual(summary["library"], "C1_offset_block")
        self.assertEqual(summary["barcode_decoding"]["layout_library"], "S1")

    def test_bad_calibration_window_names_the_option(self):
        with self.assertRaisesRegex(CountError, "--calibration-end"):
            self.run_.run(self.manifest, "--calibration-start", "50", "--calibration-end", "50")

    def test_sample_wells_option_is_gone(self):
        with self.assertRaises(SystemExit), contextlib.redirect_stderr(io.StringIO()):
            build_parser().parse_args(
                ["count", "--config", "c", "--library", "l", "--fastq-manifest", "m",
                 "--output-dir", "o", "--platform", "p", "--cohort", "c",
                 "--sample-wells", "A1-B12"]
            )


class DecodingSentenceTest(unittest.TestCase):
    def test_one_decoder_per_comparison(self):
        native = pd.DataFrame({"barcode_decoder": [NATIVE_DECODER, NATIVE_DECODER]})
        self.assertIn("native decoder", decoding_sentence(native))
        legacy = pd.DataFrame({"barcode_decoder": ["parse_runtime_kit"]})
        self.assertIn("runtime Parse WT v3 contract", decoding_sentence(legacy))
        mixed = pd.DataFrame({"barcode_decoder": [NATIVE_DECODER, "parse_runtime_kit"]})
        with self.assertRaisesRegex(ValueError, "barcode_decoding.decoder"):
            decoding_sentence(mixed)

    def test_summaries_without_the_key_are_legacy(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            _write_umi_dir(root, "L1", observed=10, valid=5, histogram={1: 5})
            table = build_umi_table(
                pd.DataFrame({"library": ["L1"], "platform": ["MiSeq"], "cohort": ["c"]}), root
            )
        self.assertEqual(table["barcode_decoder"].tolist(), ["parse_runtime_kit"])


if __name__ == "__main__":
    unittest.main()
