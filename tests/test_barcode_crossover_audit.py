"""Synthetic tests for the paired barcode-decoder crossover audit."""

import gzip
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from scripts.barcode_crossover_audit import (
    L12,
    L23,
    LinkerCandidate,
    _primary_linker_pair,
    classify_bc1_reference,
    classify_round,
    collect_sample_and_calibration,
    linker_anchored_parts,
    linker_offset_pattern,
    locate_linker_pair,
    stable_seed,
)
from scripts.qc_gex_grna_contamination import FixedLengthBarcodeEditIndex


def make_amplicon(
    umi="AAAAAAAAAA",
    bc3="CCCCCCCC",
    l23=L23,
    bc2="GGGGGGGG",
    l12=L12,
    bc1="TTTTTTTT",
):
    return umi + bc3 + l23 + bc2 + l12 + bc1


class LinkerAuditTest(unittest.TestCase):
    def test_intact_structure_and_anchored_extraction(self):
        sequence = make_amplicon()
        pair = locate_linker_pair(sequence)
        self.assertEqual(pair.status, "unique_pair")
        self.assertEqual(linker_offset_pattern(pair), "intact_position")
        self.assertEqual(
            linker_anchored_parts(sequence, pair),
            {1: "TTTTTTTT", 2: "GGGGGGGG", 3: "CCCCCCCC"},
        )

    def test_global_shift_is_recovered(self):
        sequence = "A" + make_amplicon()
        pair = locate_linker_pair(sequence)
        self.assertEqual(pair.status, "unique_pair")
        self.assertEqual(
            linker_offset_pattern(pair), "global_or_upstream_shift"
        )
        self.assertEqual(linker_anchored_parts(sequence, pair)[1], "TTTTTTTT")

    def test_intact_position_linker_substitution_is_distinguished(self):
        sequence = make_amplicon(l12="A" + L12[1:])
        pair = locate_linker_pair(sequence)
        self.assertEqual(pair.status, "unique_pair")
        self.assertEqual(
            linker_offset_pattern(pair), "intact_position_linker_damage"
        )

    def test_l12_insertion_shifts_only_bc1_anchor(self):
        sequence = make_amplicon(l12=L12[:5] + "A" + L12[5:])
        pair = locate_linker_pair(sequence)
        self.assertEqual(pair.status, "unique_pair")
        self.assertEqual(
            linker_offset_pattern(pair),
            "l12_disturbance_affecting_bc1",
        )
        self.assertEqual(linker_anchored_parts(sequence, pair)[1], "TTTTTTTT")

    def test_l12_deletion_shifts_only_bc1_anchor(self):
        sequence = make_amplicon(l12=L12[:5] + L12[6:])
        pair = locate_linker_pair(sequence)
        self.assertEqual(pair.status, "unique_pair")
        self.assertEqual(
            linker_offset_pattern(pair),
            "l12_disturbance_affecting_bc1",
        )
        self.assertEqual(linker_anchored_parts(sequence, pair)[1], "TTTTTTTT")

    def test_l23_insertion_propagates_to_l12(self):
        sequence = make_amplicon(l23=L23[:5] + "A" + L23[5:])
        pair = locate_linker_pair(sequence)
        self.assertEqual(pair.status, "unique_pair")
        self.assertEqual(
            linker_offset_pattern(pair),
            "l23_bc2_interval_disturbance",
        )
        self.assertEqual(linker_anchored_parts(sequence, pair)[1], "TTTTTTTT")

    def test_missing_and_ambiguous_linkers_are_not_rescued(self):
        missing = locate_linker_pair("A" * 58)
        self.assertNotEqual(missing.status, "unique_pair")
        self.assertEqual(
            linker_anchored_parts("A" * 58, missing),
            {1: "", 2: "", 3: ""},
        )
        candidates = {
            L23: [
                LinkerCandidate(17, 29, 0),
                LinkerCandidate(19, 31, 0),
            ],
            L12: [
                LinkerCandidate(37, 49, 0),
                LinkerCandidate(39, 51, 0),
            ],
        }
        with patch(
            "scripts.barcode_crossover_audit.linker_candidates",
            side_effect=lambda _sequence, linker, *_args: candidates[linker],
        ):
            pair = _primary_linker_pair(make_amplicon(), 2)
        self.assertEqual(pair.status, "ambiguous_pair")

    def test_truncated_read_has_no_supported_rescue(self):
        sequence = make_amplicon()[:45]
        pair = locate_linker_pair(sequence)
        self.assertNotEqual(pair.status, "unique_pair")
        self.assertEqual(
            linker_anchored_parts(sequence, pair),
            {1: "", 2: "", 3: ""},
        )


class RoundMappingTest(unittest.TestCase):
    def setUp(self):
        self.index = FixedLengthBarcodeEditIndex(
            {"AAAAAA", "AAAACC", "CCCCCC"}, max_dist=2
        )

    def test_round_categories(self):
        self.assertEqual(classify_round("AAAAAA", self.index)[0], "unique_d0")
        self.assertEqual(classify_round("AAAAAG", self.index)[0], "unique_d1")
        self.assertEqual(classify_round("CCCCAA", self.index)[0], "unique_d2")
        self.assertEqual(
            classify_round("AAAAAC", self.index)[0], "ambiguous_nearest"
        )
        self.assertEqual(classify_round("AANAAC", self.index)[0], "n_containing")
        self.assertEqual(classify_round("AGGTTA", self.index)[0], "no_neighbor_d2")
        self.assertEqual(classify_round("AAAA", self.index)[0], "too_short")

    def test_reference_partition(self):
        groups = {
            "AAAAAA": "intended_a1_b12",
            "AAAACC": "normal_c1_d12",
            "CCCCCC": "runtime_only_auxiliary",
        }
        self.assertEqual(
            classify_bc1_reference("AAAAAA", self.index, groups)[0],
            "intended_a1_b12_d0",
        )
        self.assertEqual(
            classify_bc1_reference("CCCCCA", self.index, groups)[0],
            "runtime_only_auxiliary_d1",
        )


class ReservoirTest(unittest.TestCase):
    def test_deterministic_exact_reservoir(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "r2.fastq.gz"
            with gzip.open(path, "wt") as handle:
                for index in range(40):
                    sequence = make_amplicon(
                        umi=f"{index:010d}".translate(str.maketrans("0123456789", "ACGTACGTAC"))
                    )
                    handle.write(f"@read{index}\n{sequence}\n+\n{'I' * len(sequence)}\n")
            kwargs = dict(
                paths=[path],
                library="L1",
                arm="GEX",
                calibration_correctors={},
                evaluation_reads=5,
                evaluation_pool=(10, 30),
            )
            first, _calibration, first_manifest = collect_sample_and_calibration(
                **kwargs
            )
            second, _calibration, second_manifest = collect_sample_and_calibration(
                **kwargs
            )
            self.assertEqual(first, second)
            self.assertEqual(len(first), 5)
            self.assertEqual(
                first_manifest["selected_index_digest_sha256"],
                second_manifest["selected_index_digest_sha256"],
            )
            self.assertEqual(stable_seed("L1", "gRNA"), stable_seed("L1", "gRNA"))
            self.assertNotEqual(stable_seed("L1", "gRNA"), stable_seed("L1", "GEX"))


class LayoutDecoderProfileTest(unittest.TestCase):
    """Decoder profiles run on a whitelist built from a barcode layout."""

    def test_namespace_and_fixed_parts_use_the_layout(self):
        from scripts import barcode_layout as bl
        from scripts import barcode_rejection_qc as qc
        from scripts.barcode_crossover_audit import (
            DecoderProfile,
            decoder_call,
            fixed_parts,
            make_policy_corrector,
        )

        custom = Path(__file__).resolve().parents[1] / "references" / "barcode_sets" / "custom"
        cfg = {
            "paths": {"output_dir": "/medpop/rgupta/Jiahao/unused", "barcode_set_dirs": [str(custom)]},
            "barcode_layout": {
                "schema": 1,
                "read_structure": "v3",
                "round1": {"sets": ["csm-B-R1-rank2"]},
                "round2": {"sets": ["csm-B-L-rank2"]},
                "round3": {"sets": ["csm-B-L-rank3"]},
                "samples": {"ctrl": "A1:A12"},
            },
            "libraries": [{"sublibrary_name": "S1"}],
        }
        layout = bl.load_layout(cfg, None, "S1", quiet=True)
        whitelist = qc.audit_whitelist(layout)
        by_wind = {row.wind: seq for seq, row in layout.rounds[1].by_sequence.items()}
        bc2 = next(iter(layout.rounds[2].by_sequence))
        bc3 = next(iter(layout.rounds[3].by_sequence))
        inside = make_amplicon(bc3=bc3, bc2=bc2, bc1=by_wind[1])
        outside = make_amplicon(bc3=bc3, bc2=bc2, bc1=by_wind[13])
        self.assertEqual(fixed_parts(inside, whitelist), {1: by_wind[1], 2: bc2, 3: bc3})
        profile = DecoderProfile("p", make_policy_corrector(whitelist, 1, {}), 50, True)
        self.assertTrue(decoder_call(profile, inside, whitelist.allowed_bc1_winds)["accepted"])
        result = decoder_call(profile, outside, whitelist.allowed_bc1_winds)
        self.assertTrue(result["unrestricted"])
        self.assertFalse(result["in_namespace"])
        self.assertFalse(result["accepted"])


class AuditLibraryPolicyGridTest(unittest.TestCase):
    """``audit_library`` end to end on synthetic reads with shrunken windows.

    The harmonized policy loop must apply the same Round-1 namespace test as
    ``decoder_call``: reads in sample wells count in the enforced rows of
    ``policy_grid.csv``; reads outside the sample wells do not.
    """

    def test_policy_grid_namespace_rows(self):
        import functools

        import pandas as pd

        from scripts import barcode_crossover_audit as audit
        from scripts import barcode_layout as bl
        from scripts import barcode_rejection_qc as qc

        custom = Path(__file__).resolve().parents[1] / "references" / "barcode_sets" / "custom"
        cfg = {
            "paths": {"output_dir": "/medpop/rgupta/Jiahao/unused", "barcode_set_dirs": [str(custom)]},
            "barcode_layout": {
                "schema": 1,
                "read_structure": "v3",
                "round1": {"sets": ["csm-B-R1-rank2"]},
                "round2": {"sets": ["csm-B-L-rank2"]},
                "round3": {"sets": ["csm-B-L-rank3"]},
                "samples": {"ctrl": "A1:A12"},
            },
            "libraries": [{"sublibrary_name": "S1"}],
        }
        layout = bl.load_layout(cfg, None, "S1", quiet=True)
        by_wind = {row.wind: seq for seq, row in layout.rounds[1].by_sequence.items()}
        bc2 = sorted(layout.rounds[2].by_sequence)
        bc3 = sorted(layout.rounds[3].by_sequence)
        # Reads 0-9 calibrate, reads 10-29 are the evaluation pool (all 20 are
        # sampled). Pool reads 10-24 lie in sample wells, 25-29 outside them.
        n_reads, outside = 30, 5

        def read(index):
            wind = (index % 12) + 1 if index < n_reads - outside else 13 + index % 3
            umi = f"{index:010d}".translate(str.maketrans("0123456789", "ACGTACGTAC"))
            return make_amplicon(
                umi=umi, bc3=bc3[index % 3], bc2=bc2[index % 3], bc1=by_wind[wind]
            )

        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            r2 = root / "r2.fastq.gz"
            with gzip.open(r2, "wt") as handle:
                for index in range(n_reads):
                    sequence = read(index)
                    handle.write(f"@r{index}\n{sequence}\n+\n{'I' * len(sequence)}\n")
            collect = functools.partial(
                audit.collect_sample_and_calibration, evaluation_pool=(10, 30)
            )
            with patch.object(audit.barcode_qc, "load_audit_config", return_value=cfg), \
                patch.object(audit.barcode_qc, "config_layout", return_value=layout), \
                patch.object(audit.barcode_contract, "load_layout_contract", return_value=layout), \
                patch.object(audit, "resolve_r2_paths", return_value=[r2]), \
                patch.object(audit, "load_full_run_validity", return_value=(100, 90)), \
                patch.object(audit, "collect_sample_and_calibration", collect), \
                patch.object(audit, "STEP1A_CALIBRATION", (0, 10)), \
                patch.object(audit, "STEP2_CALIBRATION", (0, 10)):
                task_dir = audit.audit_library(
                    root / "config.yaml", root / "output", root / "work", "S1",
                    evaluation_reads=20,
                )
            grid = pd.read_csv(task_dir / "policy_grid.csv")
            decoder = pd.read_csv(task_dir / "decoder_summary.csv")

        self.assertEqual(len(grid), 2 * 2 * 3 * 2)
        for (arm, calibration, distance), rows in grid.groupby(
            ["input_arm", "calibration_arm", "maximum_edit_distance"]
        ):
            counts = dict(zip(rows["namespace_enforced"], rows["accepted_reads"]))
            with self.subTest(arm=arm, calibration=calibration, distance=distance):
                self.assertEqual(counts[False], 20)
                self.assertEqual(counts[True], 20 - outside)
        future = decoder[decoder["decoder"] == "step2_future_contract_aligned"]
        self.assertEqual(future["valid_intended_namespace_reads"].tolist(), [15, 15])
        self.assertEqual(future["accepted_reads"].tolist(), [15, 15])


if __name__ == "__main__":
    unittest.main()
