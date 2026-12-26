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


if __name__ == "__main__":
    unittest.main()
