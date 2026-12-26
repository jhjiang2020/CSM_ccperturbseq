"""Focused tests for Step-1a/Step-2 barcode parity and rejection replay."""

import gzip
import tempfile
import unittest
from collections import Counter
from pathlib import Path

import pandas as pd

from scripts.barcode_contract import (
    BarcodeContract,
    apply_step1a_contract_to_bcinfo,
    enforce_bc1_namespace,
    expand_well_range,
    load_runtime_kit_contract,
    validate_step2_contract,
)
from scripts.barcode_rejection_qc import (
    _assert_public_privacy,
    _policy_acceptance,
    classify_native_read,
    make_policy_corrector,
    parse_windows,
    read_r2_windows,
)


class FakeBCInfo:
    def __init__(self, frame, spans):
        self.frame = frame
        self.spans = spans

    def get_seq_to_bci(self, round_number):
        subset = self.frame[self.frame["bc_round"] == round_number]
        return dict(zip(subset["sequence"], subset["bci"]))

    def get_seq_to_windzp(self, round_number):
        subset = self.frame[self.frame["bc_round"] == round_number]
        return dict(zip(subset["sequence"], subset["wind"]))

    def get_amp_starts_ends(self):
        return (
            [value[0] for value in self.spans],
            [value[1] for value in self.spans],
        )


class MutableFakeBCInfo(FakeBCInfo):
    def get_bc_data(self, round_number):
        return self.frame[self.frame["bc_round"] == round_number].copy()

    def get_bc_dict(self, round_number):
        return {0: {}}

    def set_bc_data_dict(self, round_number, frame, _barcode_dict):
        other = self.frame[self.frame["bc_round"] != round_number]
        self.frame = pd.concat([other, frame], ignore_index=True)


class FakeBCUtils:
    @staticmethod
    def filter_bc_dict(barcode_dict, _keep):
        return barcode_dict


def synthetic_contract():
    rows = [
        (1, "AAAAAA", 1, "01", "A1"),
        (1, "AAAACC", 2, "02", "A2"),
        (1, "CCCCCC", 25, "25", "C1"),
        (2, "GGGGGG", 1, "01", "A1"),
        (2, "TTTTTT", 2, "02", "A2"),
        (3, "ACACAC", 1, "01", "A1"),
        (3, "TGTGTG", 2, "02", "A2"),
    ]
    frame = pd.DataFrame(
        rows, columns=["bc_round", "sequence", "bci", "wind", "well"]
    )
    amplicon = "NN333333222222111111"
    spans = ((0, 2), (14, 20), (8, 14), (2, 8))
    return BarcodeContract(
        library="L1",
        kit="WT",
        chemistry=3,
        barcode_table=frame,
        sample_wells=("A1", "A2"),
        allowed_bc1_winds=frozenset({"01", "02"}),
        amplicon_sequence=amplicon,
        barcode_spans=spans,
        artifact_sha256="digest",
    )


def make_read(bc1="AAAAAA", bc2="GGGGGG", bc3="ACACAC"):
    return "AA" + bc3 + bc2 + bc1


class BarcodeContractTest(unittest.TestCase):
    def test_runtime_kit_contract_uses_full_reference_and_requested_wells(self):
        contract = synthetic_contract()
        runtime = MutableFakeBCInfo(
            contract.barcode_table.copy(), contract.barcode_spans
        )
        observed = load_runtime_kit_contract(
            runtime,
            library="external",
            kit="WT_mega",
            chemistry=3,
            amplicon_sequence=contract.amplicon_sequence,
            sample_wells=("A1", "A2"),
        )
        self.assertEqual(observed.kit, "WT_mega")
        self.assertEqual(observed.sample_wells, ("A1", "A2"))
        self.assertEqual(observed.allowed_bc1_winds, frozenset({"01", "02"}))
        self.assertEqual(len(observed.barcode_table), len(contract.barcode_table))
        self.assertEqual(len(observed.artifact_sha256), 64)

    def test_expands_all_96_round1_wells(self):
        wells = expand_well_range("A1-H12")
        self.assertEqual(len(wells), 96)
        self.assertEqual(wells[0], "A1")
        self.assertEqual(wells[-1], "H12")
        self.assertEqual(len(set(wells)), 96)

    def test_exact_runtime_contract_and_namespace(self):
        contract = synthetic_contract()
        runtime = FakeBCInfo(contract.barcode_table, contract.barcode_spans)
        result = validate_step2_contract(contract, runtime, "WT", 3)
        self.assertEqual(len(result), 3)
        self.assertTrue(result["sequence_mapping_match"].all())
        self.assertTrue(enforce_bc1_namespace("1", contract.allowed_bc1_winds))
        self.assertFalse(enforce_bc1_namespace("25", contract.allowed_bc1_winds))

    def test_mapping_change_fails_fast(self):
        contract = synthetic_contract()
        changed = contract.barcode_table.copy()
        changed.loc[
            (changed["bc_round"] == 1) & (changed["sequence"] == "AAAAAA"),
            "wind",
        ] = "03"
        with self.assertRaisesRegex(RuntimeError, "contract mismatch"):
            validate_step2_contract(
                contract,
                FakeBCInfo(changed, contract.barcode_spans),
                "WT",
                3,
            )

    def test_missing_sequence_and_metadata_changes_fail_fast(self):
        contract = synthetic_contract()
        missing = contract.barcode_table[
            contract.barcode_table["sequence"] != "AAAAAA"
        ]
        cases = [
            (FakeBCInfo(missing, contract.barcode_spans), "WT", 3),
            (FakeBCInfo(contract.barcode_table, contract.barcode_spans), "WT_mini", 3),
            (FakeBCInfo(contract.barcode_table, contract.barcode_spans), "WT", 2),
            (
                FakeBCInfo(
                    contract.barcode_table,
                    ((0, 2), (13, 19), (8, 14), (2, 8)),
                ),
                "WT",
                3,
            ),
        ]
        for runtime, kit, chemistry in cases:
            with self.subTest(kit=kit, chemistry=chemistry, spans=runtime.spans):
                with self.assertRaisesRegex(RuntimeError, "contract mismatch"):
                    validate_step2_contract(
                        contract, runtime, kit, chemistry
                    )

    def test_runtime_superset_is_canonicalized_before_processing(self):
        contract = synthetic_contract()
        extra = pd.DataFrame(
            [(1, "TTTTAA", 99, "99", "H12")],
            columns=["bc_round", "sequence", "bci", "wind", "well"],
        )
        runtime = MutableFakeBCInfo(
            pd.concat([contract.barcode_table, extra], ignore_index=True),
            contract.barcode_spans,
        )
        configured = validate_step2_contract(
            contract,
            runtime,
            "WT",
            3,
            raise_on_mismatch=False,
        )
        round1 = configured[configured["bc_round"] == 1].iloc[0]
        self.assertFalse(round1["sequence_set_match"])
        self.assertTrue(round1["canonical_subset_match"])
        self.assertEqual(round1["runtime_only_sequences"], 1)

        result = apply_step1a_contract_to_bcinfo(
            contract, runtime, FakeBCUtils, "WT", 3
        )
        effective = result[result["contract_stage"] == "effective_step2"]
        self.assertTrue(effective["sequence_mapping_match"].all())
        self.assertEqual(
            set(runtime.frame["sequence"]),
            set(contract.barcode_table["sequence"]),
        )


class BarcodeRejectionTest(unittest.TestCase):
    def setUp(self):
        self.contract = synthetic_contract()
        self.calibration = Counter(
            {
                ("AAAAAA", "GGGGGG", "ACACAC"): 20,
                ("AAAACC", "GGGGGG", "ACACAC"): 20,
            }
            | {
                (f"dummy{index}", "dummy", "dummy"): 1
                for index in range(10)
            }
        )
        self.native = make_policy_corrector(
            self.contract, maximum_edits=1, calibration_counts=self.calibration
        )
        self.diagnostic = make_policy_corrector(
            self.contract, maximum_edits=2, calibration_counts=self.calibration
        )

    def category(self, sequence):
        return classify_native_read(
            sequence,
            self.native,
            native_maximum_edits=1,
            allowed_bc1_winds=self.contract.allowed_bc1_winds,
            diagnostic_corrector=self.diagnostic,
        )["category"]

    def test_exclusive_rejection_categories(self):
        self.assertEqual(self.category(make_read()), "valid_native")
        self.assertEqual(self.category("AAAA"), "too_short")
        self.assertEqual(
            self.category(make_read(bc2="GGNGGG")), "ambiguous_bases"
        )
        self.assertEqual(
            self.category(make_read(bc2="AGCTAG")),
            "no_whitelist_neighbor_d2",
        )
        self.assertEqual(
            self.category(make_read(bc1="AAAAAC")),
            "ambiguous_nearest_whitelist",
        )
        self.assertEqual(
            self.category(make_read(bc2="GGGGAA")),
            "unique_only_beyond_native_distance",
        )
        self.assertEqual(
            self.category(make_read(bc1="CCCCCC", bc2="GGGGGA")),
            "unsupported_corrected_combination",
        )
        self.assertEqual(
            self.category(make_read(bc1="CCCCCC")),
            "outside_allowed_bc1_namespace",
        )

    def test_policy_acceptance_is_monotone_by_edit_distance(self):
        reads = [
            make_read(),
            make_read(bc2="GGGGGA"),
            make_read(bc2="GGGGAA"),
        ]
        accepted = []
        for maximum in (0, 1, 2):
            corrector = make_policy_corrector(
                self.contract, maximum, self.calibration
            )
            accepted.append(
                sum(
                    _policy_acceptance(
                        sequence,
                        corrector,
                        self.contract.allowed_bc1_winds,
                    )[1]
                    for sequence in reads
                )
            )
        self.assertEqual(accepted, sorted(accepted))
        self.assertEqual(accepted, [1, 2, 3])

    def test_calibration_transfer_changes_corrected_combination_support(self):
        supported = make_policy_corrector(
            self.contract,
            1,
            self.calibration,
        )
        unrelated_calibration = Counter(
            {
                ("AAAACC", "TTTTTT", "TGTGTG"): 20,
                ("CCCCCC", "TTTTTT", "TGTGTG"): 20,
            }
            | {
                (f"unrelated{index}", "dummy", "dummy"): 1
                for index in range(10)
            }
        )
        unsupported = make_policy_corrector(
            self.contract,
            1,
            unrelated_calibration,
        )
        corrected_read = make_read(bc2="GGGGGA")
        self.assertTrue(supported.call(corrected_read).valid)
        self.assertFalse(unsupported.call(corrected_read).valid)

    def test_published_schema_rejects_identifiers(self):
        _assert_public_privacy(pd.DataFrame({"category": ["valid"]}), "safe")
        with self.assertRaisesRegex(AssertionError, "forbidden"):
            _assert_public_privacy(
                pd.DataFrame({"read_id": ["read1"]}), "unsafe"
            )


class BarcodeWindowTest(unittest.TestCase):
    def test_windows_are_deterministic(self):
        self.assertEqual(
            parse_windows("0:2,4:6"),
            ((0, 2), (4, 6)),
        )
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "r2.fastq.gz"
            with gzip.open(path, "wt") as handle:
                for index in range(6):
                    handle.write(
                        f"@read{index}\nAAAA{index % 4}\n+\nIIIIII\n"
                    )
            first = read_r2_windows([path], ((0, 2), (4, 6)))
            second = read_r2_windows([path], ((0, 2), (4, 6)))
            self.assertEqual(first, second)
            self.assertEqual([row[0] for row in first], ["0:2", "0:2", "4:6", "4:6"])


if __name__ == "__main__":
    unittest.main()
