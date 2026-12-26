"""Tests of the layout-based contract API of scripts/barcode_contract.py.

DESIGN.md section 9 (`load_layout_contract`, `contract_table`, the Step-2 /
Step-1a validation) and check A8 of section 8: a native Step-1a process
directory and a Parse-made (legacy) one, both built in the test from the
tracked custom barcode sets, are compared with the layout of a v3 config.
"""

import csv
import inspect
import json
import tempfile
import unittest
from pathlib import Path

import pandas as pd

from scripts import barcode_contract as bc
from scripts import barcode_layout as bl
from scripts import pipeline_config as pc

ROOT = Path(__file__).resolve().parents[1]
CUSTOM_DIR = ROOT / "references" / "barcode_sets" / "custom"


def make_config(root, *, samples=None, round3="csm-B-L-rank3", excluded=None, extra=None):
    """A v3 config with one library S1 over the tracked custom sets."""
    library = {"sublibrary_name": "S1", "grna_prefix": "GUIDE_S1"}
    if excluded:
        library["excluded_round1_wells"] = {"wells": excluded, "reason": "other cell type"}
    cfg = {
        "paths": {
            "output_dir": str(Path(root) / "output"),
            "fastq_dir": str(Path(root) / "fastq"),
            "barcode_set_dirs": [str(CUSTOM_DIR)],
        },
        "barcode_layout": {
            "schema": 1,
            "read_structure": "v3",
            "round1": {"sets": ["csm-B-R1-rank2"]},
            "round2": {"sets": ["csm-B-L-rank2"]},
            "round3": {"sets": [round3]},
            "samples": samples or {"ctrl": "A1:B12"},
        },
        "libraries": [library],
    }
    if extra:
        cfg.update(extra)
    return cfg


def load(cfg, library="S1"):
    return bl.load_layout(cfg, None, library, quiet=True)


def process_dir(cfg, library="S1"):
    folder = Path(cfg["paths"]["output_dir"]) / f"gex_{library}" / "process"
    folder.mkdir(parents=True, exist_ok=True)
    return folder


def write_native_step1a(cfg, library="S1"):
    """A native Step-1a process directory made from ``cfg`` (run definition only)."""
    layout = load(cfg, library)
    folder = process_dir(cfg, library)
    bl.write_run_definition(
        folder,
        layout,
        pipeline_version="3.0-test",
        arm="gex",
        decoder_profile=pc.decoder_profile(cfg, "gex"),
        calibration={
            "n_sampled": 1, "n_perfect": 1, "threshold": 5,
            "window_used": "short", "first_record": 0, "short_input": True,
        },
        genome_dir="/medpop/rgupta/Jiahao/test_genome",
        reference_identity="test",
        fastq_pairs=[],
        fastq_identity="test",
        chunk_pairs=1,
        detection={"verdict": "ok", "enabled": True, "on_mismatch": "error",
                   "overrides": {}, "report": None},
        settings_identity="test",
    )
    bl.write_barcode_data_csv(folder, layout)
    return folder, layout


def write_legacy_step1a(cfg, wells, library="S1"):
    """A Parse-made process directory: ``barcode_data.csv`` and ``run_proc_def.json``.

    The barcode rows are those of the layout of ``cfg`` in the Parse table
    format; the one sample holds ``wells`` (a list of well names) in Round 1.
    """
    layout = load(cfg, library)
    folder = process_dir(cfg, library)
    lines = [
        "# barcode data; Kit TEST; Chemistry v3",
        "# synthetic Parse-format table built by tests/test_barcode_contract.py",
    ]
    rows = []
    for rnd in (1, 2, 3):
        rows.append(f"# Round {rnd} round{rnd}set")
        for row in layout.rounds[rnd].barcode_rows:
            rows.append(
                ",".join(
                    str(value)
                    for value in (row.set_bci, row.sequence, row.uid, row.well, row.set_plate,
                                  row.stype, row.wind, rnd)
                )
            )
    # Parse writes the column line once, after the first round comment.
    text = "\n".join(lines + [rows[0], "bci,sequence,uid,well,plate,stype,wind,bc_round"] + rows[1:])
    (folder / "barcode_data.csv").write_text(text + "\n", encoding="ascii")
    run = {
        "run": {"run_name": f"gex_{library}"},
        "chemistry": {"name": 3},
        "kit": {"kit_name": "TEST"},
        "sample": {"samples": [{"name": "Control", "well_list": [list(wells)], "meta": False}]},
    }
    (folder / "run_proc_def.json").write_text(json.dumps(run, indent=1), encoding="utf-8")
    return folder


A1_TO_B12 = [f"{row}{column}" for row in "AB" for column in range(1, 13)]
# The pilot shape of DESIGN.md section 17.1: A1 excluded, the other 23 wells in the sample.
SAMPLE_23 = "A2:A12,B1:B12"


class ContractCase(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.config_path = self.root / "config.yaml"
        self.config_path.write_text("# placeholder; tests pass cfg directly\n")


class LoadLayoutContractTest(ContractCase):
    def test_native_directory(self):
        cfg = make_config(self.root)
        _folder, made = write_native_step1a(cfg)
        loaded = bc.load_layout_contract(cfg, self.config_path, "S1")
        self.assertFalse(loaded.legacy)
        self.assertEqual(loaded.whitelist_identity, made.whitelist_identity)
        self.assertEqual(loaded.layout_identity, made.layout_identity)
        self.assertEqual(loaded.allowed_round1_winds(), made.allowed_round1_winds())

    def test_native_directory_keeps_excluded_wells(self):
        cfg = make_config(self.root, samples={"ctrl": SAMPLE_23}, excluded="A1")
        write_native_step1a(cfg)
        loaded = bc.load_layout_contract(cfg, self.config_path, "S1")
        self.assertEqual(loaded.excluded_round1_winds(), frozenset({1}))
        self.assertEqual(loaded.kept_round1_winds(), frozenset(range(1, 25)))

    def test_legacy_directory(self):
        cfg = make_config(self.root)
        write_legacy_step1a(cfg, A1_TO_B12)
        loaded = bc.load_layout_contract(cfg, self.config_path, "S1")
        self.assertTrue(loaded.legacy)
        self.assertIsNone(loaded.layout_identity)
        self.assertEqual(loaded.allowed_round1_winds(), frozenset(range(1, 25)))
        # Content-based identity: the legacy directory and the config agree.
        self.assertEqual(loaded.whitelist_identity, load(cfg).whitelist_identity)

    def test_template_key_is_honoured(self):
        cfg = make_config(self.root)
        folder, _layout = write_native_step1a(cfg)
        moved = self.root / "elsewhere" / "S1_process"
        moved.parent.mkdir()
        folder.rename(moved)
        cfg["barcode_extraction"] = {
            "step1a_process_template": str(self.root / "elsewhere" / "{library}_process")
        }
        self.assertFalse(bc.load_layout_contract(cfg, self.config_path, "S1").legacy)

    def test_missing_directory_names_the_key(self):
        cfg = make_config(self.root)
        Path(cfg["paths"]["output_dir"]).mkdir()
        with self.assertRaises(bc.ContractError) as caught:
            bc.load_layout_contract(cfg, self.config_path, "S1")
        self.assertIn("barcode_extraction.step1a_process_template", str(caught.exception))

    def test_damaged_directory_names_the_key(self):
        cfg = make_config(self.root)
        process_dir(cfg)  # neither run_definition.json nor run_proc_def.json
        with self.assertRaises(bc.ContractError) as caught:
            bc.load_layout_contract(cfg, self.config_path, "S1")
        self.assertIn("step1a_process_template", str(caught.exception))
        self.assertIsInstance(caught.exception, ValueError)

    def test_bare_barcode_extraction_key(self):
        """A ``barcode_extraction:`` line with no children loads as None."""
        cfg = make_config(self.root)
        write_native_step1a(cfg)
        cfg["barcode_extraction"] = None
        self.assertFalse(bc.load_layout_contract(cfg, self.config_path, "S1").legacy)
        self.assertIsNone(cfg["barcode_extraction"])  # the caller's mapping is unchanged

    def test_non_mapping_barcode_extraction_names_the_key(self):
        cfg = make_config(self.root)
        write_native_step1a(cfg)
        cfg["barcode_extraction"] = ["step1a_process_template"]
        with self.assertRaises(bc.ContractError) as caught:
            bc.load_layout_contract(cfg, self.config_path, "S1")
        self.assertIn("config key barcode_extraction", str(caught.exception))


class ContractTableTest(ContractCase):
    def test_columns_and_rows(self):
        layout = load(make_config(self.root))
        table = bc.contract_table(layout)
        self.assertEqual(list(table.columns), ["bc_round", "sequence", "bci", "wind", "well"])
        self.assertEqual(len(table), 192 + 96 + 96)
        self.assertTrue(table.equals(table.sort_values(["bc_round", "sequence"]).reset_index(drop=True)))
        self.assertEqual(str(table["bc_round"].dtype), "int64")
        self.assertEqual(str(table["bci"].dtype), "int64")
        first = layout.rounds[1].barcode_rows[0]
        row = table[(table["bc_round"] == 1) & (table["sequence"] == first.sequence)].iloc[0]
        self.assertEqual(row["wind"], layout.windzp(1, first.wind))
        self.assertEqual(row["well"], layout.well_label(1, first.wind))
        self.assertEqual(int(row["bci"]), first.bci)

    def test_width_comes_from_the_layout(self):
        layout = load(make_config(self.root))
        table = bc.contract_table(layout)
        for rnd in (1, 2, 3):
            widths = set(table.loc[table["bc_round"] == rnd, "wind"].str.len())
            self.assertEqual(widths, {layout.rounds[rnd].width})


class ValidateLayoutContractTest(ContractCase):
    def test_native_match(self):
        cfg = make_config(self.root)
        write_native_step1a(cfg)
        step1a = bc.load_layout_contract(cfg, self.config_path, "S1")
        frame = bc.validate_step2_layout_contract(load(cfg), step1a)
        self.assertEqual(list(frame.columns), list(bc.LAYOUT_PARITY_COLUMNS))
        self.assertEqual(list(frame["bc_round"]), [1, 2, 3])
        for column in ("sequence_set_match", "sequence_mapping_match", "kit_match",
                       "chemistry_match", "amplicon_coordinate_match", "canonical_subset_match"):
            self.assertTrue(frame[column].all(), column)
        self.assertEqual(set(frame["contract_sha256"]), {step1a.whitelist_identity})
        self.assertEqual(set(frame["allowed_bc1_winds"]), {24})

    def test_parity_columns_are_those_of_the_parse_era_csv(self):
        # The column list of the v2 parity CSV (barcode_contract_parity.csv),
        # pinned literally now that the v2 function is gone.
        self.assertEqual(
            list(bc.LAYOUT_PARITY_COLUMNS),
            [
                "sublibrary", "contract_stage", "bc_round", "canonical_sequences",
                "runtime_sequences", "shared_sequences", "canonical_only_sequences",
                "runtime_only_sequences", "sequence_set_match", "canonical_subset_match",
                "shared_bci_mapping_matches", "shared_wind_mapping_matches",
                "sequence_mapping_match", "kit_match", "chemistry_match",
                "amplicon_coordinate_match", "allowed_bc1_wells", "allowed_bc1_winds",
                "contract_sha256",
            ],
        )

    def test_legacy_match(self):
        cfg = make_config(self.root)
        write_legacy_step1a(cfg, A1_TO_B12)
        step1a = bc.load_layout_contract(cfg, self.config_path, "S1")
        frame = bc.validate_step2_layout_contract(load(cfg), step1a)
        self.assertTrue(frame["kit_match"].all())
        self.assertTrue(frame["sequence_mapping_match"].all())

    def test_excluded_wells_are_not_sample_wells(self):
        # Step 1a and Step 2 agree on the samples; the excluded well is kept by
        # Step 2 only and does not enter the comparison.
        cfg = make_config(self.root, samples={"ctrl": SAMPLE_23}, excluded="A1")
        write_native_step1a(cfg)
        step1a = bc.load_layout_contract(cfg, self.config_path, "S1")
        bc.validate_step2_layout_contract(load(cfg), step1a)
        # Legacy Step 1a with the same 23 sample wells, excluded well in no sample.
        legacy_cfg = make_config(self.root / "legacy", samples={"ctrl": SAMPLE_23}, excluded="A1")
        write_legacy_step1a(legacy_cfg, A1_TO_B12[1:])
        legacy = bc.load_layout_contract(legacy_cfg, self.config_path, "S1")
        bc.validate_step2_layout_contract(load(legacy_cfg), legacy)

    def test_different_sample_wells_raise(self):
        cfg = make_config(self.root)
        write_legacy_step1a(cfg, A1_TO_B12)  # Step 1a: 24 wells
        step1a = bc.load_layout_contract(cfg, self.config_path, "S1")
        narrower = make_config(self.root, samples={"ctrl": SAMPLE_23}, excluded="A1")
        with self.assertRaises(bc.ContractError) as caught:
            bc.validate_step2_layout_contract(load(narrower), step1a)
        message = str(caught.exception)
        self.assertIn("allowed Round-1 wells differ", message)
        self.assertIn("A1", message)
        self.assertIn("A8", message)

    def test_different_round3_set_raises(self):
        cfg = make_config(self.root)
        write_native_step1a(cfg)
        step1a = bc.load_layout_contract(cfg, self.config_path, "S1")
        other = load(make_config(self.root, round3="csm-B-L-rank4"))
        with self.assertRaises(bc.ContractError):
            bc.validate_step2_layout_contract(other, step1a)
        frame = bc.validate_step2_layout_contract(other, step1a, raise_on_mismatch=False)
        self.assertFalse(frame["kit_match"].any())
        self.assertEqual(list(frame["sequence_set_match"]), [True, True, False])
        self.assertEqual(int(frame.loc[2, "canonical_only_sequences"]), 96)

    def test_different_read_structure_raises(self):
        cfg = make_config(self.root)
        write_native_step1a(cfg)
        step1a = bc.load_layout_contract(cfg, self.config_path, "S1")
        shifted = make_config(self.root)
        shifted["barcode_layout"]["read_structure"] = {
            "umi": [0, 10], "bc3": [10, 18], "bc2": [30, 38], "bc1": [51, 59],
            "linkers": [{"span": [18, 30], "sequence": "ATGAGGGGTCAG"},
                        {"span": [39, 51], "sequence": "TCCAACCACCTC"}],
        }
        with self.assertRaises(bc.ContractError):
            bc.validate_step2_layout_contract(load(shifted), step1a)
        frame = bc.validate_step2_layout_contract(load(shifted), step1a, raise_on_mismatch=False)
        self.assertFalse(frame["amplicon_coordinate_match"].any())
        self.assertFalse(frame["chemistry_match"].any())

    def test_raise_on_mismatch_false_returns_frame(self):
        cfg = make_config(self.root)
        write_native_step1a(cfg)
        step1a = bc.load_layout_contract(cfg, self.config_path, "S1")
        narrower = make_config(self.root, samples={"ctrl": "A1:A12"})
        frame = bc.validate_step2_layout_contract(load(narrower), step1a, raise_on_mismatch=False)
        self.assertIsInstance(frame, pd.DataFrame)
        self.assertEqual(len(frame), 3)


class Round1StampTest(unittest.TestCase):
    def test_order_independent_and_distinct(self):
        self.assertEqual(bc.round1_winds_sha256({3, 1, 2}), bc.round1_winds_sha256([1, 2, 3]))
        self.assertNotEqual(bc.round1_winds_sha256({1, 2}), bc.round1_winds_sha256({1, 2, 3}))
        self.assertEqual(len(bc.round1_winds_sha256(frozenset())), 64)


class ParseEraHelpersRemovedTest(unittest.TestCase):
    """The v2 Parse-runtime helpers are gone; the pinned name takes two layouts."""

    def test_old_helpers_are_removed(self):
        for name in (
            "BarcodeContract",
            "load_step1a_contract",
            "load_runtime_kit_contract",
            "runtime_barcode_table",
            "apply_step1a_contract_to_bcinfo",
            "expand_well_range",
            "enforce_bc1_namespace",
            "_normalize_table",
        ):
            self.assertFalse(hasattr(bc, name), name)

    def test_pinned_name_is_the_layout_validator(self):
        self.assertIs(bc.validate_step2_contract, bc.validate_step2_layout_contract)
        self.assertEqual(
            list(inspect.signature(bc.validate_step2_contract).parameters),
            ["step2_layout", "step1a_layout", "raise_on_mismatch"],
        )

    def test_module_imports_no_parse_code(self):
        source = Path(bc.__file__).read_text()
        for token in ("import splitpipe", "from splitpipe", "splitpipe_dir", "get_bc_data"):
            self.assertNotIn(token, source, token)


if __name__ == "__main__":
    unittest.main()
