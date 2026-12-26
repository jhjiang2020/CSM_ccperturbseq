"""Tests of scripts/barcode_layout.py.

Covers DESIGN.md sections 4.1 (round-level load checks), 4.2 (well grammar,
samples, names), 4.3 (well index, width, cell key, labels), 4.4 (read
structure), 4.5 (API, identities), 6.8 and 10.1 (run definition, vintage) and
the legacy-parity requirement of section 11.2.
"""

import contextlib
import copy
import importlib.util
import io
import json
import shutil
import sys
import tempfile
import unittest
import warnings
from pathlib import Path
from unittest import mock

import pandas as pd
import yaml

from scripts import barcode_layout as bl
from scripts import barcode_sets as bs
from scripts import pipeline_config as pc

ROOT = Path(__file__).resolve().parents[1]
CUSTOM_DIR = ROOT / "references" / "barcode_sets" / "custom"
STOCK_DIR = ROOT / "references" / "barcode_sets" / "stock"
LEGACY_PROCESS = ROOT / "tests" / "fixtures" / "barcode_v3" / "legacy_process"
# The Parse-made table holds stock barcode sequences, so it is gitignored and
# absent from a fresh checkout (DESIGN.md section 14, item 6).
LEGACY_TABLE_NAME = "barcode_data.csv"
LEGACY_TABLE_RELATIVE = f"tests/fixtures/barcode_v3/legacy_process/{LEGACY_TABLE_NAME}"
GITIGNORE = ROOT / ".gitignore"
REAL_CONFIG = ROOT / "config.yaml"
STOCK_READY = all(
    (STOCK_DIR / f"{set_id}.tsv").exists()
    for set_id in ("parse-n141_R1_v3_8", "parse-v1", "parse-R3_v3")
)
STOCK_SKIP = (
    "stock barcode sets are not imported; run "
    "python scripts/import_stock_barcode_sets.py --parse-dir <paths.splitpipe_dir>"
)


def legacy_fixture_skip_reason():
    """``None`` when the legacy parity table is present, else why a test skips.

    ``LEGACY_PROCESS`` is read at call time, so a test can point it elsewhere.
    """
    if (LEGACY_PROCESS / LEGACY_TABLE_NAME).is_file():
        return None
    return (
        f"legacy parity fixture {LEGACY_TABLE_RELATIVE} is absent (it holds Parse stock "
        "barcode sequences and is gitignored); recreate it by copying process/barcode_data.csv "
        "of any Parse-processed pilot library to that path"
    )


def require_legacy_fixture():
    """Skip the calling test, with the reason, when the legacy parity table is absent."""
    reason = legacy_fixture_skip_reason()
    if reason is not None:
        raise unittest.SkipTest(reason)


def custom(set_id):
    return bs.read_barcode_set(CUSTOM_DIR / f"{set_id}.tsv")


def load(cfg, library="S1", config_path=None):
    return bl.load_layout(cfg, config_path, library, quiet=True)


class LayoutCase(unittest.TestCase):
    """Base class: a scratch set directory and a small v3 config."""

    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.sets_dir = Path(self.temporary.name) / "sets"
        self.sets_dir.mkdir()
        self.addCleanup(self.temporary.cleanup)

    def config(self, **layout):
        block = {
            "schema": 1,
            "read_structure": "v3",
            "round1": {"sets": ["csm-B-R1-rank2"]},
            "round2": {"sets": ["csm-B-L-rank2"]},
            "round3": {"sets": ["csm-B-L-rank3"]},
            "samples": {"ctrl": "A1:H6", "drugA": "A7:H12"},
        }
        block.update(layout)
        return {
            "paths": {"barcode_set_dirs": [str(self.sets_dir), str(CUSTOM_DIR)]},
            "barcode_layout": block,
            "libraries": [
                {"sublibrary_name": "S1", "gex_prefix": "GEX_S1", "grna_prefix": "GUIDE_S1"},
                {"sublibrary_name": "S2", "gex_prefix": "GEX_S2", "grna_prefix": "GUIDE_S2"},
            ],
        }

    def add_set(self, set_id, rows, allowed_rounds, **keywords):
        barcode_set = bs.make_barcode_set(set_id, rows, allowed_rounds=allowed_rounds, **keywords)
        bs.write_barcode_set(barcode_set, self.sets_dir / f"{set_id}.tsv")
        return barcode_set

    def assert_layout_error(self, cfg, fragment, library="S1"):
        with self.assertRaises(pc.ConfigError) as caught:
            load(cfg, library)
        self.assertIn(fragment, str(caught.exception))
        return str(caught.exception)


class WellGrammarTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.plate = custom("csm-B-L-rank2")
        rows = [(1, r.well, "L", r.sequence, f"two:p1.{r.well}", r.bci) for r in cls.plate.rows]
        rows += [
            (2, r.well, "L", r.sequence, f"two:p2.{r.well}", r.bci + 96)
            for r in custom("csm-B-L-rank3").rows
        ]
        cls.two_plates = bs.make_barcode_set("two", rows, allowed_rounds=(2, 3))
        half = [r for r in cls.plate.rows if r.well[0] in "ABCD"]
        cls.half_plate = bs.make_barcode_set("half", half, allowed_rounds=(2, 3))

    def wells(self, spec, barcode_set=None):
        return bl.parse_wells(spec, barcode_set or self.plate)

    def test_rectangle_is_top_left_to_bottom_right(self):
        wells = self.wells("A1:H6")
        self.assertEqual(len(wells), 48)
        self.assertEqual(wells[0], (1, "A1"))
        self.assertEqual(wells[5], (1, "A6"))
        self.assertEqual(wells[6], (1, "B1"))
        self.assertEqual(wells[-1], (1, "H6"))
        self.assertNotIn((1, "A7"), wells)
        self.assertEqual(self.wells("B3:B3"), [(1, "B3")])

    def test_whole_row_dash_run_is_accepted_and_equals_the_rectangle(self):
        self.assertEqual(self.wells("A1-B12"), self.wells("A1:B12"))
        self.assertEqual(len(self.wells("A1-B12")), 24)
        self.assertEqual(len(self.wells("C1-C12")), 12)
        self.assertEqual(len(self.wells("A1-H12")), 96)

    def test_partial_row_dash_is_rejected_with_both_expansions(self):
        with self.assertRaises(bl.LayoutError) as caught:
            self.wells("A1-B6")
        message = str(caught.exception)
        rectangle = "A1 A2 A3 A4 A5 A6 B1 B2 B3 B4 B5 B6"
        run = "A1 A2 A3 A4 A5 A6 A7 A8 A9 A10 A11 A12 B1 B2 B3 B4 B5 B6"
        self.assertIn(f"12 wells ({rectangle})", message)
        self.assertIn(f"18 wells ({run})", message)
        self.assertIn("written A1:B6", message)
        self.assertIn("written A1:A12,B1:B6", message)

    def test_other_partial_dash_items_are_rejected(self):
        for spec in ("A2-B12", "A1-A6", "B1-C11", "A7-B6", "A1-C6"):
            with self.subTest(spec=spec), self.assertRaisesRegex(bl.LayoutError, "whole rows"):
                self.wells(spec)
        message = None
        with self.assertRaises(bl.LayoutError) as caught:
            self.wells("A7-B6")
        message = str(caught.exception)
        self.assertIn("as a rectangle: not valid", message)
        self.assertIn("written A7:A12,B1:B6: 12 wells", message)
        with self.assertRaises(bl.LayoutError) as caught:
            self.wells("A1-C6")
        self.assertIn("written A1:A12,B1:B12,C1:C6: 30 wells", str(caught.exception))

    def test_lists_whitespace_case_and_duplicates(self):
        self.assertEqual(self.wells(" a1 , B2:b3 ,A1"), [(1, "A1"), (1, "B2"), (1, "B3")])
        self.assertEqual(self.wells("H12,A1"), [(1, "A1"), (1, "H12")])

    def test_all_and_plate_prefix(self):
        self.assertEqual(len(self.wells("all")), 96)
        self.assertEqual(len(self.wells("ALL", self.two_plates)), 192)
        self.assertEqual(len(self.wells("p2.all", self.two_plates)), 96)
        self.assertEqual(self.wells("p2.A1:A2", self.two_plates), [(2, "A1"), (2, "A2")])
        self.assertEqual(self.wells("A1", self.two_plates), [(1, "A1")])
        self.assertEqual(self.wells("P2.h12,p1.A1", self.two_plates), [(1, "A1"), (2, "H12")])
        self.assertEqual(len(self.wells("p2.A1-B12", self.two_plates)), 24)

    def test_plate_prefix_is_written_once(self):
        with self.assertRaisesRegex(bl.LayoutError, "prefix is written once"):
            self.wells("p2.A1:p2.H6", self.two_plates)
        with self.assertRaisesRegex(bl.LayoutError, "with a dot"):
            self.wells("p2A1", self.two_plates)
        with self.assertRaisesRegex(bl.LayoutError, "has 2 plate"):
            self.wells("p3.A1", self.two_plates)

    def test_zero_padded_well_is_an_error_with_a_hint(self):
        with self.assertRaises(bl.LayoutError) as caught:
            self.wells("A01:H06")
        self.assertIn("zero-padded", str(caught.exception))
        self.assertIn("write A1", str(caught.exception))

    def test_reversed_corners(self):
        for spec in ("H6:A1", "A6:B1", "B1:A6"):
            with self.subTest(spec=spec), self.assertRaisesRegex(bl.LayoutError, "reversed"):
                self.wells(spec)

    def test_wells_the_set_lacks_are_listed(self):
        with self.assertRaises(bl.LayoutError) as caught:
            self.wells("D11:E12", self.half_plate)
        self.assertIn("has no barcode for: p1.E11, p1.E12", str(caught.exception))
        with self.assertRaises(bl.LayoutError) as caught:
            self.wells("D12,E1,E2", self.half_plate)
        self.assertIn("has no barcode for: p1.E1, p1.E2", str(caught.exception))
        self.assertEqual(len(self.wells("all", self.half_plate)), 48)

    def test_unreadable_items(self):
        for spec in ("", "A1,,B2", "I1", "A13", "A1:", "A1:B2:C3", "A1 : B2", "1A", "wells"):
            with self.subTest(spec=spec), self.assertRaises(bl.LayoutError):
                self.wells(spec)
        for spec in (None, 12, ["A1"], {"A1": "B2"}):
            with self.subTest(spec=spec), self.assertRaisesRegex(bl.LayoutError, "must be a string"):
                self.wells(spec)


class LegacyWellGrammarTest(unittest.TestCase):
    def test_dash_is_a_row_major_run(self):
        wells = bl.parse_legacy_wells("A1-B6")
        self.assertEqual(len(wells), 18)
        self.assertEqual(wells[11], (1, "A12"))
        self.assertEqual(wells[-1], (1, "B6"))
        self.assertEqual(len(bl.parse_legacy_wells("A1-B12")), 24)
        self.assertEqual(len(bl.parse_legacy_wells("A1-A12")), 12)

    def test_colon_is_a_rectangle(self):
        self.assertEqual(len(bl.parse_legacy_wells("A1:B6")), 12)
        self.assertEqual(len(bl.parse_legacy_wells("A1:H12")), 96)

    def test_rectangle_spans_stacked_plates(self):
        wells = bl.parse_legacy_wells("A4:p2.H6")
        self.assertEqual(len(wells), 48)
        self.assertEqual(wells[0], (1, "A4"))
        self.assertEqual(wells[-1], (2, "H6"))

    def test_single_wells_prefixes_lists_and_duplicates(self):
        self.assertEqual(bl.parse_legacy_wells("p2.C11"), [(2, "C11")])
        self.assertEqual(bl.parse_legacy_wells("P2C11"), [(2, "C11")])
        self.assertEqual(bl.parse_legacy_wells("p1.A1"), [(1, "A1")])
        self.assertEqual(
            bl.parse_legacy_wells("b2,A1,A1-A2"), [(1, "A1"), (1, "A2"), (1, "B2")]
        )
        self.assertEqual(len(bl.parse_legacy_wells("H12-p2.A2")), 3)

    def test_errors(self):
        for spec in ("", "A1, B2", "A13", "B6-A1", "H6:A1", "A1-B2-C3", "all"):
            with self.subTest(spec=spec), self.assertRaises(bl.LayoutError):
                bl.parse_legacy_wells(spec)


class ReadStructureTest(unittest.TestCase):
    def test_v3_preset(self):
        v3 = bl.resolve_read_structure("v3")
        self.assertEqual((v3.name, v3.length, v3.umi), ("v3", 58, (0, 10)))
        self.assertEqual(v3.rounds, {1: (50, 58), 2: (30, 38), 3: (10, 18)})
        self.assertEqual(
            v3.linkers, (((18, 30), "ATGAGGGGTCAG"), ((38, 50), "TCCAACCACCTC"))
        )
        self.assertEqual(v3.star_clip3p, "GAGGTGGTTGGA")

    def test_v2_preset_and_v1_alias(self):
        v2 = bl.resolve_read_structure("v2")
        self.assertEqual((v2.name, v2.length, v2.umi), ("v2", 86, (0, 10)))
        self.assertEqual(v2.rounds, {1: (78, 86), 2: (48, 56), 3: (10, 18)})
        self.assertEqual(
            v2.linkers,
            (
                ((18, 48), "GTGGCCGATGTTTCGCATCGGCGTACGACT"),
                ((56, 78), "ATCCACGTGCTTGAGACTGTGG"),
            ),
        )
        self.assertEqual(v2.star_clip3p, "CCACAGTCTCAAGCACGTGGAT")
        self.assertIs(bl.resolve_read_structure("v1"), v2)

    V3_EXPLICIT = {
        "umi": [0, 10],
        "bc3": [10, 18],
        "bc2": [30, 38],
        "bc1": [50, 58],
        "linkers": [
            {"span": [18, 30], "sequence": "ATGAGGGGTCAG"},
            {"span": [38, 50], "sequence": "TCCAACCACCTC"},
        ],
    }

    def test_explicit_mapping_equals_the_preset_apart_from_its_name(self):
        explicit = bl.resolve_read_structure(self.V3_EXPLICIT)
        v3 = bl.resolve_read_structure("v3")
        self.assertEqual(explicit.name, "custom")
        self.assertEqual(
            (explicit.length, explicit.umi, explicit.rounds, explicit.linkers, explicit.star_clip3p),
            (v3.length, v3.umi, v3.rounds, v3.linkers, v3.star_clip3p),
        )
        with_clip = dict(self.V3_EXPLICIT, star_clip3p="GAGGTGGTTGGA")
        self.assertEqual(bl.resolve_read_structure(with_clip).star_clip3p, "GAGGTGGTTGGA")

    def test_load_checks(self):
        def changed(**updates):
            return dict(copy.deepcopy(self.V3_EXPLICIT), **updates)

        cases = {
            "is missing": {k: v for k, v in self.V3_EXPLICIT.items() if k != "bc2"},
            "overlaps": changed(bc2=[28, 36]),
            "as long as its span": changed(
                linkers=[
                    {"span": [18, 30], "sequence": "ATGAGG"},
                    {"span": [38, 50], "sequence": "TCCAACCACCTC"},
                ]
            ),
            "not the reverse complement": changed(star_clip3p="TCCAACCACCTC"),
            "exactly one linker between BC2 and BC1": changed(
                linkers=[{"span": [18, 30], "sequence": "ATGAGGGGTCAG"}]
            ),
            "longer than 32": changed(
                umi=[100, 140],
            ),
            "at most 32": changed(bc1=[50, 70]),
            "[start, end]": changed(umi=[10, 0]),
            "not recognised": changed(bc4=[60, 68]),
        }
        for fragment, spec in cases.items():
            with self.subTest(fragment=fragment), self.assertRaises(bl.LayoutError) as caught:
                bl.resolve_read_structure(spec)
            self.assertIn(fragment, str(caught.exception))
        for spec in ("v4", None, 3):
            with self.subTest(spec=spec), self.assertRaises(bl.LayoutError):
                bl.resolve_read_structure(spec)


class WellIndexAndKeyTest(LayoutCase):
    def test_single_plate_rounds_use_two_digits_and_bare_labels(self):
        layout = load(self.config())
        self.assertEqual([layout.rounds[r].width for r in (1, 2, 3)], [2, 2, 2])
        self.assertEqual([layout.rounds[r].n_wells for r in (1, 2, 3)], [96, 96, 96])
        self.assertEqual(len(layout.rounds[1].table), 192)
        self.assertEqual(layout.cell_key(1, 87, 12), "01_87_12")
        self.assertEqual(layout.windzp(2, 5), "05")
        self.assertEqual(layout.well_label(1, 1), "A1")
        self.assertEqual(layout.well_label(3, 96), "H12")
        self.assertEqual(layout.parse_cell_key("01_87_12"), (1, 87, 12))

    def test_round1_t_and_r_rows_share_the_well_index(self):
        layout = load(self.config())
        table = layout.rounds[1].table
        a1 = table[table["well"] == "A1"]
        self.assertEqual(sorted(a1["stype"]), ["R", "T"])
        self.assertEqual(set(a1["wind"]), {1})
        self.assertEqual(sorted(a1["bci"]), [1, 97])
        source = custom("csm-B-R1-rank2")
        t_row = layout.rounds[1].by_sequence[source.rows[0].sequence]
        r_row = layout.rounds[1].by_sequence[source.rows[96].sequence]
        self.assertEqual((t_row.wind, t_row.stype, t_row.windzp), (1, "T", "01"))
        self.assertEqual((r_row.wind, r_row.stype, r_row.bci), (1, "R", 97))

    def test_192_well_round_gives_three_digit_keys_and_plate_offsets(self):
        cfg = self.config(round2={"sets": ["csm-B-L-rank2", "csm-B-L-rank3"]},
                          round3={"sets": ["csm-B-L-rank4"]})
        layout = load(cfg)
        round2 = layout.rounds[2]
        self.assertEqual((round2.width, round2.n_wells, round2.n_plates), (3, 192, 2))
        self.assertEqual(layout.rounds[1].width, 2)
        self.assertEqual(layout.rounds[3].width, 2)
        first = custom("csm-B-L-rank2").rows
        second = custom("csm-B-L-rank3").rows
        row = round2.by_sequence[first[0].sequence]
        self.assertEqual((row.wind, row.windzp, row.plate, row.well_label), (1, "001", 1, "p1.A1"))
        row = round2.by_sequence[second[0].sequence]
        self.assertEqual((row.wind, row.windzp, row.plate, row.well_label), (97, "097", 2, "p2.A1"))
        self.assertEqual((row.set_id, row.set_plate, row.set_bci, row.bci), ("csm-B-L-rank3", 1, 1, 97))
        row = round2.by_sequence[second[95].sequence]
        self.assertEqual((row.wind, row.well, row.bci), (192, "H12", 192))
        self.assertEqual(layout.cell_key(1, 97, 12), "01_097_12")
        self.assertEqual(layout.cell_key(96, 5, 96), "96_005_96")
        self.assertEqual(layout.parse_cell_key("01_097_12"), (1, 97, 12))
        self.assertEqual(layout.well_label(2, 97), "p2.A1")
        self.assertEqual(layout.well_label(2, 1), "p1.A1")
        self.assertEqual(list(round2.table["windzp"].iloc[[0, 96, 191]]), ["001", "097", "192"])

    def test_set_order_defines_plate_order(self):
        forward = load(self.config(round2={"sets": ["csm-B-L-rank2", "csm-B-L-rank3"]}))
        reverse = load(self.config(round2={"sets": ["csm-B-L-rank3", "csm-B-L-rank2"]}))
        sequence = custom("csm-B-L-rank2").rows[0].sequence
        self.assertEqual(forward.rounds[2].by_sequence[sequence].wind, 1)
        self.assertEqual(reverse.rounds[2].by_sequence[sequence].wind, 97)
        self.assertNotEqual(forward.whitelist_identity, reverse.whitelist_identity)

    def test_multi_plate_set_offsets_the_next_set_by_its_plate_count(self):
        rows = [(1, r.well, "L", r.sequence, f"two:p1.{r.well}", r.bci) for r in custom("csm-B-L-rank2").rows]
        rows += [
            (2, r.well, "L", r.sequence, f"two:p2.{r.well}", r.bci + 500)
            for r in custom("csm-B-L-rank3").rows
        ]
        self.add_set("two", rows, (2, 3))
        layout = load(self.config(round2={"sets": ["two", "csm-B-L-rank4"]}))
        round2 = layout.rounds[2]
        self.assertEqual((round2.n_plates, round2.n_wells, round2.width), (3, 288, 3))
        last = round2.by_sequence[custom("csm-B-L-rank4").rows[0].sequence]
        self.assertEqual((last.wind, last.plate, last.set_plate, last.well_label), (193, 3, 1, "p3.A1"))
        self.assertEqual(last.bci, 596 + 1)  # largest bci of the preceding set is 596
        self.assertEqual(layout.cell_key(1, 288, 1), "01_288_01")

    def test_width_follows_the_largest_index_not_the_well_count(self):
        rows = [(1, "A1", "L", "CCCCGGGG", "late:1", 1), (2, "A4", "L", "AAAAAAAA", "late:2", 2)]
        self.add_set("late", rows, (2, 3))
        layout = load(self.config(round3={"sets": ["late"]}))
        self.assertEqual((layout.rounds[3].width, layout.rounds[3].n_wells), (3, 2))
        self.assertEqual(layout.cell_key(1, 1, 100), "01_01_100")
        self.assertEqual(layout.well_label(3, 100), "p2.A4")

    def test_width_is_independent_of_declared_wells_and_of_restriction(self):
        base = {"sets": ["csm-B-L-rank2", "csm-B-L-rank3"]}
        narrow = dict(base, wells={"csm-B-L-rank2": "A1:A2", "csm-B-L-rank3": "A1"})
        for restrict in (False, True):
            layout = load(self.config(round2=narrow, restrict_to_declared_wells=restrict))
            self.assertEqual(layout.rounds[2].width, 3)
            self.assertEqual(layout.cell_key(1, 2, 1), "01_002_01")

    def test_cell_keys_of_another_layout_are_rejected(self):
        layout = load(self.config())
        for key in ("001_87_12", "01_087_12", "1_87_12", "01_87", "01_87_12_01", "00_87_12", "01_97_12", "ab_87_12", None):
            with self.subTest(key=key), self.assertRaises(bl.LayoutError):
                layout.parse_cell_key(key)
        with self.assertRaises(bl.LayoutError):
            layout.cell_key(1, 97, 12)
        with self.assertRaises(bl.LayoutError):
            layout.windzp(4, 1)
        with self.assertRaises(bl.LayoutError):
            layout.well_label(1, 0)


class NameRuleTest(LayoutCase):
    def test_invalid_sample_names(self):
        cases = {
            "1ctrl": "must start with a letter",
            "a b": "must start with a letter",
            "x" * 65: "at most 64",
            "ctrl__a": "contains '__'",
            "A1": "reads as a well",
            "h12": "reads as a well",
            "p2": "reads as a well or a plate",
            "p2.A1": "reads as a well",
            "process": "is reserved",
            "gex_combined": "is reserved",
            "all-sample": "is reserved",
            "all-well": "is reserved",
            "DGE_filtered": "is reserved",
            "dge_unfiltered": "is reserved",
        }
        for name, fragment in cases.items():
            with self.subTest(name=name):
                self.assert_layout_error(self.config(samples={name: "A1:H12"}), fragment)

    def test_valid_sample_names(self):
        for name in ("ctrl", "Drug.A-1_x", "x" * 64, "A13", "plate2", "T1"):
            with self.subTest(name=name):
                layout = load(self.config(samples={name: "A1:H12"}))
                self.assertEqual(list(layout.samples), [name])

    def test_non_string_sample_name(self):
        self.assert_layout_error(self.config(samples={1: "A1:H12"}), "is not a string")

    def test_sample_names_are_unique_case_insensitively(self):
        cfg = self.config(samples={"ctrl": "A1:H6", "Ctrl": "A7:H12"})
        self.assert_layout_error(cfg, "differ only by case")
        cfg = self.config()
        cfg["libraries"][1]["samples"] = {"CTRL": "A1:H12"}
        self.assert_layout_error(cfg, "differ only by case")

    def test_sublibrary_names(self):
        for name, fragment in {
            "1S": "must start with a letter",
            "S__1": "contains '__'",
            "gex_combined": "is reserved",
        }.items():
            cfg = self.config()
            cfg["libraries"][1]["sublibrary_name"] = name
            with self.subTest(name=name):
                self.assert_layout_error(cfg, fragment)
        cfg = self.config()
        cfg["libraries"][1]["sublibrary_name"] = "s1"
        self.assert_layout_error(cfg, "differ only by case")

    def test_pilot_sublibrary_names_that_read_as_wells_are_accepted(self):
        cfg = self.config()
        cfg["libraries"][0]["sublibrary_name"] = "C1"
        self.assertEqual(load(cfg, "C1").library, "C1")

    def test_unknown_library(self):
        self.assert_layout_error(self.config(), "library 'S9' is not in config key libraries", "S9")


class UnknownKeyTest(LayoutCase):
    def test_unknown_keys_are_errors(self):
        cases = []
        cfg = self.config(read_struct="v3")
        cases.append((cfg, "barcode_layout.read_struct is not recognised"))
        cfg = self.config(round2={"sets": ["csm-B-L-rank2"], "well": "A1:H6"})
        cases.append((cfg, "barcode_layout.round2.well is not recognised"))
        cfg = self.config(round1={"sets": ["csm-B-R1-rank2"], "wells": "A1:H6"})
        cases.append((cfg, "barcode_layout.round1.wells is not accepted"))
        cfg = self.config()
        cfg["libraries"][0]["sample"] = "ctrl"
        cases.append((cfg, "libraries[0].sample is not recognised"))
        cfg = self.config()
        cfg["auto_detect"] = {"enable": True}
        cases.append((cfg, "auto_detect.enable is not recognised"))
        for cfg, fragment in cases:
            with self.subTest(fragment=fragment):
                self.assert_layout_error(cfg, fragment)

    def test_typo_gets_a_suggestion(self):
        message = self.assert_layout_error(
            self.config(restrict_to_declared_well=True), "is not recognised"
        )
        self.assertIn("Did you mean 'restrict_to_declared_wells'?", message)

    def test_block_value_checks(self):
        cases = {
            "barcode_layout.schema must be 1": self.config(schema=2),
            "barcode_layout.min_hamming must be a positive integer": self.config(min_hamming=0),
            "restrict_to_declared_wells must be true or false": self.config(
                restrict_to_declared_wells="yes"
            ),
            "round2.sets must be a non-empty list": self.config(round2={"sets": "csm-B-L-rank2"}),
            "round3.sets must be a non-empty list": self.config(round3={}),
            "names a set twice": self.config(round2={"sets": ["csm-B-L-rank2", "csm-B-L-rank2"]}),
            "is not a preset": self.config(read_structure="v9"),
        }
        for fragment, cfg in cases.items():
            with self.subTest(fragment=fragment):
                self.assert_layout_error(cfg, fragment)

    def test_config_without_any_layout(self):
        cfg = self.config()
        del cfg["barcode_layout"]
        self.assert_layout_error(cfg, "no barcode layout")


class RoundLoadChecksTest(LayoutCase):
    """The round-level load-time checks of DESIGN.md section 4.1."""

    NEAR = [
        (1, "A1", "L", "AAAAAAAA", "near:1", 1),
        (1, "A2", "L", "AAAAAAAC", "near:2", 2),
        (1, "A3", "L", "CCCCGGGG", "near:3", 3),
    ]

    def test_set_outside_its_allowed_rounds(self):
        cfg = self.config(round2={"sets": ["csm-B-R1-rank2"]})
        self.assert_layout_error(cfg, "csm-B-R1-rank2 is allowed in round(s) 1 only")
        cfg = self.config(round1={"sets": ["csm-B-L-rank2"]})
        self.assert_layout_error(cfg, "csm-B-L-rank2 is allowed in round(s) 2,3 only")
        self.add_set("only3", self.NEAR[::2], (3,))
        self.assert_layout_error(
            self.config(round2={"sets": ["only3"]}), "only3 is allowed in round(s) 3 only"
        )
        self.assertEqual(load(self.config(round3={"sets": ["only3"]})).rounds[3].n_wells, 2)

    def test_round_whitelist_with_a_duplicate_sequence(self):
        # Planner lists A and B share barcodes: mixing them in a round is an error.
        cfg = self.config(round2={"sets": ["csm-A-L-rank2", "csm-B-L-rank2"]})
        message = self.assert_layout_error(cfg, "is in the whitelist twice")
        self.assertIn("csm-A-L-rank2", message)
        self.assertIn("csm-B-L-rank2", message)

    def test_minimum_hamming_distance_below_the_threshold(self):
        self.add_set("near", self.NEAR, (2, 3))
        message = self.assert_layout_error(
            self.config(round2={"sets": ["near"]}), "minimum pairwise Hamming distance"
        )
        self.assertIn("is 1, below barcode_layout.min_hamming = 2", message)
        self.assertIn("AAAAAAAA (near A1) / AAAAAAAC (near A2)", message)
        relaxed = load(self.config(round2={"sets": ["near"]}, min_hamming=1))
        self.assertEqual(relaxed.rounds[2].min_hamming, 1)
        self.assertEqual(relaxed.min_hamming, 1)

    def test_threshold_applies_to_the_combined_round(self):
        self.add_set("one", self.NEAR[:1], (2, 3))
        self.add_set("two", [(1, "A1", "L", "AAAAAAAC", "two:1", 1)], (2, 3))
        self.assert_layout_error(
            self.config(round2={"sets": ["one", "two"]}), "minimum pairwise Hamming distance"
        )
        strict = self.config(min_hamming=4)
        self.assert_layout_error(strict, "below barcode_layout.min_hamming = 4")

    def test_measured_minimum_hamming_is_reported(self):
        layout = load(self.config())
        self.assertGreaterEqual(layout.rounds[1].min_hamming, 3)
        self.assertGreaterEqual(layout.rounds[2].min_hamming, 3)
        self.assertEqual(bl.minimum_hamming(["AAAA", "AAAT", "TTTT"]), 1)
        self.assertEqual(bl.minimum_hamming(["AAAA"]), 4)

    def test_set_id_in_two_directories_with_different_content(self):
        other = Path(self.temporary.name) / "other"
        other.mkdir()
        self.add_set("dup", self.NEAR[::2], (2, 3))
        bs.write_barcode_set(
            bs.make_barcode_set("dup", self.NEAR[:1], allowed_rounds=(2, 3)), other / "dup.tsv"
        )
        cfg = self.config()
        cfg["paths"]["barcode_set_dirs"].append(str(other))
        self.assert_layout_error(cfg, "exists twice with different content")

    def test_edited_set_file_fails_the_header_hash_check(self):
        text = (CUSTOM_DIR / "csm-B-L-rank2.tsv").read_text()
        first = custom("csm-B-L-rank2").rows[0].sequence
        (self.sets_dir / "csm-B-L-rank2.tsv").write_text(text.replace(first, "AAAAAAAA", 1))
        self.assert_layout_error(self.config(), "does not match the rows")

    def test_barcode_length_must_equal_the_read_window(self):
        self.add_set("short", [(1, "A1", "L", "AAAAAA", "s:1", 1), (1, "A2", "L", "CCCCGG", "s:2", 2)], (2, 3))
        self.assert_layout_error(
            self.config(round3={"sets": ["short"]}), "reads a 8-nt barcode but the sets hold 6-nt"
        )
        self.assert_layout_error(
            self.config(round3={"sets": ["short", "csm-B-L-rank3"]}), "one round uses one length"
        )

    def test_missing_sets(self):
        message = self.assert_layout_error(
            self.config(round2={"sets": ["csm-B-L-rank9"]}), "barcode set 'csm-B-L-rank9' is not in"
        )
        self.assertIn("barcode_layout.round2.sets", message)
        cfg = self.config(round2={"sets": ["parse-v1"]})
        cfg["paths"]["barcode_set_dirs"] = [str(self.sets_dir), str(CUSTOM_DIR)]
        message = self.assert_layout_error(cfg, "stock barcode set 'parse-v1' is not in")
        self.assertIn("python scripts/import_stock_barcode_sets.py --parse-dir", message)

    def test_unpinned_stock_set_needs_the_accept_flag(self):
        self.add_set("parse-custom_v9", self.NEAR[::2], (2, 3))
        cfg = self.config(round3={"sets": ["parse-custom_v9"]})
        self.assert_layout_error(cfg, "is not the pinned Parse 1.6.4 table")
        cfg["barcode_layout"]["accept_unpinned_stock"] = True
        self.assertEqual(load(cfg).rounds[3].set_ids, ("parse-custom_v9",))


class SamplesAndWellsTest(LayoutCase):
    def test_samples_map_to_round1_well_indices_in_config_order(self):
        layout = load(self.config())
        self.assertEqual(list(layout.samples), ["ctrl", "drugA"])
        self.assertEqual(len(layout.samples["ctrl"]), 48)
        self.assertEqual(layout.sample_for_round1_wind(1), "ctrl")
        self.assertEqual(layout.sample_for_round1_wind(6), "ctrl")
        self.assertEqual(layout.sample_for_round1_wind(7), "drugA")
        self.assertEqual(layout.sample_for_round1_wind(96), "drugA")
        self.assertEqual(layout.allowed_round1_winds(), frozenset(range(1, 97)))
        self.assertEqual(layout.round1_denominator(), 96)
        with self.assertRaises(bl.LayoutError):
            layout.sample_for_round1_wind(97)

    def test_wells_in_no_sample_and_the_denominator_of_layout_configs(self):
        layout = load(self.config(samples={"ctrl": "A1:A12", "drugA": "B1:B6"}))
        self.assertIsNone(layout.sample_for_round1_wind(19))
        self.assertEqual(len(layout.allowed_round1_winds()), 18)
        self.assertEqual(layout.round1_denominator(), 18)
        declared = layout.rounds[1].table.groupby("wind")["declared"].first()
        self.assertEqual(int(declared.sum()), 18)
        self.assertEqual(len(layout.rounds[1].by_sequence), 192)

    def test_samples_must_be_disjoint(self):
        cfg = self.config(samples={"ctrl": "A1:H6", "drugA": "A6:H12"})
        self.assert_layout_error(cfg, "samples ctrl and drugA share Round-1 wells")

    def test_per_library_override_replaces_the_global_samples(self):
        cfg = self.config()
        cfg["libraries"][1]["samples"] = {"solo": "A1:H12"}
        self.assertEqual(list(load(cfg, "S1").samples), ["ctrl", "drugA"])
        override = load(cfg, "S2")
        self.assertEqual(list(override.samples), ["solo"])
        self.assertEqual(len(override.samples["solo"]), 96)
        self.assertNotEqual(load(cfg, "S1").layout_identity, override.layout_identity)
        self.assertEqual(load(cfg, "S1").whitelist_identity, override.whitelist_identity)

    def test_library_without_samples(self):
        cfg = self.config()
        del cfg["barcode_layout"]["samples"]
        self.assert_layout_error(cfg, "library S1 has no samples")

    def test_sample_well_errors_name_the_config_key(self):
        message = self.assert_layout_error(
            self.config(samples={"ctrl": "A1-B6"}), "barcode_layout.samples.ctrl"
        )
        self.assertIn("18 wells", message)
        self.add_set(
            "r1small",
            [(1, "A1", "T", "AAAAAAAA", "t", 1), (1, "A1", "R", "CCCCGGGG", "r", 2)],
            (1,),
        )
        cfg = self.config(round1={"sets": ["r1small"]}, samples={"ctrl": "A1:A2"})
        message = self.assert_layout_error(cfg, "has no barcode for: p1.A2")
        self.assertIn("barcode_layout.samples.ctrl (set r1small)", message)

    def r1_second_plate(self):
        known = set(custom("csm-B-R1-rank2").sequences)
        spare = [s for s in custom("csm-B-L-rank4").sequences if s not in known]
        self.assertGreaterEqual(len(spare), 24)
        wells = [bs.well_name(position) for position in range(1, 13)]
        rows = [(1, well, "T", spare[i], f"x:{well}.T", i + 1) for i, well in enumerate(wells)]
        rows += [
            (1, well, "R", spare[12 + i], f"x:{well}.R", 13 + i) for i, well in enumerate(wells)
        ]
        return self.add_set("r1-extra", rows, (1,))

    def test_multi_set_round1_samples_are_mappings(self):
        self.r1_second_plate()
        round1 = {"sets": ["csm-B-R1-rank2", "r1-extra"]}
        cfg = self.config(
            round1=round1,
            min_hamming=1,
            samples={
                "ctrl": {"csm-B-R1-rank2": "A1:H12"},
                "drugA": {"r1-extra": "A1:A6"},
                "both": {"csm-B-R1-rank2": "all", "r1-extra": "A7:A12"},
            },
        )
        self.assert_layout_error(cfg, "samples ctrl and both share Round-1 wells")
        cfg["barcode_layout"]["samples"]["both"] = {"r1-extra": "A7:A12"}
        layout = load(cfg)
        self.assertEqual(layout.rounds[1].width, 3)
        self.assertEqual(layout.samples["drugA"], frozenset(range(97, 103)))
        self.assertEqual(layout.samples["both"], frozenset(range(103, 109)))
        self.assertEqual(layout.sample_for_round1_wind(97), "drugA")
        self.assertEqual(layout.well_label(1, 97), "p2.A1")
        self.assertEqual(layout.cell_key(97, 1, 1), "097_01_01")
        self.assertEqual(layout.round1_denominator(), 108)

    def test_unqualified_spec_in_a_multi_set_round_is_an_error(self):
        self.r1_second_plate()
        round1 = {"sets": ["csm-B-R1-rank2", "r1-extra"]}
        cfg = self.config(round1=round1, min_hamming=1, samples={"ctrl": "A1:H12"})
        message = self.assert_layout_error(cfg, "the round has several sets")
        self.assertIn("{set_id: spec}", message)
        cfg = self.config(round1=round1, min_hamming=1, samples={"ctrl": {"csm-B-R1": "A1"}})
        self.assert_layout_error(cfg, "'csm-B-R1' is not a set of this round")
        cfg = self.config(round1=round1, min_hamming=1, samples={"ctrl": {1: "A1"}})
        self.assert_layout_error(cfg, "is not a set of this round")
        cfg = self.config(
            round2={"sets": ["csm-B-L-rank2", "csm-B-L-rank3"], "wells": "A1:H8"}
        )
        self.assert_layout_error(cfg, "barcode_layout.round2.wells: the round has several sets")

    def test_single_set_round_accepts_a_mapping_too(self):
        layout = load(self.config(samples={"ctrl": {"csm-B-R1-rank2": "A1:H12"}}))
        self.assertEqual(len(layout.samples["ctrl"]), 96)

    def test_wells_are_an_expectation_not_a_filter(self):
        cfg = self.config(
            round2={"sets": ["csm-B-L-rank2", "csm-B-L-rank3"], "wells": {"csm-B-L-rank3": "A1:H8"}}
        )
        layout = load(cfg)
        round2 = layout.rounds[2]
        self.assertEqual(len(round2.by_sequence), 192)
        self.assertEqual(int(round2.table["declared"].sum()), 96 + 64)
        self.assertEqual(len(round2.declared_winds), 160)
        undeclared = round2.by_sequence[custom("csm-B-L-rank3").rows[8].sequence]  # A9
        self.assertEqual((undeclared.well, undeclared.declared), ("A9", False))
        self.assertTrue(all(layout.rounds[3].table["declared"]))
        self.assertFalse(layout.restrict_to_declared_wells)

    def test_restrict_to_declared_wells_filters_the_decoding_whitelist_only(self):
        round2 = {"sets": ["csm-B-L-rank2", "csm-B-L-rank3"], "wells": {"csm-B-L-rank3": "A1:H8"}}
        open_layout = load(self.config(round2=round2))
        restricted = load(self.config(round2=round2, restrict_to_declared_wells=True))
        self.assertTrue(restricted.restrict_to_declared_wells)
        self.assertEqual(len(restricted.rounds[2].by_sequence), 160)
        self.assertEqual(len(restricted.rounds[2].table), 192)
        self.assertNotIn(custom("csm-B-L-rank3").rows[8].sequence, restricted.rounds[2].by_sequence)
        self.assertEqual(len(restricted.rounds[1].by_sequence), 192)  # Round 1 is never filtered
        self.assertEqual(restricted.rounds[2].width, open_layout.rounds[2].width)
        self.assertNotEqual(restricted.whitelist_identity, open_layout.whitelist_identity)
        other = dict(round2, wells={"csm-B-L-rank3": "A1:H7"})
        self.assertNotEqual(
            load(self.config(round2=other, restrict_to_declared_wells=True)).whitelist_identity,
            restricted.whitelist_identity,
        )
        # Without restriction the declared wells do not enter the identity.
        self.assertEqual(
            load(self.config(round2=other)).whitelist_identity, open_layout.whitelist_identity
        )


class ExcludedWellsTest(LayoutCase):
    """B2C section 3.5 and DESIGN.md section 18, item 2."""

    REASON = "other cell type, not part of this run"

    def excluded_config(self, wells="A1", library=0, **layout):
        layout.setdefault("samples", {"ctrl": "A2:A6,B1:H6", "drugA": "A7:H12"})
        cfg = self.config(**layout)
        cfg["libraries"][library]["excluded_round1_wells"] = {"wells": wells, "reason": self.REASON}
        return cfg

    def test_well_states_samples_and_kept_wells(self):
        cfg = self.excluded_config(samples={"ctrl": "A2:A6,B1:H6", "drugA": "A7:G12"})
        layout = load(cfg)
        self.assertEqual(layout.excluded_round1_winds(), frozenset({1}))
        self.assertEqual(layout.excluded_round1_reason, self.REASON)
        self.assertEqual(layout.round1_well_state(1), bl.WELL_STATE_EXCLUDED)
        self.assertEqual(layout.round1_well_state(2), bl.WELL_STATE_SAMPLE)
        self.assertEqual(layout.round1_well_state(96), bl.WELL_STATE_UNDECLARED)  # H12
        self.assertEqual(bl.WELL_STATES, ("sample", "excluded", "undeclared"))
        self.assertIsNone(layout.sample_for_round1_wind(1))
        self.assertEqual(layout.sample_for_round1_wind(2), "ctrl")
        self.assertNotIn(1, layout.allowed_round1_winds())
        self.assertEqual(len(layout.allowed_round1_winds()), 47 + 42)
        self.assertEqual(layout.kept_round1_winds(), layout.allowed_round1_winds() | {1})
        self.assertEqual(layout.round1_denominator(), 89)
        self.assertEqual(layout.barcode_space(), 89 * 96 * 96)
        states = [layout.round1_well_state(w) for w in range(1, 97)]
        self.assertEqual((states.count("sample"), states.count("excluded"), states.count("undeclared")),
                         (89, 1, 6))
        with self.assertRaises(bl.LayoutError):
            layout.round1_well_state(97)
        # Round 1 "declared" still means "in a sample"; decoding keeps every barcode.
        self.assertFalse(layout.rounds[1].by_sequence[custom("csm-B-R1-rank2").rows[0].sequence].declared)
        self.assertEqual(len(layout.rounds[1].by_sequence), 192)

    def test_exclusion_is_per_library(self):
        cfg = self.excluded_config()
        other = load(cfg, "S2")
        self.assertEqual(other.excluded_round1_winds(), frozenset())
        self.assertIsNone(other.excluded_round1_reason)
        self.assertEqual(other.round1_well_state(1), bl.WELL_STATE_UNDECLARED)
        self.assertEqual(other.kept_round1_winds(), other.allowed_round1_winds())

    def test_several_wells_and_set_mapping(self):
        layout = load(self.excluded_config(wells={"csm-B-R1-rank2": "A1,H12"},
                                           samples={"ctrl": "A2:A6,B1:H6", "drugA": "A7:G12,H7:H11"}))
        self.assertEqual(layout.excluded_round1_winds(), frozenset({1, 96}))
        self.assertEqual(layout.round1_denominator(), 94)

    def test_a_well_in_a_sample_and_excluded_is_an_error(self):
        cfg = self.excluded_config(samples={"ctrl": "A1:H6", "drugA": "A7:H12"})
        message = self.assert_layout_error(cfg, "are both in a sample and in")
        self.assertIn("A1 (sample ctrl)", message)
        self.assertIn("libraries[S1].excluded_round1_wells", message)
        self.assertIn("a well may not be both", message)

    def test_excluded_wells_must_be_whitelist_wells_and_name_the_key(self):
        self.add_set(
            "r1small",
            [(1, "A1", "T", "AAAAAAAA", "t", 1), (1, "A1", "R", "CCCCGGGG", "r", 2),
             (1, "A2", "T", "GGGGTTTT", "t2", 3)],
            (1,),
        )
        cfg = self.excluded_config(wells="A3", round1={"sets": ["r1small"]}, samples={"ctrl": "A1"})
        message = self.assert_layout_error(cfg, "has no barcode for: p1.A3")
        self.assertIn("libraries[S1].excluded_round1_wells.wells", message)
        self.assert_layout_error(self.excluded_config(wells="A1-B6"), "whole rows")

    def test_identity_and_canonical_form(self):
        excluded = load(self.excluded_config())
        plain = load(self.config(samples={"ctrl": "A2:A6,B1:H6", "drugA": "A7:H12"}))
        self.assertEqual(excluded.whitelist_identity, plain.whitelist_identity)
        self.assertNotEqual(excluded.layout_identity, plain.layout_identity)
        self.assertEqual(
            excluded.to_canonical()["excluded_round1_wells"],
            {"winds": [1], "wells": ["A1"], "reason": self.REASON},
        )
        # The reason is a note: it does not enter the identity.
        cfg = self.excluded_config()
        cfg["libraries"][0]["excluded_round1_wells"]["reason"] = "another reason"
        self.assertEqual(load(cfg).layout_identity, excluded.layout_identity)

    def test_layouts_without_excluded_wells_are_unchanged(self):
        layout = load(self.config())
        canonical = layout.to_canonical()
        self.assertNotIn("excluded_round1_wells", canonical)
        self.assertEqual(
            layout.layout_identity,
            bl._canonical_sha256({
                "whitelist_identity": layout.whitelist_identity,
                "samples": {name: sorted(winds) for name, winds in layout.samples.items()},
            }),
        )
        self.assertEqual(layout.excluded_round1_winds(), frozenset())
        self.assertEqual(layout.kept_round1_winds(), layout.allowed_round1_winds())
        self.assertEqual({layout.round1_well_state(w) for w in range(1, 97)}, {"sample"})
        self.assertEqual(layout.round1_denominator(), 96)
        self.assertNotIn(" x ", bl.format_layout_report(layout))

    def test_report_marks_excluded_wells(self):
        text = bl.format_layout_report(load(self.excluded_config(samples={"ctrl": "A2:A6,B1:D6",
                                                                         "drugA": "A7:D12"})))
        self.assertIn(f"x = excluded ({self.REASON}): 1 wells", text)
        self.assertIn(". = in no sample: 48 wells", text)
        lines = text.splitlines()
        header = next(i for i, line in enumerate(lines) if "Round-1 plate 1" in line)
        self.assertEqual(lines[header + 2].split()[1:], ["x"] + ["1"] * 5 + ["2"] * 6)

    def test_loaded_cells_fraction_ignores_excluded_wells(self):
        # One sample per library as in the pilot: with well A1 excluded the
        # sample keeps 23 wells, all of the union, so f = 23/23 and the bound is L.
        from scripts import gex_cell_calling as gcc

        cfg = self.excluded_config(samples={"Control": "A1:B12"})
        cfg["barcode_layout"]["samples"] = {"Control": "A2:A12,B1:B12"}
        layout = load(cfg)
        wells = len(layout.samples["Control"])
        union = len(layout.allowed_round1_winds())
        self.assertEqual((wells, union), (23, 23))
        bounds = gcc.sample_bounds(loaded_cells=16_250, sample_wells=wells, all_sample_wells=union)
        self.assertEqual((bounds.max_cells, bounds.min_cells, bounds.loaded_fraction), (16_250, 10, 1.0))
        self.assertEqual(layout.barcode_space(), 23 * 96 * 96)
        # Two samples, one well excluded: f = 47 / 95.
        layout = load(self.excluded_config())
        wells, union = len(layout.samples["ctrl"]), len(layout.allowed_round1_winds())
        self.assertEqual((wells, union), (47, 95))
        bounds = gcc.sample_bounds(loaded_cells=16_250, sample_wells=wells, all_sample_wells=union)
        self.assertEqual(bounds.max_cells, round(16_250 * 47 / 95))  # 8039.47 -> 8039
        self.assertEqual(bounds.max_cells, 8_039)
        self.assertEqual(bounds.min_cells, 5)  # round(4.947) = 5
        self.assertAlmostEqual(bounds.loaded_cells_sample, 16_250 * 47 / 95)

    @unittest.skipUnless(STOCK_READY, STOCK_SKIP)
    def test_legacy_denominator_leaves_excluded_wells_out(self):
        cfg = {
            "splitpipe": {"kit": "WT", "chemistry": "v3", "sample_wells": "A2-B12"},
            "libraries": [{"sublibrary_name": "C1", "gex_prefix": "g", "grna_prefix": "r",
                           "sample_name": "Control",
                           "excluded_round1_wells": {"wells": "A1", "reason": self.REASON}}],
        }
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", pc.LegacyConfigWarning)
            layout = bl.load_layout(cfg, None, "C1", quiet=True)
        self.assertEqual(layout.round1_well_state(1), bl.WELL_STATE_EXCLUDED)
        self.assertEqual(layout.round1_denominator(), 47)  # 48 whitelist wells minus A1
        self.assertEqual(len(layout.allowed_round1_winds()), 23)


class SplitPrefixedKeyTest(LayoutCase):
    def test_valid_keys(self):
        self.assertEqual(bl.split_prefixed_key("0_01_87_12"), (0, "01_87_12"))
        self.assertEqual(bl.split_prefixed_key("3_96_005_96"), (3, "96_005_96"))
        self.assertEqual(bl.split_prefixed_key("12_01_01_01"), (12, "01_01_01"))
        layout = load(self.config())
        position, key = bl.split_prefixed_key("2_01_87_12")
        self.assertEqual(layout.parse_cell_key(key), (1, 87, 12))

    def test_malformed_keys(self):
        for key in ("01_87_12", "x_01_87_12", "00_01_87_12", "01_01_87_12", "0_01_87_12_1",
                    "0__87_12", "-1_01_87_12", "0_01_87_1a", "\uff10_01_87_12", "", " 0_01_87_12",
                    None, 7, b"0_01_87_12"):
            with self.subTest(key=key), self.assertRaises(bl.LayoutError):
                bl.split_prefixed_key(key)


class BarcodeSpaceTest(LayoutCase):
    def test_space_is_sample_wells_times_decoding_wells(self):
        self.assertEqual(load(self.config()).barcode_space(), 96 * 96 * 96)
        narrow = self.config(samples={"ctrl": "A1:B12"})
        self.assertEqual(load(narrow).barcode_space(), 24 * 96 * 96)
        self.assertEqual(24 * 96 * 96, 221_184)

    def test_restriction_shrinks_the_decoding_whitelist(self):
        round2 = {"sets": ["csm-B-L-rank2"], "wells": "A1:H8"}
        self.assertEqual(load(self.config(round2=round2)).barcode_space(), 96 * 96 * 96)
        restricted = load(self.config(round2=round2, restrict_to_declared_wells=True))
        self.assertEqual(restricted.barcode_space(), 96 * 64 * 96)

    def test_round1_t_and_r_rows_count_once(self):
        layout = load(self.config(samples={"ctrl": "A1"}))
        self.assertEqual(layout.barcode_space(), 1 * 96 * 96)


class IdentityTest(LayoutCase):
    def renamed_copy(self, source_id, new_id, mutate=None):
        source = custom(source_id)
        rows = [list(row) for row in source.rows]
        if mutate:
            mutate(rows)
        return self.add_set(new_id, rows, source.allowed_rounds)

    def test_identities_are_sha256_hex(self):
        layout = load(self.config())
        self.assertRegex(layout.whitelist_identity, r"^[0-9a-f]{64}$")
        self.assertRegex(layout.layout_identity, r"^[0-9a-f]{64}$")
        self.assertFalse(layout.legacy)

    def test_identities_are_stable_under_set_renaming(self):
        self.renamed_copy("csm-B-L-rank2", "my-round2-plate")
        self.renamed_copy("csm-B-R1-rank2", "my-round1-plate")
        base = load(self.config())
        renamed = load(
            self.config(round1={"sets": ["my-round1-plate"]}, round2={"sets": ["my-round2-plate"]})
        )
        self.assertEqual(renamed.rounds[2].set_ids, ("my-round2-plate",))
        self.assertEqual(renamed.whitelist_identity, base.whitelist_identity)
        self.assertEqual(renamed.layout_identity, base.layout_identity)

    def test_identities_do_not_depend_on_the_library_or_on_uids(self):
        cfg = self.config()
        self.assertEqual(load(cfg, "S1").layout_identity, load(cfg, "S2").layout_identity)

    def test_one_well_change_in_a_set_changes_the_whitelist_identity(self):
        def swap_two_wells(rows):
            rows[0][1], rows[1][1] = rows[1][1], rows[0][1]

        self.renamed_copy("csm-B-L-rank2", "swapped", swap_two_wells)
        base = load(self.config())
        changed = load(self.config(round2={"sets": ["swapped"]}))
        self.assertNotEqual(changed.whitelist_identity, base.whitelist_identity)
        self.assertNotEqual(changed.layout_identity, base.layout_identity)

    def test_one_sequence_stype_or_bci_change_changes_the_whitelist_identity(self):
        def other_sequence(rows):
            rows[0][3] = "AAAAAAAA"

        def other_bci(rows):
            rows[0][5] = 500

        def swap_stype(rows):
            rows[0][2], rows[96][2] = "R", "T"

        base = load(self.config())
        self.renamed_copy("csm-B-L-rank2", "seq", other_sequence)
        self.renamed_copy("csm-B-L-rank2", "bci", other_bci)
        self.renamed_copy("csm-B-R1-rank2", "stype", swap_stype)
        for cfg in (
            self.config(round2={"sets": ["seq"]}, min_hamming=1),
            self.config(round2={"sets": ["bci"]}),
            self.config(round1={"sets": ["stype"]}),
        ):
            self.assertNotEqual(load(cfg).whitelist_identity, base.whitelist_identity)

    def test_one_well_change_in_a_sample_changes_only_the_layout_identity(self):
        base = load(self.config(samples={"ctrl": "A1:H6", "drugA": "A7:H11"}))
        moved = load(self.config(samples={"ctrl": "A1:H6", "drugA": "A7:H11,A12"}))
        self.assertEqual(moved.whitelist_identity, base.whitelist_identity)
        self.assertNotEqual(moved.layout_identity, base.layout_identity)
        renamed = load(self.config(samples={"ctrl": "A1:H6", "drugB": "A7:H11"}))
        self.assertNotEqual(renamed.layout_identity, base.layout_identity)

    def test_read_structure_enters_the_whitelist_identity(self):
        explicit = copy.deepcopy(ReadStructureTest.V3_EXPLICIT)
        same = load(self.config(read_structure=explicit))
        self.assertEqual(same.whitelist_identity, load(self.config()).whitelist_identity)
        explicit["linkers"][0]["sequence"] = "ATGAGGGGTCAC"
        self.assertNotEqual(
            load(self.config(read_structure=explicit)).whitelist_identity,
            load(self.config()).whitelist_identity,
        )
        self.assertNotEqual(
            load(self.config(read_structure="v2")).whitelist_identity,
            load(self.config()).whitelist_identity,
        )


class LayoutReportTest(LayoutCase):
    def test_load_layout_prints_well_counts_and_the_round1_plate_map(self):
        cfg = self.config(samples={"ctrl": "A1:D6", "drugA": "A7:D12"})
        buffer = io.StringIO()
        with contextlib.redirect_stdout(buffer):
            layout = bl.load_layout(cfg, None, "S1")
        text = buffer.getvalue()
        self.assertIn("1 = ctrl: 24 wells", text)
        self.assertIn("2 = drugA: 24 wells", text)
        self.assertIn(". = in no sample: 48 wells", text)
        self.assertIn("Round-1 plate 1 (set csm-B-R1-rank2):", text)
        lines = text.splitlines()
        header = next(i for i, line in enumerate(lines) if "Round-1 plate 1" in line)
        self.assertEqual(lines[header + 1].split(), [str(c) for c in range(1, 13)])
        grid = lines[header + 2 : header + 10]
        self.assertEqual([line.split()[0] for line in grid], list("ABCDEFGH"))
        self.assertEqual(grid[0].split()[1:], ["1"] * 6 + ["2"] * 6)
        self.assertEqual(grid[4].split()[1:], ["."] * 12)
        self.assertIn(layout.whitelist_identity, text)
        self.assertEqual(bl.format_layout_report(layout) + "\n", text)

    def test_quiet_prints_nothing(self):
        buffer = io.StringIO()
        with contextlib.redirect_stdout(buffer):
            load(self.config())
        self.assertEqual(buffer.getvalue(), "")

    def test_wells_without_a_barcode_are_blank_and_every_plate_is_drawn(self):
        self.add_set(
            "r1small",
            [(2, "B2", "T", "AAAAAAAA", "t", 1), (2, "B2", "R", "CCCCGGGG", "r", 2),
             (1, "A1", "T", "GGGGTTTT", "t1", 3)],
            (1,),
        )
        cfg = self.config(round1={"sets": ["r1small"]}, samples={"ctrl": "p2.B2"})
        text = bl.format_layout_report(load(cfg))
        self.assertIn("Round-1 plate 1 (set r1small):", text)
        self.assertIn("Round-1 plate 2 (set r1small):", text)
        lines = text.splitlines()
        plate2 = next(i for i, line in enumerate(lines) if "Round-1 plate 2" in line)
        self.assertEqual(lines[plate2 + 3].split(), ["B", "1"])
        self.assertEqual(lines[plate2 + 2].split(), ["A"])


class FakeCalibration:
    n_sampled = 1_000_000
    n_perfect = 612_345
    threshold = 7
    window_used = "primary"
    first_record = 2_999_999
    short_input = False


class FakePair:
    def __init__(self, r1, r2):
        self.r1, self.r2, self.lane_index = r1, r2, 0


DETECTION = {
    "verdict": "ok",
    "enabled": True,
    "on_mismatch": "error",
    "overrides": [],
    "report": "layout_detection.json",
}


class RunDefinitionTest(LayoutCase):
    def setUp(self):
        super().setUp()
        self.process = Path(self.temporary.name) / "gex_S1" / "process"
        self.process.mkdir(parents=True)

    def write(self, layout, cfg, **overrides):
        arguments = dict(
            pipeline_version="3.0.0",
            arm="gex",
            decoder_profile=pc.decoder_profile(cfg, "gex"),
            calibration=FakeCalibration(),
            genome_dir="/medpop/rgupta/Jiahao/reference_genome/parse_refdata-gex-GRCh38-2024-A",
            reference_identity="r" * 64,
            fastq_pairs=[FakePair("/data/a_R1_001.fastq.gz", "/data/a_R2_001.fastq.gz"),
                         {"r1": "/data/b_R1_001.fastq.gz", "r2": "/data/b_R2_001.fastq.gz"}],
            fastq_identity="f" * 64,
            chunk_pairs=1_000_000,
            detection=DETECTION,
            settings_identity="s" * 64,
        )
        arguments.update(overrides)
        return bl.write_run_definition(self.process, layout, **arguments)

    def rich_config(self):
        return self.config(
            round2={"sets": ["csm-B-L-rank2", "csm-B-L-rank3"], "wells": {"csm-B-L-rank3": "A1:H8"}},
            round3={"sets": ["csm-B-L-rank4"], "wells": "A1:D12"},
            samples={"zeta": "A7:H12", "alpha": "A1:D6", "mid": "E1:E3"},
            restrict_to_declared_wells=True,
        )

    def test_code_identity_and_thresholds_in_force_are_recorded(self):
        """DESIGN.md 18.2 items 6 and 7: code_sha256 is written but optional on
        reading; detection may carry auto_detect_overrides."""
        cfg = self.rich_config()
        layout = load(cfg)
        detection = dict(DETECTION, auto_detect_overrides={"min_contig_fraction": 0.4})
        self.write(layout, cfg, detection=detection)
        definition = bl.read_run_definition(self.process)
        self.assertRegex(definition["code_sha256"], r"^[0-9a-f]{64}$")
        # Peak memory, process and children (DESIGN.md 18.4 item 11).
        self.assertEqual(sorted(definition["peak_rss_bytes"]), ["children", "process"])
        self.assertGreater(definition["peak_rss_bytes"]["process"], 0)
        self.assertEqual(definition["detection"]["auto_detect_overrides"], {"min_contig_fraction": 0.4})
        # A definition written before the field existed still reads.
        path = self.process / "run_definition.json"
        old = json.loads(path.read_text())
        old.pop("code_sha256")
        old.pop("peak_rss_bytes")
        path.write_text(json.dumps(old))
        self.assertNotIn("code_sha256", bl.read_run_definition(self.process))
        with self.assertRaisesRegex(bl.LayoutError, "detection must be a mapping"):
            self.write(layout, cfg, detection=dict(DETECTION, unknown=1))

    def test_written_keys_follow_the_schema(self):
        cfg = self.rich_config()
        layout = load(cfg)
        path = self.write(layout, cfg)
        self.assertEqual(Path(path), self.process / "run_definition.json")
        definition = bl.read_run_definition(self.process)
        self.assertEqual(tuple(definition), bl.RUN_DEFINITION_KEYS + bl.RUN_DEFINITION_OPTIONAL_KEYS)
        self.assertEqual(definition["schema"], 1)
        self.assertEqual(definition["pipeline_version"], "3.0.0")
        self.assertEqual(definition["library"], "S1")
        self.assertEqual(definition["arm"], "gex")
        self.assertIs(definition["legacy"], False)
        self.assertEqual(definition["whitelist_identity"], layout.whitelist_identity)
        self.assertEqual(definition["layout_identity"], layout.layout_identity)
        self.assertEqual(list(definition["samples"]), ["zeta", "alpha", "mid"])
        self.assertEqual(definition["samples"]["mid"], {"wells": ["E1", "E2", "E3"], "winds": [49, 50, 51]})
        self.assertEqual(sorted(definition["decoder"]), ["calibration", "profile"])
        self.assertEqual(definition["decoder"]["profile"], pc.decoder_profile(cfg, "gex").to_dict())
        self.assertEqual(
            definition["decoder"]["calibration"],
            {"n_sampled": 1_000_000, "n_perfect": 612_345, "threshold": 7,
             "window_used": "primary", "first_record": 2_999_999, "short_input": False},
        )
        self.assertEqual(definition["preprocess"], {"chunk_pairs": 1_000_000})
        self.assertEqual(sorted(definition["genome"]), ["genome_dir", "reference_identity"])
        self.assertEqual(
            definition["inputs"],
            {
                "pairs": [
                    {"r1": "/data/a_R1_001.fastq.gz", "r2": "/data/a_R2_001.fastq.gz"},
                    {"r1": "/data/b_R1_001.fastq.gz", "r2": "/data/b_R2_001.fastq.gz"},
                ],
                "calibration_pair": 0,
                "identity_sha256": "f" * 64,
            },
        )
        self.assertEqual(definition["detection"], DETECTION)
        self.assertEqual(definition["settings_identity"], "s" * 64)
        self.assertEqual(definition["layout"], json.loads(json.dumps(layout.to_canonical())))
        self.assertFalse(list(self.process.glob(".run_definition*")))  # no temporary left

    def test_round_trip_through_the_native_run_definition(self):
        cfg = self.rich_config()
        layout = load(cfg)
        self.write(layout, cfg)
        self.assertEqual(bl.process_vintage(self.process), "native")
        restored = bl.layout_from_run_definition(self.process)
        self.assertEqual(restored.library, "S1")
        self.assertFalse(restored.legacy)
        self.assertEqual(restored.whitelist_identity, layout.whitelist_identity)
        self.assertEqual(restored.layout_identity, layout.layout_identity)
        self.assertEqual(restored.read_structure, layout.read_structure)
        self.assertEqual(restored.samples, layout.samples)
        self.assertEqual(list(restored.samples), ["zeta", "alpha", "mid"])
        self.assertTrue(restored.restrict_to_declared_wells)
        self.assertEqual(restored.min_hamming, layout.min_hamming)
        self.assertEqual(restored.round1_denominator(), layout.round1_denominator())
        for rnd in (1, 2, 3):
            pd.testing.assert_frame_equal(restored.rounds[rnd].table, layout.rounds[rnd].table)
            self.assertEqual(restored.rounds[rnd].by_sequence, layout.rounds[rnd].by_sequence)
            self.assertEqual(restored.rounds[rnd].set_ids, layout.rounds[rnd].set_ids)
            self.assertEqual(restored.rounds[rnd].width, layout.rounds[rnd].width)
        self.assertEqual(restored.cell_key(1, 97, 12), layout.cell_key(1, 97, 12))
        self.assertEqual(restored.to_canonical(), layout.to_canonical())

    def test_round_trip_keeps_excluded_wells(self):
        cfg = self.rich_config()
        cfg["barcode_layout"]["samples"] = {"zeta": "A7:H12", "alpha": "A2:D6", "mid": "E1:E3"}
        cfg["libraries"][0]["excluded_round1_wells"] = {"wells": "A1,H1", "reason": "other cell type"}
        layout = load(cfg)
        self.write(layout, cfg)
        definition = bl.read_run_definition(self.process)
        self.assertEqual(definition["layout"]["excluded_round1_wells"],
                         {"winds": [1, 85], "wells": ["A1", "H1"], "reason": "other cell type"})
        self.assertEqual(tuple(definition), bl.RUN_DEFINITION_KEYS + bl.RUN_DEFINITION_OPTIONAL_KEYS)
        restored = bl.layout_from_run_definition(self.process)
        self.assertEqual(restored.excluded_round1_winds(), frozenset({1, 85}))
        self.assertEqual(restored.excluded_round1_reason, "other cell type")
        self.assertEqual(restored.layout_identity, layout.layout_identity)
        self.assertEqual(restored.kept_round1_winds(), layout.kept_round1_winds())
        self.assertEqual(restored.round1_well_state(85), bl.WELL_STATE_EXCLUDED)
        self.assertEqual(restored.barcode_space(), layout.barcode_space())
        self.assertEqual(restored.to_canonical(), layout.to_canonical())
        # An edited excluded-well list no longer matches the recorded identity.
        path = self.process / "run_definition.json"
        tampered = json.loads(path.read_text())
        tampered["layout"]["excluded_round1_wells"]["winds"] = [1]
        path.write_text(json.dumps(tampered))
        with self.assertRaisesRegex(bl.LayoutError, "recorded identities do not match"):
            bl.layout_from_run_definition(self.process)
        tampered["layout"]["excluded_round1_wells"]["winds"] = [1, 7]  # 7 is in sample zeta
        path.write_text(json.dumps(tampered))
        with self.assertRaisesRegex(bl.LayoutError, "cannot be rebuilt"):
            bl.layout_from_run_definition(self.process)

    def test_round_trip_does_not_need_the_set_files_or_the_config(self):
        cfg = self.config()
        layout = load(cfg)
        self.write(layout, cfg)
        shutil.rmtree(self.sets_dir)
        restored = bl.layout_from_run_definition(self.process, cfg=None)
        self.assertEqual(restored.layout_identity, layout.layout_identity)

    def test_edited_run_definition_is_rejected(self):
        cfg = self.config()
        layout = load(cfg)
        path = Path(self.write(layout, cfg))
        original = json.loads(path.read_text())

        tampered = copy.deepcopy(original)
        tampered["layout"]["samples"]["ctrl"].remove(1)
        path.write_text(json.dumps(tampered))
        with self.assertRaisesRegex(bl.LayoutError, "recorded identities do not match"):
            bl.layout_from_run_definition(self.process)

        tampered = copy.deepcopy(original)
        rows = tampered["layout"]["rounds"]["2"]["sets"][0]["rows"]
        rows[0] = rows[0].replace("\tA1\t", "\tA2\t")
        path.write_text(json.dumps(tampered))
        with self.assertRaisesRegex(bl.LayoutError, "cannot be rebuilt"):
            bl.layout_from_run_definition(self.process)

        tampered = copy.deepcopy(original)
        del tampered["settings_identity"]
        path.write_text(json.dumps(tampered))
        with self.assertRaisesRegex(bl.LayoutError, "lacks settings_identity"):
            bl.read_run_definition(self.process)

        path.write_text(json.dumps(dict(original, schema=2)))
        with self.assertRaisesRegex(bl.LayoutError, "unsupported run definition schema"):
            bl.read_run_definition(self.process)

        # A file that is not JSON names the file and the remedy, not a JSON traceback.
        for damaged in (b"", b"{", b'{"schema": 1, "library": "caf\xc3\xa9"}', b"\x00\x01"):
            with self.subTest(damaged=damaged):
                path.write_bytes(damaged)
                with self.assertRaises(bl.LayoutError) as caught:
                    bl.layout_from_run_definition(self.process)
                self.assertIn(str(path), str(caught.exception))
                self.assertIn("re-run the preprocess stage", str(caught.exception))

    def test_writer_argument_checks(self):
        cfg = self.config()
        layout = load(cfg)
        with self.assertRaisesRegex(bl.LayoutError, "arm must be"):
            self.write(layout, cfg, arm="rna")
        with self.assertRaisesRegex(bl.LayoutError, "exactly the keys"):
            self.write(layout, cfg, detection={"verdict": "ok"})
        with self.assertRaisesRegex(bl.LayoutError, "calibration lacks"):
            self.write(layout, cfg, calibration={"threshold": 5})
        with self.assertRaisesRegex(bl.LayoutError, "FASTQ pair lacks"):
            self.write(layout, cfg, fastq_pairs=[{"r1": "a"}])
        with self.assertRaisesRegex(bl.LayoutError, "DecoderProfile or a mapping"):
            self.write(layout, cfg, decoder_profile="parity")
        self.assertFalse((self.process / "run_definition.json").exists())

    def test_profile_of_the_same_module_under_its_other_import_name(self):
        # Step scripts run as "python scripts/x.py" import pipeline_config under
        # its bare name; this module may have been imported as
        # scripts.pipeline_config. The two DecoderProfile classes are distinct.
        spec = importlib.util.spec_from_file_location(
            "pipeline_config_under_another_name", ROOT / "scripts" / "pipeline_config.py"
        )
        other = importlib.util.module_from_spec(spec)
        sys.modules[spec.name] = other
        self.addCleanup(sys.modules.pop, spec.name, None)
        spec.loader.exec_module(other)
        cfg = self.config()
        profile = other.decoder_profile(cfg, "gex")
        self.assertNotIsInstance(profile, pc.DecoderProfile)
        self.write(load(cfg), cfg, decoder_profile=profile)
        recorded = bl.read_run_definition(self.process)["decoder"]["profile"]
        self.assertEqual(recorded, pc.decoder_profile(cfg, "gex").to_dict())

    def test_barcode_data_csv(self):
        cfg = self.rich_config()
        layout = load(cfg)
        path = bl.write_barcode_data_csv(self.process, layout)
        self.assertEqual(Path(path), self.process / "barcode_data.csv")
        text = Path(path).read_text()
        self.assertTrue(text.startswith("# "))
        self.assertIn(layout.whitelist_identity, text.splitlines()[1])
        table = pd.read_csv(path, comment="#", dtype={"windzp": str})
        self.assertEqual(tuple(table.columns), ("bc_round",) + bl.TABLE_COLUMNS)
        self.assertEqual(tuple(table.columns), bl.BARCODE_DATA_COLUMNS)
        self.assertEqual(len(table), 192 + 192 + 96)
        for rnd in (1, 2, 3):
            part = table[table["bc_round"] == rnd].drop(columns="bc_round").reset_index(drop=True)
            self.assertEqual(part.to_dict("list"), layout.rounds[rnd].table.to_dict("list"))
        self.assertEqual(table.loc[table["bc_round"] == 2, "windzp"].iloc[0], "001")
        self.assertEqual(Path(path).read_bytes(), Path(bl.write_barcode_data_csv(self.process, layout)).read_bytes())

    def test_process_vintage(self):
        with self.assertRaisesRegex(bl.LayoutError, "holds neither"):
            bl.process_vintage(self.process)
        (self.process / "run_proc_def.json").write_text("{}")
        self.assertEqual(bl.process_vintage(self.process), "legacy")
        (self.process / "run_definition.json").write_text("{}")
        with self.assertRaisesRegex(bl.LayoutError, "holds both"):
            bl.process_vintage(self.process)
        (self.process / "run_proc_def.json").unlink()
        self.assertEqual(bl.process_vintage(self.process), "native")
        with self.assertRaises(bl.LayoutError):
            bl.layout_from_run_definition(self.process / "absent")


class LegacyFixtureAbsentTest(unittest.TestCase):
    """The legacy parity table is not tracked; the tests that need it skip with the reason."""

    def run_class(self, case_class, process_dir=None):
        """Run one test class, optionally with ``LEGACY_PROCESS`` pointed elsewhere."""
        result = unittest.TestResult()
        suite = unittest.defaultTestLoader.loadTestsFromTestCase(case_class)
        if process_dir is None:
            suite.run(result)
        else:
            with mock.patch.object(sys.modules[__name__], "LEGACY_PROCESS", process_dir):
                suite.run(result)
        return result

    def run_without_the_table(self, case_class):
        """A fresh checkout: the directory and ``run_proc_def.json`` exist, the table does not."""
        with tempfile.TemporaryDirectory() as temporary:
            stand_in = Path(temporary) / "legacy_process"
            stand_in.mkdir()
            shutil.copy(LEGACY_PROCESS / bl.LEGACY_RUN_DEFINITION_NAME, stand_in)
            return self.run_class(case_class, stand_in)

    def assert_skips_name_the_file(self, result):
        for _, reason in result.skipped:
            self.assertIn(LEGACY_TABLE_RELATIVE, reason)
            self.assertIn("is absent", reason)
            self.assertIn("copying process/barcode_data.csv of any Parse-processed pilot library", reason)

    def test_the_table_is_gitignored(self):
        self.assertIn(LEGACY_TABLE_RELATIVE, GITIGNORE.read_text().splitlines())

    def test_reason_is_none_exactly_when_the_table_exists(self):
        self.assertEqual(legacy_fixture_skip_reason() is None, (LEGACY_PROCESS / LEGACY_TABLE_NAME).is_file())
        with tempfile.TemporaryDirectory() as temporary:
            with mock.patch.object(sys.modules[__name__], "LEGACY_PROCESS", Path(temporary)):
                self.assertIn(LEGACY_TABLE_RELATIVE, legacy_fixture_skip_reason())
                with self.assertRaises(unittest.SkipTest):
                    require_legacy_fixture()

    def test_process_directory_tests_skip_without_the_table(self):
        result = self.run_without_the_table(LegacyProcessDirectoryTest)
        self.assertEqual((result.errors, result.failures), ([], []))
        self.assertGreater(result.testsRun, 0)
        self.assertEqual(len(result.skipped), result.testsRun)
        self.assert_skips_name_the_file(result)

    def test_process_directory_tests_run_with_the_table(self):
        require_legacy_fixture()
        result = self.run_class(LegacyProcessDirectoryTest)
        self.assertEqual((result.errors, result.failures, result.skipped), ([], [], []))
        self.assertGreater(result.testsRun, 0)

    @unittest.skipUnless(STOCK_READY, STOCK_SKIP)
    def test_parity_tests_skip_without_the_table_and_the_translation_test_still_runs(self):
        result = self.run_without_the_table(RealConfigLegacyTranslationTest)
        self.assertEqual((result.errors, result.failures), ([], []))
        self.assertEqual(result.testsRun, 4)
        self.assertEqual(
            sorted(test.id().rsplit(".", 1)[1] for test, _ in result.skipped),
            [
                "test_legacy_parity_cell_keys_and_labels",
                "test_legacy_parity_identity_and_barcode_maps",
                "test_native_round_trip_of_the_translated_layout_keeps_parity",
            ],
        )
        self.assert_skips_name_the_file(result)


class LegacyProcessDirectoryTest(unittest.TestCase):
    """A Parse-made process directory read without any set file."""

    def setUp(self):
        require_legacy_fixture()

    def test_layout_from_the_pilot_fixture(self):
        self.assertEqual(bl.process_vintage(LEGACY_PROCESS), "legacy")
        layout = bl.layout_from_run_definition(LEGACY_PROCESS)
        self.assertTrue(layout.legacy)
        self.assertIsNone(layout.layout_identity)
        self.assertRegex(layout.whitelist_identity, r"^[0-9a-f]{64}$")
        self.assertEqual(layout.library, "C1")
        self.assertEqual(layout.read_structure.name, "v3")
        self.assertEqual(
            [layout.rounds[r].set_ids for r in (1, 2, 3)],
            [("legacy:n141_R1_v3_8",), ("legacy:v1",), ("legacy:R3_v3",)],
        )
        self.assertEqual([len(layout.rounds[r].table) for r in (1, 2, 3)], [96, 96, 96])
        self.assertEqual([layout.rounds[r].n_wells for r in (1, 2, 3)], [48, 96, 96])
        self.assertEqual([layout.rounds[r].width for r in (1, 2, 3)], [2, 2, 2])
        self.assertEqual(list(layout.samples), ["Control"])
        self.assertEqual(layout.allowed_round1_winds(), frozenset(range(1, 25)))
        self.assertEqual(layout.round1_denominator(), 48)
        self.assertEqual(layout.sample_for_round1_wind(24), "Control")
        self.assertIsNone(layout.sample_for_round1_wind(25))
        self.assertFalse(layout.restrict_to_declared_wells)

    def test_table_matches_the_parse_file_row_for_row(self):
        layout = bl.layout_from_run_definition(LEGACY_PROCESS)
        source = pd.read_csv(LEGACY_PROCESS / "barcode_data.csv", comment="#")
        for rnd in (1, 2, 3):
            expected = source[source["bc_round"] == rnd]
            got = layout.rounds[rnd].table
            for column in ("sequence", "bci", "wind", "well", "stype", "uid"):
                self.assertEqual(list(got[column]), list(expected[column]), (rnd, column))
            self.assertEqual(list(got["windzp"]), [f"{w:02d}" for w in expected["wind"]])
            self.assertEqual(list(got["well_label"]), list(expected["well"]))

    def test_sample_name_comes_from_the_config_when_given(self):
        cfg = {
            "splitpipe": {"kit": "WT", "chemistry": "v3", "sample_wells": "A1-B12"},
            "libraries": [
                {"sublibrary_name": "C1", "gex_prefix": "g", "grna_prefix": "r", "sample_name": "Renamed"}
            ],
        }
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", pc.LegacyConfigWarning)
            layout = bl.layout_from_run_definition(LEGACY_PROCESS, cfg)
        self.assertEqual(list(layout.samples), ["Renamed"])
        other = copy.deepcopy(cfg)
        other["libraries"][0]["sublibrary_name"] = "Z9"
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", pc.LegacyConfigWarning)
            self.assertEqual(list(bl.layout_from_run_definition(LEGACY_PROCESS, other).samples), ["Control"])

    def test_legacy_layout_cannot_be_written_as_a_native_run_definition(self):
        layout = bl.layout_from_run_definition(LEGACY_PROCESS)
        with tempfile.TemporaryDirectory() as temporary, self.assertRaisesRegex(
            bl.LayoutError, "Parse-made process directory"
        ):
            bl.write_run_definition(
                temporary, layout, pipeline_version="3", arm="gex", decoder_profile={},
                calibration=FakeCalibration(), genome_dir="g", reference_identity="r",
                fastq_pairs=[], fastq_identity="f", chunk_pairs=1, detection=DETECTION,
                settings_identity="s",
            )

    def test_inconsistent_wind_column_is_rejected(self):
        with tempfile.TemporaryDirectory() as temporary:
            process = Path(temporary) / "gex_C1" / "process"
            shutil.copytree(LEGACY_PROCESS, process)
            path = process / "barcode_data.csv"
            path.write_text(path.read_text().replace(",A2,1,R,2,1\n", ",A2,1,R,3,1\n"))
            with self.assertRaisesRegex(bl.LayoutError, "not its row-major index"):
                bl.layout_from_run_definition(process)

    def test_damaged_legacy_files_name_the_file(self):
        with tempfile.TemporaryDirectory() as temporary:
            process = Path(temporary) / "gex_C1" / "process"
            shutil.copytree(LEGACY_PROCESS, process)
            table = process / "barcode_data.csv"
            run = process / "run_proc_def.json"
            table_text = table.read_text()
            run_text = run.read_text()
            definition = json.loads(run_text)
            last_row = table_text.rstrip("\n").rsplit("\n", 1)[1]
            cases = [
                # A copy cut off inside its last row.
                (table, table_text.rstrip("\n")[: -len(last_row) + 3], "fewer fields than the header"),
                (table, table_text.replace("# Round 1", "# R\u00f6und 1", 1), "not ASCII"),
                (run, "", "not readable as JSON"),
                (run, run_text[: len(run_text) // 2], "not readable as JSON"),
                (run, json.dumps(dict(definition, run=None)), "cannot read"),
                (run, json.dumps(dict(definition, sample={"samples": ["Control"]})), "cannot read"),
            ]
            for path, damaged, fragment in cases:
                with self.subTest(file=path.name, fragment=fragment):
                    table.write_text(table_text)
                    run.write_text(run_text)
                    path.write_text(damaged, encoding="utf-8")
                    with self.assertRaises(bl.LayoutError) as caught:
                        bl.layout_from_run_definition(process)
                    self.assertIn(str(path), str(caught.exception))
                    self.assertIn(fragment, str(caught.exception))


@unittest.skipUnless(STOCK_READY, STOCK_SKIP)
@unittest.skipUnless(STOCK_READY, STOCK_SKIP)
class LegacyExcludedWellsLayoutTest(unittest.TestCase):
    """Excluded wells in a kit-style config (DESIGN.md 18.1, B2C 3.5)."""

    REASON = "other cell type"

    def config(self, **excluded):
        cfg = {
            "splitpipe": {"kit": "WT", "chemistry": "v3", "sample_wells": "A1-B12"},
            "libraries": [
                {"sublibrary_name": "C1", "gex_prefix": "g1", "grna_prefix": "r1",
                 "sample_name": "Control", "loaded_cells": 16250},
                {"sublibrary_name": "T1", "gex_prefix": "g2", "grna_prefix": "r2",
                 "sample_name": "Treatment", "loaded_cells": 18750},
            ],
        }
        for entry in cfg["libraries"]:
            wells = excluded.get(entry["sublibrary_name"])
            if wells is not None:
                entry["excluded_round1_wells"] = {"wells": wells, "reason": self.REASON}
        return cfg

    def layouts(self, cfg):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", pc.LegacyConfigWarning)
            return {name: bl.load_layout(cfg, None, name, quiet=True)
                    for name in pc.library_names(cfg)}

    def test_kept_and_excluded_winds_per_library(self):
        plain = self.layouts(self.config())
        declared = self.layouts(self.config(C1="A1"))
        c1, t1 = declared["C1"], declared["T1"]
        self.assertEqual(c1.excluded_round1_winds(), frozenset({1}))
        self.assertEqual(c1.excluded_round1_reason, self.REASON)
        self.assertEqual(c1.allowed_round1_winds(), frozenset(range(2, 25)))
        self.assertEqual(c1.kept_round1_winds(), frozenset(range(1, 25)))
        self.assertIsNone(c1.sample_for_round1_wind(1))
        self.assertEqual(c1.round1_well_state(1), bl.WELL_STATE_EXCLUDED)
        self.assertEqual(c1.round1_well_state(25), bl.WELL_STATE_UNDECLARED)
        # The same well is a sample well of the other library.
        self.assertEqual(t1.sample_for_round1_wind(1), "Treatment")
        self.assertEqual(t1.excluded_round1_winds(), frozenset())
        self.assertEqual(t1.allowed_round1_winds(), plain["T1"].allowed_round1_winds())
        self.assertEqual(t1.layout_identity, plain["T1"].layout_identity)
        self.assertNotEqual(c1.layout_identity, plain["C1"].layout_identity)
        self.assertEqual(c1.whitelist_identity, plain["C1"].whitelist_identity)
        self.assertEqual(plain["C1"].kept_round1_winds(), frozenset(range(1, 25)))

    def test_barcode_space_ignores_excluded_wells(self):
        plain = self.layouts(self.config())["C1"]
        declared = self.layouts(self.config(C1="A1:A3"))["C1"]
        self.assertEqual(plain.barcode_space(), 24 * 96 * 96)
        self.assertEqual(declared.barcode_space(), 21 * 96 * 96)

    def test_loaded_cells_bound_is_unchanged_by_the_declaration(self):
        from scripts import gex_cell_calling as gcc
        bounds = []
        for cfg in (self.config(), self.config(C1="A1")):
            layout = self.layouts(cfg)["C1"]
            loaded = pc.loaded_cells(cfg, "C1")
            (sample,) = layout.samples
            bounds.append(gcc.sample_bounds(
                loaded_cells=loaded, sample_wells=len(layout.samples[sample]),
                round1_wells=layout.round1_denominator(),
                all_sample_wells=len(layout.allowed_round1_winds())))
        # L counts the cells loaded into the sample wells, so one sample's bound is L.
        self.assertEqual([b.max_cells for b in bounds], [16250, 16250])
        self.assertEqual({b.max_cells_source for b in bounds}, {"loaded_cells"})

    def test_errors(self):
        with self.assertRaises(pc.ConfigError) as caught:
            self.layouts(self.config(C1="A1:B12"))
        self.assertIn("libraries[0].excluded_round1_wells", str(caught.exception))
        self.assertIn("excludes every well", str(caught.exception))
        # A well the Round-1 set has no barcode for is refused by load_layout.
        with self.assertRaises(pc.ConfigError) as caught:
            self.layouts(self.config(C1="H12"))
        self.assertIn("libraries[C1].excluded_round1_wells", str(caught.exception))

    def test_native_config_keeps_the_overlap_rule(self):
        cfg = self.config()
        cfg.pop("splitpipe")
        cfg["barcode_layout"] = {
            "schema": 1, "read_structure": "v3",
            "round1": {"sets": ["parse-n141_R1_v3_8"]}, "round2": {"sets": ["parse-v1"]},
            "round3": {"sets": ["parse-R3_v3"]}, "samples": {"Control": "A1:B12"},
        }
        for entry in cfg["libraries"]:
            entry.pop("sample_name")
        cfg["libraries"].pop()
        cfg["libraries"][0]["excluded_round1_wells"] = {"wells": "A1", "reason": self.REASON}
        with self.assertRaises(pc.ConfigError) as caught:
            self.layouts(cfg)
        self.assertIn("a well may not be both", str(caught.exception))


@unittest.skipUnless(STOCK_READY, STOCK_SKIP)
class LegacyWrongKitMessageTest(unittest.TestCase):
    """A kit-style config whose kit lacks the declared wells names the kit-style
    keys (ops:autodetect, OPS case E1: kit WT instead of WT_mega, wells A1-H12)."""

    def config(self, kit):
        return {
            "splitpipe": {"kit": kit, "chemistry": "v3", "sample_wells": "A1-H12"},
            "libraries": [{"sublibrary_name": "sub2", "gex_prefix": "g2", "grna_prefix": "r2",
                           "sample_name": "Control", "loaded_cells": 80000}],
        }

    def load(self, cfg):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", pc.LegacyConfigWarning)
            return bl.load_layout(cfg, None, "sub2", quiet=True)

    def test_wrong_kit_names_splitpipe_kit_and_sample_wells(self):
        with self.assertRaises(pc.ConfigError) as caught:
            self.load(self.config("WT"))
        message = str(caught.exception)
        # The kit-style keys come first: the translated well list can be long.
        self.assertTrue(message.startswith(
            "kit-style config: check splitpipe.kit and splitpipe.sample_wells"), message[:200])
        self.assertIn("has no barcode for: p1.E1", message)
        self.assertIn("splitpipe.kit 'WT'", message)
        self.assertIn("splitpipe.sample_wells 'A1-H12'", message)
        self.assertIn("parse-n141_R1_v3_8 (48 wells)", message)

    def test_right_kit_loads(self):
        if not (STOCK_DIR / "parse-n302_R1_v3_8.tsv").exists():
            self.skipTest(STOCK_SKIP)
        layout = self.load(self.config("WT_mega"))
        self.assertEqual(len(layout.allowed_round1_winds()), 96)

    def test_native_form_message_is_unchanged(self):
        cfg = {
            "barcode_layout": {"schema": 1, "read_structure": "v3",
                               "round1": {"sets": ["parse-n141_R1_v3_8"]},
                               "round2": {"sets": ["parse-v1"]}, "round3": {"sets": ["parse-R3_v3"]},
                               "samples": {"Control": "A1-H12"}},
            "libraries": [{"sublibrary_name": "sub2", "gex_prefix": "g2", "grna_prefix": "r2"}],
        }
        with self.assertRaises(pc.ConfigError) as caught:
            self.load(cfg)
        self.assertIn("has no barcode for: p1.E1", str(caught.exception))
        self.assertNotIn("splitpipe", str(caught.exception))


class RealConfigLegacyTranslationTest(unittest.TestCase):
    """The repository's config.yaml (legacy keys) and the pilot process directory.

    The live config declares the pilot's excluded wells (A1 in C1/C2, B1 in
    T1/T2; DESIGN.md section 18.1), so it has 23 sample wells per library. The
    24-well parity with the Parse-made process directory is checked on a config
    built here from it: the same kit and wells, no excluded wells.
    """

    PILOT_EXCLUDED = {"C1": "A1", "C2": "A1", "T1": "B1", "T2": "B1"}

    @classmethod
    def setUpClass(cls):
        with REAL_CONFIG.open() as handle:
            cls.raw = yaml.safe_load(handle)
        cls.before = copy.deepcopy(cls.raw)
        parity_raw = copy.deepcopy(cls.raw)
        for entry in parity_raw["libraries"]:
            entry.pop("excluded_round1_wells", None)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", pc.LegacyConfigWarning)
            cls.cfg = pc.load_config(REAL_CONFIG)
            cls.layouts = {
                name: bl.load_layout(cls.cfg, str(REAL_CONFIG), name, quiet=True)
                for name in pc.library_names(cls.cfg)
            }
            pc.validate_blocks(parity_raw)
            cls.parity_cfg = parity_raw
            cls.parity_layouts = {
                name: bl.load_layout(parity_raw, str(REAL_CONFIG), name, quiet=True)
                for name in pc.library_names(parity_raw)
            }
            # Absent on a fresh checkout; the parity tests then skip, the translation test runs.
            cls.legacy = None
            if legacy_fixture_skip_reason() is None:
                cls.legacy = bl.layout_from_run_definition(LEGACY_PROCESS, cls.parity_cfg)

    def test_real_config_translates_to_a_layout(self):
        self.assertEqual(self.raw, self.before)  # the user's config object is not modified
        self.assertNotIn("barcode_layout", self.cfg)
        self.assertEqual(list(self.layouts), ["C1", "C2", "T1", "T2"])
        layout = self.layouts["C1"]
        self.assertFalse(layout.legacy)
        self.assertEqual(layout.read_structure.name, "v3")
        self.assertEqual(
            [layout.rounds[r].set_ids for r in (1, 2, 3)],
            [("parse-n141_R1_v3_8",), ("parse-v1",), ("parse-R3_v3",)],
        )
        self.assertEqual([len(layout.rounds[r].table) for r in (1, 2, 3)], [96, 96, 96])
        self.assertEqual([layout.rounds[r].n_wells for r in (1, 2, 3)], [48, 96, 96])
        self.assertEqual(list(layout.samples), ["Control"])
        for name, current in self.layouts.items():
            with self.subTest(library=name):
                excluded = current.excluded_round1_winds()
                self.assertEqual(
                    [current.well_label(1, wind) for wind in sorted(excluded)],
                    [self.PILOT_EXCLUDED[name]],
                )
                self.assertEqual(len(current.allowed_round1_winds()), 23)
                self.assertFalse(current.allowed_round1_winds() & excluded)
                self.assertEqual(current.kept_round1_winds(), frozenset(range(1, 25)))
                for wind in excluded:
                    self.assertIsNone(current.sample_for_round1_wind(wind))
                    self.assertEqual(current.round1_well_state(wind), bl.WELL_STATE_EXCLUDED)
                # Parse's whitelist rule for legacy kits, less the excluded well.
                self.assertEqual(current.round1_denominator(), 47)
                self.assertEqual(current.barcode_space(), 23 * 96 * 96)
        self.assertRegex(layout.layout_identity, r"^[0-9a-f]{64}$")
        self.assertEqual(list(self.layouts["T1"].samples), ["Treatment"])
        self.assertEqual(self.layouts["T1"].whitelist_identity, layout.whitelist_identity)
        self.assertNotEqual(self.layouts["T1"].layout_identity, layout.layout_identity)
        self.assertEqual(self.layouts["C2"].layout_identity, layout.layout_identity)
        # The same kit and wells without the declaration: the Parse-era 24 wells.
        parity = self.parity_layouts["C1"]
        self.assertEqual(parity.allowed_round1_winds(), frozenset(range(1, 25)))
        self.assertEqual(parity.excluded_round1_winds(), frozenset())
        self.assertEqual(parity.round1_denominator(), 48)
        self.assertEqual(parity.whitelist_identity, layout.whitelist_identity)
        self.assertNotEqual(parity.layout_identity, layout.layout_identity)

    def test_legacy_parity_identity_and_barcode_maps(self):
        require_legacy_fixture()
        translated = self.parity_layouts["C1"]
        self.assertEqual(self.legacy.whitelist_identity, translated.whitelist_identity)
        self.assertEqual(self.legacy.read_structure, translated.read_structure)
        for rnd in (1, 2, 3):
            with self.subTest(round=rnd):
                from_process = {
                    seq: (row.wind, row.bci, row.stype)
                    for seq, row in self.legacy.rounds[rnd].by_sequence.items()
                }
                from_config = {
                    seq: (row.wind, row.bci, row.stype)
                    for seq, row in translated.rounds[rnd].by_sequence.items()
                }
                self.assertEqual(len(from_process), 96)
                self.assertEqual(from_process, from_config)
        self.assertEqual(self.legacy.allowed_round1_winds(), translated.allowed_round1_winds())
        self.assertEqual(self.legacy.samples, translated.samples)
        self.assertEqual(self.legacy.round1_denominator(), translated.round1_denominator())

    def test_legacy_parity_cell_keys_and_labels(self):
        require_legacy_fixture()
        translated = self.parity_layouts["C1"]
        for rnd in (1, 2, 3):
            self.assertEqual(self.legacy.rounds[rnd].width, translated.rounds[rnd].width)
            for wind in sorted(translated.rounds[rnd].label_by_wind):
                self.assertEqual(self.legacy.windzp(rnd, wind), translated.windzp(rnd, wind))
                self.assertEqual(self.legacy.well_label(rnd, wind), translated.well_label(rnd, wind))
            self.assertEqual(
                {s: r.windzp for s, r in self.legacy.rounds[rnd].by_sequence.items()},
                {s: r.windzp for s, r in translated.rounds[rnd].by_sequence.items()},
            )
        for triple in ((1, 1, 1), (1, 87, 12), (24, 96, 96), (48, 9, 10)):
            key = translated.cell_key(*triple)
            self.assertEqual(self.legacy.cell_key(*triple), key)
            self.assertEqual(self.legacy.parse_cell_key(key), triple)
        self.assertEqual(translated.cell_key(1, 87, 12), "01_87_12")

    def test_native_round_trip_of_the_translated_layout_keeps_parity(self):
        require_legacy_fixture()
        translated = self.parity_layouts["C1"]
        with tempfile.TemporaryDirectory() as temporary:
            bl.write_run_definition(
                temporary, translated, pipeline_version="3.0.0", arm="gex",
                decoder_profile=pc.decoder_profile(self.parity_cfg, "gex"), calibration=FakeCalibration(),
                genome_dir=self.parity_cfg["paths"]["genome_dir"], reference_identity="r" * 64,
                fastq_pairs=[("a_R1.fastq.gz", "a_R2.fastq.gz")], fastq_identity="f" * 64,
                chunk_pairs=1_000_000, detection=DETECTION, settings_identity="s" * 64,
            )
            restored = bl.layout_from_run_definition(temporary)
        self.assertEqual(restored.whitelist_identity, self.legacy.whitelist_identity)
        self.assertEqual(restored.round1_denominator(), 48)


if __name__ == "__main__":
    unittest.main()
