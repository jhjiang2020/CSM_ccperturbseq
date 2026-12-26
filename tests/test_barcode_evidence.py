"""Tests of scripts/barcode_evidence.py (B2C section 5).

Hand-built barcode sets on a real layout (tracked custom barcode sets):
every class definition and the precedence between classes, excluded wells,
the top-construct tie-break, matchable cells without a detected guide, the
chance expectations against a direct (brute-force) computation, the two label
warnings and the rule-disagreement warning, and the table file.
"""

import gzip
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from scripts import barcode_evidence as be
from scripts import barcode_layout as bl

try:
    from tests.test_gex_run_context import layout_config
except ImportError:
    from test_gex_run_context import layout_config


ROOT = Path(__file__).resolve().parents[1]
OPTIONS = {"max_guide_not_called_fraction": 0.25, "max_copy_fraction": 0.20}


def make_layout():
    # Samples ctrl = A1:A6 (winds 1-6), drug = A7:A12 (7-12); B1 (wind 13) excluded.
    config = layout_config(ROOT / "unused", libraries=("C1", "C2"), excluded="B1")
    return bl.load_layout(config, None, "C1", quiet=True)


class Scenario:
    """The barcodes of sublibrary C1 and the matchable cells of C2."""

    def __init__(self):
        self.layout = make_layout()
        key = self.layout.cell_key
        self.keys = {
            "X": key(1, 10, 10), "Y": key(2, 20, 20), "Z": key(3, 30, 30), "E": key(5, 50, 50),
            "A": key(4, 40, 40), "B": key(1, 10, 11), "C": key(1, 11, 10), "D": key(2, 20, 21),
            "F": key(2, 20, 22), "N1": key(6, 60, 60), "N2": key(6, 60, 61), "M1": key(7, 70, 70),
            "M2": key(7, 70, 71), "Xex": key(13, 40, 40), "Xbg": key(13, 11, 11),
        }
        k = self.keys
        tscp = {"X": 500, "Y": 400, "Z": 300, "E": 200, "A": 20, "B": 15, "C": 10, "D": 12, "F": 8,
                "N1": 50, "N2": 49, "M1": 51, "M2": 50, "Xbg": 80}
        self.counts = pd.Series({k[name]: value for name, value in tscp.items()}, dtype="int64")
        rows = [("X", "P1", 3, 2), ("X", "P1", 2, 1), ("X", "", 4, 4), ("Y", "P2", 2, 0),
                ("Z", "P4", 3, 1), ("Z", "P3", 3, 1), ("E", "P1", 6, 6), ("A", "P5", 4, 4),
                ("B", "P1", 3, 0), ("C", "P1", 2, 2), ("D", "P9", 5, 5), ("F", "P2", 1, 1),
                ("Xex", "P5", 2, 2)]
        self.ledger = pd.DataFrame([(k[n], pair, umi, r2) for n, pair, umi, r2 in rows],
                                   columns=["key", "pair_id", "umi_count", "umi_count_r2"])
        self.detected = {k[name]: 1 for name in ("X", "E", "A", "B", "C", "D", "F", "Xex")}
        self.called = {k[name] for name in ("X", "Y", "Z", "E")}
        self.thresholds = {"ctrl": 100, "drug": 101}
        self.other = be.SublibraryCells(
            sublibrary="C2", n_called=4, barcode_space=10_000,
            matchable={(4, 40, 40): "P5", (1, 10, 11): "P1", (5, 50, 50): "P1", (13, 40, 40): "P5",
                       (9, 9, 9): "P7"})

    def run(self, **changes):
        arguments = dict(sublibrary="C1", layout=self.layout, counts=self.counts, ledger=self.ledger,
                         detected=self.detected, called=self.called, thresholds=self.thresholds,
                         input_min_tscp=1, others={"C2": self.other}, comparison_set=["C1", "C2"])
        arguments.update(changes)
        return be.classify_sublibrary(**arguments)

    def row(self, result, name):
        table = result.table.set_index("bc_wells")
        return table.loc[self.keys[name]]


class ClassTests(unittest.TestCase):
    def setUp(self):
        self.s = Scenario()
        self.result = self.s.run()

    def cls(self, name):
        return self.s.row(self.result, name)["barcode_class"]

    def test_every_class_and_its_definition(self):
        expected = {"X": "cell", "Y": "cell", "Z": "cell", "E": "cell", "A": "copy_other_sublibrary",
                    "B": "copy_other_sublibrary", "C": "neighbour_one_round", "D": "guide_detected_not_called",
                    "F": "neighbour_one_round", "N1": "near_threshold", "N2": "background",
                    "M1": "near_threshold", "M2": "background", "Xex": "copy_other_sublibrary",
                    "Xbg": "background"}
        for name, cls in expected.items():
            with self.subTest(barcode=name):
                self.assertEqual(self.cls(name), cls)
        self.assertEqual(len(self.result.table), len(expected))
        self.assertEqual(list(self.result.table.columns), be.TABLE_COLUMNS)

    def test_precedence(self):
        # Called beats copy: E is a matchable cell of C2 with the same construct.
        self.assertEqual(self.cls("E"), "cell")
        # Copy beats neighbour: B differs from cell X in Round 3 with the same construct.
        self.assertEqual(self.cls("B"), "copy_other_sublibrary")
        self.assertEqual(self.s.row(self.result, "B")["copy_sublibraries"], "C2")
        # A detected guide beats near_threshold: D (12 transcripts) is a guide label.
        lowered = dict(self.s.thresholds, ctrl=20)
        result = self.s.run(thresholds=lowered)
        self.assertEqual(self.s.row(result, "D")["barcode_class"], "guide_detected_not_called")
        self.assertEqual(self.s.row(result, "C")["barcode_class"], "neighbour_one_round")
        self.assertEqual(self.s.row(result, "A")["barcode_class"], "copy_other_sublibrary")

    def test_neighbour_rounds_and_construct_must_match(self):
        self.assertEqual(self.s.row(self.result, "C")["neighbour_rounds"], "2")
        self.assertEqual(self.s.row(self.result, "F")["neighbour_rounds"], "3")
        # D's one-round neighbour Y carries P2, not P9.
        self.assertEqual(self.s.row(self.result, "D")["neighbour_rounds"], "")
        self.assertEqual(self.result.summary["neighbours_by_round"], {"1": 0, "2": 1, "3": 1})

    def test_matchable_cells_need_no_detected_guide(self):
        self.assertNotIn(self.s.keys["Y"], self.s.detected)
        self.assertEqual(self.cls("F"), "neighbour_one_round")
        # Without UMIs on a construct Y is not matchable.
        ledger = self.s.ledger.copy()
        ledger.loc[ledger["key"] == self.s.keys["Y"], "pair_id"] = ""
        self.assertEqual(self.s.row(self.s.run(ledger=ledger), "F")["barcode_class"],
                         "guide_detected_not_called")

    def test_near_threshold_band(self):
        # 2 * 50 >= 100 and 2 * 49 < 100; odd threshold 101: 2 * 51 >= 101, 2 * 50 < 101.
        self.assertEqual(self.cls("N1"), "near_threshold")
        self.assertEqual(self.cls("N2"), "background")
        self.assertEqual(self.cls("M1"), "near_threshold")
        self.assertEqual(self.cls("M2"), "background")
        # A failed call has no threshold: no near_threshold label in that sample.
        result = self.s.run(thresholds={"ctrl": None, "drug": 101})
        self.assertEqual(self.s.row(result, "N1")["barcode_class"], "background")
        self.assertTrue(pd.isna(self.s.row(result, "N1")["threshold"]))

    def test_top_construct_tie_break_and_share(self):
        z = self.s.row(self.result, "Z")
        self.assertEqual((z["top_construct"], z["top_construct_umis"]), ("P3", 3))
        self.assertAlmostEqual(z["top_construct_share"], 0.5)
        x = self.s.row(self.result, "X")
        # Groups with no construct count as guide UMIs but never as a construct.
        self.assertEqual((x["guide_umis"], x["guide_umis_r2"], x["top_construct"], x["top_construct_umis"]),
                         (9, 7, "P1", 5))
        tops = be.top_constructs(pd.DataFrame({"key": ["k", "k", "k"], "pair_id": ["b", "a", "c"],
                                               "umi_count": [2, 2, 1]}))
        self.assertEqual(tops.loc["k", "top_construct"], "a")

    def test_rank_and_threshold_per_sample(self):
        table = self.result.table.set_index("bc_wells")
        ranks = {name: table.loc[self.s.keys[name], "rank"] for name in ("X", "Y", "Z", "E", "A")}
        # ctrl population: X 500, Y 400, Z 300, E 200, N1 50, N2 49, A 20, ...
        self.assertEqual(ranks, {"X": 1, "Y": 2, "Z": 3, "E": 4, "A": 7})
        self.assertEqual(table.loc[self.s.keys["M1"], "rank"], 1)
        self.assertEqual(table.loc[self.s.keys["M1"], "threshold"], 101)
        # Below input_min_tscp a barcode has no rank.
        result = self.s.run(input_min_tscp=60)
        self.assertTrue(pd.isna(self.s.row(result, "N1")["rank"]))

    def test_excluded_wells(self):
        xex = self.s.row(self.result, "Xex")
        self.assertEqual((xex["round1_well_state"], xex["sample"], xex["bc1_well"]), ("excluded", "", "B1"))
        self.assertFalse(bool(xex["called"]))
        self.assertTrue(pd.isna(xex["rank"]) and pd.isna(xex["threshold"]))
        xbg = self.s.row(self.result, "Xbg")
        self.assertEqual(xbg["barcode_class"], "background")  # no sample, so never near_threshold
        # An excluded well is never called.
        with self.assertRaisesRegex(be.EvidenceError, "excluded wells are never called"):
            self.s.run(called=self.s.called | {self.s.keys["Xbg"]})
        # Excluded-well barcodes are counted apart and left out of the warning numerators.
        outside = self.result.summary["class_counts_outside_sample_wells"]
        self.assertEqual(outside["copy_other_sublibrary"], 1)
        self.assertEqual(self.result.summary["copy_fraction"], (3 - 1) / 4)
        self.assertEqual(self.result.summary["guide_not_called_fraction"], 1 / 4)

    def test_inconsistent_inputs_stop(self):
        with self.assertRaisesRegex(be.EvidenceError, "no transcript count"):
            self.s.run(called=self.s.called | {self.s.layout.cell_key(3, 3, 3)})
        with self.assertRaisesRegex(be.EvidenceError, "no cell-calling record for sample"):
            self.s.run(thresholds={"ctrl": 100})
        ledger = pd.concat([self.s.ledger, pd.DataFrame([{"key": "01_02", "pair_id": "", "umi_count": 1,
                                                           "umi_count_r2": 0}])])
        with self.assertRaisesRegex(be.EvidenceError, "C1"):
            self.s.run(ledger=ledger)

    def test_called_is_an_input_never_an_output(self):
        table = self.result.table
        self.assertEqual(set(table.loc[table["called"], "bc_wells"]), self.s.called)
        self.assertEqual(set(table.loc[table["barcode_class"] == "cell", "bc_wells"]), self.s.called)


class ChanceTests(unittest.TestCase):
    """The chance formulas of B2C 5 against a direct computation."""

    def test_copy_and_neighbour_chance(self):
        s = Scenario()
        result = s.run()
        table = result.table.set_index("bc_wells")
        own = {}
        for key in s.called:
            top = table.loc[key, "top_construct"]
            if top:
                own[tuple(s.layout.parse_cell_key(key))] = top
        own_freq = {c: sum(1 for v in own.values() if v == c) / len(own) for c in set(own.values())}
        other_freq = {c: sum(1 for v in s.other.matchable.values() if v == c) / len(s.other.matchable)
                      for c in set(s.other.matchable.values())}
        candidates = table.loc[(~table["called"]) & (table["n_guides_detected"] > 0)]
        copy = sum(s.other.n_called / s.other.barcode_space * other_freq.get(top, 0.0)
                   for top in candidates["top_construct"])
        neighbour, by_round = 0.0, {1: 0.0, 2: 0.0, 3: 0.0}
        for key, row in candidates.iterrows():
            if row["barcode_class"] == "copy_other_sublibrary":
                continue
            winds = tuple(s.layout.parse_cell_key(key))
            p = own_freq.get(row["top_construct"], 0.0)
            per_round = {}
            for rnd in (1, 2, 3):
                per_round[rnd] = sum(1 for cell in own if cell[rnd - 1] != winds[rnd - 1]
                                     and all(cell[r - 1] == winds[r - 1] for r in (1, 2, 3) if r != rnd))
                by_round[rnd] += 1 - (1 - p) ** per_round[rnd]
            neighbour += 1 - (1 - p) ** sum(per_round.values())
        chance = result.summary["chance"]
        self.assertGreater(copy, 0)
        self.assertGreater(neighbour, 0)
        self.assertAlmostEqual(chance["copy_other_sublibrary"], copy, places=12)
        self.assertAlmostEqual(chance["neighbour_one_round"], neighbour, places=12)
        for rnd in (1, 2, 3):
            self.assertAlmostEqual(chance["neighbour_by_round"][str(rnd)], by_round[rnd], places=12)
        # Spot value: candidate C (P1) has 1 matchable neighbour (X, Round 2); p = 2/4.
        self.assertAlmostEqual(be.chance_neighbour(0.5, 1), 0.5)
        self.assertEqual(be.chance_neighbour(0.0, 9), 0.0)

    def test_copy_chance_counts_every_candidate(self):
        # The copy chance is summed over all candidates, copies included; with no
        # other sublibrary it is zero and nothing is a copy.
        s = Scenario()
        alone = s.run(others={}, comparison_set=["C1"])
        self.assertEqual(alone.summary["chance"]["copy_other_sublibrary"], 0.0)
        self.assertEqual(alone.summary["class_counts"]["copy_other_sublibrary"], 0)
        self.assertEqual(s.row(alone, "B")["barcode_class"], "neighbour_one_round")
        self.assertEqual(s.row(alone, "A")["barcode_class"], "guide_detected_not_called")


class WarningTests(unittest.TestCase):
    def test_label_warnings_use_called_cells_and_strict_levels(self):
        result = Scenario().run()
        warnings = be.evidence_warnings(result.summary, OPTIONS)
        self.assertEqual([w["check"] for w in warnings], ["auto_detect.max_copy_fraction"])
        self.assertAlmostEqual(warnings[0]["observed"], 0.5)
        self.assertIn("C1", warnings[0]["message"])
        relaxed = be.evidence_warnings(result.summary, {"max_guide_not_called_fraction": 0.2,
                                                        "max_copy_fraction": 0.6})
        self.assertEqual([w["check"] for w in relaxed], ["auto_detect.max_guide_not_called_fraction"])
        empty = dict(result.summary, guide_not_called_fraction=None, copy_fraction=None)
        self.assertEqual(be.evidence_warnings(empty, OPTIONS), [])

    def test_message_prints_a_ratio_per_called_cell(self):
        """DESIGN 18.5 item 7: OPS printed '12.623 of called cells' for a ratio per called
        cell; the message names the labelled barcodes, the called cells and the ratio."""
        summary = {"sublibrary": "sub1", "n_called": 1000,
                   "class_counts": {"guide_detected_not_called": 12_700},
                   "class_counts_outside_sample_wells": {"guide_detected_not_called": 77},
                   "guide_not_called_fraction": 12.623, "copy_fraction": 0.0}
        warning = be.evidence_warnings(summary, OPTIONS)[0]
        self.assertEqual(warning["check"], "auto_detect.max_guide_not_called_fraction")
        self.assertEqual(warning["observed"], 12.623)
        self.assertIn("12,623 barcodes labelled guide_detected_not_called", warning["message"])
        self.assertIn("against 1,000 called cells, 12.623 per called cell", warning["message"])
        self.assertNotIn("of called cells", warning["message"])

    def test_rule_disagreement(self):
        records = [
            {"sublibrary": "C1", "sample": "ctrl", "comparison_rules": {
                "inflection": {"relative_difference_from_knee": 0.02},
                "order_of_magnitude": {"relative_difference_from_knee": -0.2}}},
            {"sublibrary": "C1", "sample": "drug", "comparison_rules": {
                "inflection": {"relative_difference_from_knee": None},
                "order_of_magnitude": {"relative_difference_from_knee": 0.15}}},
        ]
        found = be.rule_disagreement_warnings(records, 0.15)
        self.assertEqual([(w["sample"], w["observed"]) for w in found], [("ctrl", -0.2)])
        self.assertEqual(found[0]["check"], "auto_detect.cell_rule_disagreement")


class TableFileTests(unittest.TestCase):
    def test_write_is_deterministic_and_reads_back(self):
        result = Scenario().run()
        with tempfile.TemporaryDirectory() as tmp:
            first, second = Path(tmp) / "a" / "C1.tsv.gz", Path(tmp) / "b" / "C1.tsv.gz"
            be.write_table(first, result)
            be.write_table(second, result)
            self.assertEqual(first.read_bytes(), second.read_bytes())
            with gzip.open(first, "rt") as handle:
                head = [next(handle) for _ in range(3)]
            self.assertEqual(head[0].strip(), f"# {be.TABLE_FORMAT}")
            table, header = be.read_table(first)
            self.assertEqual(header["comparison_set"], "C1,C2")
            self.assertEqual(header["sublibrary"], "C1")
            self.assertEqual(table["bc_wells"].tolist(), result.table["bc_wells"].tolist())
            self.assertEqual(table["barcode_class"].tolist(), result.table["barcode_class"].tolist())
            self.assertEqual(table["neighbour_rounds"].tolist(), result.table["neighbour_rounds"].tolist())
            self.assertEqual(int(table["tscp_count"].sum()), int(result.table["tscp_count"].sum()))
            leftovers = [p for p in Path(tmp).rglob("*") if p.name.startswith(".")]
            self.assertEqual(leftovers, [])


if __name__ == "__main__":
    unittest.main()
