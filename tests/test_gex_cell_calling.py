"""Cell calling: pilot parity oracle, failure contract, pin rule and bounds helper.

Covers `scripts/gex_cell_calling.py` (`.agents/dev/native_gex_v3/DESIGN.md`
sections 7.5 and 11.4). The oracle fixtures under `tests/fixtures/cell_calling/`
are frozen copies of what the pre-v3 pipeline reported for the four pilot
sublibraries; `build_fixtures.py` in that folder documents how they were made.
"""
import csv
import dataclasses
import gzip
import json
import math
import unittest
from pathlib import Path

import numpy as np

from scripts.gex_cell_calling import (
    BOUND_SOURCE_EXPECTED,
    BOUND_SOURCE_LOADED,
    BOUND_SOURCE_MAX,
    BOUND_SOURCE_NONE,
    CELL_BOUND_CHANGE_ERROR,
    CELL_BOUND_CHANGE_WARN,
    CELL_CALL_GIVEN,
    CELL_CALL_KNEE,
    RECIPE_KEYS,
    STATUS_SKIPPED,
    UPPER_BOUND_COUNT,
    UPPER_BOUND_CURVE_END,
    UPPER_BOUND_GIVEN,
    UPPER_BOUND_RANK,
    CellBounds,
    CellCall,
    _inflection_index,
    _unique_totals_with_average_ranks,
    call_cells,
    called_over_loaded_check,
    config_loading_check,
    inflection_rule,
    loading_statistics,
    loading_summary,
    order_of_magnitude_rule,
    post_run_loading_checks,
    round_half_up,
    sample_bounds,
)


FIXTURES = Path(__file__).resolve().parent / "fixtures" / "cell_calling"
PILOT_LIBRARIES = ("C1", "C2", "T1", "T2")
# The pilot ran kit WT (30,000 cells per sublibrary) with each sample in 24 of
# the 48 Round-1 wells of the whitelist.
PILOT_KIT_MAX_CELLS = 30_000
PILOT_SAMPLE_WELLS = 24
PILOT_ROUND1_WELLS = 48
# The oracle table prints three decimals.
ORACLE_DECIMALS = 3
ORACLE_HALF_UNIT = 0.5 * 10 ** -ORACLE_DECIMALS


def load_pilot(library: str) -> tuple[np.ndarray, dict]:
    """Transcript counts (expanded from the multiset) and the oracle record."""
    folder = FIXTURES / library
    with gzip.open(folder / "tscp_count_multiset.csv.gz", "rt", newline="") as handle:
        reader = csv.reader(handle)
        assert next(reader) == ["count", "multiplicity"]
        rows = [(int(count), int(multiplicity)) for count, multiplicity in reader]
    values, multiplicities = (np.array(column) for column in zip(*rows))
    oracle = json.loads((folder / "parse_cutoff.json").read_text())
    return np.repeat(values, multiplicities), oracle


def oracle_recipe(oracle: dict) -> dict:
    """The recipe rows of the oracle table as numbers."""
    recipe = {}
    for key in RECIPE_KEYS:
        number = float(oracle["tscp_cutoff_calc"][key])
        recipe[key] = int(number) if number.is_integer() else number
    return recipe


def two_population_counts() -> np.ndarray:
    """20,000 cells (20,000 down to 2,000 transcripts) and 200,000 empty barcodes (60 to 1)."""
    cells = np.round(np.geomspace(20_000, 2_000, 20_000))
    background = np.round(np.geomspace(60, 1, 200_000))
    return np.concatenate([cells, background])


class PilotParityTest(unittest.TestCase):
    """DESIGN.md section 11.4: exact cutoff and cell count on every pilot sublibrary."""

    @classmethod
    def setUpClass(cls):
        cls.pilot = {library: load_pilot(library) for library in PILOT_LIBRARIES}

    def test_fixtures_are_complete_and_small(self):
        for library, (counts, oracle) in self.pilot.items():
            with self.subTest(library=library):
                self.assertEqual(oracle["library"], library)
                self.assertEqual(counts.size, oracle["n_barcodes"])
                self.assertEqual(counts.size, int(oracle["tscp_cutoff_calc"]["nbc_tot"]))
                self.assertGreaterEqual(counts.min(), 1)
                for path in (FIXTURES / library).iterdir():
                    self.assertLess(path.stat().st_size, 1_000_000, path.name)

    def test_cutoff_and_cell_count_equal_the_oracle(self):
        for library, (counts, oracle) in self.pilot.items():
            with self.subTest(library=library):
                table = oracle["tscp_cutoff_calc"]
                call = call_cells(counts, max_cells=None, recipe=oracle_recipe(oracle))
                self.assertTrue(call.ok, call.problem)
                self.assertEqual(call.problem, "")
                self.assertEqual(call.threshold, int(table["cell_tscp_cutoff"]))
                self.assertIsInstance(call.threshold, int)
                self.assertEqual(call.n_cells, int(oracle["sample_all_stats"]["number_of_cells"]))
                self.assertEqual(call.recipe["cell_tscp_cutoff"], call.threshold)
                self.assertEqual(call.recipe["nbc_tot"], int(table["nbc_tot"]))
                # Counted against the unrounded threshold, so it may differ from n_cells.
                self.assertEqual(call.recipe["ncell_thresh"], int(table["ncell_thresh"]))

    def test_raw_threshold_and_window_agree_to_the_printed_precision(self):
        for library, (counts, oracle) in self.pilot.items():
            with self.subTest(library=library):
                table = oracle["tscp_cutoff_calc"]
                call = call_cells(counts, max_cells=None, recipe=oracle_recipe(oracle))
                slack = ORACLE_HALF_UNIT * (1 + 1e-6)
                self.assertLessEqual(abs(call.threshold_raw - float(table["thresh_raw"])), slack)
                self.assertEqual(f"{call.threshold_raw:.{ORACLE_DECIMALS}f}",
                                 f"{float(table['thresh_raw']):.{ORACLE_DECIMALS}f}")
                self.assertLessEqual(abs(call.window[0] - float(table["thwin_min"])), slack)
                self.assertLessEqual(abs(call.window[1] - float(table["thwin_max"])), slack)
                self.assertEqual(call.recipe["thresh_raw"], call.threshold_raw)
                self.assertEqual(call.recipe["thwin_min"], call.window[0])
                self.assertEqual(call.recipe["thwin_max"], call.window[1])

    def test_keyword_route_through_the_bounds_helper_gives_the_same_call(self):
        bounds = sample_bounds(max_cells=PILOT_KIT_MAX_CELLS, sample_wells=PILOT_SAMPLE_WELLS,
                               round1_wells=PILOT_ROUND1_WELLS)
        for library, (counts, oracle) in self.pilot.items():
            with self.subTest(library=library):
                recipe = oracle_recipe(oracle)
                self.assertEqual((bounds.min_cells, bounds.max_cells),
                                 (recipe["min_cells"], recipe["max_cells"]))
                by_keyword = call_cells(counts, max_cells=bounds.max_cells,
                                        min_cells=bounds.min_cells)
                by_recipe = call_cells(counts, max_cells=None, recipe=recipe)
                self.assertEqual(by_keyword, by_recipe)

    def test_pilot_window_is_closed_by_the_rank_bound_but_not_pinned(self):
        for library, (counts, oracle) in self.pilot.items():
            with self.subTest(library=library):
                call = call_cells(counts, max_cells=None, recipe=oracle_recipe(oracle))
                self.assertEqual(call.upper_bound_source, UPPER_BOUND_RANK)
                self.assertFalse(call.pinned_at_bound)
                check = call.recipe["pin_check"]
                self.assertEqual(check["max_cells"], 15_000)
                self.assertEqual(check["max_cells_doubled"], 30_000)
                self.assertEqual(check["n_cells"], call.n_cells)
                doubled = call_cells(counts, max_cells=30_000, min_cells=5)
                self.assertEqual(check["n_cells_doubled"], doubled.n_cells)
                self.assertEqual(check["cell_tscp_cutoff_doubled"], doubled.threshold)
                self.assertEqual(check["thresh_raw_doubled"], doubled.threshold_raw)
                self.assertAlmostEqual(
                    check["relative_change"],
                    abs(doubled.n_cells - call.n_cells) / call.n_cells, places=15)
                self.assertLess(check["relative_change"], CELL_BOUND_CHANGE_WARN)
                self.assertEqual(check["status"], "ok")
                self.assertTrue(check["rank_bound_closed_window"])
                self.assertFalse(check["pinned"])
                self.assertEqual(call.bound_change, check["relative_change"])
                self.assertEqual(call.bound_change_status, "ok")

    def test_result_is_json_serialisable(self):
        counts, oracle = self.pilot["C1"]
        call = call_cells(counts, max_cells=None, recipe=oracle_recipe(oracle))
        restored = json.loads(json.dumps(dataclasses.asdict(call)))
        self.assertEqual(restored["threshold"], call.threshold)
        self.assertEqual(restored["recipe"]["pin_check"]["n_cells_doubled"],
                         call.recipe["pin_check"]["n_cells_doubled"])


class KneeBehaviourTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.counts = two_population_counts()
        cls.call = call_cells(cls.counts, max_cells=None)

    def test_knee_separates_the_two_populations(self):
        call = self.call
        self.assertTrue(call.ok, call.problem)
        self.assertEqual(call.upper_bound_source, UPPER_BOUND_COUNT)
        self.assertFalse(call.pinned_at_bound)
        self.assertIsNone(call.recipe["pin_check"])
        self.assertEqual(call.recipe["cell_call"], CELL_CALL_KNEE)
        # The knee lies in the gap between the populations (2,000 down to 60).
        self.assertLess(call.threshold, 2_000)
        self.assertGreater(call.threshold, 60)
        self.assertEqual(call.n_cells, 20_000)

    def test_reported_cells_are_the_barcodes_at_or_above_the_threshold(self):
        call = self.call
        self.assertEqual(call.n_cells, int(np.count_nonzero(self.counts >= call.threshold)))
        self.assertEqual(call.recipe["n_cells"], call.n_cells)
        self.assertEqual(call.recipe["ncell_thresh"],
                         int(np.count_nonzero(self.counts >= call.threshold_raw)))
        self.assertLess(call.window[0], call.window[1])
        diagnostics = call.recipe["diagnostics"]
        self.assertLessEqual(diagnostics["window_start_index"], diagnostics["knee_index"])
        self.assertLess(diagnostics["knee_index"], diagnostics["window_end_index"])
        self.assertGreater(diagnostics["knee_weighted_slope"], 0)

    def test_order_shape_and_empty_barcodes_do_not_matter(self):
        shuffled = self.counts[np.random.RandomState(7).permutation(self.counts.size)]
        self.assertEqual(call_cells(shuffled, max_cells=None), self.call)
        self.assertEqual(call_cells(self.counts.reshape(-1, 1), max_cells=None), self.call)
        self.assertEqual(call_cells(self.counts.astype(np.int64), max_cells=None), self.call)
        with_zeros = np.concatenate([np.zeros(1_000), self.counts])
        self.assertEqual(call_cells(with_zeros, max_cells=None), self.call)

    def test_threshold_scales_with_the_counts_when_the_rank_bound_closes_the_window(self):
        base = call_cells(self.counts, max_cells=50_000, min_count=1)
        self.assertEqual(base.upper_bound_source, UPPER_BOUND_RANK)
        tripled = call_cells(3 * self.counts, max_cells=50_000, min_count=1)
        self.assertEqual(tripled.recipe["diagnostics"]["knee_index"],
                         base.recipe["diagnostics"]["knee_index"])
        self.assertAlmostEqual(tripled.threshold_raw / base.threshold_raw, 3.0, places=9)
        self.assertEqual(tripled.n_cells, base.n_cells)

    def test_threshold_is_floored_at_min_count_after_the_knee(self):
        counts = np.concatenate([np.full(200, 40.0), np.full(3, 28.0), np.full(20_000, 1.0)])
        call = call_cells(counts, max_cells=None, min_cells=5, min_count=30)
        self.assertTrue(call.ok, call.problem)
        self.assertLess(call.threshold_raw, 28)
        self.assertEqual(call.threshold, 30)
        self.assertEqual(call.n_cells, 200)
        # The diagnostic count uses the raw knee value, not the floored one.
        self.assertEqual(call.recipe["ncell_thresh"], 203)
        self.assertEqual(call.recipe["threshold"], call.threshold_raw)


class PinRuleTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.counts = two_population_counts()

    def test_knee_beyond_max_cells_is_pinned(self):
        call = call_cells(self.counts, max_cells=5_000)
        self.assertTrue(call.ok, call.problem)
        self.assertEqual(call.upper_bound_source, UPPER_BOUND_RANK)
        self.assertTrue(call.pinned_at_bound)
        self.assertTrue(call.recipe["pinned_at_bound"])
        check = call.recipe["pin_check"]
        self.assertTrue(check["pinned"])
        self.assertEqual((check["max_cells"], check["max_cells_doubled"]), (5_000, 10_000))
        self.assertEqual(check["n_cells"], call.n_cells)
        doubled = call_cells(self.counts, max_cells=10_000)
        self.assertEqual(check["n_cells_doubled"], doubled.n_cells)
        self.assertEqual(check["cell_tscp_cutoff_doubled"], doubled.threshold)
        self.assertEqual(check["upper_bound_source_doubled"], doubled.upper_bound_source)
        self.assertGreater(check["relative_change"], CELL_BOUND_CHANGE_ERROR)
        self.assertEqual((check["warn_level"], check["error_level"]),
                         (CELL_BOUND_CHANGE_WARN, CELL_BOUND_CHANGE_ERROR))
        self.assertEqual((check["status"], call.bound_change_status), ("error", "error"))
        self.assertEqual(call.bound_change, check["relative_change"])
        # The window ends at the bound, so the call cannot see the real knee.
        self.assertLess(call.n_cells, 20_000)

    def test_count_bound_closing_the_window_is_never_pinned(self):
        call = call_cells(self.counts, max_cells=150_000)
        self.assertEqual(call.upper_bound_source, UPPER_BOUND_COUNT)
        self.assertFalse(call.pinned_at_bound)
        # The change is always recorded; doubling a bound that did not close
        # the window gives the same call.
        check = call.recipe["pin_check"]
        self.assertEqual((check["relative_change"], check["status"]), (0.0, "ok"))
        self.assertFalse(check["rank_bound_closed_window"])
        self.assertEqual((call.bound_change, call.bound_change_status), (0.0, "ok"))
        self.assertEqual(call.threshold, call_cells(self.counts, max_cells=None).threshold)

    def test_rank_bound_past_the_knee_is_not_pinned(self):
        # 40,000 is past the knee at 20,000 and before the count bound.
        call = call_cells(self.counts, max_cells=40_000)
        self.assertEqual(call.upper_bound_source, UPPER_BOUND_RANK)
        self.assertFalse(call.pinned_at_bound)
        self.assertLessEqual(call.recipe["pin_check"]["relative_change"], CELL_BOUND_CHANGE_WARN)

    def test_given_threshold_skips_the_pin_rule(self):
        call = call_cells(self.counts, max_cells=5_000, given_threshold=1_000)
        self.assertFalse(call.pinned_at_bound)
        self.assertIsNone(call.recipe["pin_check"])


class GivenThresholdTest(unittest.TestCase):
    def test_override_short_circuits_the_curve(self):
        counts = np.array([5, 5, 4, 3, 2, 1, 1])
        call = call_cells(counts, max_cells=None, given_threshold=3)
        self.assertTrue(call.ok)
        self.assertEqual(call.threshold, 3)
        self.assertEqual(call.n_cells, 4)
        self.assertIsNone(call.threshold_raw)
        self.assertIsNone(call.window)
        self.assertEqual(call.upper_bound_source, UPPER_BOUND_GIVEN)
        self.assertEqual(call.recipe["cell_call"], CELL_CALL_GIVEN)
        self.assertEqual(call.recipe["cell_tscp_cutoff"], 3)
        self.assertEqual(call.recipe["thresh_given"], 3)
        self.assertEqual(call.recipe["nbc_tot"], 7)

    def test_override_is_not_floored_at_min_count(self):
        call = call_cells(two_population_counts(), max_cells=None, given_threshold=7)
        self.assertEqual(call.threshold, 7)

    def test_override_works_where_the_knee_cannot_be_called(self):
        counts = np.array([12, 9, 3])
        self.assertFalse(call_cells(counts, max_cells=None).ok)
        self.assertEqual(call_cells(counts, max_cells=None, given_threshold=9).n_cells, 2)

    def test_cell_count_never_grows_with_the_threshold(self):
        counts = two_population_counts()
        cells = [call_cells(counts, max_cells=None, given_threshold=value).n_cells
                 for value in (1, 2, 30, 61, 2_000, 2_001, 20_000)]
        self.assertEqual(cells, sorted(cells, reverse=True))
        self.assertEqual(cells[0], counts.size)
        self.assertEqual(cells[4], 20_000)

    def test_threshold_above_every_barcode_fails_without_raising(self):
        call = call_cells(np.array([5, 4, 1]), max_cells=None, given_threshold=6)
        self.assertFalse(call.ok)
        self.assertIn("no barcode reaches the given threshold 6", call.problem)
        self.assertIsNone(call.threshold)
        self.assertIsNone(call.n_cells)
        self.assertEqual(call.recipe["problem"], call.problem)

    def test_invalid_override_is_an_argument_error(self):
        for value in (0, -3, 2.5, True, "30"):
            with self.subTest(value=value):
                with self.assertRaises(ValueError):
                    call_cells(np.array([5, 4, 1]), max_cells=None, given_threshold=value)


class FailureContractTest(unittest.TestCase):
    def assert_failed(self, call: CellCall, phrase: str):
        self.assertIsInstance(call, CellCall)
        self.assertFalse(call.ok)
        self.assertIn(phrase, call.problem)
        self.assertIsNone(call.threshold)
        self.assertIsNone(call.threshold_raw)
        self.assertIsNone(call.n_cells)
        self.assertFalse(call.pinned_at_bound)
        self.assertEqual(call.recipe["problem"], call.problem)
        self.assertIsNone(call.recipe["cell_tscp_cutoff"])
        json.dumps(dataclasses.asdict(call))

    def test_no_barcodes(self):
        for counts in ([], np.zeros(40), np.array([[0.0], [0.0]])):
            call = call_cells(counts, max_cells=1_000)
            self.assert_failed(call, "too few barcodes: 0 ")
            self.assertEqual(call.recipe["nbc_tot"], 0)

    def test_fewer_barcodes_than_min_cells(self):
        call = call_cells(np.full(9, 500), max_cells=1_000, min_cells=10)
        self.assert_failed(call, "too few barcodes: 9 ")
        self.assertIn("min_cells is 10", call.problem)
        self.assertIn("cell_calling.cell_umi_threshold", call.problem)

    def test_count_at_rank_min_cells_below_min_count(self):
        counts = np.concatenate([np.full(9, 500), np.full(5_000, 29)])
        call = call_cells(counts, max_cells=1_000, min_cells=10)
        self.assert_failed(call, "count at rank min_cells below min_count")
        self.assertIn("rank 10 has 29 transcripts, fewer than 30", call.problem)
        self.assertEqual(call.recipe["nbc_tot"], 5_009)
        # One more barcode at the floor and the pre-check passes.
        counts[9] = 30
        self.assertNotIn("count at rank min_cells",
                         call_cells(counts, max_cells=1_000, min_cells=10).problem)

    def test_all_barcodes_below_min_count(self):
        self.assert_failed(call_cells(np.full(2_000, 12), max_cells=None),
                           "count at rank min_cells below min_count")

    def test_count_bound_before_the_window_start_is_a_degenerate_window(self):
        # Five barcodes pass the pre-check, but the curve drops under the count
        # bound long before the area bound lets the search start.
        counts = np.concatenate([np.full(5, 40.0), np.full(1_000_000, 1.0)])
        call = call_cells(counts, max_cells=None, min_cells=5)
        self.assert_failed(call, "degenerate window")
        self.assertEqual(call.upper_bound_source, UPPER_BOUND_COUNT)
        diagnostics = call.recipe["diagnostics"]
        self.assertLess(diagnostics["count_bound_index"], diagnostics["window_start_index"])
        self.assertIsNotNone(call.window)
        # DESIGN.md 18.4 item 13: the remedy names the count bound, not the cell bound.
        self.assertIn("the count bound min_count 30 closed the window", call.problem)
        self.assertIn("raising the cell bound does not help", call.problem)
        self.assertNotIn("raise the cell bound", call.problem)

    def test_curve_that_starts_below_min_count_is_a_degenerate_window(self):
        # The top barcode passes the pre-check, but smoothing pulls the first
        # curve point under the count bound.
        counts = np.concatenate([[30.0], np.full(100_000, 1.0)])
        call = call_cells(counts, max_cells=None, min_cells=1)
        self.assert_failed(call, "degenerate window")
        self.assertEqual(call.upper_bound_source, UPPER_BOUND_COUNT)
        self.assertEqual(call.recipe["diagnostics"]["count_bound_index"], 0)
        self.assertEqual(call.recipe["diagnostics"]["window_end_index"], 1)

    def test_rank_bound_below_the_window_start_is_a_degenerate_window(self):
        call = call_cells(two_population_counts(), max_cells=20, min_cells=5)
        self.assert_failed(call, "degenerate window")
        self.assertEqual(call.upper_bound_source, UPPER_BOUND_RANK)
        self.assertIn("max_cells 20", call.problem)
        # DESIGN.md 18.4 item 13: the rank bound closed it, so the remedy is the cell bound.
        self.assertIn("the rank bound max_cells 20 (the cell bound of the sample) closed the window",
                      call.problem)
        self.assertIn("raise the cell bound of the sample", call.problem)

    def test_all_ones_with_min_count_one_is_a_degenerate_curve(self):
        call = call_cells(np.ones(500), max_cells=None, min_count=1)
        self.assert_failed(call, "degenerate curve")

    def test_auc_min_of_one_is_a_degenerate_window_not_a_degenerate_curve(self):
        # The area is positive; the running share only ends a hair under 1.
        for counts in (two_population_counts(), np.round(np.geomspace(5_000, 1, 3_000))):
            call = call_cells(counts, max_cells=None, auc_min=1.0)
            self.assert_failed(call, "degenerate window")
            self.assertNotIn("degenerate curve", call.problem)
            self.assertEqual(call.recipe["diagnostics"]["window_start_index"], 999)

    def test_fractional_counts_whose_knee_rounds_above_every_barcode_fail(self):
        # Flat curve at 100.7: the knee value rounds to 101, which no barcode has.
        call = call_cells(np.full(500, 100.7), max_cells=None)
        self.assert_failed(call, "no barcode reaches the knee threshold 101")
        self.assertIn("largest transcript count 100.7", call.problem)
        self.assertIn("cell_calling.cell_umi_threshold", call.problem)
        self.assertEqual(call.recipe["nbc_tot"], 500)
        # One step lower the rounding goes down and every barcode is a cell.
        self.assertEqual(call_cells(np.full(500, 100.4), max_cells=None).n_cells, 500)

    def test_non_numeric_and_non_finite_counts_do_not_raise(self):
        self.assert_failed(call_cells(["a", "b"], max_cells=None), "not numeric")
        self.assert_failed(call_cells([50.0, float("nan")], max_cells=None), "NaN or infinite")
        self.assert_failed(call_cells([50.0, float("inf")], max_cells=None), "NaN or infinite")
        self.assert_failed(call_cells(["a"], max_cells=None, given_threshold=3), "not numeric")

    def test_flat_curve_calls_every_barcode(self):
        # No point of the window has a positive slope: the first window point
        # is taken, whose value is the common count.
        for size in (50, 1_000, 30_000):
            with self.subTest(size=size):
                call = call_cells(np.full(size, 100), max_cells=None)
                self.assertTrue(call.ok, call.problem)
                self.assertEqual(call.threshold, 100)
                self.assertEqual(call.n_cells, size)
                self.assertEqual(call.upper_bound_source, UPPER_BOUND_CURVE_END)
                diagnostics = call.recipe["diagnostics"]
                self.assertEqual(diagnostics["knee_index"], diagnostics["window_start_index"])
                self.assertEqual(diagnostics["knee_weighted_slope"], 0.0)

    def test_single_barcode(self):
        call = call_cells([75], max_cells=None, min_cells=1)
        self.assertTrue(call.ok, call.problem)
        self.assertEqual((call.threshold, call.n_cells), (75, 1))


class ArgumentTest(unittest.TestCase):
    def test_invalid_bounds_raise(self):
        counts = np.full(100, 50)
        for keywords in (
            {"max_cells": 0}, {"max_cells": 12.5}, {"max_cells": True},
            {"max_cells": None, "min_cells": 0}, {"max_cells": None, "min_count": 0},
            {"max_cells": None, "auc_min": 1.5}, {"max_cells": None, "auc_min": -0.1},
            {"max_cells": None, "auc_min": "0.5"},
        ):
            with self.subTest(keywords=keywords):
                with self.assertRaises(ValueError):
                    call_cells(counts, **keywords)

    def test_recipe_replaces_the_keyword_arguments(self):
        counts = two_population_counts()
        recipe = {"min_cnt": 45, "min_cells": 7, "max_cells": 5_000, "min_cell_auc": 0.4}
        call = call_cells(counts, max_cells=None, recipe=recipe)
        self.assertEqual(call, call_cells(counts, max_cells=5_000, min_cells=7, min_count=45,
                                          auc_min=0.4))
        for key, value in recipe.items():
            self.assertEqual(call.recipe[key], value)
        self.assertEqual(call.recipe["cv_steps"], 1000)
        self.assertEqual(call.recipe["cnt_scale_fac"], 1)

    def test_recipe_refuses_unknown_and_unsupported_values(self):
        counts = np.full(100, 50)
        with self.assertRaisesRegex(ValueError, "unknown keys \\['max_cell'\\]"):
            call_cells(counts, max_cells=None, recipe={"max_cell": 10})
        for key, value in (("cv_steps", 500), ("cnt_scale_fac", 1.2), ("use_cells", 4_000),
                           ("use_cnt", 100), ("edge_pen_x", 0.4), ("cv_smooth_win", "0.02")):
            with self.subTest(key=key):
                with self.assertRaisesRegex(ValueError, f"recipe key '{key}'"):
                    call_cells(counts, max_cells=None, recipe={key: value})
        with self.assertRaises(ValueError):
            call_cells(counts, max_cells=None, recipe={"min_cells": 2.5})


class SampleBoundsTest(unittest.TestCase):
    def test_pilot_half_plate(self):
        bounds = sample_bounds(max_cells=30_000, sample_wells=24, round1_wells=48)
        self.assertEqual(bounds, CellBounds(min_cells=5, max_cells=15_000, scale_factor=0.5,
                                            unscaled_max_cells=30_000,
                                            max_cells_source="max_cells"))

    def test_expected_cells_gives_three_times_the_bound(self):
        bounds = sample_bounds(expected_cells=10_000, sample_wells=48, round1_wells=48)
        self.assertEqual((bounds.min_cells, bounds.max_cells), (10, 30_000))
        self.assertEqual(bounds.unscaled_max_cells, 30_000)
        self.assertEqual(bounds.max_cells_source, "expected_cells")
        halved = sample_bounds(expected_cells=10_000, sample_wells=24, round1_wells=48)
        self.assertEqual((halved.min_cells, halved.max_cells), (5, 15_000))

    def test_scale_factor_arithmetic(self):
        cases = (
            # wells, denominator, max_cells -> min_cells, scaled max_cells
            (48, 48, 30_000, 10, 30_000),
            (36, 48, 30_000, 8, 22_500),      # round(7.5) is 8
            (12, 48, 30_000, 5, 7_500),       # round(2.5) is 2, raised to the hard minimum
            (1, 48, 30_000, 5, 625),
            (60, 96, 150_000, 6, 93_750),     # round(6.25) is 6
            (62, 96, 150_000, 6, 96_875),     # round(6.458...) is 6
            (72, 96, 100_001, 8, 75_001),     # round(75000.75) is 75001
            (1, 4, 10, 5, 2),                 # round(2.5) is 2: half to even
            (3, 4, 10, 8, 8),                 # round(7.5) is 8
            (8, 8, 1, 10, 1),
        )
        for wells, denominator, maximum, min_cells, max_cells in cases:
            with self.subTest(wells=wells, denominator=denominator, maximum=maximum):
                bounds = sample_bounds(max_cells=maximum, sample_wells=wells,
                                       round1_wells=denominator)
                self.assertEqual((bounds.min_cells, bounds.max_cells), (min_cells, max_cells))
                self.assertEqual(bounds.scale_factor, wells / denominator)
                self.assertIsInstance(bounds.min_cells, int)
                self.assertIsInstance(bounds.max_cells, int)

    def test_expected_cells_rounding(self):
        self.assertEqual(sample_bounds(expected_cells=2_500.5, scale_by_sample_wells=False)
                         .max_cells, 7_502)            # round(7501.5) is 7502
        self.assertEqual(sample_bounds(expected_cells=2_500.2, scale_by_sample_wells=False)
                         .max_cells, 7_501)

    def test_scaling_switched_off(self):
        bounds = sample_bounds(max_cells=30_000, sample_wells=24, round1_wells=48,
                               scale_by_sample_wells=False)
        self.assertEqual((bounds.min_cells, bounds.max_cells, bounds.scale_factor),
                         (10, 30_000, 1.0))
        self.assertEqual(sample_bounds(expected_cells=4_000, scale_by_sample_wells=False)
                         .max_cells, 12_000)

    def test_no_bound_configured_leaves_the_rank_unbounded(self):
        bounds = sample_bounds(sample_wells=24, round1_wells=48)
        self.assertEqual((bounds.min_cells, bounds.max_cells, bounds.unscaled_max_cells),
                         (5, None, None))
        self.assertEqual(bounds.max_cells_source, "none")

    def test_both_bounds_is_an_error_naming_both_keys(self):
        with self.assertRaises(ValueError) as caught:
            sample_bounds(expected_cells=10_000, max_cells=30_000, sample_wells=24,
                          round1_wells=48)
        self.assertIn("cell_calling.expected_cells_per_sublibrary", str(caught.exception))
        self.assertIn("cell_calling.max_cells_per_sublibrary", str(caught.exception))

    def test_invalid_numbers_raise(self):
        for keywords in (
            {"expected_cells": 0, "sample_wells": 1, "round1_wells": 1},
            {"expected_cells": -5, "sample_wells": 1, "round1_wells": 1},
            {"expected_cells": float("nan"), "sample_wells": 1, "round1_wells": 1},
            {"max_cells": 0, "sample_wells": 1, "round1_wells": 1},
            {"max_cells": 100.5, "sample_wells": 1, "round1_wells": 1},
            {"max_cells": 100},                                       # wells missing
            {"max_cells": 100, "sample_wells": 24},                   # denominator missing
            {"max_cells": 100, "sample_wells": 0, "round1_wells": 48},
            {"max_cells": 100, "sample_wells": 49, "round1_wells": 48},
            {"max_cells": 100, "sample_wells": 2.5, "round1_wells": 48},
            {"max_cells": 10, "sample_wells": 1, "round1_wells": 96},  # scaled bound is 0
        ):
            with self.subTest(keywords=keywords):
                with self.assertRaises(ValueError):
                    sample_bounds(**keywords)


PILOT_LOADED_CELLS = {"C1": 16_250, "C2": 16_250, "T1": 18_750, "T2": 18_750}
PILOT_BARCODE_SPACE = 24 * 96 * 96          # 221,184


class LoadedCellsBoundTest(unittest.TestCase):
    """DESIGN.md sections 15.3 and 15.4; B2C section 3.2."""

    def test_pilot_bound_is_the_loaded_cells(self):
        bounds = sample_bounds(loaded_cells=16_250, sample_wells=24, all_sample_wells=24)
        self.assertEqual(bounds, CellBounds(
            min_cells=10, max_cells=16_250, scale_factor=1.0, unscaled_max_cells=16_250,
            max_cells_source=BOUND_SOURCE_LOADED, loaded_cells=16_250, loaded_fraction=1.0,
            loaded_cells_sample=16_250.0))

    def test_fraction_arithmetic_with_and_without_excluded_wells(self):
        cases = (
            # sample wells, union of sample wells, L -> max_cells, min_cells
            (24, 24, 16_250, 16_250, 10),     # pilot, all 24 wells in the sample
            (23, 23, 16_250, 16_250, 10),     # pilot with A1 excluded: f = 23/23
            (12, 24, 16_250, 8_125, 5),       # two half-plate samples
            (11, 23, 16_250, 7_772, 5),       # 7771.74 -> 7772; round(4.78) = 5
            (12, 23, 16_250, 8_478, 5),       # 8478.26 -> 8478; round(5.22) = 5
            (72, 95, 18_750, 14_211, 8),      # 14210.53 -> 14211; round(7.58) = 8
            (1, 4, 10, 2, 5),                 # round(2.5) is 2: half to even, as everywhere
        )
        for wells, union, loaded, max_cells, min_cells in cases:
            with self.subTest(wells=wells, union=union, loaded=loaded):
                bounds = sample_bounds(loaded_cells=loaded, sample_wells=wells,
                                       all_sample_wells=union)
                self.assertEqual((bounds.max_cells, bounds.min_cells), (max_cells, min_cells))
                self.assertEqual(bounds.scale_factor, wells / union)
                self.assertEqual(bounds.loaded_fraction, wells / union)
                self.assertEqual(bounds.loaded_cells_sample, loaded * wells / union)
                self.assertEqual(bounds.max_cells_source, BOUND_SOURCE_LOADED)

    def test_bound_is_rounded_from_the_exact_ratio(self):
        # L * (wells / union) in floating point lands on the wrong side of .5
        # here; the bound and the recorded loaded cells use the exact ratio.
        cases = (
            # L, sample wells, union -> exact L * f, max_cells (half to even)
            (45, 7, 10, 31.5, 32),             # float product 31.499999999999996
            (210, 7, 12, 122.5, 122),          # float product 122.50000000000001
            (91, 9, 14, 58.5, 58),             # float product 58.50000000000001
        )
        for loaded, wells, union, exact, max_cells in cases:
            with self.subTest(loaded=loaded, wells=wells, union=union):
                self.assertNotEqual(round(loaded * (wells / union)), max_cells)
                bounds = sample_bounds(loaded_cells=loaded, sample_wells=wells,
                                       all_sample_wells=union)
                self.assertEqual(bounds.max_cells, max_cells)
                self.assertIsInstance(bounds.max_cells, int)
                self.assertEqual(bounds.loaded_cells_sample, exact)
                self.assertIsInstance(bounds.loaded_cells_sample, float)
                self.assertIsInstance(bounds.loaded_fraction, float)
                self.assertIsInstance(bounds.scale_factor, float)
                summary = loading_summary(
                    loaded_cells=loaded, barcode_space=PILOT_BARCODE_SPACE,
                    all_sample_wells=union,
                    samples={"s": {"sample_wells": wells, "called_cells": None,
                                   "cell_bound": max_cells, "cell_bound_source": "loaded_cells"}})
                self.assertEqual(summary["samples"]["s"]["loaded_cells_sample"], exact)
                json.dumps(summary)

    def test_loaded_fraction_is_always_applied(self):
        # The bound is the physical number of cells in the sample; the
        # scale_by_sample_wells switch belongs to the other two sources.
        bounds = sample_bounds(loaded_cells=16_250, sample_wells=12, all_sample_wells=24,
                               scale_by_sample_wells=False)
        self.assertEqual(bounds.max_cells, 8_125)

    def test_loaded_cells_with_another_source_are_recorded_but_do_not_set_the_bound(self):
        bounds = sample_bounds(max_cells=30_000, loaded_cells=16_250, sample_wells=24,
                               round1_wells=48, all_sample_wells=24)
        self.assertEqual((bounds.max_cells, bounds.min_cells, bounds.max_cells_source),
                         (15_000, 5, BOUND_SOURCE_MAX))
        self.assertEqual((bounds.loaded_cells, bounds.loaded_cells_sample), (16_250, 16_250.0))
        bounds = sample_bounds(expected_cells=5_000, loaded_cells=16_250, sample_wells=24,
                               round1_wells=48, all_sample_wells=24)
        self.assertEqual((bounds.max_cells, bounds.max_cells_source), (7_500, BOUND_SOURCE_EXPECTED))
        self.assertEqual(bounds.loaded_fraction, 1.0)

    def test_exactly_one_source_sets_the_bound(self):
        with self.assertRaises(ValueError) as caught:
            sample_bounds(expected_cells=5_000, max_cells=30_000, loaded_cells=16_250,
                          sample_wells=24, round1_wells=48, all_sample_wells=24)
        self.assertIn("keep exactly one", str(caught.exception))
        bounds = sample_bounds(sample_wells=24, round1_wells=48)
        self.assertEqual((bounds.max_cells, bounds.max_cells_source), (None, BOUND_SOURCE_NONE))
        self.assertIsNone(bounds.loaded_cells)
        self.assertIsNone(bounds.loaded_cells_sample)

    def test_invalid_loaded_cells_arguments(self):
        for keywords in (
            {"loaded_cells": 0, "sample_wells": 1, "all_sample_wells": 1},
            {"loaded_cells": 1.5, "sample_wells": 1, "all_sample_wells": 1},
            {"loaded_cells": True, "sample_wells": 1, "all_sample_wells": 1},
            {"loaded_cells": 100, "sample_wells": 24},                 # union missing
            {"loaded_cells": 100, "all_sample_wells": 24},             # sample wells missing
            {"loaded_cells": 100, "sample_wells": 25, "all_sample_wells": 24},
            {"loaded_cells": 1, "sample_wells": 1, "all_sample_wells": 96},  # bound rounds to 0
        ):
            with self.subTest(keywords=keywords):
                with self.assertRaises(ValueError):
                    sample_bounds(**keywords)
        with self.assertRaises(ValueError) as caught:
            sample_bounds(loaded_cells=0, sample_wells=1, all_sample_wells=1)
        self.assertIn("libraries[].loaded_cells", str(caught.exception))

    def test_loaded_bound_call_on_the_pilot(self):
        # B2C section 1 table, "All 24 wells, bound from loaded cells", and the
        # bound-doubling changes of section 3.2 (1.71 / 0.77 / 1.78 / 1.93 %).
        expected = {"C1": (7_187, 0.0171), "C2": (7_050, 0.0077),
                    "T1": (11_284, 0.0178), "T2": (11_621, 0.0193)}
        for library, (cells, change) in expected.items():
            counts, _ = load_pilot(library)
            bounds = sample_bounds(loaded_cells=PILOT_LOADED_CELLS[library], sample_wells=24,
                                   all_sample_wells=24)
            with self.subTest(library=library):
                call = call_cells(counts, max_cells=bounds.max_cells, min_cells=bounds.min_cells)
                self.assertEqual(call.n_cells, cells)
                self.assertEqual(round(call.bound_change, 4), change)
                self.assertEqual(call.bound_change_status, "ok")
                self.assertFalse(call.pinned_at_bound)


class BoundChangeLevelTest(unittest.TestCase):
    """B2C section 3.2: the change is always recorded; warn and error levels."""

    @classmethod
    def setUpClass(cls):
        cls.counts = two_population_counts()
        cls.base = call_cells(cls.counts, max_cells=15_000)   # rank-closed, change 0.318

    def test_defaults_equal_the_config_defaults(self):
        from scripts import pipeline_config as pc

        self.assertEqual(pc.AUTO_DETECT_SPEC["cell_bound_change_warn"][0], CELL_BOUND_CHANGE_WARN)
        self.assertEqual(pc.AUTO_DETECT_SPEC["cell_bound_change_error"][0], CELL_BOUND_CHANGE_ERROR)
        self.assertEqual((CELL_BOUND_CHANGE_WARN, CELL_BOUND_CHANGE_ERROR), (0.06, 0.12))

    def test_levels_decide_the_status_and_the_pin(self):
        change = self.base.bound_change
        self.assertGreater(change, 0.3)
        self.assertEqual(self.base.upper_bound_source, UPPER_BOUND_RANK)
        cases = (
            # warn, error -> status, pinned
            (0.06, 0.12, "error", True),
            (0.30, 0.40, "warn", False),
            (0.40, 0.50, "ok", False),
            (change, 1.0, "ok", False),        # equal to the level is not above it
            (0.0, change, "warn", False),
        )
        for warn, error, status, pinned in cases:
            with self.subTest(warn=warn, error=error):
                call = call_cells(self.counts, max_cells=15_000, bound_change_warn=warn,
                                  bound_change_error=error)
                self.assertEqual(call.bound_change, change)
                self.assertEqual((call.bound_change_status, call.pinned_at_bound), (status, pinned))
                self.assertEqual(call.recipe["pin_check"]["status"], status)
                self.assertEqual(call.recipe["bound_change"], change)
                self.assertEqual(call.n_cells, self.base.n_cells)

    def test_without_a_rank_bound_nothing_is_recorded(self):
        call = call_cells(self.counts, max_cells=None)
        self.assertIsNone(call.bound_change)
        self.assertIsNone(call.bound_change_status)
        given = call_cells(self.counts, max_cells=15_000, given_threshold=100)
        self.assertIsNone(given.bound_change)
        self.assertIsNone(given.recipe["bound_change"])
        failed = call_cells(np.full(9, 500), max_cells=1_000, min_cells=10)
        self.assertIsNone(failed.bound_change)
        self.assertIsNone(failed.recipe["bound_change_status"])

    def test_invalid_levels(self):
        for keywords in ({"bound_change_warn": 0.2, "bound_change_error": 0.1},
                         {"bound_change_warn": -0.1}, {"bound_change_error": True},
                         {"bound_change_warn": "0.06"}, {"bound_change_error": float("nan")}):
            with self.subTest(keywords=keywords):
                with self.assertRaises(ValueError):
                    call_cells(self.counts, max_cells=15_000, **keywords)


class LoadingRecordTest(unittest.TestCase):
    """DESIGN.md sections 15.6 and 15.7, numbers checked against the planner formulas."""

    def test_planner_formulas_on_the_pilot(self):
        stats = loading_statistics(16_250, PILOT_BARCODE_SPACE)
        lam = 16_250 / 221_184
        self.assertAlmostEqual(stats["occupancy"], lam, places=15)
        self.assertAlmostEqual(stats["occupancy"], 0.0734682, places=7)
        self.assertAlmostEqual(stats["combinations_per_loaded_cell"], 221_184 / 16_250, places=12)
        self.assertAlmostEqual(stats["combinations_per_loaded_cell"], 13.6113231, places=7)
        self.assertAlmostEqual(stats["expected_fraction_cells_sharing_barcode"],
                               1 - math.exp(-lam), places=15)
        self.assertAlmostEqual(stats["expected_fraction_cells_sharing_barcode"], 0.0708343, places=7)
        doublets = (1 - math.exp(-lam) - lam * math.exp(-lam)) / (1 - math.exp(-lam))
        self.assertAlmostEqual(stats["expected_doublets_among_called_barcodes"], doublets, places=12)
        self.assertAlmostEqual(stats["expected_doublets_among_called_barcodes"], 0.0362844, places=7)

    def test_small_occupancy_uses_half_lambda(self):
        stats = loading_statistics(1, 10_000_000)
        self.assertEqual(stats["expected_doublets_among_called_barcodes"], 1e-7 / 2)
        # Just above the switch the exact formula is used and agrees closely.
        stats = loading_statistics(2, 1_000_000)
        self.assertAlmostEqual(stats["expected_doublets_among_called_barcodes"], 1e-6, delta=1e-9)

    def test_summary_of_a_pilot_sublibrary(self):
        summary = loading_summary(
            loaded_cells=16_250, barcode_space=PILOT_BARCODE_SPACE, all_sample_wells=24,
            samples={"Control": {"sample_wells": 24, "called_cells": 7_187, "cell_bound": 16_250,
                                 "cell_bound_source": "loaded_cells"}},
        )
        self.assertTrue(summary["loaded_cells_declared"])
        self.assertIsNone(summary["note"])
        sublibrary = summary["sublibrary"]
        self.assertEqual(list(sublibrary), [
            "loaded_cells", "barcode_space", "combinations_per_loaded_cell", "occupancy",
            "expected_fraction_cells_sharing_barcode", "expected_doublets_among_called_barcodes",
            "called_cells", "called_over_loaded"])
        self.assertEqual((sublibrary["loaded_cells"], sublibrary["barcode_space"]), (16_250, 221_184))
        self.assertEqual(sublibrary["called_cells"], 7_187)
        self.assertAlmostEqual(sublibrary["called_over_loaded"], 7_187 / 16_250)
        self.assertEqual(
            {k: sublibrary[k] for k in ("combinations_per_loaded_cell", "occupancy")},
            {k: loading_statistics(16_250, 221_184)[k]
             for k in ("combinations_per_loaded_cell", "occupancy")})
        sample = summary["samples"]["Control"]
        self.assertEqual(sample, {"sample_wells": 24, "loaded_fraction": 1.0,
                                  "loaded_cells_sample": 16_250.0, "called_cells": 7_187,
                                  "called_over_loaded": 7_187 / 16_250, "cell_bound": 16_250,
                                  "cell_bound_source": "loaded_cells"})
        json.dumps(summary)

    def test_summary_of_two_samples_one_failed(self):
        summary = loading_summary(
            loaded_cells=18_750, barcode_space=23 * 96 * 96, all_sample_wells=23,
            samples={
                "ctrl": {"sample_wells": 11, "called_cells": 5_000, "cell_bound": 8_967,
                         "cell_bound_source": "loaded_cells"},
                "drug": {"sample_wells": 12, "called_cells": None, "cell_bound": 9_783,
                         "cell_bound_source": "loaded_cells"},
            },
        )
        self.assertIsNone(summary["sublibrary"]["called_cells"])
        self.assertIsNone(summary["sublibrary"]["called_over_loaded"])
        ctrl = summary["samples"]["ctrl"]
        self.assertAlmostEqual(ctrl["loaded_cells_sample"], 18_750 * 11 / 23)
        self.assertAlmostEqual(ctrl["called_over_loaded"], 5_000 / (18_750 * 11 / 23))
        self.assertIsNone(summary["samples"]["drug"]["called_over_loaded"])
        self.assertEqual(list(summary["samples"]), ["ctrl", "drug"])

    def test_summary_without_loaded_cells(self):
        summary = loading_summary(
            loaded_cells=None, barcode_space=PILOT_BARCODE_SPACE, all_sample_wells=24,
            samples={"Control": {"sample_wells": 24, "called_cells": 7_187, "cell_bound": 15_000,
                                 "cell_bound_source": "max_cells"}},
        )
        self.assertFalse(summary["loaded_cells_declared"])
        self.assertIn("loaded cells are not declared", summary["note"])
        sublibrary = summary["sublibrary"]
        for key in ("loaded_cells", "combinations_per_loaded_cell", "occupancy",
                    "expected_fraction_cells_sharing_barcode",
                    "expected_doublets_among_called_barcodes", "called_over_loaded"):
            self.assertIsNone(sublibrary[key], key)
        self.assertEqual((sublibrary["barcode_space"], sublibrary["called_cells"]), (221_184, 7_187))
        sample = summary["samples"]["Control"]
        self.assertIsNone(sample["loaded_cells_sample"])
        self.assertIsNone(sample["called_over_loaded"])
        self.assertEqual((sample["cell_bound"], sample["cell_bound_source"]), (15_000, "max_cells"))

    def test_summary_argument_errors(self):
        base = {"sample_wells": 24, "called_cells": 1, "cell_bound": 1, "cell_bound_source": "none"}
        for samples, keywords in (
            ({"s": dict(base, cell_bound_source="kit")}, {}),
            ({"s": dict(base, sample_wells=25)}, {}),
            ({"s": dict(base, called_cells=-1)}, {}),
            ({"s": base}, {"barcode_space": 0}),
            ({"s": base}, {"loaded_cells": 0}),
        ):
            arguments = dict(loaded_cells=100, barcode_space=1_000, all_sample_wells=24,
                             samples=samples)
            arguments.update(keywords)
            with self.subTest(samples=samples, keywords=keywords):
                with self.assertRaises(ValueError):
                    loading_summary(**arguments)


class LoadingChecksTest(unittest.TestCase):
    def test_config_time_check(self):
        ok = config_loading_check(16_250, PILOT_BARCODE_SPACE)
        self.assertEqual(ok["status"], "ok")
        self.assertAlmostEqual(ok["observed"], 13.6113231, places=6)
        self.assertEqual(set(ok), {"id", "status", "observed", "threshold", "message", "remedy"})
        warn = config_loading_check(50_000, PILOT_BARCODE_SPACE)     # r = 4.42
        self.assertEqual((warn["status"], warn["threshold"]), ("warn", 5.0))
        self.assertIn("expected fraction of cells sharing a barcode 0.202", warn["message"])
        self.assertIn("auto_detect.min_combinations_per_loaded_cell", warn["message"])
        error = config_loading_check(300_000, PILOT_BARCODE_SPACE)   # r = 0.74
        self.assertEqual((error["status"], error["threshold"]), ("error", 1.0))
        self.assertIn("more loaded cells than barcode combinations", error["message"])
        self.assertEqual(config_loading_check(221_184, PILOT_BARCODE_SPACE)["status"], "warn")  # r = 1
        planned = config_loading_check(30_000, PILOT_BARCODE_SPACE,          # r = 7.37
                                       min_combinations_per_loaded_cell=10)
        self.assertEqual(planned["status"], "warn")
        absent = config_loading_check(None, PILOT_BARCODE_SPACE)
        self.assertEqual((absent["status"], absent["observed"]), ("skipped", None))
        self.assertEqual(absent["status"], STATUS_SKIPPED)
        self.assertIn("not declared", absent["message"])
        self.assertIn("not checked", absent["message"])
        with self.assertRaises(ValueError):
            config_loading_check(100, PILOT_BARCODE_SPACE, min_combinations_per_loaded_cell=0)

    def test_post_run_check_per_sample(self):
        self.assertEqual(called_over_loaded_check("s", 7_187, 16_250.0)["status"], "ok")
        error = called_over_loaded_check("s", 16_251, 16_250.0)
        self.assertEqual(error["status"], "error")
        self.assertIn("more cells called than were loaded", error["message"])
        self.assertEqual(called_over_loaded_check("s", 16_250, 16_250.0)["status"], "warn")  # 1.0 > 0.9
        low = called_over_loaded_check("s", 1_000, 16_250.0)
        self.assertEqual((low["status"], low["threshold"]), ("warn", [0.10, 0.90]))
        self.assertIn("auto_detect.called_over_loaded_range", low["message"])
        self.assertEqual(called_over_loaded_check("s", 1_000, 16_250.0,
                                                  called_over_loaded_range=(0.05, 0.9))["status"], "ok")
        self.assertEqual(called_over_loaded_check("s", 1_625, 16_250.0)["status"], "ok")  # 0.10 inside
        for called, loaded, reason in ((None, 16_250.0, "no successful cell call"),
                                       (7_187, None, "loaded cells are not declared")):
            result = called_over_loaded_check("s", called, loaded)
            self.assertEqual((result["status"], result["observed"]), ("skipped", None))
            self.assertIn(reason, result["message"])
        with self.assertRaises(ValueError):
            called_over_loaded_check("s", 1, 10.0, called_over_loaded_range=(0.9, 0.1))

    def test_post_run_checks_of_a_summary(self):
        summary = loading_summary(
            loaded_cells=16_250, barcode_space=PILOT_BARCODE_SPACE, all_sample_wells=24,
            samples={"a": {"sample_wells": 12, "called_cells": 9_000, "cell_bound": 8_125,
                           "cell_bound_source": "loaded_cells"},
                     "b": {"sample_wells": 12, "called_cells": 4_000, "cell_bound": 8_125,
                           "cell_bound_source": "loaded_cells"}},
        )
        results = post_run_loading_checks(summary)
        self.assertEqual([r["status"] for r in results], ["error", "ok"])
        self.assertIn("sample a", results[0]["message"])
        undeclared = loading_summary(
            loaded_cells=None, barcode_space=PILOT_BARCODE_SPACE, all_sample_wells=24,
            samples={"a": {"sample_wells": 24, "called_cells": 9_000, "cell_bound": None,
                           "cell_bound_source": "none"}},
        )
        self.assertEqual([r["status"] for r in post_run_loading_checks(undeclared)], ["skipped"])


class ComparisonRuleTest(unittest.TestCase):
    """B2C section 3.3: inflection and order-of-magnitude rules, reported only."""

    def test_round_half_up(self):
        for value, expected in ((162.5, 163), (2.5, 3), (3.5, 4), (0.5, 1), (0.49999999999999994, 0),
                                (7771.739, 7772), (122.5, 123), (0, 0), (16_250, 16_250)):
            with self.subTest(value=value):
                self.assertEqual(round_half_up(value), expected)
                self.assertIsInstance(round_half_up(value), int)

    def test_average_ranks_of_tied_totals(self):
        totals, ranks = _unique_totals_with_average_ranks(np.array([300, 500, 10, 300, 500, 300.0]))
        self.assertEqual(list(totals), [500, 300, 10])
        self.assertEqual(list(ranks), [1.5, 4.0, 6.0])

    def test_inflection_on_a_hand_traced_curve(self):
        # Windows of arc length 1 (start -> end, gradient, midpoint vs chord):
        #   0 -> 2: -0.25, midpoint 1 above   (concave shoulder)
        #   1 -> 3: -1.108, midpoint 2 above  (steepest so far)
        #   2 -> 4: -3.5,  midpoint 3 below and steeper than -1: the search ends
        # so the threshold is the total at point 2, the midpoint of window 1 -> 3.
        x = np.array([0.0, 0.5, 1.0, 1.15, 1.30, 1.50, 2.10, 2.70, 3.30])
        y = np.array([5.0, 4.92, 4.75, 4.20, 3.70, 3.45, 3.30, 3.20, 3.12])
        self.assertEqual(_inflection_index(x, y), 2)
        # Without the convex foot no window ends the search: the steepest
        # window (1 -> 3 is still steepest among 0 -> 2 and 1 -> 3) is used.
        self.assertEqual(_inflection_index(x[:4], y[:4]), 2)
        self.assertIsNone(_inflection_index(x[:1], y[:1]))
        # A first window that already ends the search leaves no answer.
        self.assertIsNone(_inflection_index(np.array([0.0, 0.1, 0.2, 1.0]),
                                            np.array([5.0, 2.0, 1.9, 1.8])))

    def test_inflection_rule_on_a_plateau_cliff_and_background(self):
        cells = np.round(np.geomspace(8_000, 5_000, 3_000))
        cliff = np.round(np.geomspace(5_000, 200, 30))
        background = np.round(np.geomspace(200, 1, 100_000))
        top = np.full(20, 1e6)  # ranks 1..20 are never on the curve
        counts = np.concatenate([top, cells, cliff, background])
        result = inflection_rule(counts, knee_n_cells=3_050)
        self.assertEqual(list(result), ["rule", "threshold", "n_cells", "relative_difference_from_knee"])
        self.assertEqual(result["rule"], "inflection")
        self.assertGreater(result["threshold"], 200)
        self.assertLess(result["threshold"], 5_000)
        self.assertGreater(result["n_cells"], 3_020)
        self.assertLess(result["n_cells"], 3_050)
        self.assertEqual(result["n_cells"], int(np.count_nonzero(counts >= result["threshold"])))
        self.assertAlmostEqual(result["relative_difference_from_knee"],
                               (result["n_cells"] - 3_050) / 3_050)
        shuffled = counts[np.random.RandomState(3).permutation(counts.size)]
        self.assertEqual(inflection_rule(shuffled, knee_n_cells=3_050), result)

    def test_inflection_filters_and_no_answer(self):
        # Totals at or below 100 and ranks up to 50 never enter the curve.
        result = inflection_rule(np.concatenate([np.full(50, 5_000), np.arange(100, 0, -1)]),
                                 knee_n_cells=50)
        self.assertEqual(result, {"rule": "inflection", "threshold": None, "n_cells": None,
                                  "relative_difference_from_knee": None})
        self.assertIsNone(inflection_rule([], knee_n_cells=None)["threshold"])
        self.assertIsNone(inflection_rule([1.0, float("nan")], knee_n_cells=None)["threshold"])

    def test_order_of_magnitude_rank_rounds_half_up(self):
        # Count 10 * (1001 - rank): rank 163 has 8380, rank 162 (banker's
        # rounding of 162.5) would have 8390.
        counts = 10.0 * (1001 - np.arange(1, 1001))
        result = order_of_magnitude_rule(counts, loaded_cells_sample=16_250, knee_n_cells=900)
        self.assertEqual(result["threshold"], 838)
        self.assertEqual(result["n_cells"], int(np.count_nonzero(counts >= 838)))
        self.assertEqual(result["n_cells"], 917)
        self.assertAlmostEqual(result["relative_difference_from_knee"], (917 - 900) / 900)
        self.assertEqual(list(result), ["rule", "threshold", "n_cells", "relative_difference_from_knee"])

    def test_order_of_magnitude_half_up_everywhere(self):
        # N = round(1250.5) = 1251 (banker's: 1250); rank round(12.51) = 13
        # (with N = 1250 it would be round(12.5) = 12).
        counts = np.arange(2_000, 0, -1, dtype=float)
        self.assertEqual(order_of_magnitude_rule(counts, loaded_cells_sample=1_250.5,
                                                 knee_n_cells=None)["threshold"],
                         round_half_up((2_001 - 13) / 10))      # 198.8 -> 199
        # m / 10 = 122.5 is rounded to 123 (banker's: 122).
        counts = np.concatenate([np.full(163, 1_225.0), np.arange(1_000, 0, -1.0)])
        result = order_of_magnitude_rule(counts, loaded_cells_sample=16_250, knee_n_cells=None)
        self.assertEqual(result["threshold"], 123)
        self.assertIsNone(result["relative_difference_from_knee"])
        # The threshold and the rank never fall below 1.
        result = order_of_magnitude_rule(np.array([4.0, 3.0, 1.0]), loaded_cells_sample=40,
                                         knee_n_cells=2)
        self.assertEqual((result["threshold"], result["n_cells"]), (1, 3))

    def test_order_of_magnitude_not_reported(self):
        none = {"rule": "order_of_magnitude", "threshold": None, "n_cells": None,
                "relative_difference_from_knee": None}
        self.assertEqual(order_of_magnitude_rule(np.arange(100.0), loaded_cells_sample=None,
                                                 knee_n_cells=10), none)
        # Fewer barcodes than rank round(0.01 * 16250) = 163.
        self.assertEqual(order_of_magnitude_rule(np.arange(1.0, 163.0), loaded_cells_sample=16_250,
                                                 knee_n_cells=10), none)
        for value in (0, -1, float("nan"), True):
            with self.subTest(value=value), self.assertRaises(ValueError):
                order_of_magnitude_rule(np.arange(100.0), loaded_cells_sample=value, knee_n_cells=1)

    def test_pilot_comparison_rules(self):
        # Against the parity-call knee. Order of magnitude with N = L (one
        # sample of 24 wells): +5.62 / +3.90 / +0.15 / -0.72 %. B2C section 3.3
        # quotes +5.5 / +3.8 for C1 / C2, which is rank 162, Python's round of
        # 162.5; the rule as specified rounds half up to rank 163.
        expected_order = {"C1": (2_105, 7_591), "C2": (1_611, 7_267),
                          "T1": (1_850, 11_301), "T2": (1_475, 11_537)}
        for library, (threshold, cells) in expected_order.items():
            counts, oracle = load_pilot(library)
            knee = call_cells(counts, max_cells=None, recipe=oracle_recipe(oracle)).n_cells
            with self.subTest(library=library):
                order = order_of_magnitude_rule(counts, loaded_cells_sample=PILOT_LOADED_CELLS[library],
                                                knee_n_cells=knee)
                self.assertEqual((order["threshold"], order["n_cells"]), (threshold, cells))
                self.assertAlmostEqual(order["relative_difference_from_knee"], (cells - knee) / knee)
                # B2C: "an approximate inflection by about +2 to +3 %".
                inflection = inflection_rule(counts, knee_n_cells=knee)
                self.assertGreater(inflection["relative_difference_from_knee"], 0.015)
                self.assertLess(inflection["relative_difference_from_knee"], 0.035)


class KneeAmbiguityTest(unittest.TestCase):
    """DESIGN 18.5 item 6 (warning only, provisional): the record gains the cell
    numbers of every local slope maximum within 1 % of the best; status warn when
    one differs from the chosen cell number by more than 25 %. The call is unchanged."""

    COUNTS = np.concatenate([np.full(1000, 200), np.full(400, 60), np.full(5000, 5)])

    def maxima(self, second_cutoff):
        from scripts.gex_cell_calling import _knee_maxima
        # Index 1 (best) and 3 (0.5 % lower) are within 1 %; index 5 (10 % lower) is not.
        weighted = np.array([0.1, 1.0, 0.5, 0.995, 0.2, 0.9, 0.3])
        start = 4
        y_smooth = np.zeros(start + weighted.size)
        y_smooth[start + 1] = math.log10(100)
        y_smooth[start + 3] = math.log10(second_cutoff)
        y_smooth[start + 5] = math.log10(10)
        return _knee_maxima(weighted, y_smooth, start, self.COUNTS, 30)

    def test_two_maxima_within_one_percent_more_than_25_percent_apart_warn(self):
        from scripts.gex_cell_calling import knee_ambiguity
        maxima = self.maxima(40)
        self.assertEqual([m["knee_index"] for m in maxima], [5, 7])
        self.assertEqual([m["cell_tscp_cutoff"] for m in maxima], [100, 40])
        self.assertEqual([m["n_cells"] for m in maxima], [1000, 1400])
        record = knee_ambiguity(maxima, 1000)
        self.assertEqual(record["n_cells_of_maxima"], [1000, 1400])
        self.assertAlmostEqual(record["max_relative_difference"], 0.4)
        self.assertEqual(record["status"], "warn")
        self.assertEqual((record["within"], record["warn_level"]), (0.01, 0.25))
        json.dumps(record)

    def test_two_maxima_within_one_percent_not_more_than_25_percent_apart_are_ok(self):
        from scripts.gex_cell_calling import knee_ambiguity
        maxima = self.maxima(90)   # cutoff 90: the same 1,000 cells
        self.assertEqual([m["n_cells"] for m in maxima], [1000, 1000])
        record = knee_ambiguity(maxima, 1000)
        self.assertEqual(record["max_relative_difference"], 0.0)
        self.assertEqual(record["status"], "ok")
        # 1,250 against 1,000 is exactly 25 %: not more than the level.
        self.assertEqual(knee_ambiguity([{"n_cells": 1000}, {"n_cells": 1250}], 1000)["status"], "ok")
        self.assertEqual(knee_ambiguity([{"n_cells": 1000}, {"n_cells": 1251}], 1000)["status"], "warn")
        self.assertEqual(knee_ambiguity([{"n_cells": 1000}, {"n_cells": 749}], 1000)["status"], "warn")

    def test_plateau_counts_once_and_non_positive_slopes_give_none(self):
        from scripts.gex_cell_calling import _knee_maxima
        y_smooth = np.full(5, math.log10(100))
        flat = _knee_maxima(np.array([0.2, 1.0, 1.0, 1.0, 0.1]), y_smooth, 0, self.COUNTS, 30)
        self.assertEqual([m["knee_index"] for m in flat], [1])
        self.assertEqual(_knee_maxima(np.array([0.0, -1.0, 0.0]), y_smooth, 0, self.COUNTS, 30), [])

    def test_pilot_calls_are_unchanged_and_carry_the_record(self):
        for library in PILOT_LIBRARIES:
            with self.subTest(library=library):
                counts, oracle = load_pilot(library)
                call = call_cells(counts, max_cells=None, recipe=oracle_recipe(oracle))
                self.assertEqual(call.threshold, int(oracle["tscp_cutoff_calc"]["cell_tscp_cutoff"]))
                self.assertEqual(call.n_cells, int(oracle["sample_all_stats"]["number_of_cells"]))
                record = call.recipe["knee_ambiguity"]
                self.assertEqual(record["n_cells_chosen"], call.n_cells)
                # The chosen knee is one of the recorded maxima, with the chosen cells.
                chosen = [m for m in record["maxima"]
                          if m["knee_index"] == call.recipe["diagnostics"]["knee_index"]]
                self.assertEqual(len(chosen), 1)
                self.assertEqual(chosen[0]["n_cells"], call.n_cells)
                self.assertEqual(chosen[0]["cell_tscp_cutoff"], call.threshold)
                self.assertIn(record["status"], ("ok", "warn"))


if __name__ == "__main__":
    unittest.main()
