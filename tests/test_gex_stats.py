"""Tests of scripts/gex_stats.py (DESIGN.md section 6 item 7).

Run from the repository root:
    python -m unittest discover -s tests -p test_gex_stats.py
"""

import os
import tempfile
import unittest
from pathlib import Path

from scripts import gex_stats


class PreAlignStatsTest(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.process = Path(self._tmp.name) / "process"
        self.process.mkdir()
        self.path = self.process / "pre_align_stats.csv"

    def test_creates_the_table_with_rows_in_the_given_order(self):
        written = gex_stats.update_pre_align_stats(
            self.process,
            {
                "number_of_reads": 5_000_000,
                "reads_valid_barcode": 3_100_000,
                "bc_edit_dist_NA": 0,
                "bc1_perfrac": 0.912,
                "bc1_Q30": 0.5,
            },
        )
        self.assertEqual(written, str(self.path))
        self.assertEqual(written, gex_stats.pre_align_stats_path(self.process))
        self.assertEqual(
            self.path.read_text(),
            "statistic,value\n"
            "number_of_reads,5000000\n"
            "reads_valid_barcode,3100000\n"
            "bc_edit_dist_NA,0\n"
            "bc1_perfrac,0.912\n"
            "bc1_Q30,0.5\n",
        )
        self.assertEqual(os.listdir(self.process), ["pre_align_stats.csv"])

    def test_update_keeps_row_order_and_untouched_text(self):
        # A table as an earlier run wrote it, with a three-decimal fraction.
        self.path.write_text(
            "statistic,value\n"
            "bc1_Q30,0.950\n"
            "number_of_reads,100\n"
            "reads_valid_barcode,60\n"
        )
        gex_stats.update_pre_align_stats(
            self.process,
            {"reads_align_input": 60, "number_of_reads": 101, "reads_align_unique": 40},
        )
        self.assertEqual(
            self.path.read_text(),
            "statistic,value\n"
            "bc1_Q30,0.950\n"
            "number_of_reads,101\n"
            "reads_valid_barcode,60\n"
            "reads_align_input,60\n"
            "reads_align_unique,40\n",
        )
        gex_stats.update_pre_align_stats(self.process, {"number_of_tscp": 33, "reads_align_input": 61})
        self.assertEqual(
            list(gex_stats.read_pre_align_stats(self.process).items()),
            [
                ("bc1_Q30", 0.95),
                ("number_of_reads", 101),
                ("reads_valid_barcode", 60),
                ("reads_align_input", 61),
                ("reads_align_unique", 40),
                ("number_of_tscp", 33),
            ],
        )
        self.assertEqual(os.listdir(self.process), ["pre_align_stats.csv"])

    def test_integers_stay_integers(self):
        huge = 2**53 + 1  # not representable as a double
        gex_stats.update_pre_align_stats(self.process, {"number_of_reads": huge, "zero": 0})
        stats = gex_stats.read_pre_align_stats(self.process)
        self.assertEqual(stats, {"number_of_reads": huge, "zero": 0})
        self.assertTrue(all(type(value) is int for value in stats.values()))
        self.assertIn(f"number_of_reads,{huge}\n", self.path.read_text())
        self.assertNotIn(".", self.path.read_text())

    def test_floats_round_trip_and_numpy_scalars_are_accepted(self):
        try:
            import numpy
        except ImportError:
            self.skipTest("numpy is not installed")
        gex_stats.update_pre_align_stats(
            self.process,
            {
                "count": numpy.int64(12),
                "small": numpy.uint8(3),
                "fraction": numpy.float64(0.1) + 0.2,
                "third": 1 / 3,
                "whole_float": 2.0,
            },
        )
        text = self.path.read_text()
        self.assertIn("count,12\n", text)
        self.assertIn("small,3\n", text)
        self.assertIn("whole_float,2.0\n", text)
        stats = gex_stats.read_pre_align_stats(self.process)
        self.assertEqual(stats["fraction"], 0.1 + 0.2)
        self.assertEqual(stats["third"], 1 / 3)
        self.assertIs(type(stats["count"]), int)
        self.assertIs(type(stats["whole_float"]), float)

    def test_values_that_cannot_be_written(self):
        gex_stats.update_pre_align_stats(self.process, {"number_of_reads": 7})
        before = self.path.read_text()
        for rows in (
            {"reads_ok": 1, "flag": True},
            {"text": "12"},
            {"missing": None},
            {"nan": float("nan")},
            {"inf": float("inf")},
            {"bad,key": 1},
            {"bad key": 1},
            {"": 1},
            {3: 1},
        ):
            with self.assertRaises(gex_stats.StatsError, msg=rows):
                gex_stats.update_pre_align_stats(self.process, rows)
            self.assertEqual(self.path.read_text(), before)
            self.assertEqual(os.listdir(self.process), ["pre_align_stats.csv"])

    def test_values_read_the_way_existing_readers_parse_them(self):
        try:
            import pandas
        except ImportError:
            self.skipTest("pandas is not installed")
        gex_stats.update_pre_align_stats(
            self.process, {"number_of_reads": 10, "bc_edit_dist_NA": 4, "bc1_Q30": 0.987}
        )
        frame = pandas.read_csv(self.path, index_col=0)
        self.assertEqual(list(frame.columns), ["value"])
        self.assertEqual(int(float(frame.loc["bc_edit_dist_NA", "value"])), 4)
        self.assertEqual(float(frame.loc["bc1_Q30", "value"]), 0.987)
        self.assertEqual(list(frame.index), ["number_of_reads", "bc_edit_dist_NA", "bc1_Q30"])

    def test_reads_tables_with_windows_line_ends_and_blank_lines(self):
        self.path.write_bytes(b"statistic,value\r\nnumber_of_reads,12\r\n\r\nbc1_Q30,0.5\r\n")
        self.assertEqual(
            gex_stats.read_pre_align_stats(self.process), {"number_of_reads": 12, "bc1_Q30": 0.5}
        )
        gex_stats.update_pre_align_stats(self.process, {"x": 1})
        self.assertEqual(
            self.path.read_bytes(), b"statistic,value\nnumber_of_reads,12\nbc1_Q30,0.5\nx,1\n"
        )

    def test_malformed_tables_are_errors(self):
        for content in (
            "",
            "stat,value\nnumber_of_reads,1\n",
            "statistic,value\nnumber_of_reads\n",
            "statistic,value\nnumber_of_reads,1,2\n",
            "statistic,value\nnumber_of_reads,1\nnumber_of_reads,2\n",
            "statistic,value\n,1\n",
        ):
            self.path.write_text(content)
            with self.assertRaises(gex_stats.StatsError, msg=repr(content)):
                gex_stats.read_pre_align_stats(self.process)
            with self.assertRaises(gex_stats.StatsError, msg=repr(content)):
                gex_stats.update_pre_align_stats(self.process, {"x": 1})
            self.assertEqual(self.path.read_text(), content)
        self.path.write_text("statistic,value\nnumber_of_reads,many\n")
        with self.assertRaises(gex_stats.StatsError) as caught:
            gex_stats.read_pre_align_stats(self.process)
        self.assertIn("number_of_reads", str(caught.exception))

    def test_missing_table_or_directory(self):
        with self.assertRaises(FileNotFoundError) as caught:
            gex_stats.read_pre_align_stats(self.process)
        self.assertIn("pre_align_stats.csv", str(caught.exception))
        with self.assertRaises(FileNotFoundError):
            gex_stats.update_pre_align_stats(self.process / "absent", {"x": 1})

    def test_empty_update_writes_a_header_only_table(self):
        gex_stats.update_pre_align_stats(self.process, {})
        self.assertEqual(self.path.read_text(), "statistic,value\n")
        self.assertEqual(gex_stats.read_pre_align_stats(self.process), {})


if __name__ == "__main__":
    unittest.main()
