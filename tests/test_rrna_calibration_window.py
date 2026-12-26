"""Regressions for the barcode-combination calibration window.

Written in unittest style, unlike tests/test_rrna_barcode_diagnostic.py, so it
runs under `python -m unittest` in the production `splitpipe` environment, which
has no pytest.
"""

import tempfile
import unittest
from collections import Counter
from pathlib import Path

from scripts.rrna_barcode_diagnostic import calibration_counts


class _StubCorrector:
    """Minimal stand-in exposing only what calibration_counts consumes."""

    def __init__(self, whitelist):
        self.sequences_by_round = {
            round_number: whitelist for round_number in (1, 2, 3)
        }

    @staticmethod
    def raw_parts(sequence):
        return sequence[:4], sequence[4:6], sequence[6:8], sequence[8:10]


def _write_r2(path: Path, sequences) -> None:
    with path.open("w") as handle:
        for index, sequence in enumerate(sequences):
            handle.write(f"@read{index}\n{sequence}\n+\n{'I' * len(sequence)}\n")


class CalibrationWindowTest(unittest.TestCase):
    def test_default_window_still_requires_pilot_depth(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "r2.fastq"
            _write_r2(path, ["ACGTAABBCC"] * 100)
            with self.assertRaisesRegex(
                ValueError, "Calibration requested through"
            ):
                calibration_counts(_StubCorrector({"AA", "BB", "CC"}), [str(path)])

    def test_window_counts_only_the_requested_records(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "r2.fastq"
            _write_r2(
                path,
                ["ACGTAABBCC", "ACGTAABBCC", "ACGTDDEEFF", "ACGTAABBCC"],
            )
            counts = calibration_counts(
                _StubCorrector({"AA", "BB", "CC"}),
                [str(path)],
                sample_start=1,
                sample_end=4,
            )
        # Record 0 falls outside the window; record 2 is not whitelisted.
        self.assertEqual(counts, Counter({("AA", "BB", "CC"): 2}))

    def test_end_of_zero_consumes_the_whole_library(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "r2.fastq"
            _write_r2(path, ["ACGTAABBCC"] * 7)
            counts = calibration_counts(
                _StubCorrector({"AA", "BB", "CC"}),
                [str(path)],
                sample_start=0,
                sample_end=0,
            )
        self.assertEqual(counts, Counter({("AA", "BB", "CC"): 7}))

    def test_end_of_zero_spans_multiple_input_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            first = Path(tmp) / "a.fastq"
            second = Path(tmp) / "b.fastq"
            _write_r2(first, ["ACGTAABBCC"] * 3)
            _write_r2(second, ["ACGTAABBCC"] * 4)
            counts = calibration_counts(
                _StubCorrector({"AA", "BB", "CC"}),
                [str(first), str(second)],
                sample_start=0,
                sample_end=0,
            )
        self.assertEqual(counts, Counter({("AA", "BB", "CC"): 7}))

    def test_rejects_a_start_beyond_the_library(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "r2.fastq"
            _write_r2(path, ["ACGTAABBCC"] * 3)
            with self.assertRaisesRegex(ValueError, "only 3 R2 records exist"):
                calibration_counts(
                    _StubCorrector({"AA", "BB", "CC"}),
                    [str(path)],
                    sample_start=10,
                    sample_end=0,
                )

    def test_rejects_an_empty_window(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "r2.fastq"
            _write_r2(path, ["ACGTAABBCC"] * 3)
            with self.assertRaisesRegex(ValueError, "non-empty"):
                calibration_counts(
                    _StubCorrector({"AA", "BB", "CC"}),
                    [str(path)],
                    sample_start=5,
                    sample_end=5,
                )


if __name__ == "__main__":
    unittest.main()
