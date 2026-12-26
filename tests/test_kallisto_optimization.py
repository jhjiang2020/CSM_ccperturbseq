"""Performance-related contracts of the native counter that must not change results.

Spool aggregation of adjacent records, barcode shards that never split a cell,
and a deterministic gzip molecule table that does not depend on the worker
count (DESIGN.md sections 7.3 and 7.6).
"""
import gzip
import sqlite3
import tempfile
import unittest
from pathlib import Path

import numpy as np

from scripts import kallisto_count_parallel as parallel
from scripts.run_star_fractional import _Spooler

# The module, not its classes: importing a TestCase here would run its tests twice.
try:
    from tests import test_kallisto_backend as backend
except ImportError:
    import test_kallisto_backend as backend


class SpoolTests(unittest.TestCase):
    def test_adjacent_records_are_aggregated_and_others_kept(self):
        connection = sqlite3.connect(":memory:")
        connection.execute("CREATE TABLE reads (barcode TEXT, umi TEXT, ec INTEGER, n INTEGER)")
        spooler = _Spooler(connection)
        for row in [("A", "U1", 0)] * 3 + [("A", "U2", 0), ("A", "U1", 0), ("B", "U1", 1), ("B", "U1", 1)]:
            spooler.add(*row)
        spooler.finish()
        rows = connection.execute("SELECT barcode, umi, ec, n FROM reads ORDER BY rowid").fetchall()
        self.assertEqual(rows, [("A", "U1", 0, 3), ("A", "U2", 0, 1), ("A", "U1", 0, 1), ("B", "U1", 1, 2)])
        # Summing per key gives the unaggregated totals.
        self.assertEqual(connection.execute(
            "SELECT SUM(n) FROM reads WHERE barcode='A' AND umi='U1'").fetchone()[0], 4)


class ShardTests(unittest.TestCase):
    def test_shards_cover_every_barcode_once_and_never_split_one(self):
        connection = sqlite3.connect(":memory:")
        connection.execute("CREATE TABLE reads (barcode TEXT, umi TEXT, ec INTEGER, n INTEGER)")
        rng = np.random.default_rng(5)
        barcodes = [f"BC{index:03d}" for index in range(40)]
        rows = [(barcode, f"U{j}", 0, 1) for barcode in barcodes for j in range(int(rng.integers(1, 30)))]
        connection.executemany("INSERT INTO reads VALUES (?,?,?,?)", rows)
        for workers in (1, 3, 8):
            ranges = parallel.barcode_shards(connection, workers)
            covered = [barcode for first, last in ranges for barcode in barcodes if first <= barcode <= last]
            self.assertEqual(covered, barcodes)
            self.assertLessEqual(len(ranges), workers * 4 + 1)


class AssignmentOutputTests(unittest.TestCase):
    def test_gzip_table_is_deterministic_across_worker_counts(self):
        outputs = []
        for threads in (1, 2):
            with tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                options = backend.NativeBusTests.options(None, gene_assignment="fractional")
                backend.native_fixture(root, options, threads=threads)
                # Re-run the shared counter with a gzip destination.
                from scripts.run_kallisto_gex import count_native
                import pandas as pd
                genes = pd.DataFrame([["A", "Alpha", "human"], ["B", "Beta", "human"]],
                                     columns=["gene_id", "gene_name", "genome"])
                lookup = {"AACCGG": ("01_02_03", "1_2_3", "T", "AA_CC_GG"),
                          "TTCCGG": ("01_02_03", "4_2_3", "R", "TT_CC_GG")}
                count_native(root / "output.bus", root / "transcripts.txt", root / "matrix.ec",
                             root / "reference", genes, lookup, 6, 4, root / "again.sqlite",
                             root / "tscp_assignment.csv.gz", options, threads=threads)
                outputs.append((root / "tscp_assignment.csv.gz").read_bytes())
        self.assertEqual(outputs[0], outputs[1])
        header = outputs[0][:10]
        self.assertEqual(header[4:8], b"\x00\x00\x00\x00")
        text = gzip.decompress(outputs[0]).decode()
        self.assertTrue(text.startswith(",".join(parallel.ASSIGNMENT_COLUMNS) + "\n"))
        self.assertNotIn("\r", text)

    def test_plain_destination_stays_uncompressed(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "table.csv"
            with parallel.open_assignment_output(path) as handle:
                handle.write("a,b\n")
            self.assertEqual(path.read_text(), "a,b\n")


if __name__ == "__main__":
    unittest.main()
