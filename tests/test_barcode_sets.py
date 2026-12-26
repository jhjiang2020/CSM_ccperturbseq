"""Tests of scripts/barcode_sets.py and scripts/import_stock_barcode_sets.py.

Covers DESIGN.md section 4.1: the csm-barcode-set v1 format, table_sha256, the
pinned hashes of the five tracked planner sets, every per-set load-time check,
set-library discovery, stock pins and the stock importer.
"""

import hashlib
import itertools
import json
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from scripts import barcode_sets as bs
from scripts import import_stock_barcode_sets as importer

ROOT = Path(__file__).resolve().parents[1]
CUSTOM_DIR = ROOT / "references" / "barcode_sets" / "custom"
STOCK_DIR = ROOT / "references" / "barcode_sets" / "stock"
STOCK_READY = (STOCK_DIR / "parse-v1.tsv").exists()
STOCK_SKIP = (
    "stock barcode sets are not imported; run "
    "python scripts/import_stock_barcode_sets.py --parse-dir <paths.splitpipe_dir>"
)

# DESIGN.md section 4.1: set_id -> (rows, table_sha256). Never edit these to
# make a test pass; a mismatch means the tracked file or the planner changed.
PINNED_PLANNER_SETS = {
    "csm-A-L-rank2": (96, "41d7e313785b8a52c3f5c0cea3ac5784387cb497547dba78051dd2e12c5dd7be"),
    "csm-B-L-rank2": (96, "20bdaf8109c528cb5509ad1398e9a5126ac0f7e4b48d0e8c61dfa457312fd887"),
    "csm-B-L-rank3": (96, "23cfced87258847e590eb79b4b0bd514a551a2f9e1aea979ca8cfcfeabc9a6a1"),
    "csm-B-L-rank4": (96, "9bb4e3f6693c634a9a20bf675a920133f840c8c1b1ea515af683c5b94b8af91e"),
    "csm-B-R1-rank2": (192, "c9f172560e209c16b132a1034a73297d5dcf653876995c75437618b5afe80eb4"),
}

# SHA-256 of the tracked file bytes (header lines included): the planner export
# named below, installed byte for byte (DESIGN.md section 14, item 5). The same
# rule applies: a mismatch means the tracked file changed, not that the pin is old.
PLANNER_EXPORT = "ccperturbseq-planner barcode-data 2026-12-24.1"
PINNED_PLANNER_FILES = {
    "csm-A-L-rank2": "0cfa1257ef45ab34ad700615409b14755e06c825f99141f9a9d30b65891ed51c",
    "csm-B-L-rank2": "712b72629bd95676c32c5534d83f6d881e9b8c7219072411042bd662f0ad2724",
    "csm-B-L-rank3": "182599c4505e7f20f5da5bad9066a67385da87b2cdfc3e99114e5fc7ec88303c",
    "csm-B-L-rank4": "75d5ea62bfabc8bde15ea8a0fb4bd3ce4f2a8a1d46cdc1fc0161e4fe6b2acfec",
    "csm-B-R1-rank2": "10b7dbea29053aef4389a8684cc8e72c2059b9fdf9ccef3360155cb8507bb828",
}

LIGATION_ROWS = [
    (1, "A1", "L", "AAAAAAAA", "demo:p1.A1", 1),
    (1, "A2", "L", "AAACCCGG", "demo:p1.A2", 2),
    (1, "B1", "L", "CCGGTTAA", "demo:p1.B1", 3),
]


def demo_set(set_id="demo", rows=LIGATION_ROWS, allowed_rounds=(2, 3), **keywords):
    return bs.make_barcode_set(set_id, rows, allowed_rounds=allowed_rounds, **keywords)


def write_demo(folder, set_id="demo", **keywords):
    barcode_set = demo_set(set_id, **keywords)
    return Path(bs.write_barcode_set(barcode_set, Path(folder) / f"{set_id}.tsv"))


class TableHashTest(unittest.TestCase):
    def test_hash_is_sha256_of_tab_joined_fields_without_uid(self):
        rows = [bs.BarcodeSetRow(*row) for row in LIGATION_ROWS]
        text = "1\tA1\tL\tAAAAAAAA\t1\n1\tA2\tL\tAAACCCGG\t2\n1\tB1\tL\tCCGGTTAA\t3"
        self.assertEqual(bs.table_sha256(rows), hashlib.sha256(text.encode("ascii")).hexdigest())

    def test_uid_and_header_do_not_enter_the_hash(self):
        renamed = [(p, w, s, q, f"other-{b}", b) for p, w, s, q, _, b in LIGATION_ROWS]
        self.assertEqual(
            demo_set().table_sha256,
            demo_set("renamed", renamed, description="x", source="y").table_sha256,
        )

    def test_row_order_enters_the_hash(self):
        self.assertNotEqual(
            demo_set().table_sha256, demo_set(rows=LIGATION_ROWS[::-1]).table_sha256
        )


class TrackedPlannerSetsTest(unittest.TestCase):
    def test_table_sha256_equals_the_design_literals(self):
        for set_id, (n_rows, digest) in PINNED_PLANNER_SETS.items():
            with self.subTest(set_id=set_id):
                barcode_set = bs.read_barcode_set(CUSTOM_DIR / f"{set_id}.tsv")
                self.assertEqual(barcode_set.set_id, set_id)
                self.assertEqual(len(barcode_set.rows), n_rows)
                self.assertEqual(barcode_set.table_sha256, digest)
                self.assertEqual(bs.table_sha256(barcode_set.rows), digest)

    def test_file_sha256_equals_the_planner_export(self):
        self.assertEqual(sorted(PINNED_PLANNER_FILES), sorted(PINNED_PLANNER_SETS))
        for set_id, digest in PINNED_PLANNER_FILES.items():
            with self.subTest(set_id=set_id):
                raw = (CUSTOM_DIR / f"{set_id}.tsv").read_bytes()
                self.assertEqual(hashlib.sha256(raw).hexdigest(), digest)
                self.assertIn(f"# source={PLANNER_EXPORT}\n".encode("ascii"), raw)

    def test_only_the_five_pinned_sets_are_tracked(self):
        found = sorted(p.stem for p in CUSTOM_DIR.glob("*.tsv") if not p.name.startswith("."))
        self.assertEqual(found, sorted(PINNED_PLANNER_SETS))

    def test_file_bytes_are_ascii_lf_with_one_trailing_newline_and_round_trip(self):
        for set_id in PINNED_PLANNER_SETS:
            with self.subTest(set_id=set_id):
                path = CUSTOM_DIR / f"{set_id}.tsv"
                raw = path.read_bytes()
                self.assertTrue(raw.isascii())
                self.assertNotIn(b"\r", raw)
                self.assertTrue(raw.endswith(b"\n") and not raw.endswith(b"\n\n"))
                self.assertEqual(bs.format_barcode_set(bs.read_barcode_set(path)).encode(), raw)

    def test_ligation_sets_follow_the_planner_row_rules(self):
        wells = [bs.well_name(position) for position in range(1, 97)]
        for set_id in ("csm-A-L-rank2", "csm-B-L-rank2", "csm-B-L-rank3", "csm-B-L-rank4"):
            with self.subTest(set_id=set_id):
                barcode_set = bs.read_barcode_set(CUSTOM_DIR / f"{set_id}.tsv")
                self.assertEqual(barcode_set.allowed_rounds, (2, 3))
                self.assertEqual(barcode_set.plates, 1)
                self.assertEqual([row.well for row in barcode_set.rows], wells)
                self.assertEqual([row.bci for row in barcode_set.rows], list(range(1, 97)))
                self.assertEqual({row.stype for row in barcode_set.rows}, {"L"})
                self.assertEqual(barcode_set.rows[0].uid, f"{set_id}:p1.A1")

    def test_round1_set_lists_t_rows_then_r_rows(self):
        wells = [bs.well_name(position) for position in range(1, 97)]
        barcode_set = bs.read_barcode_set(CUSTOM_DIR / "csm-B-R1-rank2.tsv")
        self.assertEqual(barcode_set.allowed_rounds, (1,))
        self.assertEqual([row.stype for row in barcode_set.rows], ["T"] * 96 + ["R"] * 96)
        self.assertEqual([row.well for row in barcode_set.rows], wells + wells)
        self.assertEqual([row.bci for row in barcode_set.rows], list(range(1, 193)))
        self.assertEqual(barcode_set.rows[0].uid, "csm-B-R1-rank2:p1.A1.T")
        self.assertEqual(barcode_set.rows[96].uid, "csm-B-R1-rank2:p1.A1.R")
        self.assertEqual(len(barcode_set.wells), 96)

    def test_list_b_ranks_are_disjoint(self):
        ranks = [
            set(bs.read_barcode_set(CUSTOM_DIR / f"csm-B-L-rank{rank}.tsv").sequences)
            for rank in (2, 3, 4)
        ]
        for first, second in itertools.combinations(ranks, 2):
            self.assertFalse(first & second)


class WellHelpersTest(unittest.TestCase):
    def test_row_major_positions(self):
        self.assertEqual(bs.well_position("A1"), 1)
        self.assertEqual(bs.well_position("A12"), 12)
        self.assertEqual(bs.well_position("B1"), 13)
        self.assertEqual(bs.well_position("H12"), 96)
        self.assertEqual([bs.well_name(p) for p in (1, 12, 13, 96)], ["A1", "A12", "B1", "H12"])

    def test_zero_padded_and_out_of_grid_wells_are_rejected(self):
        for well in ("A01", "I1", "A13", "a1", "A0"):
            with self.subTest(well=well), self.assertRaises(bs.BarcodeSetError):
                bs.well_position(well)


class SetLoadChecksTest(unittest.TestCase):
    """One test per load-time check of a single set (DESIGN.md section 4.1)."""

    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.folder = Path(self.temporary.name)
        self.addCleanup(self.temporary.cleanup)

    def edited(self, transform, name="demo.tsv"):
        """Write the demo set with ``transform`` applied to its text; return the path."""
        text = bs.format_barcode_set(demo_set())
        path = self.folder / name
        path.write_bytes(transform(text).encode("utf-8"))
        return path

    def assert_rejected(self, path, fragment):
        with self.assertRaises(bs.BarcodeSetError) as caught:
            bs.read_barcode_set(path)
        self.assertIn(fragment, str(caught.exception))
        self.assertIn(str(path), str(caught.exception))

    def test_valid_file_round_trips(self):
        path = write_demo(self.folder)
        loaded = bs.read_barcode_set(path)
        self.assertEqual(loaded.rows, demo_set().rows)
        self.assertEqual(loaded.sequence_length, 8)
        self.assertEqual(loaded.max_bci, 3)
        self.assertEqual(loaded.wells, frozenset({(1, "A1"), (1, "A2"), (1, "B1")}))

    def test_cr_line_ends_are_stripped(self):
        path = self.edited(lambda text: text.replace("\n", "\r\n"))
        self.assertEqual(bs.read_barcode_set(path).table_sha256, demo_set().table_sha256)

    def test_first_line_must_be_the_format_line(self):
        self.assert_rejected(self.edited(lambda t: t.replace("v1", "v2", 1)), "first line")

    def test_non_ascii_is_rejected(self):
        self.assert_rejected(self.edited(lambda t: t.replace("demo:p1.A1", "d\u00e9mo")), "ASCII")

    def test_unknown_header_key(self):
        path = self.edited(lambda t: t.replace("# plates=1", "# plates=1\n# colour=red"))
        self.assert_rejected(path, "unknown header key 'colour'")

    def test_missing_header_key(self):
        path = self.edited(lambda t: t.replace("# source=\n", ""))
        self.assert_rejected(path, "header is missing source")

    def test_header_hash_must_match_rows(self):
        path = self.edited(lambda t: t.replace("AAACCCGG", "AAACCCGT"))
        self.assert_rejected(path, "does not match the rows")

    def test_header_plate_count_must_match_rows(self):
        self.assert_rejected(self.edited(lambda t: t.replace("# plates=1", "# plates=2")), "plates=2")

    def test_file_name_must_be_the_set_id(self):
        self.assert_rejected(self.edited(lambda t: t, name="other.tsv"), "file name")

    def test_wrong_column_header(self):
        path = self.edited(lambda t: t.replace("plate\twell", "well\tplate"))
        self.assert_rejected(path, "column names")

    def test_duplicate_sequence(self):
        rows = LIGATION_ROWS + [(1, "B2", "L", "AAAAAAAA", "demo:p1.B2", 4)]
        with self.assertRaisesRegex(bs.BarcodeSetError, "duplicate sequence 'AAAAAAAA'"):
            demo_set(rows=rows)

    def test_duplicate_plate_well_stype(self):
        rows = LIGATION_ROWS + [(1, "A1", "L", "GGGGTTTT", "demo:x", 4)]
        with self.assertRaisesRegex(bs.BarcodeSetError, r"duplicate \(plate, well, stype\)"):
            demo_set(rows=rows)

    def test_round1_well_may_hold_one_t_and_one_r(self):
        rows = [(1, "A1", "T", "AAAAAAAA", "t", 1), (1, "A1", "R", "CCCCGGGG", "r", 2)]
        self.assertEqual(len(demo_set(rows=rows, allowed_rounds=(1,)).wells), 1)

    def test_duplicate_bci_and_uid(self):
        with self.assertRaisesRegex(bs.BarcodeSetError, "duplicate bci 1"):
            demo_set(rows=LIGATION_ROWS + [(1, "B2", "L", "GGGGTTTT", "demo:x", 1)])
        with self.assertRaisesRegex(bs.BarcodeSetError, "duplicate uid"):
            demo_set(rows=LIGATION_ROWS + [(1, "B2", "L", "GGGGTTTT", "demo:p1.A1", 4)])

    def test_one_sequence_length_per_set(self):
        rows = LIGATION_ROWS + [(1, "B2", "L", "GGGGTTT", "demo:x", 4)]
        with self.assertRaisesRegex(bs.BarcodeSetError, "several lengths"):
            demo_set(rows=rows)

    def test_field_grammar(self):
        bad_rows = {
            "zero padding": (1, "A01", "L", "GGGGTTTT", "u", 4),
            "A, C, G, T": (1, "B2", "L", "ggggtttt", "u", 4),
            "A, C, G, T only": (1, "B2", "L", "GGGGTTTN", "u", 4),
            "stype": (1, "B2", "X_ibh", "GGGGTTTT", "u", 4),
            "leading zeros": ("01", "B2", "L", "GGGGTTTT", "u", 4),
            "bci": (1, "B2", "L", "GGGGTTTT", "u", "0"),
            "uid": (1, "B2", "L", "GGGGTTTT", "", 4),
            "expected 6": (1, "B2", "L", "GGGGTTTT", "u"),
        }
        for fragment, row in bad_rows.items():
            with self.subTest(row=row), self.assertRaises(bs.BarcodeSetError) as caught:
                demo_set(rows=LIGATION_ROWS + [row])
            self.assertIn(fragment.split(" only")[0], str(caught.exception))

    def test_allowed_rounds_must_fit_the_stype(self):
        with self.assertRaisesRegex(bs.BarcodeSetError, "does not fit stype"):
            demo_set(allowed_rounds=(1,))
        with self.assertRaisesRegex(bs.BarcodeSetError, "does not fit stype"):
            demo_set(allowed_rounds=(1, 2))
        with self.assertRaisesRegex(bs.BarcodeSetError, "ascending list"):
            demo_set(allowed_rounds=(3, 2))
        with self.assertRaisesRegex(bs.BarcodeSetError, "ascending list"):
            demo_set(allowed_rounds=())

    def test_set_id_rules(self):
        for set_id in ("1abc", "has.dot", "has space", "A1", "h12", "p2", "P2.A1", "x" * 65, ""):
            with self.subTest(set_id=set_id), self.assertRaises(bs.BarcodeSetError):
                demo_set(set_id)
        for set_id in ("csm-B-L-rank2", "parse-n141_R1_v3_8", "x" * 64, "A13", "plate2"):
            with self.subTest(set_id=set_id):
                self.assertEqual(demo_set(set_id).set_id, set_id)

    def test_wells_may_be_any_subset_of_the_grid(self):
        rows = [(1, "C5", "L", "AAAAAAAA", "u1", 7), (2, "H12", "L", "CCCCGGGG", "u2", 300)]
        barcode_set = demo_set(rows=rows)
        self.assertEqual(barcode_set.plates, 2)
        self.assertEqual(barcode_set.max_bci, 300)


class SetLibraryTest(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.first = Path(self.temporary.name) / "first"
        self.second = Path(self.temporary.name) / "second"
        self.first.mkdir()
        self.second.mkdir()
        self.addCleanup(self.temporary.cleanup)

    def test_discovery_over_directories_and_missing_directory(self):
        write_demo(self.first, "alpha")
        write_demo(self.second, "beta")
        library = bs.load_set_library([self.first, self.second, self.first / "absent"])
        self.assertEqual(sorted(library.sets), ["alpha", "beta"])
        self.assertEqual(library.get("alpha").set_id, "alpha")

    def test_hidden_files_are_ignored(self):
        write_demo(self.first, "alpha")
        (self.first / "._alpha.tsv").write_bytes(b"\x00\x05\x16\x07")
        self.assertEqual(sorted(bs.load_set_library([self.first]).sets), ["alpha"])

    def test_same_id_same_content_in_two_directories_is_accepted(self):
        write_demo(self.first, "alpha")
        write_demo(self.second, "alpha", description="a copy")
        library = bs.load_set_library([self.first, self.second])
        self.assertEqual(Path(library.get("alpha").path).parent, self.first)

    def test_same_id_different_content_in_two_directories_is_an_error(self):
        write_demo(self.first, "alpha")
        write_demo(self.second, "alpha", rows=LIGATION_ROWS[:2])
        with self.assertRaisesRegex(bs.BarcodeSetError, "exists twice with different content"):
            bs.load_set_library([self.first, self.second])

    def test_invalid_file_in_a_directory_fails_the_load(self):
        (self.first / "broken.tsv").write_text("not a barcode set\n")
        with self.assertRaisesRegex(bs.BarcodeSetError, "first line"):
            bs.load_set_library([self.first])

    def test_missing_stock_set_names_the_importer(self):
        library = bs.load_set_library([self.first])
        with self.assertRaises(bs.BarcodeSetError) as caught:
            library.get("parse-v1")
        self.assertIn("import_stock_barcode_sets.py --parse-dir", str(caught.exception))

    def test_missing_custom_set_lists_what_exists(self):
        write_demo(self.first, "alpha")
        with self.assertRaisesRegex(bs.BarcodeSetError, "available: alpha"):
            bs.load_set_library([self.first]).get("gamma")

    def test_same_sequences_in_different_wells_are_reported(self):
        swapped = [
            (1, "A2", "L", "AAAAAAAA", "s:1", 1),
            (1, "A1", "L", "AAACCCGG", "s:2", 2),
            (1, "B1", "L", "CCGGTTAA", "s:3", 3),
        ]
        write_demo(self.first, "alpha")
        write_demo(self.first, "copy")  # same wells: not reported
        write_demo(self.first, "swapped", rows=swapped)
        pairs = bs.load_set_library([self.first]).same_sequences_different_wells()
        self.assertEqual(pairs, [("alpha", "swapped"), ("copy", "swapped")])


class StockPinTest(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.folder = Path(self.temporary.name)
        self.addCleanup(self.temporary.cleanup)
        self.pins = self.folder / "stock_expected.json"

    def write_pins(self, sets):
        self.pins.write_text(json.dumps({"schema": 1, "parse_version": "test", "sets": sets}))

    def load(self, **keywords):
        return bs.load_set_library([self.folder], stock_expected_path=self.pins, **keywords)

    def test_tracked_allowed_rounds_table(self):
        self.assertEqual(bs.stock_allowed_rounds("v1", {"L"}), ((2, 3), None))
        self.assertEqual(bs.stock_allowed_rounds("R3_v3", {"L"}), ((3,), None))
        self.assertEqual(bs.stock_allowed_rounds("r2_megaPlus", {"L"}), ((2,), None))
        self.assertEqual(bs.stock_allowed_rounds("r3_megaPlus", {"L"}), ((3,), None))
        for name in ("v2", "n24_v4", "n99_v5", "n198_v5", "n38_R1_v3_8", "n141_R1_v3_8", "n302_R1_v3_8"):
            self.assertEqual(bs.stock_allowed_rounds(name, {"T", "R"}), ((1,), None))

    def test_unknown_stock_name_falls_back_to_stype_with_a_warning(self):
        rounds, warning = bs.stock_allowed_rounds("future_set", {"T", "R"})
        self.assertEqual(rounds, (1,))
        self.assertIn("future_set", warning)
        rounds, warning = bs.stock_allowed_rounds("future_lig", {"L"})
        self.assertEqual(rounds, (2, 3))
        self.assertIsNotNone(warning)
        with self.assertRaises(bs.BarcodeSetError):
            bs.stock_allowed_rounds("mixed", {"T", "L"})

    def test_matching_stock_set_loads(self):
        barcode_set = demo_set("parse-demo")
        write_demo(self.folder, "parse-demo")
        self.write_pins({"parse-demo": {"rows": 3, "table_sha256": barcode_set.table_sha256}})
        self.assertIn("parse-demo", self.load().sets)

    def test_stock_set_with_another_hash_is_an_error_unless_accepted(self):
        write_demo(self.folder, "parse-demo")
        self.write_pins({"parse-demo": {"rows": 3, "table_sha256": "0" * 64}})
        with self.assertRaises(bs.BarcodeSetError) as caught:
            self.load()
        self.assertIn("accept_unpinned_stock", str(caught.exception))
        self.assertIn("import_stock_barcode_sets.py", str(caught.exception))
        self.assertIn("parse-demo", self.load(accept_unpinned_stock=True).sets)

    def test_unlisted_stock_set_is_an_error_unless_accepted(self):
        write_demo(self.folder, "parse-demo")
        self.write_pins({})
        with self.assertRaisesRegex(bs.BarcodeSetError, "not listed"):
            self.load()
        self.assertIn("parse-demo", self.load(accept_unpinned_stock=True).sets)

    def test_known_stock_name_must_keep_its_tracked_allowed_rounds(self):
        barcode_set = demo_set("parse-R3_v3")  # header says 2,3; the table says 3
        write_demo(self.folder, "parse-R3_v3")
        self.write_pins({"parse-R3_v3": {"rows": 3, "table_sha256": barcode_set.table_sha256}})
        with self.assertRaisesRegex(bs.BarcodeSetError, "allowed_rounds=2,3 differs"):
            self.load()

    def test_custom_sets_are_not_pinned(self):
        write_demo(self.folder, "alpha")
        self.write_pins({})
        self.assertIn("alpha", self.load().sets)

    def test_tracked_pin_file_holds_hashes_and_row_counts_only(self):
        payload = json.loads((ROOT / bs.STOCK_EXPECTED_RELATIVE).read_text())
        self.assertEqual(payload["schema"], 1)
        self.assertEqual(payload["parse_version"], "1.6.4")
        self.assertEqual(
            sorted(payload["sets"]),
            sorted(f"parse-{name}" for name in bs.STOCK_ALLOWED_ROUNDS),
        )
        for set_id, entry in payload["sets"].items():
            with self.subTest(set_id=set_id):
                self.assertEqual(sorted(entry), ["rows", "table_sha256"])
                self.assertRegex(entry["table_sha256"], r"^[0-9a-f]{64}$")
                self.assertIsInstance(entry["rows"], int)

    @unittest.skipUnless(STOCK_READY, STOCK_SKIP)
    def test_imported_stock_sets_match_the_tracked_pins(self):
        library = bs.load_set_library([CUSTOM_DIR, STOCK_DIR])
        expected = bs.load_stock_expected()
        for set_id, pin in expected.items():
            with self.subTest(set_id=set_id):
                self.assertEqual(library.get(set_id).table_sha256, pin["table_sha256"])
                self.assertEqual(len(library.get(set_id).rows), pin["rows"])
                self.assertEqual(
                    library.get(set_id).allowed_rounds,
                    bs.STOCK_ALLOWED_ROUNDS[set_id[len("parse-"):]],
                )
        self.assertEqual(len(library.get("parse-n141_R1_v3_8").wells), 48)
        self.assertEqual(library.get("parse-r2_megaPlus").plates, 2)

    @unittest.skipUnless(STOCK_READY, STOCK_SKIP)
    def test_planner_list_a_and_megaplus_plate_two_are_indistinguishable_by_sequence(self):
        pairs = bs.load_set_library([CUSTOM_DIR, STOCK_DIR]).same_sequences_different_wells()
        self.assertIn(("csm-A-L-rank2", "parse-r2_megaPlus:p2"), pairs)


def levenshtein(first, second):
    previous = list(range(len(second) + 1))
    for i, a in enumerate(first, start=1):
        current = [i]
        for j, b in enumerate(second, start=1):
            current.append(min(previous[j] + 1, current[j - 1] + 1, previous[j - 1] + (a != b)))
        previous = current
    return previous[-1]


class BruteForceIndex:
    """Reference implementation of the pinned RoundIndex.build / candidates API."""

    def __init__(self, sequences, max_distance):
        self.sequences = list(sequences)
        self.max_distance = max_distance

    @classmethod
    def build(cls, sequences, max_distance):
        return cls(sequences, max_distance)

    def candidates(self, raw):
        distances = [(levenshtein(raw, sequence), sequence) for sequence in self.sequences]
        best = min(distance for distance, _ in distances)
        if best > self.max_distance:
            return None
        return best, tuple(sequence for distance, sequence in distances if distance == best)


class OffByOneIndex(BruteForceIndex):
    """An index that wrongly drops one candidate of every ambiguous key."""

    def candidates(self, raw):
        found = super().candidates(raw)
        if found is None or len(found[1]) == 1:
            return found
        return found[0], found[1][:1]


class StockImporterTest(unittest.TestCase):
    """The importer on a synthetic Parse barcode folder with 4-nt barcodes."""

    ROWS = [
        # bci, sequence, uid, well, stype, plate
        ("1", "AAAA", "pbs_1", "A1", "R", "1"),
        ("2", "CCCC", "pbs_2", "A2", "R", "1"),
        ("7", "AATT", "pbs_3", "A1", "T", "1"),
        ("8", "GGCC", "pbs_4", "A2", "T", "1"),
        ("20", "AAAC", "pbs_x1", "A1", "X_ibh", "1"),
        ("21", "TTTT", "pbs_x2", "A2", "RTX_ibh", "1"),
    ]

    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name)
        self.addCleanup(self.temporary.cleanup)
        self.barcodes = self.root / "install" / "splitpipe" / "barcodes"
        self.barcodes.mkdir(parents=True)
        self.out = self.root / "stock"
        self.pins = self.root / "stock_expected.json"
        lines = ["bci,sequence,uid,well,stype,plate"] + [",".join(row) for row in self.ROWS]
        (self.barcodes / "bc_data_demo.csv").write_bytes("\r\n".join(lines).encode() + b"\r\n")
        (self.barcodes / "bc_dict_demo.json").write_text(json.dumps(self.shipped_dictionary()))

    def shipped_dictionary(self):
        """Layers 0-3 over all six rows, as the vendor table is built."""
        everything = [row[1] for row in self.ROWS]
        layers = {str(distance): {} for distance in range(4)}
        for letters in itertools.product("ACGT", repeat=4):
            key = "".join(letters)
            for sequence in everything:
                distance = levenshtein(key, sequence)
                if distance <= 3:
                    layers[str(distance)].setdefault(key, []).append(sequence)
        return layers

    def run_import(self, **keywords):
        keywords.setdefault("index_class", BruteForceIndex)
        keywords.setdefault("expected_path", self.pins)
        return importer.import_stock_sets(self.root / "install", self.out, **keywords)

    def test_finds_the_barcode_folder_from_the_install_root_or_directly(self):
        self.assertEqual(importer.find_barcode_dir(self.root / "install"), self.barcodes)
        self.assertEqual(importer.find_barcode_dir(self.barcodes), self.barcodes)
        with self.assertRaises(importer.StockImportError):
            importer.find_barcode_dir(self.root)

    def test_keeps_exactly_t_r_l_rows_and_preserves_bci_uid_plate(self):
        report = self.run_import(write_expected_version="test")
        self.assertEqual(report["status"], "ok")
        imported = bs.read_barcode_set(self.out / "parse-demo.tsv")
        self.assertEqual(
            [tuple(row) for row in imported.rows],
            [
                (1, "A1", "R", "AAAA", "pbs_1", 1),
                (1, "A2", "R", "CCCC", "pbs_2", 2),
                (1, "A1", "T", "AATT", "pbs_3", 7),
                (1, "A2", "T", "GGCC", "pbs_4", 8),
            ],
        )
        self.assertEqual(imported.allowed_rounds, (1,))
        entry = report["sets"]["parse-demo"]
        self.assertEqual(entry["rows_in_source"], 6)
        self.assertEqual(entry["rows_kept"], 4)
        self.assertEqual(entry["rows_dropped_by_stype"], {"RTX_ibh": 1, "X_ibh": 1})
        self.assertNotIn("\r", (self.out / "parse-demo.tsv").read_text())
        self.assertTrue(any("allowed_rounds table" in text for text in report["warnings"]))

    def test_neighbourhood_equality_holds_for_a_correct_index(self):
        report = self.run_import(write_expected_version="test")
        neighbourhood = report["sets"]["parse-demo"]["neighbourhood"]
        self.assertEqual(neighbourhood["status"], "equal")
        self.assertEqual(neighbourhood["strings_queried"], 256)
        self.assertEqual(report["neighbourhood_check"], "passed")

    def test_neighbourhood_difference_fails_the_import_and_writes_no_set(self):
        report = self.run_import(write_expected_version="test", index_class=OffByOneIndex)
        self.assertEqual(report["status"], "failed")
        self.assertEqual(report["neighbourhood_check"], "failed")
        self.assertGreater(report["sets"]["parse-demo"]["neighbourhood"]["mismatches"], 0)
        self.assertFalse((self.out / "parse-demo.tsv").exists())
        self.assertTrue((self.out / importer.REPORT_NAME).exists())

    def test_filter_drops_non_kept_targets_and_emptied_keys(self):
        kept = frozenset({"AAAA", "CCCC", "AATT", "GGCC"})
        filtered = importer.filter_dictionary(self.shipped_dictionary(), kept)
        self.assertEqual(filtered["TTTT"], (2, frozenset({"AATT"})))  # exact RTX row dropped
        self.assertNotIn("TTTG", filtered)  # its only target within 2 was the RTX row
        self.assertEqual(filtered["AAAC"], (1, frozenset({"AAAA"})))  # exact X row dropped
        self.assertEqual(filtered["AAAA"], (0, frozenset({"AAAA"})))
        self.assertTrue(all(distance <= 2 for distance, _ in filtered.values()))

    def test_pin_written_then_checked(self):
        self.run_import(write_expected_version="test")
        pins = json.loads(self.pins.read_text())
        self.assertEqual(pins["parse_version"], "test")
        self.assertEqual(sorted(pins["sets"]["parse-demo"]), ["rows", "table_sha256"])
        self.assertEqual(self.run_import()["sets"]["parse-demo"]["pin"], "match")

    def test_unpinned_table_is_an_error_unless_accepted(self):
        self.pins.write_text(json.dumps({"schema": 1, "sets": {}}))
        report = self.run_import()
        self.assertEqual(report["status"], "failed")
        self.assertFalse((self.out / "parse-demo.tsv").exists())
        accepted = self.run_import(accept_different_version=True)
        self.assertEqual(accepted["status"], "ok")
        self.assertTrue((self.out / "parse-demo.tsv").exists())

    def test_absent_decoder_module_is_recorded_as_skipped(self):
        with mock.patch.object(importer, "round_index_class", return_value=None):
            report = self.run_import(write_expected_version="test", index_class=None)
        self.assertEqual(report["status"], "ok")
        self.assertEqual(report["neighbourhood_check"], "skipped (decoder module absent)")
        self.assertEqual(
            report["sets"]["parse-demo"]["neighbourhood"]["status"],
            "skipped (decoder module absent)",
        )

    def test_command_line_exit_status(self):
        self.pins.write_text(json.dumps({"schema": 1, "sets": {}}))
        arguments = ["--parse-dir", str(self.root / "install"), "--out-dir", str(self.out)]
        with mock.patch.object(bs, "STOCK_EXPECTED_RELATIVE", str(self.pins)), mock.patch.object(
            importer, "round_index_class", return_value=BruteForceIndex
        ), mock.patch("sys.stdout"), mock.patch("sys.stderr"):
            self.assertEqual(importer.main(arguments), 1)
            self.assertEqual(importer.main(arguments + ["--accept-different-version"]), 0)
            self.assertEqual(importer.main(["--parse-dir", str(self.root), "--out-dir", str(self.out)]), 1)

    def test_native_index_agrees_with_the_reference_on_the_synthetic_set(self):
        index_class = importer.round_index_class()
        if index_class is None:
            self.skipTest("scripts/barcode_decoder.py (package WP1b) is not present")
        report = self.run_import(write_expected_version="test", index_class=index_class)
        self.assertEqual(report["sets"]["parse-demo"]["neighbourhood"]["status"], "equal")


if __name__ == "__main__":
    unittest.main()
