"""Deterministic gzip writing, content hashes and the gRNA-arm step record.

Covers `scripts/grna_io.py` (`.agents/dev/native_gex_v3/cell_calling/
BARCODE_TO_CELL_DESIGN.md` section 4.2).
"""
import gzip
import io
import json
import os
import tempfile
import time
import unittest
from pathlib import Path
from unittest import mock

from scripts import grna_io
from scripts.grna_io import (
    atomic_text,
    content_sha256,
    deterministic_gzip_text,
    file_sha256,
    read_step_record,
    remove_step_record,
    verify_step_record,
    write_dataframe_gz,
    write_step_record,
)

TEXT = "barcode\tguide\tumi_count\n" + "".join(
    f"bc{i:05d}\tg{i % 7}\t{i % 13}\n" for i in range(2000)
)


class Workspace(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.dir = Path(self._tmp.name)

    def tearDown(self):
        self._tmp.cleanup()

    def write(self, name, text=TEXT, **kwargs):
        path = self.dir / name
        with deterministic_gzip_text(path, **kwargs) as handle:
            handle.write(text)
        return path

    def leftovers(self):
        return sorted(p.name for p in self.dir.iterdir() if p.name.endswith(".tmp"))


class GzipWriterTests(Workspace):
    def test_identical_bytes_across_time_and_names(self):
        first = self.write("a.tsv.gz")
        time.sleep(1.1)
        second = self.write("b.tsv.gz")
        self.assertEqual(first.read_bytes(), second.read_bytes())
        # The header carries mtime 0 and no file name (FLG byte 0).
        header = first.read_bytes()[:10]
        self.assertEqual(header[3], 0)
        self.assertEqual(header[4:8], b"\x00\x00\x00\x00")
        with gzip.open(first, "rt") as handle:
            self.assertEqual(handle.read(), TEXT)
        self.assertEqual(self.leftovers(), [])

    def test_identical_bytes_through_different_temporary_names(self):
        tokens = iter(["aaaaaaaaaaaa", "bbbbbbbbbbbb"])
        with mock.patch.object(grna_io.secrets, "token_hex", lambda n: next(tokens)):
            first = self.write("one/x.tsv.gz").read_bytes()
            second = self.write("two/x.tsv.gz").read_bytes()
        self.assertEqual(first, second)

    def test_failed_write_leaves_no_file(self):
        path = self.dir / "fail.tsv.gz"
        with self.assertRaisesRegex(RuntimeError, "boom"):
            with deterministic_gzip_text(path) as handle:
                handle.write(TEXT)
                raise RuntimeError("boom")
        self.assertFalse(path.exists())
        self.assertEqual(list(self.dir.iterdir()), [])

    def test_failed_write_keeps_previous_file(self):
        path = self.write("keep.tsv.gz", "old\n")
        with self.assertRaises(RuntimeError):
            with deterministic_gzip_text(path) as handle:
                handle.write("new\n")
                raise RuntimeError("boom")
        with gzip.open(path, "rt") as handle:
            self.assertEqual(handle.read(), "old\n")
        self.assertEqual(self.leftovers(), [])

    def test_newlines_are_not_translated(self):
        path = self.write("nl.txt.gz", "a\nb\n")
        with gzip.open(path, "rb") as handle:
            self.assertEqual(handle.read(), b"a\nb\n")

    def test_bad_level(self):
        for level in (-1, 10, 1.5, True):
            with self.assertRaisesRegex(ValueError, "compresslevel"):
                with deterministic_gzip_text(self.dir / "x.gz", compresslevel=level):
                    pass
        self.assertEqual(list(self.dir.iterdir()), [])

    def test_flush_does_not_change_the_bytes(self):
        reference = self.write("plain.tsv.gz").read_bytes()
        path = self.dir / "flushed.tsv.gz"
        lines = TEXT.splitlines(keepends=True)
        with deterministic_gzip_text(path) as handle:
            for number, line in enumerate(lines):
                handle.write(line)
                if number % 97 == 0:
                    handle.flush()
            handle.flush()
        self.assertEqual(path.read_bytes(), reference)
        # A sync flush would have written the empty stored block 00 00 ff ff.
        self.assertNotIn(b"\x00\x00\xff\xff", path.read_bytes())
        with gzip.open(path, "rt") as handle:
            self.assertEqual(handle.read(), TEXT)

    def test_temporary_file_removed_when_close_raises(self):
        class FailingClose(io.FileIO):
            failures = 0

            def close(self):
                super().close()
                if FailingClose.failures < 2:     # the success path and the cleanup
                    FailingClose.failures += 1
                    raise OSError("close failed")

        def open_failing(path):
            return FailingClose(os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o666), "wb")

        for writer in (deterministic_gzip_text, atomic_text):
            FailingClose.failures = 0
            path = self.dir / f"close_{writer.__name__}.txt"
            with self.subTest(writer=writer.__name__):
                with mock.patch.object(grna_io, "_open_new", open_failing):
                    with self.assertRaisesRegex(OSError, "close failed"):
                        with writer(path) as handle:
                            handle.write("x\n")
                self.assertEqual(FailingClose.failures, 2)
                self.assertFalse(path.exists())
                self.assertEqual(self.leftovers(), [])

    def test_atomic_text(self):
        path = self.dir / "plain.txt"
        with atomic_text(path) as handle:
            handle.write("x\n")
        self.assertEqual(path.read_bytes(), b"x\n")
        with self.assertRaises(RuntimeError):
            with atomic_text(self.dir / "never.txt") as handle:
                handle.write("y\n")
                raise RuntimeError("boom")
        self.assertFalse((self.dir / "never.txt").exists())
        self.assertEqual(self.leftovers(), [])


class HashTests(Workspace):
    def test_content_hash_ignores_level(self):
        fast = self.write("fast.gz", compresslevel=1)
        best = self.write("best.gz", compresslevel=9)
        self.assertNotEqual(fast.read_bytes(), best.read_bytes())
        self.assertNotEqual(file_sha256(fast), file_sha256(best))
        self.assertEqual(content_sha256(fast), content_sha256(best))
        plain = self.dir / "plain.tsv"
        plain.write_text(TEXT)
        self.assertEqual(content_sha256(plain), content_sha256(fast))
        self.assertEqual(content_sha256(plain), file_sha256(plain))

    def test_content_hash_of_foreign_gzip(self):
        # A gzip written with a file name and a time still hashes by content.
        foreign = self.dir / "foreign.gz"
        with gzip.open(foreign, "wt") as handle:
            handle.write(TEXT)
        self.assertEqual(content_sha256(foreign), content_sha256(self.write("own.gz")))


class DataFrameTests(Workspace):
    def setUp(self):
        super().setUp()
        try:
            import pandas as pd
        except ImportError:  # pragma: no cover - pandas is in both environments
            self.skipTest("pandas not installed")
        self.pd = pd
        self.frame = pd.DataFrame({"b": [1, 2], "a": ["NA", None], "c": [0.5, 1.25]})

    def test_explicit_columns_and_sep(self):
        path = self.dir / "f.tsv.gz"
        write_dataframe_gz(path, self.frame, sep="\t", columns=["a", "b"])
        with gzip.open(path, "rt") as handle:
            self.assertEqual(handle.read(), "a\tb\nNA\t1\n\t2\n")
        again = self.dir / "g.tsv.gz"
        write_dataframe_gz(again, self.frame, sep="\t", columns=["a", "b"])
        self.assertEqual(path.read_bytes(), again.read_bytes())

    def test_errors(self):
        with self.assertRaisesRegex(KeyError, "missing"):
            write_dataframe_gz(self.dir / "x.gz", self.frame, sep=",", columns=["z"])
        with self.assertRaisesRegex(ValueError, "duplicates"):
            write_dataframe_gz(self.dir / "x.gz", self.frame, sep=",", columns=["a", "a"])
        with self.assertRaises(TypeError):
            write_dataframe_gz(self.dir / "x.gz", {"a": [1]}, sep=",", columns=["a"])
        with self.assertRaises(TypeError):
            write_dataframe_gz(self.dir / "x.gz", self.frame, sep=",", columns="a")
        self.assertEqual(list(self.dir.iterdir()), [])


class StepRecordTests(Workspace):
    def make_outputs(self):
        out = self.dir / "grna_assignment"
        out.mkdir()
        ledger = out / "grna_umi_counts.csv.gz"
        with deterministic_gzip_text(ledger) as handle:
            handle.write(TEXT)
        stats = out / "grna_qc_stats.yaml"
        stats.write_text("n: 1\n")
        return out, ledger, stats

    def write_record(self, out, outputs, **overrides):
        arguments = dict(
            step="step4", library="C1",
            settings={"grna_matching": {"compat": None, "max_ibar_edits": 1},
                      "reference": ("abc", 1)},
            inputs={"step3_record_sha256": "f" * 64},
            outputs=outputs, extra={"legacy_step3": False},
        )
        arguments.update(overrides)
        return write_step_record(out / "C1_step4.complete.json", **arguments)

    def test_round_trip(self):
        out, ledger, stats = self.make_outputs()
        record = self.write_record(out, {"ledger": ledger, "stats": stats})
        loaded = read_step_record(out / "C1_step4.complete.json")
        self.assertEqual(loaded, record)
        body = loaded["body"]
        self.assertTrue(body["complete"])
        self.assertEqual(body["settings"]["reference"], ["abc", 1])
        self.assertEqual(body["outputs"]["ledger"]["path"], "grna_umi_counts.csv.gz")
        self.assertEqual(body["outputs"]["ledger"]["content_sha256"], content_sha256(ledger))
        self.assertEqual(body["outputs"]["ledger"]["file_sha256"], file_sha256(ledger))
        self.assertEqual(verify_step_record(out / "C1_step4.complete.json"), [])
        text = (out / "C1_step4.complete.json").read_text()
        self.assertEqual(json.loads(text), record)
        self.assertEqual(list(json.loads(text)), sorted(json.loads(text)))
        self.assertNotIn("created_at", body)

    def test_hash_does_not_depend_on_time(self):
        out, ledger, stats = self.make_outputs()
        first = self.write_record(out, [ledger, stats])
        with mock.patch.object(grna_io.datetime, "datetime") as fake:
            fake.now.return_value.isoformat.return_value = "2030-01-01T00:00:00+00:00"
            second = self.write_record(out, [ledger, stats])
        self.assertNotEqual(first["created_at"], second["created_at"])
        self.assertEqual(first["record_sha256"], second["record_sha256"])
        self.assertEqual(sorted(first["body"]["outputs"]),
                         ["grna_qc_stats.yaml", "grna_umi_counts.csv.gz"])

    def test_verify_detects_changed_output(self):
        out, ledger, stats = self.make_outputs()
        record_path = out / "C1_step4.complete.json"
        self.write_record(out, {"ledger": ledger, "stats": stats})
        stats.write_text("n: 2\n")
        problems = verify_step_record(record_path)
        self.assertEqual(len(problems), 1)
        self.assertIn("'stats' changed content", problems[0])

        stats.write_text("n: 1\n")
        with gzip.open(ledger, "wt", compresslevel=1) as handle:
            handle.write(TEXT)
        problems = verify_step_record(record_path)
        self.assertEqual(len(problems), 1)
        self.assertIn("recompressed", problems[0])

        ledger.unlink()
        self.assertIn("missing", verify_step_record(record_path)[0])

    def test_verify_detects_edited_or_missing_record(self):
        out, ledger, stats = self.make_outputs()
        record_path = out / "C1_step4.complete.json"
        self.assertIn("missing", verify_step_record(record_path)[0])
        self.assertIsNone(read_step_record(record_path))
        self.write_record(out, [ledger])
        record = json.loads(record_path.read_text())
        record["body"]["settings"]["grna_matching"]["compat"] = "v2_1"
        record_path.write_text(json.dumps(record))
        self.assertIn("record_sha256", verify_step_record(record_path)[0])
        with self.assertRaisesRegex(ValueError, "record_sha256"):
            read_step_record(record_path)
        record_path.write_text("{}")
        with self.assertRaisesRegex(ValueError, "not a csm-grna-step-record"):
            read_step_record(record_path)

    def test_record_removed_before_rewrite(self):
        out, ledger, stats = self.make_outputs()
        record_path = out / "C1_step4.complete.json"
        self.write_record(out, [ledger, stats])
        # The step protocol: remove the record, rewrite outputs, record last.
        self.assertTrue(remove_step_record(record_path))
        self.assertFalse(record_path.exists())
        self.assertFalse(remove_step_record(record_path))
        self.assertIn("missing", verify_step_record(record_path)[0])
        with deterministic_gzip_text(ledger) as handle:
            handle.write(TEXT + "extra\n")
        self.write_record(out, [ledger, stats])
        self.assertEqual(verify_step_record(record_path), [])

    def test_failed_record_write_leaves_no_record(self):
        out, ledger, stats = self.make_outputs()
        record_path = out / "C1_step4.complete.json"
        with self.assertRaisesRegex(FileNotFoundError, "does not exist"):
            self.write_record(out, [ledger, out / "absent.tsv.gz"])
        with self.assertRaisesRegex(TypeError, "'extra'"):
            self.write_record(out, [ledger], extra={"bad": object()})
        with self.assertRaisesRegex(ValueError, "step"):
            self.write_record(out, [ledger], step="")
        with self.assertRaisesRegex(ValueError, "share the file name"):
            self.write_record(out, [ledger, self.dir / ledger.name])
        self.assertFalse(record_path.exists())
        self.assertEqual(self.leftovers(), [])
        self.assertEqual(sorted(p.name for p in out.iterdir()),
                         ["grna_qc_stats.yaml", "grna_umi_counts.csv.gz"])

    def test_outputs_outside_record_directory_keep_their_path(self):
        out, ledger, stats = self.make_outputs()
        elsewhere = self.dir / "other.txt"
        elsewhere.write_text("z\n")
        record = self.write_record(out, {"ledger": ledger, "other": elsewhere})
        self.assertEqual(record["body"]["outputs"]["other"]["path"], str(elsewhere))
        self.assertEqual(verify_step_record(out / "C1_step4.complete.json"), [])

    def test_relative_outside_path_is_stored_absolute(self):
        out, ledger, stats = self.make_outputs()
        (self.dir / "other.txt").write_text("z\n")
        record_path = out / "C1_step4.complete.json"
        start = os.getcwd()
        try:
            os.chdir(self.dir)
            record = self.write_record(out, {"ledger": ledger, "other": "other.txt"})
            stored = record["body"]["outputs"]["other"]["path"]
            self.assertTrue(os.path.isabs(stored), stored)
            self.assertEqual(os.path.realpath(stored),
                             os.path.realpath(self.dir / "other.txt"))
            os.chdir(out)
            self.assertEqual(verify_step_record(record_path), [])
        finally:
            os.chdir(start)
        self.assertEqual(verify_step_record(record_path), [])

    def test_truncated_or_corrupt_gzip_is_a_problem(self):
        out, ledger, stats = self.make_outputs()
        record_path = out / "C1_step4.complete.json"
        self.write_record(out, {"ledger": ledger, "stats": stats})
        original = ledger.read_bytes()

        ledger.write_bytes(original[: len(original) // 2])           # truncated
        problems = verify_step_record(record_path)
        self.assertEqual(len(problems), 1)
        self.assertIn("'ledger'", problems[0])
        self.assertIn(str(ledger), problems[0])
        self.assertIn("unreadable", problems[0])

        corrupt = bytearray(original)                                  # damaged deflate data
        for index in range(20, min(len(corrupt) - 8, 200)):
            corrupt[index] ^= 0xFF
        ledger.write_bytes(bytes(corrupt))
        problems = verify_step_record(record_path)
        self.assertEqual(len(problems), 1)
        self.assertIn("'ledger'", problems[0])
        self.assertIn("unreadable", problems[0])

        ledger.write_bytes(original)
        self.assertEqual(verify_step_record(record_path), [])

    def test_match_record_path(self):
        match = self.dir / "grna_matches" / "L1_grna_matches.tsv.gz"
        self.assertEqual(grna_io.match_record_path(match, "L1"),
                         self.dir / "grna_matches" / "L1_grna_matches.record.json")
        self.assertEqual(grna_io.match_record_path(str(match), "L1"),
                         grna_io.match_record_path(match, "L1"))
        self.assertTrue(str(grna_io.match_record_path(match, "L1")).endswith(
            grna_io.MATCH_RECORD_SUFFIX))
        for bad in ("", None):
            with self.assertRaises(ValueError):
                grna_io.match_record_path(match, bad)

    def test_relative_paths_survive_a_move(self):
        out, ledger, stats = self.make_outputs()
        self.write_record(out, [ledger, stats])
        moved = self.dir / "moved"
        os.rename(out, moved)
        self.assertEqual(verify_step_record(moved / "C1_step4.complete.json"), [])


class CodeIdentityTest(unittest.TestCase):
    """DESIGN.md 18.2 item 7: code_sha256 over the sorted (relative path, file
    SHA-256) pairs of the in-repository modules a step loaded; recorded only."""

    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        (self.root / "scripts" / "sub").mkdir(parents=True)
        (self.root / "elsewhere").mkdir()
        self.files = {"scripts/b.py": "b = 1\n", "scripts/a.py": "a = 1\n",
                      "scripts/sub/c.py": "c = 1\n", "elsewhere/d.py": "d = 1\n"}
        for relative, text in self.files.items():
            (self.root / relative).write_text(text)
        self.modules = {name: mock.Mock(__file__=str(self.root / relative))
                        for name, relative in (("b", "scripts/b.py"), ("scripts.a", "scripts/a.py"),
                                               ("a_again", "scripts/a.py"), ("c", "scripts/sub/c.py"),
                                               ("d", "elsewhere/d.py"))}
        self.modules["builtin"] = mock.Mock(__file__=None)
        patcher = mock.patch.object(grna_io, "REPOSITORY_ROOT", self.root)
        patcher.start()
        self.addCleanup(patcher.stop)

    def test_files_under_scripts_sorted_by_relative_path(self):
        files = grna_io.loaded_code_files(self.modules)
        self.assertEqual([relative for relative, _ in files],
                         ["scripts/a.py", "scripts/b.py", "scripts/sub/c.py"])
        self.assertEqual(dict(files)["scripts/a.py"], file_sha256(self.root / "scripts/a.py"))
        import hashlib
        expected = hashlib.sha256("".join(f"{r}\t{h}\n" for r, h in files).encode()).hexdigest()
        self.assertEqual(grna_io.code_sha256(self.modules), expected)
        # Module order does not matter; a changed file changes the identity.
        reordered = dict(reversed(list(self.modules.items())))
        self.assertEqual(grna_io.code_sha256(reordered), expected)
        (self.root / "scripts/b.py").write_text("b = 2\n")
        self.assertNotEqual(grna_io.code_sha256(self.modules), expected)
        # A file outside scripts/ is not covered.
        (self.root / "scripts/b.py").write_text("b = 1\n")
        (self.root / "elsewhere/d.py").write_text("d = 2\n")
        self.assertEqual(grna_io.code_sha256(self.modules), expected)

    def test_this_repository_modules_are_covered(self):
        with mock.patch.object(grna_io, "REPOSITORY_ROOT", Path(grna_io.__file__).resolve().parents[1]):
            relatives = [relative for relative, _ in grna_io.loaded_code_files()]
            self.assertIn("scripts/grna_io.py", relatives)
            self.assertRegex(grna_io.code_sha256(), r"^[0-9a-f]{64}$")

    def test_a_changed_source_file_does_not_invalidate_a_completed_step(self):
        output = self.root / "out"
        output.mkdir()
        (output / "x.tsv").write_text("x\n")
        path = output / "S.record.json"
        with mock.patch.object(grna_io, "code_sha256", return_value="1" * 64):
            first = write_step_record(path, step="step3", library="C1", settings={"k": 1}, inputs={},
                                      outputs=[output / "x.tsv"])
        self.assertEqual(first["code_sha256"], "1" * 64)
        self.assertNotIn("code_sha256", first["body"])
        # The source changed (another code identity): the completed step still verifies,
        # reads intact and a rewrite with the same body keeps the same record hash.
        with mock.patch.object(grna_io, "code_sha256", return_value="2" * 64):
            self.assertEqual(verify_step_record(path), [])
            self.assertEqual(read_step_record(path)["record_sha256"], first["record_sha256"])
            second = write_step_record(output / "T.record.json", step="step3", library="C1",
                                       settings={"k": 1}, inputs={}, outputs=[output / "x.tsv"])
        self.assertEqual(second["record_sha256"], first["record_sha256"])
        self.assertEqual(second["code_sha256"], "2" * 64)


class PeakMemoryTest(unittest.TestCase):
    """DESIGN.md 18.4 item 11: peak_rss_bytes (process and children) in every
    step record, outside the hashed body; it never affects reuse."""

    def test_units_follow_the_platform(self):
        self.assertEqual(grna_io._maxrss_bytes(3, "linux"), 3 * 1024)
        self.assertEqual(grna_io._maxrss_bytes(3, "darwin"), 3)

    def test_measured_values_are_positive_bytes(self):
        peak = grna_io.peak_rss_bytes()
        self.assertEqual(sorted(peak), ["children", "process"])
        # A Python interpreter holds more than one megabyte: kilobytes were converted.
        self.assertGreater(peak["process"], 1 << 20)
        self.assertGreaterEqual(peak["children"], 0)

    def test_recorded_outside_the_body_and_never_affects_reuse(self):
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary)
            (output / "x.tsv").write_text("x\n")
            with mock.patch.object(grna_io, "peak_rss_bytes", return_value={"process": 1, "children": 2}):
                first = write_step_record(output / "S.record.json", step="step3", library="C1",
                                          settings={"k": 1}, inputs={}, outputs=[output / "x.tsv"])
            self.assertEqual(first["peak_rss_bytes"], {"process": 1, "children": 2})
            self.assertNotIn("peak_rss_bytes", first["body"])
            with mock.patch.object(grna_io, "peak_rss_bytes", return_value={"process": 9, "children": 9}):
                second = write_step_record(output / "T.record.json", step="step3", library="C1",
                                           settings={"k": 1}, inputs={}, outputs=[output / "x.tsv"])
            self.assertEqual(second["record_sha256"], first["record_sha256"])
            # An edited or missing peak leaves the record intact and verified.
            path = output / "S.record.json"
            record = json.loads(path.read_text())
            record["peak_rss_bytes"] = {"process": 10 ** 12, "children": 0}
            path.write_text(json.dumps(record))
            self.assertEqual(verify_step_record(path), [])
            record.pop("peak_rss_bytes")
            path.write_text(json.dumps(record))
            self.assertEqual(verify_step_record(path), [])


if __name__ == "__main__":
    unittest.main()
