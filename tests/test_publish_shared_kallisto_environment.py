"""Runtime checks of the shared tools publication (no Parse package needed)."""

import stat
import tempfile
import unittest
from pathlib import Path

from scripts import publish_shared_kallisto_environment as publish


def write_tool(folder: Path, name: str, output: str, status: int = 0) -> Path:
    path = folder / name
    path.write_text(f"#!/bin/sh\necho '{output}'\nexit {status}\n")
    path.chmod(path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP)
    return path


class RuntimeCheckTest(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.bin = Path(self.temporary.name)

    def test_no_parse_module_is_required(self):
        self.assertNotIn("splitpipe", publish.RUNTIME_MODULES)
        self.assertNotIn("cy_utils", publish.RUNTIME_MODULES)
        names = [name for name, _flag in publish.RUNTIME_EXECUTABLES]
        self.assertEqual(names, ["STAR", "samtools", "pigz"])

    def test_executables_are_resolved_with_version_and_hash(self):
        write_tool(self.bin, "STAR", "2.7.10b")
        write_tool(self.bin, "samtools", "samtools 1.21\nUsing htslib 1.21")
        write_tool(self.bin, "pigz", "pigz 2.8")
        found = publish.check_executables(path=str(self.bin))
        self.assertEqual(sorted(found), ["STAR", "pigz", "samtools"])
        self.assertEqual(found["samtools"]["version"], "samtools 1.21")
        self.assertEqual(found["STAR"]["path"], str(self.bin / "STAR"))
        self.assertEqual(found["pigz"]["sha256"], publish.digest(self.bin / "pigz"))

    def test_missing_or_broken_executables_are_named(self):
        write_tool(self.bin, "STAR", "2.7.10b")
        write_tool(self.bin, "samtools", "broken", status=1)
        with self.assertRaises(RuntimeError) as caught:
            publish.check_executables(path=str(self.bin))
        message = str(caught.exception)
        self.assertIn("pigz is not on PATH", message)
        self.assertIn("samtools", message)
        self.assertNotIn("STAR is not on PATH", message)
        self.assertIn("CSM_PRODUCTION_PREFIX/bin", message)

    def test_submit_script_runs_no_parse_wrapper_test(self):
        text = (Path(__file__).resolve().parents[1]
                / "submit/submit_shared_kallisto_environment.sh").read_text()
        self.assertNotIn("test_splitpipe_gex_wrapper", text)
        self.assertIn("tests.test_gex_star", text)


if __name__ == "__main__":
    unittest.main()
