"""Capture stage of scripts/grna_assignment_benchmark.py stops cleanly without Parse assets."""
import importlib.util
from pathlib import Path
import tempfile
import unittest
from unittest import mock

ROOT = Path(__file__).resolve().parents[1]
PATH = ROOT / 'scripts/grna_assignment_benchmark.py'
spec = importlib.util.spec_from_file_location('grna_assignment_benchmark_under_test', PATH)
bench = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bench)

WRAPPER = 'scripts/splitpipe_gex_wrapper.py'
PATCH = 'patches/parsebio_splitpipe_1.6.4_gex_decontamination.patch'


def make_tree(root, names):
    for name in names:
        path = Path(root) / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text('# placeholder\n')


class CaptureGuard(unittest.TestCase):
    def test_present_assets_are_returned(self):
        with tempfile.TemporaryDirectory() as tmp:
            make_tree(tmp, [WRAPPER, PATCH])
            wrapper, patch = bench.require_parse_capture_assets(tmp)
            self.assertEqual(wrapper, Path(tmp) / WRAPPER)
            self.assertEqual(patch, Path(tmp) / PATCH)

    def test_missing_wrapper_is_named(self):
        with tempfile.TemporaryDirectory() as tmp:
            make_tree(tmp, [PATCH])
            with self.assertRaises(SystemExit) as caught:
                bench.require_parse_capture_assets(tmp)
            message = str(caught.exception)
            self.assertIn(WRAPPER, message)
            self.assertNotIn(PATCH, message)
            self.assertIn('section 18.1', message)

    def test_missing_patch_is_named(self):
        with tempfile.TemporaryDirectory() as tmp:
            make_tree(tmp, [WRAPPER])
            with self.assertRaises(SystemExit) as caught:
                bench.require_parse_capture_assets(tmp)
            self.assertIn(PATCH, str(caught.exception))
            self.assertNotIn(WRAPPER, str(caught.exception))

    def test_capture_stops_before_touching_the_core(self):
        with tempfile.TemporaryDirectory() as tmp:
            core = Path(tmp) / 'core'
            empty_root = Path(tmp) / 'checkout'
            empty_root.mkdir()
            with mock.patch.object(bench, 'ROOT', empty_root), \
                    mock.patch.object(bench, 'run') as run:
                with self.assertRaises(SystemExit) as caught:
                    bench.capture(core, 'C1')
            message = str(caught.exception)
            self.assertIn(WRAPPER, message)
            self.assertIn(PATCH, message)
            run.assert_not_called()
            self.assertFalse(core.exists())

    def test_capture_command_uses_the_checked_paths(self):
        source = PATH.read_text()
        self.assertIn('run([sys.executable,wrapper,', source)
        self.assertIn("'--wrapper_patch',wrapper_patch,", source)


if __name__ == '__main__':
    unittest.main()
