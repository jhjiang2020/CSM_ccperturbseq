"""Messages that name a document name one that exists, and the known-issue notes.

* Every `docs/<name>.md` named in `scripts/*.py` exists, except a report that
  the script itself writes (its default output path).
* The layout error of a config without a barcode layout names an existing
  document (it once named a missing `docs/BARCODE_LAYOUT.md`).
* The A5 Round-2 remedy names the stock Round-2 wells found empty in every
  library validated so far, and `docs/AUTO_DETECTION.md` lists them under
  known open issues; the level and the whitelist do not change.
"""
import re
import unittest
from pathlib import Path

from scripts import barcode_detect

ROOT = Path(__file__).resolve().parents[1]

# Reports written by the script that names them (an output path, not a
# document to read): rrna_barcode_diagnostic.py --report-path default.
WRITTEN_REPORTS = {'docs/PILOT_100K_RRNA_BARCODE_SMOKE_REPORT.md'}


class ShippedDocReferences(unittest.TestCase):
    def test_every_named_doc_exists(self):
        missing = []
        for path in sorted((ROOT / 'scripts').glob('*.py')):
            if path.name.startswith('._'):
                continue
            for name in sorted(set(re.findall(r'docs/[A-Za-z0-9_.\-]+\.md', path.read_text(errors='replace')))):
                if name not in WRITTEN_REPORTS and not (ROOT / name).is_file():
                    missing.append(f'{path.name}: {name}')
        self.assertEqual(missing, [])

    def test_layout_error_names_an_existing_document(self):
        from scripts import barcode_layout, pipeline_config
        cfg = {'paths': {'output_dir': '/tmp/none'}, 'libraries': [{'sublibrary_name': 'S1'}]}
        with self.assertRaises(pipeline_config.ConfigError) as caught:
            barcode_layout.load_layout(cfg, None, 'S1', quiet=True)
        message = str(caught.exception)
        self.assertIn('no barcode layout', message)
        self.assertNotIn('BARCODE_LAYOUT.md', message)
        self.assertIn("README.md, section 'Configure a run'", message)
        readme = (ROOT / 'README.md').read_text()
        self.assertIn('\n## Configure a run\n', readme)
        self.assertIn('barcode_layout:', readme)


class KnownEmptyRound2Wells(unittest.TestCase):
    def test_remedy_names_the_known_open_issue(self):
        remedy = barcode_detect.round_wells_remedy(2, ['A9', 'B8', 'G2'])
        self.assertTrue(remedy.startswith('correct barcode_layout.round2.wells; note: '))
        for fragment in ('A9, B8, G2 (and F9 in most guide arms)',
                         'empty in every library validated so far (28 libraries of two experiments)',
                         'whitelist is unchanged pending more libraries',
                         'docs/AUTO_DETECTION.md, Known open issues'):
            self.assertIn(fragment, remedy)
        self.assertIn('note:', barcode_detect.round_wells_remedy(2, ['F9']))

    def test_note_only_for_the_stock_round2_set(self):
        """A custom Round-2 set has the same well labels: no note (review round 3, code F11)."""
        self.assertIn('note:', barcode_detect.round_wells_remedy(2, ['A9'], set_ids=('parse-v1',)))
        self.assertEqual(barcode_detect.round_wells_remedy(2, ['A9', 'B8', 'G2'], set_ids=('my-r2-plate',)),
                         'correct barcode_layout.round2.wells')
        self.assertEqual(barcode_detect.round_wells_remedy(2, ['A9'], set_ids=('parse-r2_megaPlus',)),
                         'correct barcode_layout.round2.wells')

    def test_other_wells_and_round3_keep_the_plain_remedy(self):
        self.assertEqual(barcode_detect.round_wells_remedy(2, ['C3']), 'correct barcode_layout.round2.wells')
        self.assertEqual(barcode_detect.round_wells_remedy(2, []), 'correct barcode_layout.round2.wells')
        self.assertEqual(barcode_detect.round_wells_remedy(3, ['A9', 'B8']), 'correct barcode_layout.round3.wells')

    def test_doc_lists_the_issue_with_the_evidence(self):
        text = (ROOT / 'docs/AUTO_DETECTION.md').read_text()
        self.assertIn('\n## Known open issues\n', text)
        section = text.split('\n## Known open issues\n', 1)[1].split('\n## ', 1)[0]
        for fragment in ('A9, B8 and G2', '28 libraries', '7 of the 8 guide arms', '1-13 of\n    400,000',
                         'whitelist is\n  unchanged pending more libraries'):
            self.assertIn(fragment, section)


if __name__ == '__main__':
    unittest.main()
