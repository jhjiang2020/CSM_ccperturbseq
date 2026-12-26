"""Q3 sample handling and gene-name tolerance (DESIGN.md sections 7.6 and 9)."""
import importlib
import importlib.util
import sys
import unittest
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

HAS_SCANPY = importlib.util.find_spec('scanpy') is not None


@unittest.skipUnless(HAS_SCANPY, 'scripts/qc_q3_kd_efficacy.py imports scanpy (runs in the cluster env)')
class Q3V3Test(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.q3 = importlib.import_module('scripts.qc_q3_kd_efficacy')

    def test_gene_names_accept_bare_and_suffixed_forms(self):
        bare = pd.Index(['GAPDH', 'TP53', 'MT-CO1'])
        suffixed = pd.Index(['GAPDH_hg38', 'TP53_hg38'])
        self.assertEqual(self.q3._gene_form('TP53', bare), 'TP53')
        self.assertEqual(self.q3._gene_form('TP53_hg38', bare), 'TP53')
        self.assertEqual(self.q3._gene_form('TP53', suffixed), 'TP53_hg38')
        self.assertEqual(self.q3._gene_form('TP53_hg38', suffixed), 'TP53_hg38')
        self.assertIsNone(self.q3._gene_form('MYC', bare))
        self.assertEqual(self.q3._resolve_gene_name('tp53_hg38', bare), 'TP53')
        self.assertEqual(self.q3._resolve_gene_name('MT-CO1_hg38', bare), 'MT-CO1')

    def config(self):
        return {
            'barcode_layout': {'samples': {'Treatment': 'A1-A6', 'Control': 'A7-A12'}},
            'libraries': [{'sublibrary_name': 'L1'}, {'sublibrary_name': 'L2'}],
        }

    def test_sample_order_follows_the_layout_then_the_object(self):
        obs = pd.DataFrame({'sample': ['Control', 'Extra', '', 'Treatment']})
        self.assertEqual(self.q3.sample_order(self.config(), obs), ['Treatment', 'Control', 'Extra'])
        self.assertEqual(self.q3.sample_order(None, obs), ['Control', 'Extra', 'Treatment'])

    def test_cell_samples_prefer_the_object_field(self):
        frame = pd.DataFrame({'sample': ['Control', 'Treatment'], 'sublibrary': ['L1', 'L1']})
        self.assertEqual(list(self.q3.cell_samples(frame, self.config())), ['Control', 'Treatment'])

    def test_sublibrary_fallback_needs_one_sample_per_library(self):
        frame = pd.DataFrame({'sublibrary': ['L1', 'L2']})
        with self.assertRaises(ValueError) as caught:
            self.q3.cell_samples(frame, self.config())
        self.assertIn("obs['sample']", str(caught.exception))
        legacy = {
            'splitpipe': {'kit': 'WT', 'chemistry': 'v3', 'sample_wells': 'A1-A12'},
            'libraries': [{'sublibrary_name': 'L1', 'sample_name': 'Control'},
                          {'sublibrary_name': 'L2', 'sample_name': 'Control'}],
        }
        self.assertEqual(list(self.q3.cell_samples(frame, legacy)), ['Control', 'Control'])


if __name__ == '__main__':
    unittest.main()
