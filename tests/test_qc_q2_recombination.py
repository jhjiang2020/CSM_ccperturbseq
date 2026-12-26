"""Q2 reads the v3 Step 4 ledger with the detection count of B2C section 4.1."""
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


@unittest.skipUnless(HAS_SCANPY, 'scripts/qc_q2_recombination.py imports scanpy (runs in the cluster env)')
class DetectionLedgerTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.q2 = importlib.import_module('scripts.qc_q2_recombination')

    def ledger(self):
        return pd.DataFrame({
            'bc_wells': ['0_01_01_01', '0_01_01_01', '0_01_01_02'],
            'grna_name': ['g1', 'g2', 'g1'],
            'umi_count': [5, 3, 2],
            'umi_count_r2': [4, 0, 2],
        })

    def test_one_read_uses_every_umi(self):
        selected = self.q2.detection_ledger(self.ledger(), {'guide_assignment': {'min_reads_per_umi': 1}})
        self.assertEqual(list(selected['umi_count']), [5, 3, 2])

    def test_two_reads_use_umi_count_r2_and_drop_zero_groups(self):
        selected = self.q2.detection_ledger(self.ledger(), {'guide_assignment': {'min_reads_per_umi': 2}})
        self.assertEqual(list(selected['umi_count']), [4, 2])
        self.assertEqual(list(selected['umi_count_all']), [5, 2])

    def test_pre_v3_ledger_is_returned_as_is(self):
        old = self.ledger().drop(columns=['umi_count_r2'])
        self.assertIs(self.q2.detection_ledger(old, {'guide_assignment': {'min_reads_per_umi': 2}}), old)


if __name__ == '__main__':
    unittest.main()
