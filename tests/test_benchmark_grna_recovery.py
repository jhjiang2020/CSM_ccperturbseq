"""The recovery benchmarks build the Step 3 legacy matcher with its current rules.

Every (grna_name, grna_seq) pair is held and the designed iBARs reach the
worker by default; `grna_matching.compat: v2_1` restores the v2.1 rule of one
spacer per guide name (B2C section 4.2).
"""
import sys
import unittest
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import benchmark_grna_recovery as bench  # noqa: E402


def reference():
    rows = [
        ('g1', 'GTCACATGATGCTCACGCTC', 'AAAAAAA', 1, 'P1', 'T1'),
        # g1 carries a second spacer with a second iBAR.
        ('g1', 'CAGGTACCATTGACGTAGCA', 'AAAAAAC', 1, 'P2', 'T1'),
        ('g2', 'TTGCAGGACTCCATGATCCA', 'GGGGGGG', 2, 'P1', 'T2'),
        ('g2', 'TTGCAGGACTCCATGATCCA', 'GGGGGGT', 2, 'P2', 'T2'),
    ]
    frame = pd.DataFrame(rows, columns=['grna_name', 'grna_seq', 'ibar_seq', 'position',
                                        'pair_id', 'target_gene'])
    frame['target_combo'] = frame['pair_id']
    return frame


def config(compat=None):
    cfg = {
        'grna_structure': {
            'fixed_seq_1': 'AAGCAGTGGTATCAACGCAGAGTGAATGGG', 'fixed_seq_2': 'GTTTGAGAGC',
            'fixed_seq_3': 'GTTTCAGAGC', 'fixed_seq_4': 'GACTGCTTAG', 'fixed_seq_5': 'AACAGCATAG',
            'grna_lengths': [20], 'ibar_length': 7, 'fixed_seq_max_mismatches': 2,
            'tso_max_edit_dist': 3,
        },
        'grna_matching': {'max_lev_dist': 3, 'max_lev_dist_ibar': 2},
    }
    if compat:
        cfg['grna_matching']['compat'] = compat
    return cfg


class WorkerConfigTest(unittest.TestCase):
    def test_every_spacer_is_held_by_default(self):
        worker = bench.worker_config(config(), reference())
        self.assertEqual(sorted(worker['grna_seqs']), sorted(set(reference()['grna_seq'])))
        names = {worker['grna_seqs'][i]: names for i, names in worker['seq_id_to_names'].items()}
        self.assertEqual(names['CAGGTACCATTGACGTAGCA'], ['g1'])
        self.assertIsNone(worker['grna_matching_compat'])
        self.assertEqual(sorted(worker['ibar_seqs']), sorted(set(reference()['ibar_seq'])))

    def test_v2_1_keeps_one_spacer_per_name(self):
        worker = bench.worker_config(config('v2_1'), reference())
        self.assertNotIn('CAGGTACCATTGACGTAGCA', worker['grna_seqs'])
        self.assertEqual(len(worker['grna_seqs']), 2)
        self.assertEqual(worker['grna_matching_compat'], 'v2_1')

    def test_matcher_spacers_rule(self):
        self.assertEqual(len(bench.matcher_spacers(reference(), None)), 3)
        self.assertEqual(len(bench.matcher_spacers(reference(), 'v2_1')), 2)

    def test_bad_compat_names_the_key(self):
        with self.assertRaises(ValueError) as caught:
            bench.worker_config(config('v3'), reference())
        self.assertIn('grna_matching.compat', str(caught.exception))


class SampleLabelTest(unittest.TestCase):
    """The sample label comes from pipeline_config.library_samples."""

    def test_v3_layout_config_without_sample_name(self):
        cfg = {
            'barcode_layout': {'schema': 1, 'samples': {'ctrl': 'A1:H6'}},
            'libraries': [{'sublibrary_name': 'L1'}, {'sublibrary_name': 'L2',
                                                      'samples': {'a': 'A1:A6', 'b': 'A7:A12'}}],
        }
        self.assertEqual(bench.library_sample_label(cfg, 'L1'), 'ctrl')
        self.assertEqual(bench.library_sample_label(cfg, 'L2'), '')

    def test_legacy_config_keeps_sample_name(self):
        import warnings
        cfg = {'libraries': [{'sublibrary_name': 'L1', 'sample_name': 'S1'}],
               'splitpipe': {'kit': 'WT', 'chemistry': 'v3', 'sample_wells': 'A1'}}
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            self.assertEqual(bench.library_sample_label(cfg, 'L1'), 'S1')


if __name__ == '__main__':
    unittest.main()
