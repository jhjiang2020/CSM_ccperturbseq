"""iBAR UMI counts of single-guide iBAR runs (Step 4 and its pure helpers).

The guide's identity is its spacer; for each guide detected in a cell, Step 4
also counts how many of its UMIs carry the guide's own iBAR, another
designed guide's iBAR, or no designed iBAR (`umi_count_ibar_own`,
`umi_count_ibar_other`, `umi_count_ibar_unmatched` in the guide table). The
counts are information only. `tests/fixtures/step4_ibar_pre_change.json`
holds the Step 4 outputs of the cases below as written before the counts
existed; every output except the added columns and statistics must still
equal it.
"""
import gzip
import hashlib
import io
import json
import tempfile
import unittest
from pathlib import Path

import pandas as pd
import yaml

from scripts import guide_calls

ROOT = Path(__file__).resolve().parents[1]


def _load_base():
    import importlib.util
    import sys
    name = 'test_step4_assign'
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, ROOT / 'tests' / 'test_step4_assign.py')
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


base = _load_base()

FIXTURE = Path(__file__).resolve().parent / 'fixtures' / 'step4_ibar_pre_change.json'

# Step 4 option sets of the comparison with the pre-change outputs.
CASES = {
    'dual': {},
    'single_dedup_ibar': {'dual_guide_counting_mode': False},
    'single_pooled_ibar': {'dual_guide_counting_mode': False, 'umi_dedup_ibar': False},
    'single_pooled_ibar_r2': {'dual_guide_counting_mode': False, 'umi_dedup_ibar': False,
                              'min_reads_per_umi': 2},
}


def case_rows():
    """The default rows plus reads whose iBAR names another guide, and mixed UMIs."""
    rows = base.default_rows()
    rows['L1'] = (rows['L1']
                  # a1 with b1's iBAR (other) on 4 UMIs and its own on 2.
                  + base.reads('01_06_06', 'a1', dict.fromkeys(base.umis(4, 'G'), 2),
                               ibar='GGGGGGG', corrected='GGGGGGG')
                  + base.reads('01_06_06', 'a1', {'TTTTGGGG': 3, 'TTTTCCCC': 3})
                  # a 1-read own UMI absorbed by GAAAAAAA (2 reads, other): class other.
                  + base.reads('01_06_06', 'a1', {'GAAAAAAC': 1})
                  # one UMI read 2x with the own and 2x with another iBAR (tie -> own),
                  # one UMI read 1x own and 3x unmatched (-> unmatched).
                  + base.reads('01_07_07', 'b1', {'ACACACAC': 2, 'CTCTCTCT': 1})
                  + base.reads('01_07_07', 'b1', {'ACACACAC': 2}, ibar='TTTTTTT', corrected='TTTTTTT')
                  + base.reads('01_07_07', 'b1', {'CTCTCTCT': 3}, ibar='GTGTGTG')
                  + base.reads('01_07_07', 'b1', dict.fromkeys(base.umis(4, 'C'), 2)))
    return rows


COLUMNS = list(guide_calls.IBAR_COUNT_COLUMNS)
OWN, OTHER, UNMATCHED = guide_calls.OWN, guide_calls.OTHER, guide_calls.UNMATCHED


class ReadClassTest(unittest.TestCase):
    def setUp(self):
        # g1 and g2 share the iBAR SHARED; g3 has two iBARs.
        self.reference = guide_calls.IbarReference([
            ('g1', 'AAAA'), ('g1', 'SHARED'), ('g2', 'SHARED'), ('g3', 'CCCC'), ('g3', 'GGGG'),
            ('g4', '')])

    def test_classes(self):
        cls = self.reference.read_class
        self.assertEqual(cls('g1', 'AAAA'), OWN)
        self.assertEqual(cls('g3', 'GGGG'), OWN)
        self.assertEqual(cls('g1', 'CCCC'), OTHER)
        self.assertEqual(cls('g4', 'AAAA'), OTHER)
        self.assertEqual(cls('g1', ''), UNMATCHED)        # none extracted or not corrected
        self.assertEqual(cls('g1', 'TTTT'), UNMATCHED)    # not a reference iBAR
        self.assertEqual(cls('g1', None), UNMATCHED)

    def test_shared_ibar_counts_as_own(self):
        self.assertEqual(self.reference.read_class('g1', 'SHARED'), OWN)
        self.assertEqual(self.reference.read_class('g2', 'SHARED'), OWN)
        self.assertEqual(self.reference.read_class('g3', 'SHARED'), OTHER)


class UmiClassTest(unittest.TestCase):
    def test_majority_and_tie_order(self):
        identity = {u: u for u in ('u1', 'u2', 'u3', 'u4', 'u5')}
        reads = {'u1': [2, 2, 0],   # tie own/other -> own
                 'u2': [0, 3, 3],   # tie other/unmatched -> other
                 'u3': [1, 1, 1],   # three-way tie -> own
                 'u4': [1, 0, 3],   # most reads -> unmatched
                 'u5': [0, 2, 1]}   # most reads -> other
        self.assertEqual(guide_calls.ibar_umi_classes(identity, reads), [2, 2, 1])

    def test_cluster_takes_the_reads_of_its_members(self):
        # Child c (own, 1 read) joins parent p (other, 2 reads): one UMI, class other.
        self.assertEqual(guide_calls.ibar_umi_classes({'p': 'p', 'c': 'p'},
                                                      {'p': [0, 2, 0], 'c': [1, 0, 0]}), [0, 1, 0])
        # Two own children outweigh an other parent.
        self.assertEqual(guide_calls.ibar_umi_classes({'p': 'p', 'c': 'p', 'd': 'p'},
                                                      {'p': [0, 3, 0], 'c': [2, 0, 0], 'd': [2, 0, 0]}),
                         [1, 0, 0])

    def test_sum_equals_the_umi_count(self):
        import random
        from scripts import guide_umi
        rng = random.Random(7)
        for _ in range(200):
            reads = {}
            for _ in range(rng.randint(1, 25)):
                umi = ''.join(rng.choice('AC') for _ in range(4))
                reads.setdefault(umi, [0, 0, 0])[rng.randrange(3)] += rng.randint(1, 4)
            cluster_map, counts = guide_umi.collapse_group({u: sum(v) for u, v in reads.items()}, 1)
            self.assertEqual(sum(guide_calls.ibar_umi_classes(cluster_map, reads)), counts.umi_count)


class AddCountsTest(unittest.TestCase):
    def test_sums_per_guide_and_check(self):
        guides = pd.DataFrame({'bc_wells': ['c1', 'c2'], 'grna_name': ['g1', 'g1'], 'umi_count': [5, 2]})
        counts = pd.DataFrame({'bc_wells': ['c1', 'c1', 'c2', 'c3'], 'grna_name': ['g1'] * 4,
                               COLUMNS[0]: [3, 0, 2, 9], COLUMNS[1]: [0, 1, 0, 0], COLUMNS[2]: [0, 1, 0, 0]})
        result = guide_calls.add_ibar_counts(guides, counts)
        self.assertEqual(list(result.columns), ['bc_wells', 'grna_name', 'umi_count'] + COLUMNS)
        self.assertEqual(result[COLUMNS].values.tolist(), [[3, 1, 1], [2, 0, 0]])
        self.assertTrue(all(str(result[c].dtype) == 'int64' for c in COLUMNS))
        counts.loc[0, COLUMNS[0]] = 2
        with self.assertRaisesRegex(RuntimeError, 'sum to 4, not to its umi_count 5'):
            guide_calls.add_ibar_counts(guides, counts)

    def test_totals_and_shares(self):
        table = pd.DataFrame({'sublibrary': ['L1', 'L1', 'L2'], COLUMNS[0]: [3, 1, 0],
                              COLUMNS[1]: [1, 0, 0], COLUMNS[2]: [0, 0, 0]})
        totals = guide_calls.ibar_count_totals(table)
        self.assertEqual(totals['all'], {'umis': 5, 'own': 4, 'other': 1, 'unmatched': 0,
                                         'own_share': 0.8, 'other_share': 0.2, 'unmatched_share': 0.0})
        self.assertIsNone(totals['libraries']['L2']['own_share'])


class GatingTest(unittest.TestCase):
    """`ibar_count_reference` on the design-aware path reads the design's iBAR
    lengths (from the reference), not `grna_structure.ibar_length` (review
    round 3, code F7; DESIGN.md 18.6 D16: single-guide mode with iBARs only)."""

    SINGLE = {'guide_assignment': {'dual_guide_counting_mode': False}}
    WITH_IBAR = [{'grna_name': 'g1', 'ibar_seq': 'AAAAAAA'}, {'grna_name': 'g2', 'ibar_seq': 'CCCCCCC'}]
    WITHOUT_IBAR = [{'grna_name': 'g1', 'ibar_seq': ''}, {'grna_name': 'g2', 'ibar_seq': ''}]

    def reference(self, structure, rows):
        return base.STEP4.ibar_count_reference(dict(self.SINGLE, grna_structure=structure), rows)

    def test_design_without_ibars_gives_no_counts(self):
        self.assertIsNone(self.reference({'ibar_lengths_by_position': {1: 0}}, self.WITHOUT_IBAR))

    def test_design_with_ibars_gives_counts_whatever_ibar_length_says(self):
        active = self.reference({'ibar_length': 0, 'ibar_lengths_by_position': {1: 7}}, self.WITH_IBAR)
        self.assertIsNotNone(active)
        self.assertEqual(active.pool, frozenset({'AAAAAAA', 'CCCCCCC'}))

    def test_legacy_path_unchanged(self):
        self.assertIsNotNone(self.reference({'ibar_length': 7}, self.WITH_IBAR))
        self.assertIsNotNone(self.reference({}, self.WITH_IBAR))            # default 7
        self.assertIsNone(self.reference({'ibar_length': 0}, self.WITH_IBAR))
        dual = {'guide_assignment': {'dual_guide_counting_mode': True}, 'grna_structure': {'ibar_length': 7}}
        self.assertIsNone(base.STEP4.ibar_count_reference(dual, self.WITH_IBAR))


def _run_case(root, options, rows=None, reference=None, config=None):
    work = base.Workspace(root)
    work.config['guide_assignment'].update(options)
    for section, values in (config or {}).items():
        work.config.setdefault(section, {}).update(values)
    work.save()
    if reference is not None:
        reference.to_csv(work.reference, index=False)
    work.write_all(rows or case_rows(),
                   compat=(config or {}).get('grna_matching', {}).get('compat'))
    work.run()
    return work


def _guides(work, name='grna_cell_guides.tsv.gz', directory=None):
    return work.table(name, directory)


class Step4EndToEnd(unittest.TestCase):
    """Step 4 on the cases of the pre-change fixture."""

    @classmethod
    def setUpClass(cls):
        cls.fixture = json.loads(FIXTURE.read_text())

    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)

    def _compare_with_fixture(self, case, work, added):
        expected = self.fixture[case]
        for name in base.DETERMINISTIC_OUTPUTS:
            path = work.assign_dir / name
            if name in expected and name not in ('grna_cell_guides.tsv.gz', 'grna_qc_stats.yaml'):
                self.assertEqual(hashlib.sha256(path.read_bytes()).hexdigest(), expected[name],
                                 f'{case}: {name} changed')
        text = gzip.decompress((work.assign_dir / 'grna_cell_guides.tsv.gz').read_bytes()).decode()
        table = pd.read_csv(io.StringIO(text), sep='\t', keep_default_na=False, dtype=str)
        before = pd.read_csv(io.StringIO(expected['_cell_guides_tsv']), sep='\t', keep_default_na=False,
                             dtype=str)
        if added:
            self.assertEqual(list(table.columns), list(before.columns) + COLUMNS, case)
            table = table.drop(columns=COLUMNS)
        else:
            self.assertEqual(text, expected['_cell_guides_tsv'], f'{case}: guide table changed')
        pd.testing.assert_frame_equal(table, before)
        stats = yaml.safe_load((work.assign_dir / 'grna_qc_stats.yaml').read_text())
        old_stats = yaml.safe_load(expected['_qc_stats_yaml'])
        self.assertEqual(set(stats) - set(old_stats), {'ibar_umis'} if added else set(), case)
        stats.pop('ibar_umis', None)
        self.assertEqual(stats, old_stats, case)

    def test_dual_mode_unchanged_and_without_counts(self):
        work = _run_case(self.temporary.name, CASES['dual'])
        self._compare_with_fixture('dual', work, added=False)

    def test_single_guide_cases(self):
        expected = {
            # (barcode, guide): (own, other, unmatched)
            'single_dedup_ibar': {('0_01_06_06', 'a1'): (3, 4, 0), ('0_01_07_07', 'b1'): (6, 1, 1)},
            'single_pooled_ibar': {('0_01_06_06', 'a1'): (2, 4, 0), ('0_01_07_07', 'b1'): (5, 0, 1)},
            'single_pooled_ibar_r2': {('0_01_06_06', 'a1'): (2, 4, 0), ('0_01_07_07', 'b1'): (5, 0, 1)},
        }
        for case, values in expected.items():
            with self.subTest(case=case), tempfile.TemporaryDirectory() as root:
                work = _run_case(root, CASES[case])
                self._compare_with_fixture(case, work, added=True)
                guides = _guides(work)
                self.assertTrue((guides[COLUMNS].sum(axis=1) == guides['umi_count']).all())
                got = {(r['bc_wells'], r['grna_name']): tuple(int(r[c]) for c in COLUMNS)
                       for r in guides.to_dict('records')}
                for key, value in values.items():
                    self.assertEqual(got[key], value, (case, key))
                # Guides read only with their own iBAR (or an uncorrected one).
                self.assertEqual(got[('0_07_01_02', 'a1')], (5, 0, 0))
                stats = yaml.safe_load((work.assign_dir / 'grna_qc_stats.yaml').read_text())
                totals = stats['ibar_umis']
                self.assertEqual(totals['all']['umis'], int(guides['umi_count'].sum()))
                self.assertEqual(totals['all']['other'], int(guides[COLUMNS[1]].sum()))
                self.assertEqual(set(totals['libraries']), set(guides['sublibrary']))
                # The ledger, assignment table and matrices do not carry them.
                self.assertFalse(set(COLUMNS) & set(work.ledger().columns))
                assignment = pd.read_csv(work.assign_dir / 'grna_cell_assignment.csv', nrows=0)
                self.assertFalse(set(COLUMNS) & set(assignment.columns))

    def test_shared_reference_ibar_counts_as_own(self):
        reference = pd.read_csv(io.StringIO(
            'grna_name,grna_seq,ibar_seq,target_gene,position,pair_id\n'
            + '\n'.join(','.join(map(str, row)) for row in base.REFERENCE)
            # b1 also carries a1's iBAR.
            + '\nb1,GGGGACGTACGTACGTACGT,AAAAAAA,GC,1,pB\n'), keep_default_na=False)
        rows = {'L1': base.reads('01_08_08', 'b1', dict.fromkeys(base.umis(5), 2),
                                 ibar='AAAAAAA', corrected='AAAAAAA')
                + base.reads('01_08_08', 'a2', dict.fromkeys(base.umis(5, 'C'), 2),
                             ibar='AAAAAAA', corrected='AAAAAAA'),
                'L2': base.reads('01_03_03', 'b2', dict.fromkeys(base.umis(5), 2))}
        work = _run_case(self.temporary.name, CASES['single_pooled_ibar'], rows=rows, reference=reference)
        got = {r['grna_name']: tuple(int(r[c]) for c in COLUMNS)
               for r in _guides(work).to_dict('records') if r['bc_wells'] == '0_01_08_08'}
        self.assertEqual(got, {'b1': (5, 0, 0), 'a2': (0, 5, 0)})

    def test_absent_without_ibar_and_under_compat(self):
        for label, options, config in (
                ('ibar_length 0', CASES['single_pooled_ibar'], {'grna_structure': {'ibar_length': 0}}),
                ('compat v2_1', CASES['single_pooled_ibar'], {'grna_matching': {'compat': 'v2_1'}})):
            with self.subTest(label), tempfile.TemporaryDirectory() as root:
                work = _run_case(root, options, config=config)
                self.assertFalse(set(COLUMNS) & set(_guides(work).columns), label)
                stats = yaml.safe_load((work.assign_dir / 'grna_qc_stats.yaml').read_text())
                self.assertNotIn('ibar_umis', stats, label)

    def test_gex_and_combined_products_carry_the_counts(self):
        work = base.Workspace(self.temporary.name)
        work.config['guide_assignment'].update(CASES['single_pooled_ibar'])
        work.config['gex_decontamination'] = {
            'step1c': {'enabled': True, 'output_namespace': 'gex_grna_identity'},
            'combine_with_grna_arm': {'enabled': True}}
        work.save()
        work.write_all(case_rows())
        work.write_all({'L1': base.reads('01_06_06', 'a1', {'TTTTGGGG': 1, 'AGAGAGAG': 2},
                                         ibar='CCCCCCC', corrected='CCCCCCC'),
                        'L2': base.reads('01_03_03', 'b2', {'GGGGGGGG': 2})},
                       namespace='gex_grna_identity')
        work.run()
        combined = _guides(work, 'grna_cell_guides_combined.tsv.gz')
        row = combined[(combined.bc_wells == '0_01_06_06') & (combined.grna_name == 'a1')].iloc[0]
        # TTTTGGGG: 3 own + 1 other read -> own; AGAGAGAG (gex only) -> other.
        self.assertEqual(tuple(int(row[c]) for c in COLUMNS), (2, 5, 0))
        self.assertTrue((combined[COLUMNS].sum(axis=1) == combined['umi_count']).all())
        summary = yaml.safe_load((work.assign_dir / 'grna_gex_merge_summary.yaml').read_text())
        self.assertEqual(summary['ibar_umis']['all']['umis'], int(combined['umi_count'].sum()))
        gex_dir = work.output / 'gex_grna_identity/grna_assignment'
        self.assertIn(COLUMNS[0], _guides(work, 'gex_grna_cell_guides.tsv.gz', gex_dir).columns)


if __name__ == '__main__':
    unittest.main()
