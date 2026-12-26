"""Q1 guide-seq matching follows the Step 3 matcher rules (B2C section 4.2).

Default: an observed iBAR that exactly matches any designed iBAR is never
corrected to another one, and an exact iBAR owned by one of the guide names
that share a spacer decides the name. `grna_matching.compat: v2_1` restores
the v2.1 within-guide override for comparison.
"""
import gzip
import sys
import tempfile
import unittest
from collections import Counter
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import qc_q1_guideseq as q1  # noqa: E402

SPACER_1 = 'GTCACATGATGCTCACGCTC'
SPACER_2 = 'TTGCAGGACTCCATGATCCA'
SPACER_3 = 'CAGGTACCATTGACGTAGCA'
SPACER_4 = 'ACTGGATCCTAGCATGCAAG'
SPACER_5 = 'GGATCCGTATTCAGCTGACC'
SPACER_6 = 'TCGAAGTCGGCATTACGGTA'
SHARED = 'AGCTTAGCGATCGGATACGT'


def mutate(sequence, index=5):
    return sequence[:index] + ('A' if sequence[index] != 'A' else 'C') + sequence[index + 1:]


def reference():
    rows = [
        # g1 (position 1) carries AAAAAAA; g3 (position 1) carries the iBAR
        # AAAAAAC, one edit from g1's.
        ('g1', SPACER_1, 'AAAAAAA', 1, 'P1', 'T1'),
        ('g2', SPACER_2, 'GGGGGGG', 2, 'P1', 'T2'),
        ('g3', SPACER_3, 'AAAAAAC', 1, 'P2', 'T3'),
        ('g4', SPACER_4, 'GGGGGGT', 2, 'P2', 'T4'),
        # One spacer carried by gA (position 1) and gB (position 2), with
        # iBARs one edit apart.
        ('gA', SHARED, 'CCCCCCA', 1, 'P3', 'T5'),
        ('g5', SPACER_5, 'GGGGGGA', 2, 'P3', 'T6'),
        ('g6', SPACER_6, 'AAAAAAG', 1, 'P4', 'T7'),
        ('gB', SHARED, 'CCCCCCT', 2, 'P4', 'T5'),
    ]
    frame = pd.DataFrame(rows, columns=['grna_name', 'grna_seq', 'ibar_seq', 'position',
                                        'pair_id', 'target_gene'])
    frame['target_combo'] = frame['pair_id']
    return frame


class ResolveUnitTest(unittest.TestCase):
    """One guide unit through resolve_guide_unit (Step 3's rules)."""

    def setUp(self):
        self.matchers = q1.build_matchers(reference(), 3, 2)
        self.legacy = q1.build_matchers(reference(), 3, 2, compat='v2_1')

    def resolve(self, matchers, spacer, ibar, variant='1'):
        return q1.resolve_guide_unit(spacer, variant, ibar, matchers, Counter())

    def test_foreign_exact_ibar_is_kept(self):
        # g1's spacer with one error and g3's exact iBAR.
        current = self.resolve(self.matchers, mutate(SPACER_1), 'AAAAAAC')
        self.assertEqual(current, (None, 'decoupled', 'g1'))
        legacy = self.resolve(self.legacy, mutate(SPACER_1), 'AAAAAAC')
        self.assertEqual(legacy, ('P1', 'ok', 'g1'))

    def test_non_designed_ibar_is_still_corrected(self):
        result = self.resolve(self.matchers, mutate(SPACER_1), 'AAAAATA')
        self.assertEqual(result, ('P1', 'ok', 'g1'))

    def test_exact_ibar_owner_decides_shared_spacer(self):
        current = self.resolve(self.matchers, mutate(SHARED), 'CCCCCCT', variant='1')
        self.assertEqual(current, ('P4', 'ok', 'gB'))
        # v2.1: both candidates match the iBAR within one edit, so the stem
        # variant (position 1) decides and corrects the iBAR to gA's.
        legacy = self.resolve(self.legacy, mutate(SHARED), 'CCCCCCT', variant='1')
        self.assertEqual(legacy, ('P3', 'ok', 'gA'))

    def test_unknown_compat_value_is_an_error(self):
        with self.assertRaises(ValueError) as caught:
            q1.build_matchers(reference(), 3, 2, compat='v2')
        self.assertIn('grna_matching.compat', str(caught.exception))


def multi_row_reference():
    """Several iBAR rows per guide name, a spacer shared by two names, and a
    name carrying two spacers (as in references/grna_ibar_reference.csv)."""
    rows = [
        ('a1', SPACER_1, 'AAAAAAA', 1, 'PA', 'TA'),
        ('a1', SPACER_1, 'ACACACA', 1, 'PA2', 'TA'),
        ('a1', SPACER_1, 'AGAGAGA', 1, 'PA3', 'TA'),
        ('a2', SPACER_2, 'CCCCCCC', 1, 'PB', 'TA'),
        ('a2', SPACER_2, 'CTCTCTC', 1, 'PB2', 'TA'),
        ('b1', SPACER_3, 'GGGGGGG', 2, 'PA', 'TB'),
        ('b1', SPACER_3, 'GTGTGTG', 2, 'PA2', 'TB'),
        ('b1', SPACER_3, 'GAGAGAG', 2, 'PA3', 'TB'),
        ('b2', SPACER_4, 'TTTTTTT', 2, 'PB', 'TB'),
        ('b2', SPACER_6, 'TGTGTGT', 2, 'PB2', 'TB'),
        # SHARED is carried by sA (position 1) and sB (position 2).
        ('sA', SHARED, 'CACCACC', 1, 'PC', 'TC'),
        ('sA', SHARED, 'CGCCGCC', 1, 'PC2', 'TC'),
        ('c2', SPACER_5, 'TCTTCTT', 2, 'PC', 'TD'),
        ('c2', SPACER_5, 'TATTATT', 2, 'PC2', 'TD'),
        ('sB', SHARED, 'GACGACG', 2, 'PD', 'TC'),
        ('sB', SHARED, 'GTCGTCG', 2, 'PD2', 'TC'),
        ('d1', mutate(SPACER_2, 12), 'ATTATTA', 1, 'PD', 'TE'),
        ('d1', mutate(SPACER_2, 12), 'AGTAGTA', 1, 'PD2', 'TE'),
    ]
    frame = pd.DataFrame(rows, columns=['grna_name', 'grna_seq', 'ibar_seq', 'position',
                                        'pair_id', 'target_gene'])
    frame['target_combo'] = frame['pair_id']
    return frame


def step3_call(ref_df, compat, spacer, ibar, variant, max_lev=3, max_lev_ibar=2):
    """Step 3's call for one unit, built as 03_match_grna_ibar.py main and
    _process_rows_baseline build it: (name, pair of the corrected iBAR)."""
    step3 = q1._step3
    lookup = {(r.grna_seq, r.ibar_seq): (r.grna_name, r.pair_id) for r in ref_df.itertuples()}
    if (spacer, ibar) in lookup:
        name, pair = lookup[(spacer, ibar)]
        return name, pair
    dedup = (ref_df.drop_duplicates('grna_name') if compat
             else ref_df.drop_duplicates(['grna_name', 'grna_seq']))
    seq_to_names = {}
    for r in dedup.itertuples():
        seq_to_names.setdefault(r.grna_seq, []).append(r.grna_name)
    seqs = list(seq_to_names)
    matcher = step3.NeighborhoodMatcher(seqs, list(range(len(seqs))), max_dist=max_lev)
    raw, _dist, _unique = matcher.match(spacer)
    if raw is None:
        return None, None
    names = seq_to_names[seqs[raw]]
    grna_to_ibars, position = {}, {}
    for r in ref_df.itertuples():
        grna_to_ibars.setdefault(r.grna_name, []).append(r.ibar_seq)
        position[r.grna_name] = r.position
    designed = None if compat else frozenset(ref_df['ibar_seq'])
    ibar_guide = None
    if len(names) == 1:
        name = names[0]
    else:
        name, _res, ibar_guide, _d = step3._resolve_shared_grna(
            names, ibar, q1._variant_for_step3(variant), grna_to_ibars, position,
            max_lev_ibar, designed_ibars=designed)
        if name is None:
            return None, None
    if designed is not None and ibar in designed:
        corrected = ibar
    else:
        if ibar_guide is None:
            ibar_guide, _d = step3._match_ibar_within_guide(ibar, grna_to_ibars[name], max_lev_ibar)
        corrected = ibar_guide
    pairs = {(r.grna_name, r.ibar_seq): r.pair_id for r in ref_df.itertuples()}
    return name, pairs.get((name, corrected))


def unit_queries(ref_df):
    """Spacer (exact and one edit) x iBAR (every designed one, one edit from
    each, one unrelated) x stem variant."""
    spacers = sorted(set(ref_df['grna_seq']))
    spacers += [mutate(seq, 3) for seq in spacers]
    ibars = sorted(set(ref_df['ibar_seq']))
    ibars += [mutate(seq, 2) for seq in ibars] + ['TTTTAAA']
    for spacer in spacers:
        for ibar in ibars:
            for variant in ('1', '2', 'AMBIGUOUS'):
                yield spacer, ibar, variant


class Step3ParityTest(unittest.TestCase):
    """Q1 names and pairs equal Step 3's when a name has several iBAR rows."""

    def check(self, ref_df, compat):
        matchers = q1.build_matchers(ref_df, 3, 2, compat=compat)
        differences = []
        for spacer, ibar, variant in unit_queries(ref_df):
            pid, status, name = q1.resolve_guide_unit(spacer, variant, ibar, matchers, Counter())
            q1_call = (name if status in ('ok', 'decoupled') else None, pid)
            expected = step3_call(ref_df, compat, spacer, ibar, variant)
            if q1_call != expected:
                differences.append((spacer, ibar, variant, q1_call, expected))
        self.assertEqual(differences, [])

    def test_current_rules(self):
        self.check(multi_row_reference(), None)

    def test_v2_1_rules(self):
        self.check(multi_row_reference(), 'v2_1')

    def test_review_scenarios(self):
        ref_df = multi_row_reference()
        matchers = q1.build_matchers(ref_df, 3, 2)
        counts = Counter()
        # A one-error shared spacer with the exact iBAR of sB, stem variant 1.
        self.assertEqual(q1.resolve_guide_unit(mutate(SHARED), '1', 'GTCGTCG', matchers, counts),
                         ('PD2', 'ok', 'sB'))
        self.assertEqual(counts['shared_grna_ibar_exact_resolved'], 1)
        # a1's exact spacer with the exact iBAR of b1: one candidate, decoupled.
        self.assertEqual(q1.resolve_guide_unit(SPACER_1, '1', 'GGGGGGG', matchers, Counter()),
                         (None, 'decoupled', 'a1'))
        # An ordinary guide with a one-error spacer and its own exact iBAR.
        self.assertEqual(q1.resolve_guide_unit(mutate(SPACER_1), '1', 'ACACACA', matchers, Counter()),
                         ('PA2', 'ok', 'a1'))
        # b2's second spacer is held by default and dropped under v2_1.
        self.assertEqual(q1.resolve_guide_unit(SPACER_6, '2', 'TTTTTTT', matchers, Counter())[2], 'b2')
        legacy = q1.build_matchers(ref_df, 3, 2, compat='v2_1')
        self.assertEqual(q1.resolve_guide_unit(SPACER_6, '2', 'TTTTTTT', legacy, Counter())[1],
                         'grna_deletion')


PILOT_REFERENCE = Path(__file__).resolve().parents[1] / 'references' / 'grna_ibar_reference.csv'


@unittest.skipUnless(PILOT_REFERENCE.exists(), 'references/grna_ibar_reference.csv is absent')
class PilotReferenceParityTest(unittest.TestCase):
    """The pilot reference: 3-27 iBAR rows per name, 16 shared spacers."""

    def test_shared_spacers_match_step3(self):
        ref_df = pd.read_csv(PILOT_REFERENCE)
        shared = ref_df.groupby('grna_seq')['grna_name'].nunique()
        sub = ref_df[ref_df['grna_seq'].isin(shared[shared > 1].index[:3])]
        spacers = sorted(set(sub['grna_seq']))
        ibars = sorted(set(sub['ibar_seq']))[:12]
        for compat in (None, 'v2_1'):
            matchers = q1.build_matchers(ref_df, 3, 3, compat=compat)
            for spacer in spacers + [mutate(seq, 4) for seq in spacers]:
                for ibar in ibars:
                    for variant in ('1', '2'):
                        pid, status, name = q1.resolve_guide_unit(
                            spacer, variant, ibar, matchers, Counter())
                        got = (name if status in ('ok', 'decoupled') else None, pid)
                        expected = step3_call(ref_df, compat, spacer, ibar, variant,
                                              max_lev_ibar=3)
                        self.assertEqual(got, expected, (compat, spacer, ibar, variant))

    def test_own_exact_ibar_with_one_error_spacer_is_matched(self):
        ref_df = pd.read_csv(PILOT_REFERENCE)
        row = ref_df[ref_df['grna_name'] == 'CCM2_A_1'].iloc[0]
        matchers = q1.build_matchers(ref_df, 3, 3)
        pid, status, name = q1.resolve_guide_unit(
            mutate(row['grna_seq'], 4), '1', row['ibar_seq'], matchers, Counter())
        self.assertEqual((pid, status, name), (row['pair_id'], 'ok', 'CCM2_A_1'))


class MatchFromTsvTest(unittest.TestCase):
    def rates(self, rows, compat=None):
        columns = ['pos1_grna_seq', 'pos1_variant', 'pos1_ibar_seq',
                   'pos2_grna_seq', 'pos2_variant', 'pos2_ibar_seq']
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'extraction.tsv.gz'
            with gzip.open(path, 'wt') as handle:
                pd.DataFrame(rows, columns=columns).to_csv(handle, sep='\t', index=False)
            matchers = q1.build_matchers(reference(), 3, 2, compat=compat)
            return q1.match_and_compute_from_tsv(str(path), reference(), matchers,
                                                 verbose=False)['rates']

    def test_foreign_exact_ibar_is_decoupled_by_default(self):
        # Position 1: g1's spacer with one error and g3's exact iBAR.
        row = (mutate(SPACER_1), '1', 'AAAAAAC', SPACER_2, '2', 'GGGGGGG')
        current = self.rates([row])
        self.assertEqual(current['n_decoupled_pos1'], 1)
        self.assertEqual(current['intact_rate'], 0.0)
        legacy = self.rates([row], compat='v2_1')
        self.assertNotIn('n_decoupled_pos1', legacy)
        self.assertEqual(legacy['intact_rate'], 1.0)

    def test_exact_ibar_owner_resolves_shared_spacer(self):
        # The shared spacer with one error, stem variant 1, and gB's exact iBAR.
        row = (mutate(SHARED), '1', 'CCCCCCT', SPACER_5, '2', 'GGGGGGA')
        current = self.rates([row])
        self.assertEqual(current['n_shared_grna_ibar_exact_resolved'], 1)
        # gB is the position-2 guide of P4; with g5 (P3) the read is not intact.
        self.assertEqual(current['intact_rate'], 0.0)
        legacy = self.rates([row], compat='v2_1')
        # v2.1 (Step 3's rule): both candidates match the iBAR within one
        # edit, so the stem variant (1) picks gA and corrects the iBAR to
        # gA's; with g5 the read is then intact (P3).
        self.assertEqual(legacy['n_shared_grna_stem_resolved'], 1)
        self.assertEqual(legacy['intact_rate'], 1.0)
        self.assertNotIn('n_shared_grna_ibar_exact_resolved', legacy)


if __name__ == '__main__':
    unittest.main()
