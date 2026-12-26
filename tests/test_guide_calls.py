"""Guide detection and construct annotation (scripts/guide_calls.py).

B2C sections 4.3 and 4.4
(.agents/dev/native_gex_v3/cell_calling/BARCODE_TO_CELL_DESIGN.md). Each mode
is run on a hand-built ledger; the detection and class tables are checked
case by case, and against the mode's existing assignment function in
scripts/04_assign_grna_to_cells.py (the agreement check of B2C 4.5).
"""
import importlib.util
import json
import sys
import unittest
from pathlib import Path

import pandas as pd

from scripts import guide_calls as gc
from scripts.guide_design import assign_cells

ROOT = Path(__file__).resolve().parents[1]


def load_step4():
    spec = importlib.util.spec_from_file_location('step4_for_guide_calls', ROOT / 'scripts/04_assign_grna_to_cells.py')
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


STEP4 = load_step4()
T = 5

# Legacy reference: pairs pA, pB, pC; each with one unit per position.
REFERENCE = pd.DataFrame([
    dict(grna_name='a1', ibar_seq='AAAAAAA', position=1, pair_id='pA', target_gene='GA', target_combo='GA_GB'),
    dict(grna_name='a2', ibar_seq='CCCCCCC', position=2, pair_id='pA', target_gene='GB', target_combo='GA_GB'),
    dict(grna_name='b1', ibar_seq='GGGGGGG', position=1, pair_id='pB', target_gene='GC', target_combo='GC_GD'),
    dict(grna_name='b2', ibar_seq='TTTTTTT', position=2, pair_id='pB', target_gene='GD', target_combo='GC_GD'),
    dict(grna_name='c1', ibar_seq='ACACACA', position=1, pair_id='pC', target_gene='GE', target_combo='GE_GF'),
    dict(grna_name='c2', ibar_seq='CACACAC', position=2, pair_id='pC', target_gene='GF', target_combo='GE_GF'),
])
UNIT = {row['grna_name']: row for row in REFERENCE.to_dict('records')}


def legacy_row(cell, name, umi, r2=None, raw=None, reads=None, joined=True, ibar=None):
    unit = UNIT[name]
    r2 = umi if r2 is None else r2
    row = dict(bc_wells=cell, grna_name=name, target_gene=unit['target_gene'],
               ibar_seq_corrected=unit['ibar_seq'] if ibar is None else ibar,
               ibar_seq_unresolved='', umi_count=umi, umi_count_r2=r2,
               umi_count_raw=raw if raw is not None else umi + 1,
               read_count=reads if reads is not None else 3 * umi + 1,
               sublibrary='L1', sample_name='S1')
    if joined:
        row.update(position=unit['position'], pair_id=unit['pair_id'],
                   target_combo=unit['target_combo'], ibar_seq=unit['ibar_seq'])
    else:
        row.update(position=float('nan'), pair_id=float('nan'), target_combo=float('nan'),
                   ibar_seq=float('nan'))
    return row


def legacy_ledger(rows):
    return pd.DataFrame(rows).sort_values(['bc_wells', 'grna_name', 'ibar_seq_corrected'],
                                          kind='mergesort').reset_index(drop=True)


LEGACY = legacy_ledger([
    legacy_row('0_01_01_01', 'a1', 4), legacy_row('0_01_01_01', 'a2', 1),          # 4 + 1
    legacy_row('0_01_01_02', 'a1', 2), legacy_row('0_01_01_02', 'a2', 2),          # 2 + 2
    legacy_row('0_01_01_03', 'a1', 5),                                              # 5 + 0
    legacy_row('0_01_01_04', 'a1', 6), legacy_row('0_01_01_04', 'b2', 7),          # cross pair
    legacy_row('0_01_01_05', 'a1', 3), legacy_row('0_01_01_05', 'a2', 3),
    legacy_row('0_01_01_05', 'b1', 5),                                              # multiple
    legacy_row('0_01_01_06', 'a1', 10, joined=False, ibar='GTGTGTG'),               # no construct
    legacy_row('0_01_01_07', 'a1', 5, r2=5), legacy_row('0_01_01_07', 'a2', 1, r2=0),  # 5 + 1; r2: 5 + 0
    legacy_row('0_01_01_08', 'a1', 4, r2=3), legacy_row('0_01_01_08', 'a2', 1, r2=1),  # 4 + 1; r2: 3 + 1
    legacy_row('0_01_01_09', 'a1', 6), legacy_row('0_01_01_09', 'a2', 1),
    legacy_row('0_01_01_09', 'b1', 6), legacy_row('0_01_01_09', 'c2', 9),          # complete + 2 one_arm
])


def calls(table):
    return {(row['bc_wells'], row['grna_name']): (row['basis'], row['status'])
            for row in table.to_dict('records')}


def classes(table):
    return dict(zip(table['bc_wells'], table['grna_construct_class']))


class LegacyDualTests(unittest.TestCase):
    def tables(self, min_reads=1, ledger=LEGACY):
        return gc.guide_tables(ledger, gc.LEGACY_DUAL, T, min_reads)

    def test_detection_cases(self):
        guides, constructs = self.tables()
        detected = calls(guides)
        # 4 + 1 is detected through the pair sum; 2 + 2 is not; 5 + 0 alone.
        self.assertEqual(detected[('0_01_01_01', 'a1')], ('pair_sum', 'complete'))
        self.assertEqual(detected[('0_01_01_01', 'a2')], ('pair_sum', 'complete'))
        self.assertNotIn(('0_01_01_02', 'a1'), detected)
        self.assertNotIn(('0_01_01_02', 'a2'), detected)
        self.assertEqual(detected[('0_01_01_03', 'a1')], ('alone', 'one_arm'))
        # A group with no construct is never detected, even at 10 UMIs.
        self.assertFalse(any(cell == '0_01_01_06' for cell, _ in detected))
        self.assertEqual(detected[('0_01_01_07', 'a1')], ('alone', 'complete'))
        self.assertEqual(detected[('0_01_01_07', 'a2')], ('pair_sum', 'complete'))

    def test_classes_and_cross_pair_partner(self):
        guides, constructs = self.tables()
        cls = classes(constructs)
        self.assertEqual(cls['0_01_01_01'], 'single')
        self.assertEqual(cls['0_01_01_03'], 'single')
        self.assertEqual(cls['0_01_01_04'], 'cross_pair')
        self.assertEqual(cls['0_01_01_05'], 'multiple')
        self.assertEqual(cls['0_01_01_09'], 'multiple')
        cross = constructs[constructs.bc_wells == '0_01_01_04'].set_index('construct')
        self.assertEqual(cross.loc['pA', 'cross_pair_partner'], 'pB')
        self.assertEqual(cross.loc['pB', 'cross_pair_partner'], 'pA')
        self.assertEqual(set(cross['status']), {'one_arm'})
        self.assertEqual(classes(guides), {cell: cls[cell] for cell in set(guides.bc_wells)})
        # Arm counts carry all reads; the detection count is the selected one.
        row = constructs[(constructs.bc_wells == '0_01_01_01')].iloc[0]
        self.assertEqual((row.pos1_umi_count, row.pos2_umi_count, row.detection_count), (4, 1, 5))
        self.assertEqual((row.pos1_umi_count_raw, row.pos2_umi_count_raw), (5, 2))
        self.assertEqual(row.target_combo, 'GA_GB')

    def test_min_reads_per_umi_two(self):
        guides, constructs = self.tables(min_reads=2)
        detected = calls(guides)
        # 5 + 0 on the 2-read count: the partner is not observed, one arm alone.
        self.assertEqual(detected[('0_01_01_07', 'a1')], ('alone', 'one_arm'))
        self.assertNotIn(('0_01_01_07', 'a2'), detected)
        # 3 + 1 on the 2-read count stays below the threshold.
        self.assertNotIn(('0_01_01_08', 'a1'), detected)
        row = guides[(guides.bc_wells == '0_01_01_07') & (guides.grna_name == 'a1')].iloc[0]
        self.assertEqual((row.umi_count, row.umi_count_r2, row.detection_count), (5, 5, 5))

    def test_agrees_with_assign_dual_guide_pairs(self):
        for min_reads in (1, 2):
            with self.subTest(min_reads=min_reads):
                selected = gc.select_for_detection(LEGACY, min_reads)
                assignment = STEP4.assign_dual_guide_pairs(selected, REFERENCE, T)
                guides, constructs = self.tables(min_reads)
                self.assertEqual(gc.assignment_disagreements(gc.LEGACY_DUAL, assignment, guides, constructs), [])

    def test_disagreement_is_reported(self):
        selected = gc.select_for_detection(LEGACY, 1)
        assignment = STEP4.assign_dual_guide_pairs(selected, REFERENCE, T)
        guides, constructs = self.tables()
        problems = gc.assignment_disagreements(gc.LEGACY_DUAL, assignment.iloc[1:], guides, constructs)
        self.assertTrue(problems)

    def test_two_groups_of_one_arm_are_one_construct(self):
        # Review finding: two raw iBARs of a guide whose reference iBAR is empty
        # join to one (construct, position). The legacy table calls the barcode
        # a `multiplet` (two rows); the class is `single` (one construct).
        rows = []
        for unresolved, umi in (('GTGTGTG', 6), ('TGTGTGT', 7)):
            row = legacy_row('0_02_01_01', 'a1', umi, ibar='')
            row['ibar_seq_unresolved'] = unresolved
            rows.append(row)
        rows.append(legacy_row('0_02_01_02', 'a1', 6))
        rows.append(legacy_row('0_02_01_02', 'b1', 6))                         # a real multiplet
        ledger = legacy_ledger(rows)
        assignment = STEP4.assign_dual_guide_pairs(gc.select_for_detection(ledger, 1), REFERENCE, T,
                                                   ibar_col='ibar_seq_corrected')
        self.assertEqual(set(assignment[assignment.bc_wells == '0_02_01_01'].combo_type), {'multiplet'})
        guides, constructs = self.tables(ledger=ledger)
        cls = classes(constructs)
        self.assertEqual(cls['0_02_01_01'], 'single')
        self.assertEqual(cls['0_02_01_02'], 'multiple')
        self.assertEqual(gc.assignment_disagreements(gc.LEGACY_DUAL, assignment, guides, constructs), [])
        # A multiplet of two constructs called single is still a disagreement.
        wrong = constructs.copy()
        wrong.loc[wrong.bc_wells == '0_02_01_02', 'grna_construct_class'] = 'single'
        self.assertTrue(any('combo_type multiplet' in problem for problem in
                            gc.assignment_disagreements(gc.LEGACY_DUAL, assignment, guides, wrong)))

    def test_order_independent(self):
        first = self.tables()
        shuffled = LEGACY.sample(frac=1.0, random_state=3).reset_index(drop=True)
        second = gc.guide_tables(shuffled, gc.LEGACY_DUAL, T, 1)
        pd.testing.assert_frame_equal(first[0], second[0])
        pd.testing.assert_frame_equal(first[1], second[1])

    def test_select_for_detection(self):
        selected = gc.select_for_detection(LEGACY, 2)
        self.assertFalse(((selected.bc_wells == '0_01_01_07') & (selected.grna_name == 'a2')).any())
        self.assertTrue((selected['umi_count'] > 0).all())
        with self.assertRaisesRegex(ValueError, 'guide_assignment.min_reads_per_umi'):
            gc.select_for_detection(LEGACY, 3)
        with self.assertRaisesRegex(ValueError, 'umi_count_r2'):
            gc.select_for_detection(LEGACY.drop(columns='umi_count_r2'), 2)


def design_row(cell, unit, position, candidates, umi, status='concordant', name=None, r2=None):
    return dict(bc_wells=cell, grna_name=name or unit, target_gene=f'T_{unit}', guide_unit_id=unit,
                position=position, ibar_seq_corrected=f'I_{unit}', ibar_seq_unresolved='',
                ibar_status='present_resolved', pair_candidates=json.dumps(candidates, separators=(',', ':')),
                pair_candidate_count=len(candidates), structure_status=status,
                guide_design_fingerprint='fp', resolution_status='unique_pair', legacy_model_eligible=False,
                umi_count=umi, umi_count_r2=umi if r2 is None else r2, umi_count_raw=umi, read_count=2 * umi,
                sublibrary='L1', sample_name='S1')


DESIGN_REFERENCE = pd.DataFrame([
    dict(grna_name='u1', position=1, pair_id='p1', target_gene='T_u1', target_combo='X'),
    dict(grna_name='v1', position=2, pair_id='p1', target_gene='T_v1', target_combo='X'),
    dict(grna_name='u1', position=1, pair_id='p2', target_gene='T_u1', target_combo='Y'),
    dict(grna_name='v2', position=2, pair_id='p2', target_gene='T_v2', target_combo='Y'),
    dict(grna_name='w1', position=1, pair_id='p3', target_gene='T_w1', target_combo='Z'),
    dict(grna_name='w2', position=2, pair_id='p3', target_gene='T_w2', target_combo='Z'),
])
DESIGN = pd.DataFrame([
    # complete 3 + 2
    design_row('0_01_01_01', 'w1', 1, ['p3'], 3), design_row('0_01_01_01', 'w2', 2, ['p3'], 2),
    # a unit shared by two constructs, with both partners: the shared unit is
    # allocated to neither; each partner is inferred alone; u1 is ambiguous.
    design_row('0_01_01_02', 'u1', 1, ['p1', 'p2'], 6), design_row('0_01_01_02', 'v1', 2, ['p1'], 5),
    design_row('0_01_01_02', 'v2', 2, ['p2'], 2),
    # discordant and guide_only evidence at the threshold, plus one inferred
    design_row('0_01_01_03', 'w1', 1, [], 7, status='conflict'),
    design_row('0_01_01_03', 'x9', 1, [], 5),
    design_row('0_01_01_03', 'w2', 2, ['p3'], 5),
    # below the threshold alone, no partner: nothing
    design_row('0_01_01_04', 'w1', 1, ['p3'], 4),
    # cross pair: p3 at position 1 only and p1 at position 2 only
    design_row('0_01_01_05', 'w1', 1, ['p3'], 5), design_row('0_01_01_05', 'v1', 2, ['p1'], 6),
])


class DesignAwareTests(unittest.TestCase):
    def tables(self, min_reads=1, infer=True):
        return gc.guide_tables(DESIGN, gc.DESIGN_AWARE, T, min_reads, infer_missing_partner=infer)

    def test_detection_and_statuses(self):
        guides, constructs = self.tables()
        detected = {(r['bc_wells'], r['guide_unit']): (r['status'], r['construct'], r['basis'])
                    for r in guides.to_dict('records')}
        self.assertEqual(detected[('0_01_01_01', 'w1')], ('complete', 'p3', 'pair_sum'))
        self.assertEqual(detected[('0_01_01_01', 'w2')], ('complete', 'p3', 'pair_sum'))
        self.assertEqual(detected[('0_01_01_02', 'v1')], ('one_arm', 'p1', 'alone'))
        self.assertEqual(detected[('0_01_01_02', 'u1')], ('ambiguous', '', 'alone'))
        self.assertNotIn(('0_01_01_02', 'v2'), detected)
        self.assertEqual(detected[('0_01_01_03', 'w1')], ('discordant', '', 'alone'))
        self.assertEqual(detected[('0_01_01_03', 'x9')], ('guide_only', '', 'alone'))
        self.assertEqual(detected[('0_01_01_03', 'w2')], ('one_arm', 'p3', 'alone'))
        self.assertFalse(any(cell == '0_01_01_04' for cell, _ in detected))
        ambiguous = guides[(guides.bc_wells == '0_01_01_02') & (guides.guide_unit == 'u1')].iloc[0]
        self.assertEqual(json.loads(ambiguous.construct_candidates), ['p1', 'p2'])
        cls = classes(constructs)
        self.assertEqual(cls, {'0_01_01_01': 'single', '0_01_01_02': 'unresolved',
                               '0_01_01_03': 'unresolved', '0_01_01_05': 'cross_pair'})

    def test_infer_missing_partner_off(self):
        guides, constructs = self.tables(infer=False)
        statuses = set(zip(guides.bc_wells, guides.guide_unit, guides.status))
        self.assertIn(('0_01_01_02', 'v1', 'guide_only'), statuses)
        self.assertNotIn('one_arm', set(guides.status))

    def test_agrees_with_assign_cells(self):
        for min_reads, infer in ((1, True), (1, False), (2, True)):
            with self.subTest(min_reads=min_reads, infer=infer):
                selected = gc.select_for_detection(DESIGN, min_reads)
                assignment = assign_cells(selected, DESIGN_REFERENCE, T, infer_missing_partner=infer)
                guides, constructs = self.tables(min_reads, infer)
                self.assertEqual(gc.assignment_disagreements(gc.DESIGN_AWARE, assignment, guides, constructs), [])
                # Every group in a record of any status is detected, no other.
                members = set()
                for cell, group in selected.groupby('bc_wells'):
                    rows = group.to_dict('records')
                    from scripts.guide_design import allocate_cell
                    for _, _, indices in allocate_cell(rows, T, infer):
                        members |= {(cell, rows[i]['guide_unit_id']) for i in indices}
                self.assertEqual(members, set(zip(guides.bc_wells, guides.guide_unit)))


class SingleGuideTests(unittest.TestCase):
    LEDGER = pd.DataFrame([
        # one guide in two iBAR groups: the per-name total decides (3 + 2)
        dict(bc_wells='0_01_01_01', grna_name='g1', target_gene='A', ibar_seq_corrected='', ibar_seq_unresolved='X1', umi_count=3, umi_count_r2=1, umi_count_raw=3, read_count=5),
        dict(bc_wells='0_01_01_01', grna_name='g1', target_gene='A', ibar_seq_corrected='', ibar_seq_unresolved='X2', umi_count=2, umi_count_r2=2, umi_count_raw=2, read_count=6),
        # two guides: top keeps one in the assignment table, discard none
        dict(bc_wells='0_01_01_02', grna_name='g1', target_gene='A', ibar_seq_corrected='', ibar_seq_unresolved='', umi_count=9, umi_count_r2=9, umi_count_raw=9, read_count=30),
        dict(bc_wells='0_01_01_02', grna_name='g2', target_gene='B', ibar_seq_corrected='', ibar_seq_unresolved='', umi_count=5, umi_count_r2=5, umi_count_raw=5, read_count=20),
        dict(bc_wells='0_01_01_03', grna_name='g2', target_gene='B', ibar_seq_corrected='', ibar_seq_unresolved='', umi_count=4, umi_count_r2=4, umi_count_raw=4, read_count=8),
    ])

    def test_per_name_total_and_class(self):
        guides, constructs = gc.guide_tables(self.LEDGER, gc.SINGLE, T, 1)
        self.assertEqual(set(zip(guides.bc_wells, guides.grna_name)),
                         {('0_01_01_01', 'g1'), ('0_01_01_02', 'g1'), ('0_01_01_02', 'g2')})
        row = guides[guides.bc_wells == '0_01_01_01'].iloc[0]
        self.assertEqual((row.umi_count, row.umi_count_r2, row.umi_count_raw, row.read_count), (5, 3, 5, 11))
        self.assertEqual(set(guides.grna_construct_class), {'guides_only'})
        self.assertTrue(constructs.empty)
        # On the 2-read count the first barcode falls to 3.
        guides2, _ = gc.guide_tables(self.LEDGER, gc.SINGLE, T, 2)
        self.assertNotIn('0_01_01_01', set(guides2.bc_wells))

    def test_dual_only_class_counts_are_null_in_single_mode(self):
        """DESIGN 18.5 item 7: class counts with only a dual-guide meaning are null, not 0."""
        guides, _ = gc.guide_tables(self.LEDGER, gc.SINGLE, T, 1)
        counts = gc.class_counts(guides, gc.SINGLE)
        self.assertEqual(counts["guides_only"], 2)
        for name in ("cross_pair", "multiple", "unresolved", "single"):
            self.assertIsNone(counts[name], name)
        self.assertEqual(gc.DUAL_ONLY_CLASSES, ("cross_pair", "multiple", "unresolved", "single"))
        # Without the mode (and in the dual modes) every class is counted.
        self.assertEqual(gc.class_counts(guides)["single"], 0)
        self.assertEqual(gc.class_counts(guides, gc.LEGACY_DUAL)["cross_pair"], 0)

    def test_top_and_discard_act_on_the_assignment_table_only(self):
        guides, constructs = gc.guide_tables(self.LEDGER, gc.SINGLE, T, 1)
        selected = gc.select_for_detection(self.LEDGER, 1)
        for strategy, dominance, expected in (('all', 0.0, 3), ('top', 0.0, 3), ('discard', 0.0, 2), ('top', 0.9, 2)):
            with self.subTest(strategy=strategy, dominance=dominance):
                assignment = STEP4.assign_single_guides(selected, T, strategy, dominance)
                cells = assignment.drop_duplicates(['bc_wells', 'grna_name'])
                self.assertEqual(len(guides), 3)  # the guide record never shrinks
                self.assertLessEqual(len(cells), expected)
                self.assertEqual(gc.assignment_disagreements(gc.SINGLE, assignment, guides, constructs,
                                                             strategy, dominance), [])

    def test_unknown_mode(self):
        with self.assertRaisesRegex(ValueError, 'unknown guide assignment mode'):
            gc.guide_tables(self.LEDGER, 'other', T, 1)


if __name__ == '__main__':
    unittest.main()
