"""Step 4 end to end (scripts/04_assign_grna_to_cells.py, WP-G4).

B2C sections 4.1-4.5
(.agents/dev/native_gex_v3/cell_calling/BARCODE_TO_CELL_DESIGN.md) and
DESIGN.md section 9 (.agents/dev/native_gex_v3/DESIGN.md). Synthetic Step 3
(and Step 1c) match files with their step records are written into a
temporary output tree; `main()` runs in-process. Covers: the three sources
and their file names, the ledger (every group, sorted, `umi_count_r2`),
order independence (shuffled rows give identical bytes),
`min_reads_per_umi` 1 and 2, the per-cell sample from the layout (empty for
excluded wells), record checks and `--legacy-step3`, missing inputs, mixed
formats, the legacy join uniqueness error, guide names such as `NA`, and the
closed-form saturation curve. The design-aware path end to end is in
tests/test_guide_design.py (it needs Step 3's design matcher).
"""
import contextlib
import importlib.util
import io
import json
import random
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import pandas as pd
import yaml
from scipy.io import mmread

from scripts import grna_io

ROOT = Path(__file__).resolve().parents[1]
CUSTOM_SETS = ROOT / 'references/barcode_sets/custom'


def load_step4():
    spec = importlib.util.spec_from_file_location('step4_assign_under_test',
                                                  ROOT / 'scripts/04_assign_grna_to_cells.py')
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


STEP4 = load_step4()

MATCH_COLUMNS = ['read_id', 'bc_wells', 'bc_bci', 'umi', 'grna_name', 'grna_seq', 'ibar_seq',
                 'target_gene', 'grna_dist', 'ibar_dist', 'match_type', 'variant', 'grna_length',
                 'pair_id', 'target_combo', 'ibar_seq_corrected', 'ibar_decoupled']

REFERENCE = [
    # name, spacer, iBAR, target, position, pair
    ('a1', 'ACGTACGTACGTACGTACGT', 'AAAAAAA', 'GA', 1, 'pA'),
    ('a2', 'TGCATGCATGCATGCATGCA', 'CCCCCCC', 'GB', 2, 'pA'),
    ('b1', 'GGGGACGTACGTACGTACGT', 'GGGGGGG', 'GC', 1, 'pB'),
    ('b2', 'TTTTTGCATGCATGCATGCA', 'TTTTTTT', 'GD', 2, 'pB'),
    ('NA', 'CCCCACGTACGTACGTACGT', 'ACACACA', 'GE', 1, 'pN'),
    ('n2', 'AAAATGCATGCATGCATGCA', 'CACACAC', 'GF', 2, 'pN'),
]
REF = {row[0]: row for row in REFERENCE}


def umis(n, prefix='A'):
    """n distinct 8-base UMIs, at least two edits apart, so they never collapse."""
    alphabet = 'ACGT'
    out = []
    for index in range(n):
        digits = [alphabet[(index >> (2 * k)) & 3] for k in range(4)]
        out.append(prefix + ''.join(d + d for d in digits)[:7])
    assert len(set(out)) == n
    return out


def reads(cell, name, umi_reads, ibar=None, corrected=None):
    """Match rows: `umi_reads` maps UMI -> number of reads."""
    _, spacer, designed, target, _, pair = REF[name]
    observed = designed if ibar is None else ibar
    corrected = designed if corrected is None and ibar is None else (corrected or '')
    rows = []
    for umi, count in umi_reads.items():
        for copy_index in range(count):
            rows.append({
                'read_id': f'{cell}:{name}:{observed}:{umi}:{copy_index}', 'bc_wells': cell,
                'bc_bci': '1_1_1', 'umi': umi, 'grna_name': name, 'grna_seq': spacer,
                'ibar_seq': observed, 'target_gene': target, 'grna_dist': 0,
                'ibar_dist': 0 if corrected else -1, 'match_type': 'exact', 'variant': 1,
                'grna_length': 20, 'pair_id': pair if corrected else '',
                'target_combo': '', 'ibar_seq_corrected': corrected, 'ibar_decoupled': False,
            })
    return rows


def default_rows():
    tie = {'GGTACGTC': 1, 'GGTACGGC': 1, 'GGTCCGGC': 1}  # a 1-read chain: order mattered in v2.1
    return {
        'L1': (reads('01_01_01', 'a1', dict.fromkeys(umis(4), 2))
               + reads('01_01_01', 'a2', {'TTTTTTTT': 3})                     # 4 + 1 (ctrl)
               + reads('07_01_02', 'a1', dict.fromkeys(umis(5, 'C'), 2))      # 5 + 0 (drugA)
               + reads('13_01_01', 'a1', dict.fromkeys(umis(6, 'G'), 1))      # excluded well B1
               + reads('01_02_03', 'b1', tie)                                  # tie chain, below T
               + reads('01_02_03', 'b1', {'AAAAAAAA': 1}, ibar='GTGTGTG')     # uncorrectable iBAR
               + reads('01_04_04', 'NA', dict.fromkeys(umis(5, 'T'), 1))      # guide named NA
               + reads('01_05_05', 'a1', dict.fromkeys(umis(5), 1))
               + reads('01_05_05', 'b2', dict.fromkeys(umis(6, 'C'), 3))),    # cross pair
        'L2': (reads('01_03_03', 'b1', dict.fromkeys(umis(3), 1))
               + reads('01_03_03', 'b2', dict.fromkeys(umis(2, 'T'), 4))),    # 3 + 2
    }


class Workspace:
    """A temporary output tree with a config, a reference, match files and records."""

    def __init__(self, root, **options):
        self.root = Path(root)
        self.output = self.root / 'output'
        self.reference = self.root / 'reference.csv'
        pd.DataFrame(REFERENCE, columns=['grna_name', 'grna_seq', 'ibar_seq', 'target_gene',
                                         'position', 'pair_id']).assign(
            target_combo=lambda frame: frame['pair_id'] + '_combo').to_csv(self.reference, index=False)
        self.config = {
            'paths': {'output_dir': str(self.output), 'grna_reference': str(self.reference),
                      'barcode_set_dirs': [str(CUSTOM_SETS)]},
            'barcode_layout': {
                'schema': 1, 'read_structure': 'v3',
                'round1': {'sets': ['csm-B-R1-rank2']}, 'round2': {'sets': ['csm-B-L-rank2']},
                'round3': {'sets': ['csm-B-L-rank3']},
                'samples': {'ctrl': 'A1:A6', 'drugA': 'A7:A12'},
            },
            'libraries': [
                {'sublibrary_name': 'L1', 'grna_prefix': 'G1',
                 'excluded_round1_wells': {'wells': 'B1', 'reason': 'other cell type'}},
                {'sublibrary_name': 'L2', 'grna_prefix': 'G2'},
            ],
            'grna_structure': {'ibar_length': 7},
            'grna_matching': {'max_lev_dist': 3, 'max_lev_dist_ibar': 2},
            'guide_assignment': {'dual_guide_counting_mode': True, 'min_umi_threshold': 5,
                                 'umi_dedup_ibar': True, 'max_umi_edits': 1,
                                 'multiplet_strategy': 'all', 'min_dominance_fraction': 0.0,
                                 'compute_saturation_curve': True},
        }
        for key, value in options.items():
            self.config['guide_assignment'][key] = value
        self.config_path = self.root / 'config.yaml'
        self.save()

    def save(self):
        self.config_path.write_text(yaml.safe_dump(self.config))

    def match_dir(self, namespace=None):
        base = self.output / namespace if namespace else self.output
        return base / 'grna_matches'

    def write_matches(self, library, rows, namespace=None, record=True, compat=None,
                      columns=MATCH_COLUMNS, step=None):
        directory = self.match_dir(namespace)
        directory.mkdir(parents=True, exist_ok=True)
        path = directory / f'{library}_grna_matches.tsv.gz'
        grna_io.write_dataframe_gz(path, pd.DataFrame(rows, columns=columns), sep='\t', columns=columns)
        record_path = directory / f'{library}_grna_matches.record.json'
        grna_io.remove_step_record(record_path)
        if record:
            grna_io.write_step_record(
                record_path, step=step or ('step1c' if namespace else 'step3'), library=library,
                settings={'compat': compat, 'matcher_rules': 'v2_1' if compat else 'current',
                          'reference': {'content_sha256': grna_io.content_sha256(self.reference)}},
                inputs={}, outputs={'matches': path})
        return path

    def write_all(self, rows=None, shuffle_seed=None, **keywords):
        rows = rows or default_rows()
        for library, library_rows in rows.items():
            library_rows = list(library_rows)
            if shuffle_seed is not None:
                random.Random(shuffle_seed).shuffle(library_rows)
            self.write_matches(library, library_rows, **keywords)

    def run(self, *arguments):
        with contextlib.redirect_stdout(io.StringIO()) as captured:
            STEP4.main(['--config', str(self.config_path), *arguments])
        return captured.getvalue()

    @property
    def assign_dir(self):
        return self.output / 'grna_assignment'

    def ledger(self, name='grna_umi_counts.csv.gz', directory=None):
        return pd.read_csv((directory or self.assign_dir) / name, keep_default_na=False)

    def table(self, name, directory=None):
        return pd.read_csv((directory or self.assign_dir) / name, sep='\t', keep_default_na=False)

    def record(self, name='grna_dedicated.record.json', directory=None):
        return json.loads(((directory or self.assign_dir) / name).read_text())


DETERMINISTIC_OUTPUTS = [
    'grna_umi_counts.csv.gz', 'grna_cell_assignment.csv', 'grna_cell_guides.tsv.gz',
    'grna_cell_constructs.tsv.gz', 'grna_umi_matrix.mtx', 'grna_umi_matrix_r2.mtx',
    'grna_matrix_barcodes.txt', 'grna_matrix_guides.txt', 'guide_annotations.csv',
    'grna_qc_stats.yaml',
]


class Step4Case(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.work = Workspace(self.temporary.name)


class LegacyDualEndToEnd(Step4Case):
    def test_outputs_ledger_samples_and_record(self):
        self.work.write_all()
        self.work.run()
        ledger = self.work.ledger()
        group_cols = ['bc_wells', 'grna_name', 'target_gene', 'ibar_seq_corrected', 'ibar_seq_unresolved']
        self.assertEqual(list(ledger.columns[:len(group_cols)]), group_cols)
        self.assertIn('umi_count_r2', ledger.columns)
        keys = ledger[group_cols].astype(str).apply(tuple, axis=1).tolist()
        self.assertEqual(keys, sorted(keys))
        # The guide named NA stays a name (keep_default_na=False).
        self.assertIn('NA', set(ledger.grna_name))
        guides_axis = (self.work.assign_dir / 'grna_matrix_guides.txt').read_text().split()
        self.assertIn('NA', guides_axis)
        # Per-cell sample from the layout; empty for the excluded well B1.
        samples = dict(zip(ledger.bc_wells, ledger.sample_name))
        self.assertEqual(samples['0_01_01_01'], 'ctrl')
        self.assertEqual(samples['0_07_01_02'], 'drugA')
        self.assertEqual(samples['0_13_01_01'], '')
        self.assertEqual(samples['1_01_03_03'], 'ctrl')
        # The tie chain counts one molecule whatever the read order (one-hop, ties by UMI).
        chain = ledger[(ledger.bc_wells == '0_01_02_03') & (ledger.ibar_seq_corrected == 'GGGGGGG')].iloc[0]
        self.assertEqual((chain.umi_count, chain.umi_count_r2, chain.umi_count_raw, chain.read_count), (1, 0, 3, 3))

        guides = self.work.table('grna_cell_guides.tsv.gz')
        detected = {(r['bc_wells'], r['grna_name']): (r['basis'], r['status']) for r in guides.to_dict('records')}
        self.assertEqual(detected[('0_01_01_01', 'a2')], ('pair_sum', 'complete'))
        self.assertEqual(detected[('0_07_01_02', 'a1')], ('alone', 'one_arm'))
        self.assertEqual(detected[('0_13_01_01', 'a1')], ('alone', 'one_arm'))
        self.assertEqual(detected[('1_01_03_03', 'b2')], ('pair_sum', 'complete'))
        self.assertNotIn(('0_01_02_03', 'b1'), detected)
        constructs = self.work.table('grna_cell_constructs.tsv.gz')
        cls = dict(zip(constructs.bc_wells, constructs.grna_construct_class))
        self.assertEqual(cls['0_01_05_05'], 'cross_pair')
        self.assertEqual(cls['0_01_01_01'], 'single')
        excluded = guides[guides.bc_wells == '0_13_01_01'].iloc[0]
        self.assertEqual(excluded.sample_name, '')

        # The assignment table is still the legacy function's, same columns.
        assignment = pd.read_csv(self.work.assign_dir / 'grna_cell_assignment.csv', keep_default_na=False)
        self.assertIn('pos1_umi_raw', assignment.columns)
        self.assertEqual(set(zip(assignment.bc_wells, assignment.pair_id)),
                         set(zip(constructs.bc_wells, constructs.construct)))

        # The r2 matrix has the axes of the all-UMI matrix.
        self.assertEqual(mmread(self.work.assign_dir / 'grna_umi_matrix.mtx').shape,
                         mmread(self.work.assign_dir / 'grna_umi_matrix_r2.mtx').shape)

        record_path = self.work.assign_dir / 'grna_dedicated.record.json'
        self.assertEqual(grna_io.verify_step_record(record_path), [])
        body = self.work.record()['body']
        self.assertEqual(body['step'], 'step4')
        self.assertIsNone(body['settings']['compat'])
        self.assertEqual(body['settings']['detection']['detection_count'], 'umi_count')
        self.assertEqual(body['extra']['sublibrary_positions'], [[0, 'L1'], [1, 'L2']])
        self.assertFalse(body['extra']['legacy_step3'])
        for name in DETERMINISTIC_OUTPUTS:
            self.assertIn(name, {Path(stamp['path']).name for stamp in body['outputs'].values()}, name)

        stats = yaml.safe_load((self.work.assign_dir / 'grna_qc_stats.yaml').read_text())
        for old in ('cells_with_assignment', 'total_unique_cells_with_reads', 'n_singlet_cells',
                    'lib_L1_unique_cells', 'mean_pairs_per_cell', 'unique_cell_guide_pairs'):
            self.assertNotIn(old, stats)
        for new in ('barcodes_with_assignment', 'barcodes_with_reads', 'n_singlet_barcodes',
                    'lib_L1_barcodes_with_reads', 'mean_pairs_per_assigned_barcode',
                    'mean_pairs_per_barcode_with_reads', 'ledger_groups', 'barcodes_class_cross_pair'):
            self.assertIn(new, stats)
        self.assertEqual(stats['barcodes_class_cross_pair'], 1)
        self.assertIn('saturation_curve', stats)
        self.assertEqual(len(stats['saturation_curve']['combined']), 10)

    def test_shuffled_rows_give_identical_bytes(self):
        self.work.write_all(shuffle_seed=1)
        self.work.run()
        first = {name: (self.work.assign_dir / name).read_bytes() for name in DETERMINISTIC_OUTPUTS}
        first_record = self.work.record()['body']['outputs']
        self.work.write_all(shuffle_seed=2)
        self.work.run()
        for name in DETERMINISTIC_OUTPUTS:
            self.assertEqual((self.work.assign_dir / name).read_bytes(), first[name], name)
        second_record = self.work.record()['body']['outputs']
        for name in ('counts', 'cell_guides', 'cell_constructs', 'matrix', 'matrix_r2'):
            self.assertEqual(first_record[name]['file_sha256'], second_record[name]['file_sha256'], name)

    def test_min_reads_per_umi_two_selects_detection_only(self):
        self.work.write_all()
        self.work.run()
        ledger_one = self.work.ledger()
        matrix_one = (self.work.assign_dir / 'grna_umi_matrix.mtx').read_bytes()
        self.work.config['guide_assignment']['min_reads_per_umi'] = 2
        self.work.save()
        self.work.run()
        # The ledger and the all-UMI matrix keep every group and all reads.
        pd.testing.assert_frame_equal(self.work.ledger(), ledger_one)
        self.assertEqual((self.work.assign_dir / 'grna_umi_matrix.mtx').read_bytes(), matrix_one)
        guides = self.work.table('grna_cell_guides.tsv.gz')
        detected = set(zip(guides.bc_wells, guides.grna_name))
        # 4 + 1 with 2-read UMIs stays complete; 5 one-read UMIs are not detected.
        self.assertIn(('0_01_01_01', 'a2'), detected)
        self.assertNotIn(('0_13_01_01', 'a1'), detected)
        self.assertNotIn(('0_01_04_04', 'NA'), detected)
        # 3 + 2 at L2: the 1-read arm has no 2-read UMI, the other arm (2 < 5) is alone.
        self.assertNotIn(('1_01_03_03', 'b2'), detected)
        body = self.work.record()['body']
        self.assertEqual(body['settings']['detection']['detection_count'], 'umi_count_r2')

    def test_invalid_min_reads_per_umi(self):
        self.work.write_all()
        self.work.config['guide_assignment']['min_reads_per_umi'] = 3
        self.work.save()
        with self.assertRaisesRegex(ValueError, 'guide_assignment.min_reads_per_umi'):
            self.work.run()


class SingleGuideEndToEnd(Step4Case):
    def test_single_guide_mode_and_top_strategy(self):
        self.work.config['guide_assignment'].update(dual_guide_counting_mode=False,
                                                    multiplet_strategy='top')
        self.work.save()
        self.work.write_all()
        self.work.run()
        guides = self.work.table('grna_cell_guides.tsv.gz')
        self.assertEqual(set(guides.grna_construct_class), {'guides_only'})
        # Both guides of the cross-pair barcode stay in the guide record.
        self.assertEqual(set(guides[guides.bc_wells == '0_01_05_05'].grna_name), {'a1', 'b2'})
        assignment = pd.read_csv(self.work.assign_dir / 'grna_cell_assignment.csv', keep_default_na=False)
        self.assertEqual(set(assignment[assignment.bc_wells == '0_01_05_05'].grna_name), {'b2'})
        self.assertNotIn('umi_count_all', assignment.columns)
        self.assertTrue(self.work.table('grna_cell_constructs.tsv.gz').empty)
        # DESIGN 18.5 item 7: dual-guide-only class counts are null, not 0.
        stats = yaml.safe_load((self.work.assign_dir / 'grna_qc_stats.yaml').read_text())
        for name in ('cross_pair', 'multiple', 'unresolved', 'single'):
            self.assertIn(f'barcodes_class_{name}', stats)
            self.assertIsNone(stats[f'barcodes_class_{name}'], name)
        self.assertEqual(stats['barcodes_class_guides_only'], stats['barcodes_with_detected_guide'])


class SourcesEndToEnd(Step4Case):
    def test_gex_and_combined_products(self):
        self.work.config['gex_decontamination'] = {
            'step1c': {'enabled': True, 'output_namespace': 'gex_grna_identity'},
            'combine_with_grna_arm': {'enabled': True}}
        self.work.save()
        rows = default_rows()
        self.work.write_all(rows)
        gex_rows = {'L1': reads('01_01_01', 'a2', {'TTTTTTTT': 1, 'CCCCCCCC': 2}),
                    'L2': reads('01_03_03', 'b2', {'GGGGGGGG': 2})}
        self.work.write_all(gex_rows, namespace='gex_grna_identity')
        self.work.run()
        gex_dir = self.work.output / 'gex_grna_identity/grna_assignment'
        for name in ('gex_grna_cell_guides.tsv.gz', 'gex_grna_cell_constructs.tsv.gz',
                     'gex_grna_umi_matrix_r2.mtx', 'grna_gex.record.json'):
            self.assertTrue((gex_dir / name).is_file(), name)
        for name in ('grna_cell_guides_combined.tsv.gz', 'grna_cell_constructs_combined.tsv.gz',
                     'grna_umi_matrix_r2_combined.mtx', 'grna_combined.record.json',
                     'grna_cell_guides.tsv.gz', 'grna_dedicated.record.json'):
            self.assertTrue((self.work.assign_dir / name).is_file(), name)
        combined = self.work.ledger('grna_umi_counts_by_source.csv.gz')
        row = combined[(combined.bc_wells == '0_01_01_01') & (combined.grna_name == 'a2')].iloc[0]
        # The pooled reads: TTTTTTTT has 3 + 1 reads, CCCCCCCC 2 (gex only).
        self.assertEqual((row.umi_count, row.umi_count_r2, row.read_count), (2, 2, 6))
        for record in ('grna_combined.record.json',):
            self.assertEqual(grna_io.verify_step_record(self.work.assign_dir / record), [])
        self.assertEqual(grna_io.verify_step_record(gex_dir / 'grna_gex.record.json'), [])
        body = self.work.record('grna_gex.record.json', gex_dir)['body']
        self.assertEqual({entry['source'] for entry in body['inputs']['match_files']}, {'gex'})

    def test_gex_record_must_be_step1c(self):
        self.work.config['gex_decontamination'] = {'step1c': {'enabled': True}}
        self.work.save()
        self.work.write_all()
        self.work.write_all({'L1': reads('01_01_01', 'a2', {'TTTTTTTT': 1}),
                             'L2': reads('01_03_03', 'b2', {'GGGGGGGG': 2})},
                            namespace='gex_grna_identity', step='step3')
        with self.assertRaisesRegex(ValueError, 'not the Step 1c record'):
            self.work.run()


class RecordChecks(Step4Case):
    def test_missing_record_needs_legacy_step3(self):
        self.work.write_all(record=False)
        with self.assertRaisesRegex(ValueError, '--legacy-step3'):
            self.work.run()
        self.assertFalse((self.work.assign_dir / 'grna_dedicated.record.json').exists())
        self.work.run('--legacy-step3')
        body = self.work.record()['body']
        self.assertEqual(body['settings']['compat'], 'v2_1')
        self.assertTrue(body['extra']['legacy_step3'])
        self.assertEqual(body['extra']['step3_record_absent'], ['L1:dedicated', 'L2:dedicated'])

    def test_mixed_compat_is_refused(self):
        rows = default_rows()
        self.work.write_matches('L1', rows['L1'], compat=None)
        self.work.write_matches('L2', rows['L2'], compat='v2_1')
        with self.assertRaisesRegex(ValueError, 'different grna_matching.compat'):
            self.work.run()
        # A legacy file without a record is v2_1, a current record is not: mixed.
        self.work.write_matches('L2', rows['L2'], record=False)
        with self.assertRaisesRegex(ValueError, 'different grna_matching.compat'):
            self.work.run('--legacy-step3')

    def test_compat_is_copied(self):
        self.work.config['grna_matching']['compat'] = 'v2_1'
        self.work.save()
        self.work.write_all(compat='v2_1')
        self.work.run()
        body = self.work.record()['body']
        self.assertEqual(body['settings']['compat'], 'v2_1')
        self.assertEqual(body['extra']['config_compat'], 'v2_1')

    def test_config_compat_must_match_the_records(self):
        # Review finding: a config/record compat difference was a warning and exit 0.
        self.work.config['grna_matching']['compat'] = 'v2_1'
        self.work.save()
        self.work.write_all(compat=None)
        with self.assertRaisesRegex(ValueError, 'grna_matching.compat in the config is v2_1'):
            self.work.run()
        self.assertFalse((self.work.assign_dir / 'grna_dedicated.record.json').exists())
        del self.work.config['grna_matching']['compat']
        self.work.save()
        self.work.write_all(compat='v2_1')
        with self.assertRaisesRegex(ValueError, 'grna_matching.compat in the config is unset'):
            self.work.run()
        # Match files without a record (--legacy-step3) are taken as v2_1 under
        # any config value: a warning, and the record says v2_1.
        self.work.write_all(record=False)
        output = self.work.run('--legacy-step3')
        self.assertIn('WARNING: grna_matching.compat in the config is unset', output)
        body = self.work.record()['body']
        self.assertEqual(body['settings']['compat'], 'v2_1')
        self.assertIsNone(body['extra']['config_compat'])

    def test_failed_input_check_leaves_no_step4_record(self):
        # Review finding: the record must go before the inputs are checked.
        self.work.write_all()
        self.work.run()
        record = self.work.assign_dir / 'grna_dedicated.record.json'
        self.assertTrue(record.exists())
        grna_io.remove_step_record(self.work.match_dir() / 'L2_grna_matches.record.json')
        with self.assertRaisesRegex(ValueError, 'no step record'):
            self.work.run()
        self.assertFalse(record.exists())

    def test_failure_in_an_earlier_product_leaves_no_later_record(self):
        self.work.config['gex_decontamination'] = {
            'step1c': {'enabled': True, 'output_namespace': 'gex_grna_identity'},
            'combine_with_grna_arm': {'enabled': True}}
        self.work.save()
        gex_rows = {'L1': reads('01_01_01', 'a2', {'TTTTTTTT': 1}),
                    'L2': reads('01_03_03', 'b2', {'GGGGGGGG': 2})}
        self.work.write_all()
        self.work.write_all(gex_rows, namespace='gex_grna_identity')
        self.work.run()
        gex_dir = self.work.output / 'gex_grna_identity/grna_assignment'
        records = [self.work.assign_dir / 'grna_dedicated.record.json', gex_dir / 'grna_gex.record.json',
                   self.work.assign_dir / 'grna_combined.record.json']
        self.assertTrue(all(path.exists() for path in records))
        # The dedicated build (first product) fails on a barcode in no sample.
        rows = default_rows()
        rows['L2'] = rows['L2'] + reads('14_01_01', 'b1', {'ACGTACGT': 1})
        self.work.write_all(rows)
        with self.assertRaisesRegex(ValueError, 'excluded_round1_wells'):
            self.work.run()
        self.assertEqual([path.name for path in records if path.exists()], [])

    def test_unread_record_output_is_a_warning(self):
        # Review finding: only the outputs Step 4 reads must verify.
        rows = default_rows()
        self.work.write_all(rows)
        directory = self.work.match_dir()
        failed = directory / 'L1_grna_failed_reads.tsv.gz'
        grna_io.write_dataframe_gz(failed, pd.DataFrame({'read_id': ['r1']}), sep='\t', columns=['read_id'])
        settings = {'compat': None, 'matcher_rules': 'current',
                    'reference': {'content_sha256': grna_io.content_sha256(self.work.reference)}}
        grna_io.write_step_record(directory / 'L1_grna_matches.record.json', step='step3', library='L1',
                                  settings=settings, inputs={},
                                  outputs={'matches': directory / 'L1_grna_matches.tsv.gz',
                                           'failed_reads': failed})
        failed.unlink()
        output = self.work.run()
        self.assertIn("WARNING: L1 (dedicated): output 'failed_reads' missing", output)
        self.assertTrue((self.work.assign_dir / 'grna_dedicated.record.json').exists())

    def test_changed_match_file_or_reference_is_refused(self):
        rows = default_rows()
        self.work.write_all(rows)
        path = self.work.match_dir() / 'L1_grna_matches.tsv.gz'
        grna_io.write_dataframe_gz(path, pd.DataFrame(rows['L1'][1:], columns=MATCH_COLUMNS),
                                   sep='\t', columns=MATCH_COLUMNS)
        with self.assertRaisesRegex(ValueError, 'does not match its outputs'):
            self.work.run()
        self.work.write_all(rows)
        with self.work.reference.open('a') as handle:
            handle.write('zz,ACGTACGTACGTACGTACGA,GTGTGTG,GZ,1,pZ,pZ_combo\n')
        with self.assertRaisesRegex(ValueError, 'paths.grna_reference'):
            self.work.run()

    def test_record_of_a_skipped_library_is_refused(self):
        rows = default_rows()
        self.work.write_all(rows)
        directory = self.work.match_dir()
        grna_io.write_step_record(directory / 'L2_grna_matches.record.json', step='step3', library='L2',
                                  settings={'compat': None}, inputs={}, outputs={},
                                  extra={'missing_input_allowed': True})
        with self.assertRaisesRegex(ValueError, 'lists no match file'):
            self.work.run()


class InputChecks(Step4Case):
    def test_missing_library_with_guide_arm(self):
        self.work.write_matches('L1', default_rows()['L1'])
        with self.assertRaisesRegex(FileNotFoundError, '--allow-missing-library'):
            self.work.run()
        self.work.run('--allow-missing-library')
        extra = self.work.record()['body']['extra']
        self.assertEqual(extra['sublibrary_positions'], [[0, 'L1']])
        self.assertEqual(extra['skipped_sublibraries'][0]['sublibrary'], 'L2')
        self.assertTrue(extra['allow_missing_library'])

    def test_command_line_stop_is_one_error_line(self):
        """DESIGN 18.5 item 7: a Step 4 stop prints one ERROR line (exit 1), not a traceback."""
        self.work.write_matches('L1', default_rows()['L1'])
        err = io.StringIO()
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(err):
            status = STEP4.cli(['--config', str(self.work.config_path)])
        self.assertEqual(status, 1)
        text = err.getvalue()
        # One ERROR line; the message's own detail lines (the libraries) follow it.
        self.assertTrue(text.startswith('[04_assign_grna_to_cells] ERROR:'), text)
        self.assertEqual(text.count('ERROR'), 1, text)
        self.assertNotIn('Traceback', text)
        self.assertIn('--allow-missing-library', text.splitlines()[0])
        self.assertIn('L2', text)
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(STEP4.cli(['--config', str(self.work.config_path),
                                        '--allow-missing-library']), 0)
        with mock.patch.object(STEP4, 'main', side_effect=RuntimeError('internal check')):
            with self.assertRaises(RuntimeError):
                STEP4.cli([])

    def test_library_without_guide_arm_is_skipped(self):
        del self.work.config['libraries'][1]['grna_prefix']
        self.work.save()
        self.work.write_matches('L1', default_rows()['L1'])
        self.work.run()
        extra = self.work.record()['body']['extra']
        self.assertEqual(extra['skipped_sublibraries'],
                         [{'position': 1, 'sublibrary': 'L2', 'reason': 'no guide arm configured and no match file'}])

    def test_uncompressed_match_file_is_not_read(self):
        rows = default_rows()
        self.work.write_matches('L1', rows['L1'])
        pd.DataFrame(rows['L2'], columns=MATCH_COLUMNS).to_csv(
            self.work.match_dir() / 'L2_grna_matches.tsv', sep='\t', index=False)
        with self.assertRaisesRegex(FileNotFoundError, 'L2'):
            self.work.run()

    def test_libraries_with_different_formats(self):
        rows = default_rows()
        self.work.write_matches('L1', rows['L1'])
        narrow = [c for c in MATCH_COLUMNS if c != 'ibar_seq_corrected']
        self.work.write_matches('L2', [{k: v for k, v in r.items() if k in narrow} for r in rows['L2']],
                                columns=narrow)
        with self.assertRaisesRegex(ValueError, 'different formats'):
            self.work.run()

    def test_legacy_join_must_be_unique(self):
        self.work.write_all()
        frame = pd.read_csv(self.work.reference, keep_default_na=False)
        twin = frame[frame.grna_name == 'a1'].assign(pair_id='pX')
        pd.concat([frame, twin]).to_csv(self.work.reference, index=False)
        self.work.write_all()  # records carry the new reference hash
        with self.assertRaisesRegex(ValueError, 'paths.grna_reference: a \\(grna_name, ibar_seq\\) maps'):
            self.work.run()

    def test_reference_comment_line_and_numeric_position(self):
        # Review finding: a `#` line or a blank position made `position` text, and
        # the legacy pairing (position == 1 / == 2) assigned nothing.
        self.work.write_all()
        self.work.run()
        expected = pd.read_csv(self.work.assign_dir / 'grna_cell_assignment.csv', keep_default_na=False)
        text = self.work.reference.read_text()
        self.work.reference.write_text('# reference v1\n' + text)
        self.work.write_all()  # records carry the new reference hash
        self.work.run()
        got = pd.read_csv(self.work.assign_dir / 'grna_cell_assignment.csv', keep_default_na=False)
        self.assertFalse(got.empty)
        pd.testing.assert_frame_equal(got, expected)
        reference = STEP4.read_reference(self.work.reference, numeric_position=True, dual_mode=True)
        self.assertEqual(reference['position'].tolist(), [1, 2, 1, 2, 1, 2])
        self.assertIn('NA', set(reference['grna_name']))
        # A dual-mode row without a position is an error naming the key and row.
        self.work.reference.write_text(text + 'zz,ACGTACGTACGTACGTACGA,GTGTGTG,GZ,,pZ,pZ_combo\n')
        self.work.write_all()
        with self.assertRaisesRegex(ValueError, r"paths.grna_reference .*data row 7 \(grna_name 'zz'\)"):
            self.work.run()
        # Single-guide mode accepts a blank position (NaN), not a word.
        single = STEP4.read_reference(self.work.reference, numeric_position=True)
        self.assertTrue(pd.isna(single['position'].iloc[-1]))
        self.work.reference.write_text(text + 'zz,ACGTACGTACGTACGTACGA,GTGTGTG,GZ,one,pZ,pZ_combo\n')
        with self.assertRaisesRegex(ValueError, 'position must be a number or blank'):
            STEP4.read_reference(self.work.reference, numeric_position=True)

    def test_two_raw_ibars_of_an_arm_without_designed_ibar(self):
        # Review finding: two groups at one (construct, position) are a legacy
        # `multiplet` but class `single`; Step 4 must not stop on it.
        frame = pd.read_csv(self.work.reference, keep_default_na=False)
        frame.loc[frame.grna_name == 'a2', 'ibar_seq'] = ''
        frame.to_csv(self.work.reference, index=False)
        rows = default_rows()
        for prefix, ibar in (('G', 'GTGTGTG'), ('T', 'TGTGTGT')):
            for row in reads('01_06_06', 'a2', dict.fromkeys(umis(6, prefix), 1), ibar=ibar):
                row.update(ibar_seq_corrected='', pair_id='')
                rows['L2'].append(row)
        self.work.write_all(rows)
        self.work.run()
        assignment = pd.read_csv(self.work.assign_dir / 'grna_cell_assignment.csv', keep_default_na=False)
        cell = assignment[assignment.bc_wells == '1_01_06_06']
        self.assertEqual((len(cell), set(cell.combo_type), set(cell.pair_id)), (2, {'multiplet'}, {'pA'}))
        constructs = self.work.table('grna_cell_constructs.tsv.gz')
        self.assertEqual(constructs[constructs.bc_wells == '1_01_06_06'].grna_construct_class.tolist(),
                         ['single'])

    def test_undeclared_round1_well_is_an_error(self):
        rows = default_rows()
        rows['L2'] = rows['L2'] + reads('14_01_01', 'b1', {'ACGTACGT': 1})   # B2: in no sample
        self.work.write_all(rows)
        with self.assertRaisesRegex(ValueError, 'excluded_round1_wells'):
            self.work.run()


class SaturationTests(unittest.TestCase):
    def test_closed_form(self):
        points = STEP4.saturation_points({1: 1_000_000}, 1_000_000)
        self.assertEqual([p['fraction'] for p in points], [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
        self.assertAlmostEqual(points[0]['umis_detected'], 100_000, places=0)
        self.assertAlmostEqual(points[-1]['umis_detected'], 1_000_000, places=0)
        dist = {1: 10, 2: 5, 4: 2}
        total = 10 + 10 + 8
        for point in STEP4.saturation_points(dist, total):
            p = point['fraction']
            expected = 10 * p + 5 * (1 - (1 - p) ** 2) + 2 * (1 - (1 - p) ** 4)
            self.assertAlmostEqual(point['umis_detected'], round(expected, 2))
            self.assertAlmostEqual(point['saturation'], round(1 - expected / (total * p), 4))
        # A function of the distribution only: key order does not matter.
        self.assertEqual(STEP4.saturation_points({4: 2, 1: 10, 2: 5}, total), STEP4.saturation_points(dist, total))

    def test_curve_per_library_and_combined(self):
        curve = STEP4._compute_saturation_curve({
            'L1': {'total_reads': 3, 'reads_per_umi_dist': {1: 1, 2: 1}},
            'L2': {'total_reads': 1, 'reads_per_umi_dist': {1: 1}}})
        self.assertEqual(sorted(curve), ['L1', 'L2', 'combined'])
        self.assertAlmostEqual(curve['combined'][-1]['umis_detected'], 3.0)


class DetectionCountGuard(unittest.TestCase):
    def test_overridden_umi_count_without_r2_is_refused(self):
        # Review finding: a caller replacing umi_count (one source) but keeping the
        # pooled umi_count_r2 was assigned on the pooled count at value 2.
        frame = pd.DataFrame({'bc_wells': ['c'], 'grna_name': ['a1'], 'umi_count': [2],
                              'umi_count_r2': [7]})
        ga = {'min_reads_per_umi': 2, 'dual_guide_counting_mode': False, 'min_umi_threshold': 5,
              'multiplet_strategy': 'all', 'min_dominance_fraction': 0.0}
        with self.assertRaisesRegex(ValueError, 'umi_count_r2 above umi_count'):
            STEP4._annotate_and_assign(frame, None, [], ['bc_wells', 'grna_name'], ga)
        STEP4._check_detection_counts(frame, 1)   # value 1 reads umi_count only


class SharedNameDelegation(unittest.TestCase):
    """The collapse wrappers are gone (guide_umi is the one collapse); the
    match-record name is grna_io's."""

    def test_wrappers_removed_and_record_name_from_grna_io(self):
        self.assertFalse(hasattr(STEP4, '_directional_umi_cluster_map'))
        self.assertFalse(hasattr(STEP4, '_directional_umi_collapse'))
        self.assertEqual(STEP4.MATCH_RECORD_SUFFIX, grna_io.MATCH_RECORD_SUFFIX)
        match = Path('out/grna_matches/L1_grna_matches.tsv.gz')
        self.assertEqual(STEP4.match_record_path(match, 'L1'), grna_io.match_record_path(match, 'L1'))
        with self.assertRaises(ValueError):
            STEP4.match_record_path(match, '')


if __name__ == '__main__':
    unittest.main()
