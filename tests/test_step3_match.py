"""Step 3 fixes of WP-G3 (B2C section 4.2,
.agents/dev/native_gex_v3/cell_calling/BARCODE_TO_CELL_DESIGN.md).

Covers: chunks written in submission order; an exact designed iBAR is never
overridden on the legacy path (and decides the name of a shared spacer);
every reference spacer of a guide name is held; `grna_matching.compat: v2_1`
restores both old rules; deterministic gzip output; the per-library step
record (Step 3 and Step 1c); the missing-input error and its override; the
stale failed-read file; edlib required by main() but not at import.

The command-line tests run `main()` in a child process. Where edlib is not
installed (the workstation) they use Step 3's test-only bypass,
CSM_STEP3_TEST_WITHOUT_EDLIB=1; on the cluster they run with edlib.
"""
import csv
import gzip
import hashlib
import importlib.util
import json
import os
import subprocess
import sys
import tempfile
import threading
import time
import unittest
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from unittest import mock

import yaml


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / 'scripts/03_match_grna_ibar.py'
STEP1C_SCRIPT = ROOT / 'scripts/01c_process_gex_grna.py'


def load_script(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


# Importing Step 3 must not need edlib (the workstation has none).
step3 = load_script('step3_match_under_test', SCRIPT)
step1c = load_script('step1c_record_under_test', STEP1C_SCRIPT)

try:
    import scripts.grna_io as grna_io
except ModuleNotFoundError:
    sys.path.insert(0, str(ROOT / 'scripts'))
    import grna_io

CHILD_ENV = dict(os.environ)
if importlib.util.find_spec('edlib') is None:
    CHILD_ENV[step3.EDLIB_TEST_BYPASS] = '1'

# --- Synthetic design -------------------------------------------------------
TSO = 'AAGCAGTGGTATCAACGCAGAGTGAATGGG'
STEM = {1: 'GTTTGAGAGCTAGAAATAG', 2: 'GTTTAAGAGCTATGCTGGA'}
TRACR = {1: 'GACTGCTTAGCAAGTT', 2: 'CAGCATAGCAAGTTTA'}
SPACER = {
    'A': 'ACGTGCACTGATCGTACGTA',
    'B': 'TTGCAGGCATCCGATAGCTC',
    'X': 'CAGTTCGGATACCTGAGTCA',
    'C1': 'GGATCCTTAGCAACTGGTCA',
    'C2': 'TCAAGGTCCAGTAGCTTGAC',
}
IBAR = {
    'A1': 'AACCGG', 'A2': 'TTGGCA',
    'B1': 'AACCGT',            # one substitution from A1: a foreign iBAR of gA
    'X1': 'CCATGA', 'X2': 'CCATGT',   # one substitution apart (shared spacer)
    'C1': 'GTGTAC', 'C2': 'ACACTG',
}
# name, spacer, iBAR, target, position, pair_id
REFERENCE = [
    ('gA', 'A', 'A1', 'GENEA', 1, 'pA1'),
    ('gA', 'A', 'A2', 'GENEA', 1, 'pA2'),
    ('gB', 'B', 'B1', 'GENEB', 2, 'pA1'),
    ('sX1', 'X', 'X1', 'GENEX', 1, 'pX'),
    ('sX2', 'X', 'X2', 'GENEX', 2, 'pX'),
    ('ctrl', 'C1', 'C1', 'CTRL', 1, 'pC1'),
    ('ctrl', 'C2', 'C2', 'CTRL', 1, 'pC2'),
]


def mutate(sequence, index=5):
    base = 'A' if sequence[index] != 'A' else 'C'
    return sequence[:index] + base + sequence[index + 1:]


def read(spacer, ibar, position):
    return 'GATACGT' + TSO + spacer + STEM[position] + ibar + TRACR[position]


# read id -> r1 sequence. Each case isolates one rule.
CASES = {
    # exact spacer of gA with gB's iBAR, one edit from gA's own A1
    'foreign_exact': read(SPACER['A'], IBAR['B1'], 1),
    # fuzzy shared spacer, iBAR exact for sX1 and one edit from sX2's, scaffold 2
    'shared_exact': read(mutate(SPACER['X']), IBAR['X1'], 2),
    # fuzzy second spacer of a two-spacer name
    'second_spacer': read(mutate(SPACER['C2']), IBAR['C2'], 1),
    # control: plain exact read
    'exact': read(SPACER['A'], IBAR['A1'], 1),
    # control: correctable iBAR (not a designed iBAR)
    'correctable': read(SPACER['A'], mutate(IBAR['A2'], 2), 1),
    # a read with no TSO
    'junk': 'N' * 90,
}


class Fixture:
    """A temporary output tree with a reference, a config and a Step 2 file."""

    def __init__(self, root, n_copies=1, extra_reads=0):
        self.root = Path(root)
        self.root.mkdir(parents=True, exist_ok=True)
        self.reference = self.root / 'reference.csv'
        with self.reference.open('w', newline='') as handle:
            writer = csv.writer(handle)
            writer.writerow(['grna_name', 'grna_seq', 'ibar_seq', 'target_gene',
                             'position', 'pair_id', 'target_combo'])
            for name, spacer, ibar, target, position, pair in REFERENCE:
                writer.writerow([name, SPACER[spacer], IBAR[ibar], target, position, pair, target])
        self.output = self.root / 'output'
        self.rows = []
        for copy in range(n_copies):
            for name, sequence in CASES.items():
                self.rows.append((f'{name}_{copy}', sequence))
        for index in range(extra_reads):
            name = list(CASES)[index % len(CASES)]
            self.rows.append((f'extra{index}_{name}', CASES[name]))
        self.config = {
            'paths': {'grna_reference': str(self.reference), 'output_dir': str(self.output)},
            'grna_structure': {
                'single_guide_mode': False,
                'fixed_seq_1': TSO, 'fixed_seq_2': STEM[1], 'fixed_seq_3': STEM[2],
                'fixed_seq_4': TRACR[1], 'fixed_seq_5': TRACR[2],
                'grna_lengths': [20], 'ibar_length': 6,
                'fixed_seq_max_mismatches': 1, 'tso_max_edit_dist': 0,
            },
            'grna_matching': {'max_lev_dist': 1, 'max_lev_dist_ibar': 1,
                              'save_failed_reads': True, 'preflight': {'enabled': False}},
            'barcode_extraction': {'n_processes': 1},
            'libraries': [{'sublibrary_name': 'L1', 'grna_prefix': '_g1_'}],
        }
        self.write_step2()

    @property
    def step2(self):
        return self.output / 'grna_barcodes' / 'L1_barcodes.tsv.gz'

    @property
    def matches(self):
        return self.output / 'grna_matches' / 'L1_grna_matches.tsv.gz'

    @property
    def failed(self):
        return self.output / 'grna_matches' / 'L1_grna_failed.tsv.gz'

    @property
    def record(self):
        return self.output / 'grna_matches' / 'L1_grna_matches.record.json'

    def write_step2(self):
        self.step2.parent.mkdir(parents=True, exist_ok=True)
        with gzip.open(self.step2, 'wt') as handle:
            handle.write('read_id\tbc_wells\tbc_bci\tumi\tr1_seq\tr1_qual\n')
            for index, (read_id, sequence) in enumerate(self.rows):
                handle.write(f'{read_id}\t01_02_{index % 7:02d}\t1_2_3\tACGTACGT\t'
                             f'{sequence}\t{"I" * len(sequence)}\n')

    def run(self, *extra, workers=1, chunk_size=2, check=True, name='config.yaml', env=None):
        path = self.root / name
        path.write_text(yaml.safe_dump(self.config))
        result = subprocess.run(
            [sys.executable, '-B', str(SCRIPT), '--config', str(path),
             '--n_processes', str(workers), '--chunk_size', str(chunk_size), *extra],
            capture_output=True, text=True, env=CHILD_ENV if env is None else env,
        )
        if check and result.returncode != 0:
            raise AssertionError(f'Step 3 failed ({result.returncode}):\n{result.stdout}\n{result.stderr}')
        return result

    def match_rows(self):
        with gzip.open(self.matches, 'rt', newline='') as handle:
            return {row['read_id']: row for row in csv.DictReader(handle, delimiter='\t')}

    def failed_reasons(self):
        with gzip.open(self.failed, 'rt', newline='') as handle:
            return {row['read_id']: row['failure_reason']
                    for row in csv.DictReader(handle, delimiter='\t')}


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


class OrderedResultsTest(unittest.TestCase):
    def test_results_come_out_in_submission_order_whatever_finishes_first(self):
        def slow_first(item):
            time.sleep(0.05 * (5 - item % 5))
            return item
        with ThreadPoolExecutor(4) as executor:
            output = list(step3._bounded_results(executor, slow_first, range(12), max_pending=4))
        self.assertEqual(output, list(range(12)))

    def test_pending_work_stays_bounded(self):
        consumed = []
        lock = threading.Lock()

        def items():
            for item in range(30):
                with lock:
                    consumed.append(item)
                yield item
        with ThreadPoolExecutor(3) as executor:
            seen = 0
            for _ in step3._bounded_results(executor, abs, items(), max_pending=3):
                seen += 1
                self.assertLessEqual(len(consumed) - seen, 3)
        self.assertEqual(seen, 30)

    def test_worker_error_is_raised(self):
        with ThreadPoolExecutor(2) as executor, self.assertRaises(ValueError):
            list(step3._bounded_results(executor, int, ['1', 'bad', '3'], 2))


class SharedSpacerRuleTest(unittest.TestCase):
    grna_to_ibars = {'sX1': [IBAR['X1']], 'sX2': [IBAR['X2']], 'gA': [IBAR['A1']]}
    positions = {'sX1': 1, 'sX2': 2}
    designed = frozenset(IBAR.values())

    def resolve(self, ibar, variant, designed):
        return step3._resolve_shared_grna(['sX1', 'sX2'], ibar, variant, self.grna_to_ibars,
                                          self.positions, 1, designed_ibars=designed)

    def test_exact_ibar_decides_the_name(self):
        self.assertEqual(self.resolve(IBAR['X1'], 2, self.designed), ('sX1', 'ibar_exact', IBAR['X1'], 0))

    def test_v2_1_rule_lets_the_scaffold_decide(self):
        self.assertEqual(self.resolve(IBAR['X1'], 2, None), ('sX2', 'variant', IBAR['X2'], 1))

    def test_foreign_exact_ibar_uses_the_scaffold_and_no_correction(self):
        self.assertEqual(self.resolve(IBAR['A1'], 2, self.designed), ('sX2', 'variant', None, None))
        self.assertEqual(self.resolve(IBAR['A1'], 'AMBIGUOUS', self.designed), (None, 'unresolved', None, None))

    def test_non_designed_ibar_keeps_the_within_guide_rule(self):
        observed = 'CCATGG'  # one edit from both X1 and X2: no unique candidate
        self.assertEqual(self.resolve(observed, 1, self.designed), self.resolve(observed, 1, None))


class EdlibStartupTest(unittest.TestCase):
    def test_main_stops_without_edlib_unless_the_test_bypass_is_set(self):
        environment = {k: v for k, v in os.environ.items() if k != step3.EDLIB_TEST_BYPASS}
        with mock.patch.object(step3, 'HAS_EDLIB', False), mock.patch.dict(os.environ, environment, clear=True):
            with self.assertRaises(SystemExit) as raised:
                step3.require_edlib()
            self.assertIn('edlib', str(raised.exception))
            self.assertNotEqual(raised.exception.code, 0)
            os.environ[step3.EDLIB_TEST_BYPASS] = '1'
            self.assertEqual(step3.require_edlib(), 'pure_python_test_only')
        with mock.patch.object(step3, 'HAS_EDLIB', True):
            self.assertEqual(step3.require_edlib(), 'edlib')

    @unittest.skipIf(importlib.util.find_spec('edlib') is not None, 'edlib is installed here')
    def test_command_exits_non_zero_without_edlib(self):
        with tempfile.TemporaryDirectory() as tmp:
            fixture = Fixture(tmp)
            environment = {k: v for k, v in os.environ.items() if k != step3.EDLIB_TEST_BYPASS}
            result = fixture.run(check=False, env=environment)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn('requires the Python package edlib', result.stderr)
            self.assertFalse(fixture.matches.exists())


class MatcherRulesTest(unittest.TestCase):
    """Fixes 2 and 3 with compat off (default) and on (`v2_1`)."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.rows = {}
        cls.failed = {}
        cls.records = {}
        for compat in (None, 'v2_1'):
            fixture = Fixture(Path(cls.tmp.name) / str(compat))
            if compat:
                fixture.config['grna_matching']['compat'] = compat
            fixture.run()
            cls.rows[compat] = fixture.match_rows()
            cls.failed[compat] = fixture.failed_reasons()
            cls.records[compat] = grna_io.read_step_record(fixture.record)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_exact_foreign_ibar_is_kept_and_flagged(self):
        row = self.rows[None]['foreign_exact_0']
        self.assertEqual((row['grna_name'], row['ibar_seq_corrected'], row['ibar_dist'], row['ibar_decoupled']),
                         ('gA', IBAR['B1'], '0', 'True'))
        self.assertEqual(row['match_type'], 'fuzzy_g0_i0')

    def test_v2_1_corrects_exact_foreign_ibar_to_own(self):
        row = self.rows['v2_1']['foreign_exact_0']
        self.assertEqual((row['grna_name'], row['ibar_seq_corrected'], row['ibar_dist'], row['ibar_decoupled']),
                         ('gA', IBAR['A1'], '1', 'True'))

    def test_exact_ibar_decides_shared_spacer_name(self):
        row = self.rows[None]['shared_exact_0']
        self.assertEqual((row['grna_name'], row['ibar_seq_corrected'], row['ibar_decoupled'], row['grna_dist']),
                         ('sX1', IBAR['X1'], 'False', '1'))

    def test_v2_1_lets_scaffold_decide_shared_spacer_name(self):
        row = self.rows['v2_1']['shared_exact_0']
        self.assertEqual((row['grna_name'], row['ibar_seq_corrected'], row['ibar_decoupled']),
                         ('sX2', IBAR['X2'], 'True'))

    def test_second_spacer_of_a_name_is_matched(self):
        row = self.rows[None]['second_spacer_0']
        self.assertEqual((row['grna_name'], row['ibar_seq_corrected'], row['match_type']),
                         ('ctrl', IBAR['C2'], 'fuzzy_g1_i0'))

    def test_v2_1_drops_second_spacer(self):
        self.assertNotIn('second_spacer_0', self.rows['v2_1'])
        self.assertEqual(self.failed['v2_1']['second_spacer_0'], 'grna_no_match')

    def test_unaffected_reads_agree_under_both_rules(self):
        for read_id in ('exact_0', 'correctable_0'):
            self.assertEqual(self.rows[None][read_id], self.rows['v2_1'][read_id])
        self.assertEqual(self.rows[None]['correctable_0']['ibar_seq_corrected'], IBAR['A2'])
        self.assertEqual(self.failed[None]['junk_0'], 'extraction_failed')

    def test_record_names_the_rules(self):
        current, old = self.records[None]['body'], self.records['v2_1']['body']
        self.assertIsNone(current['settings']['compat'])
        self.assertEqual(current['settings']['matcher_rules'], 'current')
        self.assertEqual(old['settings']['compat'], 'v2_1')
        self.assertEqual(old['settings']['matcher_rules'], 'v2_1')
        self.assertEqual(old['settings']['grna_matching']['compat'], 'v2_1')


class DeterminismAndRecordTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = Path(tmp.name)

    def test_row_order_and_bytes_do_not_depend_on_workers_or_run(self):
        outputs = []
        for label, workers in (('one', 1), ('three', 3), ('three_again', 3)):
            fixture = Fixture(self.tmp / label, n_copies=4, extra_reads=17)
            fixture.run(workers=workers, chunk_size=3)
            outputs.append(fixture)
            if label == 'three':
                time.sleep(1.1)  # a gzip header with a time would now differ
        with gzip.open(outputs[0].matches, 'rt') as handle:
            ids = [line.split('\t', 1)[0] for line in handle][1:]
        # Input order, without the reads that fail (no TSO).
        expected = [read_id for read_id, _ in outputs[0].rows if 'junk' not in read_id]
        self.assertEqual(ids, expected)
        for other in outputs[1:]:
            self.assertEqual(sha256(other.matches), sha256(outputs[0].matches))
            self.assertEqual(sha256(other.failed), sha256(outputs[0].failed))
        with open(outputs[0].matches, 'rb') as handle:
            header = handle.read(10)
        self.assertEqual(header[4:8], b'\x00\x00\x00\x00')   # mtime 0
        self.assertEqual(header[3] & 0x08, 0)                # no file name

    def test_record_contents(self):
        fixture = Fixture(self.tmp)
        fixture.run(workers=2)
        self.assertEqual(grna_io.verify_step_record(fixture.record), [])
        record = grna_io.read_step_record(fixture.record)
        body = record['body']
        self.assertEqual((body['step'], body['library'], body['complete']), ('step3', 'L1', True))
        settings = body['settings']
        self.assertIsNone(settings['compat'])
        self.assertIn(settings['alignment_backend'], ('edlib', 'pure_python_test_only'))
        self.assertEqual(settings['reference']['content_sha256'], sha256(fixture.reference))
        self.assertIsNone(settings['reference']['design_fingerprint'])
        self.assertEqual(settings['grna_matching'], fixture.config['grna_matching'])
        self.assertEqual(settings['grna_structure'], fixture.config['grna_structure'])
        self.assertEqual(settings['effective']['max_lev_ibar'], 1)
        stamp = body['inputs']['step2_barcodes']
        self.assertEqual(stamp['file_sha256'], sha256(fixture.step2))
        self.assertEqual(stamp['content_sha256'], grna_io.content_sha256(fixture.step2))
        self.assertEqual(body['inputs']['source'], 'step2')
        self.assertEqual(set(body['outputs']), {'matches', 'failed_reads'})
        self.assertEqual(body['outputs']['matches']['path'], fixture.matches.name)
        self.assertEqual(body['outputs']['matches']['file_sha256'], sha256(fixture.matches))
        self.assertEqual(body['outputs']['failed_reads']['file_sha256'], sha256(fixture.failed))
        self.assertFalse(body['extra']['missing_input_allowed'])
        self.assertEqual(body['extra']['statistics']['total_reads'], len(fixture.rows))

    def test_stale_failed_reads_file_is_removed_when_the_option_is_off(self):
        fixture = Fixture(self.tmp)
        fixture.run()
        self.assertTrue(fixture.failed.exists())
        fixture.config['grna_matching']['save_failed_reads'] = False
        result = fixture.run()
        self.assertFalse(fixture.failed.exists())
        self.assertIn('Removed stale failed-read file', result.stdout)
        body = grna_io.read_step_record(fixture.record)['body']
        self.assertEqual(set(body['outputs']), {'matches'})
        self.assertEqual(grna_io.verify_step_record(fixture.record), [])

    def test_missing_step2_input_is_an_error_unless_allowed(self):
        fixture = Fixture(self.tmp)
        fixture.run()
        self.assertTrue(fixture.record.exists())
        fixture.step2.unlink()
        result = fixture.run(check=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('grna_prefix', result.stderr)
        self.assertIn(str(fixture.step2), result.stderr)
        self.assertIn('--allow-missing-library', result.stderr)
        self.assertFalse(fixture.record.exists(), 'a stale record must not certify old matches')
        self.assertNotIn('Step 3 complete', result.stdout)

        result = fixture.run('--allow-missing-library')
        body = grna_io.read_step_record(fixture.record)['body']
        self.assertTrue(body['extra']['missing_input_allowed'])
        self.assertIsNone(body['inputs']['step2_barcodes'])
        self.assertEqual(body['outputs'], {})
        stats = yaml.safe_load((fixture.output / 'grna_matches/all_matching_stats.yaml').read_text())
        self.assertTrue(stats['L1']['missing_input_allowed'])

    def test_missing_barcode_input_is_an_error(self):
        fixture = Fixture(self.tmp)
        result = fixture.run('--library', 'L1', '--barcode-input', str(self.tmp / 'absent.tsv.gz'),
                             check=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('absent.tsv.gz', result.stderr)

    def test_library_without_guide_arm_or_input_is_skipped(self):
        fixture = Fixture(self.tmp)
        fixture.config['libraries'].append({'sublibrary_name': 'L2'})
        result = fixture.run()
        self.assertIn('L2 --- no guide arm configured', result.stdout)
        self.assertTrue(fixture.record.exists())

    def test_compat_with_guide_design_is_a_config_error(self):
        fixture = Fixture(self.tmp)
        fixture.config['grna_matching']['compat'] = 'v2_1'
        fixture.config['guide_design'] = {'enabled': True}
        result = fixture.run(check=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('grna_matching.compat', result.stderr)

    def test_compat_value_is_validated(self):
        fixture = Fixture(self.tmp)
        fixture.config['grna_matching']['compat'] = 'v2_0'
        result = fixture.run(check=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('grna_matching.compat', result.stderr)


class Step1cRecordTest(unittest.TestCase):
    def test_step1c_writes_the_record_for_its_match_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fixture = Fixture(root)
            fixture.config['grna_matching']['compat'] = 'v2_1'
            evidence = root / 'evidence.tsv.gz'
            with gzip.open(fixture.step2, 'rb') as source:
                evidence.write_bytes(gzip.compress(source.read()))
            manifest = root / 'L1.step1a.complete.json'
            manifest.write_text(json.dumps({
                'schema_version': 4, 'status': 'complete', 'complete': True, 'library': 'L1',
                'barcode_evidence': str(evidence),
                'barcode_evidence_sha256': sha256(evidence),
                'barcode_evidence_rows': len(fixture.rows),
                'statistics': {'csm_gex_filter_positive_valid_barcode_reads': len(fixture.rows)},
            }))
            config_path = root / 'step1c.yaml'
            config_path.write_text(yaml.safe_dump(fixture.config))
            result = subprocess.run(
                [sys.executable, '-B', str(STEP1C_SCRIPT), '--config', str(config_path),
                 '--library', 'L1', '--input-manifest', str(manifest), '--n_processes', '1'],
                capture_output=True, text=True, env=CHILD_ENV,
            )
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            namespace = fixture.output / 'gex_grna_identity' / 'grna_matches'
            record_path = namespace / 'L1_grna_matches.record.json'
            self.assertEqual(record_path, step1c.step_record_path(namespace / 'L1_grna_matches.tsv.gz', 'L1'))
            self.assertEqual(record_path, grna_io.match_record_path(namespace / 'L1_grna_matches.tsv.gz', 'L1'))
            self.assertEqual(grna_io.verify_step_record(record_path), [])
            body = grna_io.read_step_record(record_path)['body']
            self.assertEqual((body['step'], body['library']), ('step1c', 'L1'))
            self.assertEqual(body['settings']['compat'], 'v2_1')
            self.assertEqual(body['settings']['step1c_strict_matching']['enabled'], True)
            self.assertEqual(body['inputs']['source'], 'barcode_input')
            self.assertEqual(body['inputs']['step2_barcodes']['file_sha256'], sha256(evidence))
            self.assertEqual(body['inputs']['step1a_manifest']['file_sha256'], sha256(manifest))
            self.assertEqual(set(body['outputs']), {'matches', 'matches_unfiltered', 'failed_reads'})
            self.assertEqual(body['outputs']['matches']['file_sha256'],
                             sha256(namespace / 'L1_grna_matches.tsv.gz'))
            self.assertEqual(body['outputs']['matches_unfiltered']['file_sha256'],
                             sha256(namespace / 'L1_grna_matches_unfiltered.tsv.gz'))
            self.assertEqual(body['extra']['strict_matching_counts']['input_matches'],
                             body['extra']['step3_extra']['statistics']['exact_match']
                             + body['extra']['step3_extra']['statistics']['fuzzy_match']
                             + body['extra']['step3_extra']['statistics'].get('grna_only_match', 0))

    def test_step1c_refuses_a_missing_step3_record(self):
        with tempfile.TemporaryDirectory() as tmp:
            match = Path(tmp) / 'L1_grna_matches.tsv.gz'
            match.write_bytes(gzip.compress(b'read_id\n'))
            with self.assertRaisesRegex(RuntimeError, 'Step 3 step record for L1'):
                step1c.read_step3_record(match, 'L1')


class RecordPathRuleTest(unittest.TestCase):
    """Steps 3 and 1c take the record name from grna_io.match_record_path."""

    def test_both_steps_use_the_shared_helper(self):
        match_dir = Path('/medpop/rgupta/Jiahao/example/grna_matches')
        expected = grna_io.match_record_path(match_dir / 'L1_grna_matches.tsv.gz', 'L1')
        self.assertEqual(expected, match_dir / 'L1_grna_matches.record.json')
        self.assertEqual(step3.step_record_path(match_dir, 'L1'), expected)
        self.assertEqual(step1c.step_record_path(match_dir / 'L1_grna_matches.tsv.gz', 'L1'), expected)
        self.assertEqual(step3.STEP_RECORD_SUFFIX, grna_io.MATCH_RECORD_SUFFIX)
        self.assertEqual(step1c.STEP_RECORD_SUFFIX, grna_io.MATCH_RECORD_SUFFIX)


if __name__ == '__main__':
    unittest.main()
