"""Boundary tests for length-independent guide structure detection."""
import unittest

from scripts.qc_grna_spacer_lengths import StructureScanner


STRUCTURE = dict(fixed_seq_1='AAGCAGTGGTATCAACGCAGAGTGAATGGG',
                 fixed_seq_2='GTTTGAGAGCTAAGCAGGA',
                 fixed_seq_3='GTTTCAGAGCTATGCTGGA',
                 fixed_seq_4='GACTGCTTAGCAAGTT',
                 fixed_seq_5='AACAGCATAGCAAGTT',
                 ibar_length=7, grna_lengths=[20, 21],
                 fixed_seq_max_mismatches=2, tso_max_edit_dist=3)


def read(spacer, position=1, prefix='ACGTACG', stem=None, tracr=None):
    stem = stem or STRUCTURE['fixed_seq_2' if position == 1 else 'fixed_seq_3']
    tracr = tracr or STRUCTURE['fixed_seq_4' if position == 1 else 'fixed_seq_5']
    return (prefix + STRUCTURE['fixed_seq_1'] + spacer + stem + 'ACGTCAG' + tracr).encode()


class SpacerStructureTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.scanner = StructureScanner(STRUCTURE)

    def test_lengths_are_measured_independently_of_design(self):
        for position in (1, 2):
            for length in (19, 20, 21, 22, 35, 45, 71):
                with self.subTest(position=position, length=length):
                    state, candidates, _ = self.scanner.scan(read('C' * length, position))
                    self.assertEqual(state, 'unique_full_structure')
                    self.assertEqual(candidates[0]['spacer_length'], length)
                    self.assertEqual(candidates[0]['position'], str(position))
                    self.assertEqual(candidates[0]['exact'], 1)

    def test_cross_paired_scaffold_is_rejected(self):
        state, candidates, _ = self.scanner.scan(read('C' * 40, tracr=STRUCTURE['fixed_seq_5']))
        self.assertEqual(state, 'tso_no_full_structure')
        self.assertFalse(candidates)

    def test_complete_tracr_required(self):
        state, candidates, _ = self.scanner.scan(read('C' * 70)[:-1])
        self.assertEqual(state, 'tso_no_full_structure')
        self.assertFalse(candidates)

    def test_two_stem_substitutions_in_different_seeds(self):
        stem = list(STRUCTURE['fixed_seq_2'])
        stem[0] = 'A'
        stem[6] = 'C'
        state, candidates, _ = self.scanner.scan(read('C' * 42, stem=''.join(stem)))
        self.assertEqual(state, 'unique_full_structure')
        self.assertEqual(candidates[0]['stem_mm'], 2)
        self.assertEqual(candidates[0]['exact'], 0)

    def test_combined_anchor_threshold(self):
        stem = 'A' + STRUCTURE['fixed_seq_2'][1:]
        tracr = 'AC' + STRUCTURE['fixed_seq_4'][2:]
        state, candidates, _ = self.scanner.scan(read('C' * 40, stem=stem, tracr=tracr))
        self.assertEqual(state, 'tso_no_full_structure')
        self.assertFalse(candidates)

    def test_tso_error_is_kept_out_of_exact_evidence(self):
        seq = read('C' * 40)
        seq = seq[:8] + b'C' + seq[9:]
        state, candidates, _ = self.scanner.scan(seq)
        self.assertEqual(state, 'unique_full_structure')
        self.assertEqual(candidates[0]['spacer_length'], 40)
        self.assertEqual(candidates[0]['tso_edits'], 1)
        self.assertEqual(candidates[0]['exact'], 0)

    def test_prefix_does_not_extend_spacer(self):
        for prefix in ('', 'A' * 7, 'A' * 20):
            _, candidates, _ = self.scanner.scan(read('C' * 21, prefix=prefix))
            self.assertEqual(candidates[0]['spacer_length'], 21)

    def test_ambiguous_bases_are_not_positive_spacer_evidence(self):
        _, candidates, _ = self.scanner.scan(read('C' * 30 + 'N'))
        self.assertFalse(candidates)

    def test_multiple_valid_boundaries_are_not_forced_to_normal_length(self):
        seq = read('C' * 20) + read('C' * 20)[37:]
        state, candidates, _ = self.scanner.scan(seq)
        self.assertEqual(state, 'ambiguous_full_structure')
        self.assertEqual(len(candidates), 2)


if __name__ == '__main__':
    unittest.main()
