import unittest
from scripts.qc_grna_spacer_junctions import find_junction


class SpacerJunctionTests(unittest.TestCase):
    def test_real_zeb2_tandem_retains_17_exact_stem_bases(self):
        guide = 'GTCACATGATGCTCACGCTCA'
        interval = guide + 'GTTTGAGAGCTAAGCAG' + 'TCCA' + guide
        hit = find_junction(interval, {guide: {'ZEB2_A_2'}})
        self.assertEqual(hit['signature_class'], 'full_spacer_stem_full_spacer')
        self.assertEqual(hit['internal_stem_retained_nt'], 17)
        self.assertEqual(hit['right_prefix'], 'TCCA')
        self.assertEqual(hit['same_guide'], 1)
        self.assertEqual(hit['right_orientation'], '+')

    def test_inverted_partial_copy_is_labelled(self):
        guide = 'GCGCCTCTTTGGAGTCTCTCG'
        interval = guide + 'GTTTGAGAGCTAAGCAG' + 'ACTCCAAAGAGGCGCAC'
        hit = find_junction(interval, {guide: {'FDX1_A_2'}})
        self.assertEqual(hit['right_orientation'], '-')
        self.assertEqual(hit['right_matched_nt'], 15)
        self.assertEqual(hit['right_mismatches'], 0)
        self.assertEqual(hit['right_suffix'], 'AC')
        self.assertEqual(hit['signature_class'], 'partial_spacer_stem_spacer')

    def test_upstream_vector_extension_does_not_become_a_junction(self):
        guide = 'GTGGCTGCGCCGCCGCCCGCA'
        interval = 'GCCACGCGGGAGGCCCGGGTTCGATTCCCGGCCAATGCA' + guide
        self.assertIsNone(find_junction(interval, {guide: {'TLNRD1_A_1'}}))

    def test_single_guide_and_scaffold_without_second_guide_is_rejected(self):
        guide = 'GGTGGCGCGGAGCTGCGAAC'
        interval = guide + 'GTTTCAGAGCTATGCTGGA' + 'ATTGGTTTG'
        self.assertIsNone(find_junction(interval, {guide: {'KLF4_B_1'}}))

    def test_two_distinct_spacers_remain_distinct(self):
        left = 'GTCACATGATGCTCACGCTCA'
        right = 'GCGCCTCTTTGGAGTCTCTCG'
        hit = find_junction(left + 'GTTTGAGAGCTAAGCAGGA' + right,
                            {left: {'ZEB2_A_2'}, right: {'FDX1_A_2'}})
        self.assertEqual(hit['same_guide'], 0)
        self.assertEqual(hit['right_guide'], right)


if __name__ == '__main__':
    unittest.main()
