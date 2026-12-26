import unittest

from scripts.qc_grna_spacer_evidence import annotate
from scripts.qc_grna_spacer_report import internal_guide_stems


class SpacerEvidenceTests(unittest.TestCase):
    def test_designed_upstream_context_is_distinguished_from_novel_extension(self):
        guide = 'CGATCGATCGATCGATCGAT'
        ibar = 'ACGTCAG'
        ref = [dict(position='2', grna_seq=guide, ibar_seq=ibar,
                    grna_name='guide_B', design_row_index='0')]
        design = [dict(spacer_2=guide, oligo='ATATACCA' + guide + 'GTTTCAGAGCTATGCTGGA' + ibar)]
        result = annotate('TACCA' + guide, ibar, '2', ref, design)
        self.assertEqual(result['extension'], 'TACCA')
        self.assertEqual(result['ibar_compatible'], 1)
        self.assertEqual(result['designed_upstream_match'], 1)
        other = annotate('GGGGG' + guide, ibar, '2', ref, design)
        self.assertEqual(other['designed_upstream_match'], 0)

    def test_suffix_and_ibar_require_the_correct_position(self):
        guide = 'CGATCGATCGATCGATCGAT'
        ref = [dict(position='1', grna_seq=guide, ibar_seq='ACGTCAG',
                    grna_name='guide_A', design_row_index='0')]
        result = annotate('AAAAA' + guide, 'ACGTCAG', '2', ref, [])
        self.assertEqual(result['reference_spacer'], '')
        self.assertEqual(result['ibar_compatible'], 0)

    def test_guide_match_alone_does_not_imply_ibar_compatibility(self):
        guide = 'CGATCGATCGATCGATCGAT'
        ref = [dict(position='1', grna_seq=guide, ibar_seq='ACGTCAG',
                    grna_name='guide_A', design_row_index='0')]
        result = annotate('AAAAA' + guide, 'CCCCCCC', '1', ref, [])
        self.assertEqual(result['reference_spacer'], guide)
        self.assertEqual(result['ibar_compatible'], 0)

    def test_duplicated_guide_and_stem_are_detected_inside_interval(self):
        guide = 'CGATCGATCGATCGATCGAT'
        spacer = guide + 'GTTTGAGAGCTAAGCAGGA' + guide
        hits = internal_guide_stems(spacer, {guide: {'guide_A'}})
        self.assertEqual(len(hits), 1)
        self.assertEqual(hits[0]['internal_stem_mm'], 0)
        self.assertEqual(hits[0]['sequence_after_internal_stem'], guide)

    def test_normal_guide_and_upstream_extension_do_not_imply_internal_scaffold(self):
        guide = 'CGATCGATCGATCGATCGAT'
        self.assertFalse(internal_guide_stems('AACGTTAC' + guide, {guide: {'guide_A'}}))


if __name__ == '__main__':
    unittest.main()
