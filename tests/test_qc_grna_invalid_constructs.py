import sys
import unittest
from collections import Counter
from pathlib import Path

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from qc_grna_invalid_constructs import collapse_evidence, load_step4, morphology


class InvalidConstructTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cluster_map=staticmethod(load_step4()._directional_umi_cluster_map)

    def collapse(self,invalid,valid,overlap=None,min_reads=1):
        return collapse_evidence(Counter(invalid),Counter(valid),Counter(overlap or {}),{},
                                 self.cluster_map,max_edits=1,min_reads=min_reads)

    def test_invalid_read_of_normal_umi_is_not_new_molecule(self):
        c=self.collapse({'AAAAAAAAAA':4},{'AAAAAAAAAA':20})
        self.assertEqual(len(c),1)
        self.assertEqual(next(iter(c.values()))['valid_reads'],20)

    def test_one_edit_invalid_umi_joins_normal_parent(self):
        c=self.collapse({'AAAAAAAAAC':1},{'AAAAAAAAAA':20})
        self.assertEqual(len(c),1)
        self.assertEqual(next(iter(c.values()))['invalid_reads'],1)
        self.assertEqual(next(iter(c.values()))['valid_reads'],20)

    def test_abundant_invalid_parent_with_normal_child_is_still_mixed(self):
        c=self.collapse({'AAAAAAAAAA':20},{'AAAAAAAAAC':1})
        self.assertEqual(len(c),1)
        self.assertEqual(next(iter(c.values()))['valid_reads'],1)

    def test_overlap_does_not_artificially_pass_minimum_read_filter(self):
        c=self.collapse({'AAAAAAAAAA':1},{'AAAAAAAAAA':1},{'AAAAAAAAAA':1},min_reads=2)
        self.assertFalse(c)

    def test_distinct_invalid_only_molecules_survive(self):
        c=self.collapse({'AAAAAAAAAA':3,'CCCCCCCCCC':3},{})
        self.assertEqual(len(c),2)
        self.assertTrue(all(r['valid_reads']==0 for r in c.values()))

    def test_intact_spacer_and_truncation_are_distinguished(self):
        guide='GTCACATGATGCTCACGCTCA'
        self.assertEqual(morphology('GGG'+guide,guide),'intact_5prime_extension')
        self.assertEqual(morphology(guide+'AAA',guide),'intact_3prime_extension')
        self.assertEqual(morphology(guide+'GTTTGAGAGCTAAGCAG'+guide,guide),'intact_duplicated')
        self.assertEqual(morphology('AAA',guide),'truncated')


if __name__=='__main__':
    unittest.main()
