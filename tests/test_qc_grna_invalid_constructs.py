import sys
import tempfile
import unittest
from collections import Counter
from pathlib import Path

import pandas as pd

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from qc_grna_invalid_constructs import collapse_evidence, library_cells, morphology, umi_cluster_map


class InvalidConstructTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cluster_map=staticmethod(umi_cluster_map)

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

    def test_cluster_map_is_the_shared_guide_collapse(self):
        try:
            import scripts.guide_umi as guide_umi
        except ModuleNotFoundError:
            import guide_umi
        group={'AAAAAAAAAA':3,'AAAAAAAAAC':3,'AAAAAAAAAG':1}
        self.assertEqual(umi_cluster_map(group,max_edits=1),guide_umi.umi_cluster_map(group,1))
        # Ties are broken by UMI sequence, whatever the input order.
        self.assertEqual(umi_cluster_map(dict(reversed(list(group.items()))),max_edits=1),
                         umi_cluster_map(group,max_edits=1))

    def test_library_cells_follow_the_layout_samples(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td)
            for sample,rows in (('A',['01_01_01__s1','01_01_02__s2','01_01_03__s1']),
                                ('B',['13_01_01__s1'])):
                folder=root/'gex_combined'/sample/'DGE_filtered';folder.mkdir(parents=True)
                pd.DataFrame(dict(bc_wells=rows,species=['hg38']*len(rows))).to_csv(folder/'cell_metadata.csv',index=False)
            cfg=dict(barcode_layout=dict(samples={'A':'A1-A12','B':'B1-B12'}),
                     libraries=[dict(sublibrary_name='L1'),dict(sublibrary_name='L2')])
            cells=library_cells(cfg,'L1',root)
            self.assertEqual(sorted(cells['base_barcode']),['01_01_01','01_01_03','13_01_01'])
            self.assertEqual(dict(zip(cells['base_barcode'],cells['sample']))['13_01_01'],'B')
            self.assertEqual(list(library_cells(cfg,'L2',root)['base_barcode']),['01_01_02'])
            # A `sublibrary` column, when present, must agree.
            frame=pd.read_csv(root/'gex_combined/A/DGE_filtered/cell_metadata.csv')
            frame['sublibrary']=['L2','L2','L1']
            frame.to_csv(root/'gex_combined/A/DGE_filtered/cell_metadata.csv',index=False)
            self.assertEqual(sorted(library_cells(cfg,'L1',root)['base_barcode']),['01_01_03','13_01_01'])

    def test_intact_spacer_and_truncation_are_distinguished(self):
        guide='GTCACATGATGCTCACGCTCA'
        self.assertEqual(morphology('GGG'+guide,guide),'intact_5prime_extension')
        self.assertEqual(morphology(guide+'AAA',guide),'intact_3prime_extension')
        self.assertEqual(morphology(guide+'GTTTGAGAGCTAAGCAG'+guide,guide),'intact_duplicated')
        self.assertEqual(morphology('AAA',guide),'truncated')


class DetectionCountTests(unittest.TestCase):
    def run_with(self, min_reads):
        import argparse
        import yaml
        from qc_grna_invalid_constructs import run
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            config = root/'config.yaml'
            config.write_text(yaml.safe_dump({
                'paths': {'output_dir': str(root/'out')},
                'libraries': [{'sublibrary_name': 'L1'}],
                'guide_assignment': {'min_reads_per_umi': min_reads, 'min_umi_threshold': 3},
            }))
            with self.assertRaises(ValueError) as caught:
                run(argparse.Namespace(config=config, library='L1', output=root/'audit'))
            self.assertFalse((root/'audit'/'L1').exists())
            return str(caught.exception)

    def test_two_read_detection_is_refused_before_any_output(self):
        # The ledger's umi_count counts every collapsed UMI (B2C 4.1); a
        # pre-collapse two-read filter would compare with the wrong baseline.
        self.assertIn('guide_assignment.min_reads_per_umi', self.run_with(2))


if __name__=='__main__':
    unittest.main()
