import sys
import unittest
from collections import Counter
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from qc_grna_invalid_union import joint_clusters
from qc_grna_invalid_constructs import umi_cluster_map

class UnionTests(unittest.TestCase):
    def cluster(self,invalid=None,valid=None,overlap=None,normal_gex=None,invalid_gex=None):
        return joint_clusters(*[Counter(x or {}) for x in (invalid,valid,overlap,normal_gex,invalid_gex)],
                              {},{},umi_cluster_map)

    def test_same_umi_in_both_sources_is_one_canonical_cluster(self):
        c=self.cluster(invalid={'AAAAAAAAAA':2},normal_gex={'AAAAAAAAAA':1})
        self.assertEqual(len(c),1)
        self.assertEqual(next(iter(c.values()))['gex_normal_reads'],1)
        self.assertEqual(next(iter(c.values()))['invalid_reads'],2)

    def test_baseline_neighbor_of_abundant_gex_invalid_is_mixed(self):
        c=self.cluster(valid={'AAAAAAAAAC':1},invalid_gex={'AAAAAAAAAA':10})
        self.assertEqual(len(c),1)
        self.assertEqual(next(iter(c.values()))['baseline_reads'],1)

    def test_shared_invalid_umi_between_sources_is_one_invalid_molecule(self):
        c=self.cluster(invalid={'AAAAAAAAAA':2},invalid_gex={'AAAAAAAAAA':10})
        self.assertEqual(len(c),1)
        self.assertEqual(next(iter(c.values()))['invalid_reads'],12)

    def test_duplicated_read_is_subtracted_before_directional_rule(self):
        c=self.cluster(invalid={'AAAAAAAAAA':2},valid={'AAAAAAAAAA':2},overlap={'AAAAAAAAAA':2},invalid_gex={'AAAAAAAAAC':2})
        self.assertEqual(len(c),2) # 2 vs 2 cannot form a directional parent.


class PipelineFixtureTests(unittest.TestCase):
    @unittest.skipUnless(__import__('importlib.util').util.find_spec('edlib'),
                         'StructureScanner needs edlib (runs in the cluster env)')
    def test_threshold_and_inferred_partner_with_cross_source_dedup(self):
        import argparse
        import csv
        import gzip
        import json
        import tempfile
        import pandas as pd
        import yaml
        from qc_grna_invalid_union import run
        structure=dict(fixed_seq_1='AAGCAGTGGTATCAACGCAGAGTGAATGGG',
            fixed_seq_2='GTTTGAGAGCTAAGCAGGA',fixed_seq_3='GTTTCAGAGCTATGCTGGA',
            fixed_seq_4='GACTGCTTAGCAAGTT',fixed_seq_5='AACAGCATAGCAAGTT',ibar_length=7,grna_lengths=[20,21])
        ref=[dict(position='1',ibar_seq='AAAACCC',grna_seq='GTCACATGATGCTCACGCTCA',pair_id='P',grna_name='g1',target_gene='A'),
             dict(position='2',ibar_seq='TGGGCCT',grna_seq='TCATGATGCTCACGCTCAGT',pair_id='P',grna_name='g2',target_gene='B')]
        with tempfile.TemporaryDirectory() as td:
            root=Path(td);output=root/'production';audit=root/'audit';gex=root/'gex'/'C1';gex.mkdir(parents=True)
            for d in ('gex_combined/Control/DGE_filtered','grna_assignment','grna_barcodes','grna_matches'):(output/d).mkdir(parents=True)
            pd.DataFrame(dict(bc_wells=['01_01_01__s1','01_01_02__s1','01_01_03__s1'],species='hg38')).to_csv(output/'gex_combined/Control/DGE_filtered/cell_metadata.csv',index=False)
            pd.DataFrame([dict(bc_wells='0_01_01_0'+str(i),pair_id='P',pos1_umi=5,pos2_umi=0,combo_type='singlet',detection_status='inferred') for i in (2,3)]).to_csv(output/'grna_assignment/grna_cell_assignment.csv',index=False)
            pd.DataFrame([dict(bc_wells='0_01_01_0'+str(i),pair_id='P',position=1,ibar_seq_corrected='AAAACCC',target_gene='A',umi_count=2 if i==1 else 5,sublibrary='C1') for i in (1,2,3)]).to_csv(output/'grna_assignment/grna_umi_counts.csv.gz',index=False)
            pd.DataFrame(ref).to_csv(root/'reference.csv',index=False)
            cfg=dict(paths=dict(output_dir=str(output),grna_reference=str(root/'reference.csv')),
                libraries=[dict(sublibrary_name='C1',sample_name='Control')],grna_structure=structure,
                splitpipe=dict(kit='WT',chemistry='v3',sample_wells='A1-A12'),
                guide_assignment=dict(min_umi_threshold=5,max_umi_edits=1,min_reads_per_umi=1))
            (root/'config.yaml').write_text(yaml.safe_dump(cfg))
            umis=['AAAAAAAAAA','CCCCCCCCCC','GGGGGGGGGG','TTTTTTTTTT','ACACACACAC']
            barcodes=[];matches=[]
            for i in (1,2,3):
                for j,u in enumerate(umis[:2 if i==1 else 5]):
                    matches.append(dict(grna_name='g1',bc_wells='01_01_0'+str(i),variant='1',ibar_seq_corrected='AAAACCC',umi=u,read_id=f'normal{i}_{j}'))
                pos=1 if i==1 else 2;r=ref[pos-1]
                for j,u in enumerate(umis[2:] if i==1 else umis[:1]):
                    seq=structure['fixed_seq_1']+'GGGGG'+r['grna_seq']+structure['fixed_seq_2' if pos==1 else 'fixed_seq_3']+r['ibar_seq']+structure['fixed_seq_4' if pos==1 else 'fixed_seq_5']
                    barcodes.append(dict(bc_wells='01_01_0'+str(i),umi=u,read_id=f'invalid{i}_{j}',r1_seq=seq,r1_qual='I'*len(seq)))
            matches.append(dict(grna_name='g1',bc_wells='01_01_02',variant='1',ibar_seq_corrected='AAAACCC',umi=umis[0],read_id='invalid2_0'))
            matches[0]['variant']='2' # Production position comes from the concordant design, not the parser variant.
            matches.append(dict(grna_name='g2',bc_wells='01_01_01',variant='1',ibar_seq_corrected='AAAACCC',umi='AGAGAGAGAG',read_id='discordant_guide_ibar'))
            pd.DataFrame(barcodes).to_csv(output/'grna_barcodes/C1_barcodes.tsv.gz',sep='\t',index=False)
            pd.DataFrame(matches).to_csv(output/'grna_matches/C1_grna_matches.tsv.gz',sep='\t',index=False)
            pd.DataFrame([dict(gex_good_cell=1,bc_wells='01_01_03',position=2,ibar='TGGGCCT',pair_id='P',
                invalid_spacer_length=0,exact_reference_guide=1,barcode_max_distance=0,umi=umis[0],spacer=ref[1]['grna_seq'],exact_anchors_q30=1)]).to_csv(gex/'gex_guide_evidence.tsv.gz',sep='\t',index=False)
            (gex/'_SUCCESS').write_text('complete\n')
            run(argparse.Namespace(config=root/'config.yaml',library='C1',output=audit,gex_root=gex.parent))
            calls=pd.read_csv(audit/'C1/rescue_pair_calls.csv')
            self.assertEqual(set(calls['bc_wells']),{'0_01_01_01'})
            self.assertTrue(calls['augmented_pair_umis'].eq(5).all())
            partners=pd.read_csv(audit/'C1/inferred_partner_calls.csv.gz')
            before=partners[partners['variant'].eq('grna_only')&partners['bc_wells'].eq('0_01_01_03')].iloc[0]
            after=partners[partners['variant'].eq('plus_gex_all')&partners['bc_wells'].eq('0_01_01_03')].iloc[0]
            self.assertEqual(before['invalid_exclusive_hq_umis'],1)
            self.assertEqual(after['invalid_exclusive_hq_umis'],0)
            self.assertEqual(after['normal_partner_detected'],1)
            self.assertEqual(after['valid_target_gene_umis'],1)
            ambiguous=partners[partners['variant'].eq('grna_only')&partners['bc_wells'].eq('0_01_01_02')].iloc[0]
            self.assertEqual(ambiguous['invalid_exclusive_hq_umis'],0)
            self.assertEqual(ambiguous['ambiguous_identity_clusters'],1)

    def test_two_read_detection_is_refused_before_any_output(self):
        import argparse
        import tempfile
        import yaml
        from qc_grna_invalid_union import run
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            (root/'config.yaml').write_text(yaml.safe_dump({
                'paths':{'output_dir':str(root/'out')},
                'libraries':[{'sublibrary_name':'C1'}],
                'guide_assignment':{'min_reads_per_umi':2,'min_umi_threshold':3}}))
            with self.assertRaises(ValueError) as caught:
                run(argparse.Namespace(config=root/'config.yaml',library='C1',output=root/'audit',gex_root=None))
            self.assertIn('guide_assignment.min_reads_per_umi',str(caught.exception))
            self.assertFalse((root/'audit'/'C1').exists())


if __name__=='__main__':
    unittest.main()
