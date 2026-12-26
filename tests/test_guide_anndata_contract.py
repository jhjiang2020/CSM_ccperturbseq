import gzip
import importlib.util
import json
import tempfile
import types
import unittest
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

from scripts import grna_io
from scripts import guide_anndata
from scripts.guide_anndata import assignment_matrix, attach_contract, guide_table

HAVE_ANNDATA = importlib.util.find_spec('anndata') is not None
ROOT = Path(__file__).resolve().parents[1]


def load_step4():
    spec = importlib.util.spec_from_file_location('step4_contract', ROOT/'scripts/04_assign_grna_to_cells.py')
    step4 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(step4)
    return step4


class GuideAnnDataContract(unittest.TestCase):
    @unittest.skipUnless(HAVE_ANNDATA, 'anndata is required for the H5AD round trip')
    def test_pair_sum_and_missing_arm_survive_roundtrip(self):
        import anndata as ad
        counts = sparse.csr_matrix([[3,3],[5,0],[9,0],[0,0]])
        cells = ['c1','c2','c3','c4']
        guides = ['a','b']
        call_rows = pd.DataFrame(dict(bc_wells=cells[:3], pair_id=['ab','ab',''],
            pos1_grna=['a','a','a'],pos2_grna=['b','',''],pos1_umi=[3,5,9],pos2_umi=[3,0,0],
            inferred_pos2_grna=['','b','']))
        primary = assignment_matrix(call_rows,counts,cells,guides,True)
        self.assertEqual(primary.toarray().tolist(),[[1,1],[1,0],[0,0],[0,0]])
        ref = pd.DataFrame(dict(grna_name=guides,grna_seq=['AAAA','CCCC'],target_gene=['A','B'],
                                position=[1,2],ibar_seq=['AG',''],pair_id=['ab','ab']))
        evidence = pd.DataFrame(dict(bc_wells=['c1','c1','c2','c3','c4'],grna_name=['a','b','a','a','unit_x'],
                                     umi_count=[3,3,5,9,1]))
        obj = ad.AnnData(sparse.csr_matrix([[1],[2],[3],[4]]),obs=pd.DataFrame(index=pd.Index(cells, dtype=object)))
        obj.uns['gRNA_names'] = guides
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp)/'counts.csv.gz'
            evidence.to_csv(path,index=False)
            attach_contract(obj,counts,primary,evidence,call_rows,ref,path,
                            {'dual_guide_counting_mode':True,'min_umi_threshold':5},'combined',[],path.name)
            self.assertEqual(obj.uns['grna_schema']['cache_content_sha256'], grna_io.content_sha256(path))
            self.assertEqual(obj.uns['grna_schema']['cache_sha256'], grna_io.file_sha256(path))
            guide_anndata.plain_strings(obj)
            output = Path(temp)/'test.h5ad'
            # Production settings: no nullable-string switch (anndata 0.12 refuses them).
            obj.write_h5ad(output, convert_strings_to_categoricals=False)
            check = ad.read_h5ad(output)
        self.assertEqual(check.obs.grna_primary_n_guides.tolist(),[2,1,0,0])
        self.assertEqual(check.obs.grna_observed_umis.tolist(),[6,5,9,1])
        self.assertEqual(check.obs.grna_unindexed_umis.tolist(),[0,0,0,1])
        self.assertEqual(check.uns['grna_inferred_partners'].guide_id.tolist(),['b'])
        self.assertEqual(check.uns['grna_features'].ibar_design.tolist(),['present','none'])

    def test_ambiguous_named_guide_is_marked(self):
        reference = pd.DataFrame(dict(grna_name=['a','a'],grna_seq=['AAAA','CCCC'],target_gene=['A','A']))
        self.assertEqual(guide_table(['a'],reference,reference).identity_status.tolist(),['ambiguous'])

    def test_single_honors_accepted_rows(self):
        counts = sparse.csr_matrix([[8,6],[1,5],[0,0]])
        frame = pd.DataFrame(dict(bc_wells=['c1','c2'],grna_name=['a','b'],umi_count=[8,5]))
        self.assertEqual(assignment_matrix(frame,counts,['c1','c2','c3'],['a','b'],False).toarray().tolist(),
                         [[1,0],[0,1],[0,0]])

    def test_fixed_guide_cutoff_sums_units_before_top_or_discard(self):
        step4 = load_step4()
        evidence = pd.DataFrame(dict(bc_wells=['c1','c1','c1','c2','c2'],grna_name=['a','a','b','a','a'],
                                     umi_count=[3,3,5,4,2],ibar_seq=['AG','AT','CA','AG','AT']))
        top = step4.assign_single_guides(evidence,5,'top')
        self.assertEqual(top.groupby('bc_wells').umi_count.sum().to_dict(),{'c1':6,'c2':6})
        self.assertEqual(set(top.grna_name),{'a'})
        discarded = step4.assign_single_guides(evidence,5,'discard')
        self.assertEqual(set(discarded.bc_wells),{'c2'})


class GuideRecordContract(unittest.TestCase):
    """The new guide fields of B2C 6.1 (decision D14)."""

    def guides(self):
        return pd.DataFrame({
            'bc_wells': ['0_01_01_01', '0_01_01_01', '0_01_01_01', '1_02_02_02', '0_09_09_09'],
            'grna_name': ['g1', 'g2', 'g2', 'NA', 'g3'],
            'grna_construct_class': ['single', 'single', 'single', 'guides_only', 'single'],
        })

    def constructs(self):
        return pd.DataFrame({
            'bc_wells': ['0_01_01_01', '0_01_01_01', '0_01_01_01', '0_09_09_09'],
            'construct': ['P2', 'P1', '', 'P3'],
            'status': ['one_arm', 'complete', 'guide_only', 'complete'],
            'pos1_umi_count': [3, 4, 0, 6],
        })

    def test_cell_summaries(self):
        cells = ['0_01_01_01', '1_02_02_02', '1_03_03_03']
        summary = guide_anndata.cell_guide_summary(self.guides(), self.constructs(), cells)
        self.assertEqual(summary['grna_n_guides_detected'].tolist(), [2, 1, 0])
        self.assertEqual(summary['grna_n_constructs'].tolist(), [2, 0, 0])
        self.assertEqual(summary['grna_construct_class'].tolist(), ['single', 'guides_only', 'none'])
        self.assertEqual(summary['grna_n_guides_detected'].dtype, np.int64)
        self.assertEqual(summary['grna_n_constructs'].dtype, np.int64)
        broken = self.guides()
        broken.loc[1, 'grna_construct_class'] = 'multiple'
        with self.assertRaisesRegex(ValueError, 'more than one grna_construct_class'):
            guide_anndata.cell_guide_summary(broken, self.constructs(), cells)

    def test_construct_table_of_cells(self):
        table = guide_anndata.cell_construct_table(self.constructs(), ['0_01_01_01'])
        self.assertEqual(table.columns[0], 'cell_id')
        self.assertEqual(table['construct'].tolist(), ['', 'P1', 'P2'])
        self.assertEqual(list(table.index), ['0', '1', '2'])
        self.assertNotIn('0_09_09_09', set(table['cell_id']))

    def test_guide_table_reader_keeps_na_names(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/'grna_cell_guides.tsv.gz'
            frame = self.guides().assign(umi_count=[1, 2, 3, 4, 5], umi_count_r2=[0, 1, 2, 3, 4])
            grna_io.write_dataframe_gz(path, frame, sep='\t', columns=list(frame.columns))
            table = guide_anndata.read_guide_table(path)
        self.assertEqual(table['grna_name'].tolist()[3], 'NA')
        self.assertEqual(table['umi_count'].dtype, np.int64)

    def record(self):
        return {'record_sha256': 'r', 'body': {'settings': {
            'source_mode': 'dedicated', 'compat': None,
            'detection': {'mode': 'legacy_dual', 'rule': 'rule text', 'min_umi_threshold': 4,
                          'min_reads_per_umi': 2, 'detection_count': 'umi_count_r2',
                          'infer_missing_partner': None},
            'collapse': {'rule': 'one-hop', 'max_umi_edits': 1},
            'guide_assignment': {'min_umi_threshold': 4, 'dual_guide_counting_mode': True,
                                 'multiplet_strategy': 'top'}}}}

    def test_calls_and_schema_come_from_the_step4_record(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            guides = root/'grna_assignment/grna_cell_guides.tsv.gz'
            guides.parent.mkdir()
            grna_io.write_dataframe_gz(guides, self.guides(), sep='\t', columns=list(self.guides().columns))
            record_path = root/'grna_assignment/grna_dedicated.record.json'
            record_path.write_text('{}')
            calls = guide_anndata.calls_record(
                self.record(), legacy_step4=False, guides_path=guides, constructs_path=None, base_dir=root,
                record_path=record_path, deprecated_columns=['combo_type', 'has_grna'])
            self.assertEqual(calls['guides_content_sha256'], grna_io.content_sha256(guides))
            self.assertEqual(calls['guides_sha256'], grna_io.file_sha256(guides))
        self.assertEqual(calls['version'], 1)
        self.assertEqual(calls['guides_path'], 'grna_assignment/grna_cell_guides.tsv.gz')
        self.assertEqual((calls['min_umi_threshold'], calls['min_reads_per_umi'], calls['compat']), (4, 2, ''))
        self.assertEqual((calls['detection_count'], calls['infer_missing_partner'], calls['constructs_path']),
                         ('umi_count_r2', '', ''))
        self.assertEqual(calls['deprecated_columns'], ['combo_type', 'has_grna'])
        self.assertFalse(any(value is None for value in calls.values()))
        # The schema is filled from the record even when the config says otherwise.
        options = guide_anndata.schema_options(self.record(), {'min_umi_threshold': 9})
        self.assertEqual(options, {'min_umi_threshold': 4, 'dual_guide_counting_mode': True,
                                   'multiplet_strategy': 'top'})
        legacy = guide_anndata.calls_record(
            None, legacy_step4=True, guides_path=None, constructs_path=None, base_dir='.', record_path=None,
            deprecated_columns=[], config_options={'min_umi_threshold': 5, 'compat': 'v2_1'})
        self.assertEqual((legacy['legacy_step4'], legacy['compat'], legacy['min_umi_threshold']), (True, 'v2_1', 5))
        # DESIGN 18.5 item 7: r2_count_key names the layer only when the object has it.
        self.assertEqual(calls['r2_count_key'], 'gRNA_counts_r2')
        self.assertEqual(legacy['r2_count_key'], 'gRNA_counts_r2')
        absent = guide_anndata.calls_record(
            None, legacy_step4=True, guides_path=None, constructs_path=None, base_dir='.', record_path=None,
            deprecated_columns=[], config_options={'min_umi_threshold': 5}, r2_layer_present=False)
        self.assertEqual(absent['r2_count_key'], '')
        self.assertEqual(guide_anndata.schema_options(None, {'min_umi_threshold': 5})['min_umi_threshold'], 5)

    def test_summarize_cache_sums_r2(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/'ledger.csv.gz'
            pd.DataFrame({'bc_wells': ['c1', 'c1', 'c2', 'x'], 'grna_name': ['a', 'NA', 'a', 'a'],
                          'umi_count': [3, 2, 5, 9], 'umi_count_r2': [1, 2, 0, 9]}).to_csv(path, index=False)
            _, (total, omitted), r2 = guide_anndata.summarize_cache(path, ['c1', 'c2'], ['a', 'NA'], r2=True)
            self.assertEqual(guide_anndata.summarize_cache(path, ['c1'], ['a']).__len__(), 2)
        self.assertEqual((total.tolist(), omitted.tolist(), r2.tolist()), ([5, 5], [0, 0], [3, 0]))

    def test_product_names_equal_step4(self):
        self.assertEqual(guide_anndata.PRODUCT_FILE_NAMES, load_step4().PRODUCT_FILE_NAMES)
        paths = guide_anndata.product_paths('/out', 'gex', 'ns')
        self.assertEqual(paths['record'], Path('/out/ns/grna_assignment/grna_gex.record.json'))


class StoredFormContract(unittest.TestCase):
    def test_plain_strings_object_columns_and_declared_categoricals(self):
        with pd.option_context('future.infer_string', True):
            obs = pd.DataFrame({'sample': ['ctrl', 'drug'], 'grna_construct_class': ['single', 'none'],
                                'note': ['x', None], 'free_text': ['a', 'b'], 'count': [1, 2]},
                               index=pd.Index(['0_01_01_01', '1_01_01_01'], name='bc_wells'))
            var = pd.DataFrame({'gene_id': ['E1']}, index=pd.Index(['A'], name='gene'))
            table = pd.DataFrame({'cell_id': ['c']}, index=pd.Index(['0']))
            adata = types.SimpleNamespace(obs=obs, var=var, uns={'t': table, 'nested': {'u': table.copy()},
                                                                 'scalar': 3})
            guide_anndata.plain_strings(adata)
        self.assertIsNone(adata.obs.index.name)
        self.assertEqual(adata.obs.index.dtype, object)
        self.assertIsInstance(adata.obs['sample'].dtype, pd.CategoricalDtype)
        self.assertEqual(adata.obs['sample'].cat.categories.dtype, object)
        self.assertIsInstance(adata.obs['grna_construct_class'].dtype, pd.CategoricalDtype)
        self.assertEqual(adata.obs['free_text'].dtype, object)
        self.assertIsInstance(adata.obs['note'].dtype, pd.CategoricalDtype)
        self.assertEqual(adata.obs['count'].dtype, np.int64)
        self.assertEqual(adata.var.index.dtype, object)
        self.assertEqual(adata.var['gene_id'].dtype, object)
        self.assertEqual(adata.uns['t']['cell_id'].dtype, object)
        self.assertEqual(adata.uns['nested']['u'].index.dtype, object)
        self.assertEqual(adata.uns['scalar'], 3)
        for name in ('target_combo', 'sample', 'sublibrary', 'grna_construct_class'):
            self.assertIn(name, guide_anndata.DECLARED_CATEGORICALS)
        # 25 of B2C 6.1 plus the nine legacy single-guide columns.
        self.assertEqual(len(guide_anndata.DECLARED_CATEGORICALS), 25 + 9)
        self.assertEqual(guide_anndata.DECLARED_CATEGORICALS[25:],
                         guide_anndata.LEGACY_SINGLE_GUIDE_CATEGORICALS)

    def test_legacy_single_guide_columns_stay_categorical(self):
        """As in v2.1, the nine legacy single-guide obs columns (ibar_seqs included) are
        categorical in the written object (v3 had made them plain strings)."""
        names = ('grna_names', 'target_genes', 'target_combos', 'pair_ids', 'positions', 'gi_pairs',
                 'gi_versions', 'target_versions', 'ibar_seqs')
        self.assertEqual(guide_anndata.LEGACY_SINGLE_GUIDE_CATEGORICALS, names)
        obs = pd.DataFrame({name: np.array(['b', 'unassigned', 'a'], dtype=object) for name in names},
                           index=['c1', 'c2', 'c3'])
        obs['free_text'] = np.array(['x', 'y', 'z'], dtype=object)
        adata = types.SimpleNamespace(obs=obs, var=pd.DataFrame(index=['g']), uns={})
        guide_anndata.plain_strings(adata)
        for name in names:
            self.assertIsInstance(adata.obs[name].dtype, pd.CategoricalDtype, name)
            self.assertEqual(list(adata.obs[name].cat.categories), ['a', 'b', 'unassigned'])
            self.assertEqual(list(adata.obs[name].astype(str)), ['b', 'unassigned', 'a'])
        self.assertIsInstance(adata.obs['ibar_seqs'].dtype, pd.CategoricalDtype)
        self.assertEqual(adata.obs['free_text'].dtype, object)


class IbarCountContract(unittest.TestCase):
    """iBAR UMI counts of single-guide iBAR runs: obs sums and the record (information only)."""

    COLUMNS = ['umi_count_ibar_own', 'umi_count_ibar_other', 'umi_count_ibar_unmatched']

    def guides(self):
        return pd.DataFrame({
            'bc_wells': ['c1', 'c1', 'c2', 'x9'], 'sublibrary': ['L1', 'L1', 'L2', 'L2'],
            'grna_name': ['a', 'b', 'a', 'a'], 'umi_count': [6, 3, 4, 7],
            'umi_count_ibar_own': [3, 3, 0, 7], 'umi_count_ibar_other': [2, 0, 4, 0],
            'umi_count_ibar_unmatched': [1, 0, 0, 0]})

    def test_cell_sums_and_record(self):
        cells = ['c1', 'c2', 'c3']
        frame = guide_anndata.cell_ibar_summary(self.guides(), cells)
        self.assertEqual(list(frame.columns), ['grna_ibar_own_umis', 'grna_ibar_other_umis',
                                               'grna_ibar_unmatched_umis'])
        self.assertEqual(frame.values.tolist(), [[6, 2, 1], [0, 4, 0], [0, 0, 0]])
        self.assertTrue(all(frame[c].dtype == np.int64 for c in frame))
        record = guide_anndata.ibar_umis_record(self.guides(), cells)
        self.assertEqual(record['all']['umis'], 13)     # barcode x9 is not a cell
        self.assertEqual(record['libraries']['L2'], {'umis': 4, 'own': 0, 'other': 4, 'unmatched': 0,
                                                     'own_share': 0.0, 'other_share': 1.0,
                                                     'unmatched_share': 0.0})
        empty = guide_anndata.ibar_umis_record(self.guides(), ['c3'])
        self.assertEqual(empty['all']['own_share'], '')   # no null in HDF5
        # The JSON record (combined_adata.record.json) writes null, not "" (review round 3, code F11).
        written = json.loads(json.dumps(guide_anndata.ibar_umis_json(empty)))
        self.assertIsNone(written['all']['own_share'])
        self.assertEqual(written['all']['umis'], 0)
        self.assertEqual(guide_anndata.ibar_umis_json(record), record)   # no empty share: unchanged
        self.assertEqual(empty['all']['own_share'], '')                   # the uns record is not altered
        self.assertIsNone(guide_anndata.ibar_umis_json(None))

    def test_absent_without_the_columns(self):
        guides = self.guides().drop(columns=self.COLUMNS)
        self.assertIsNone(guide_anndata.cell_ibar_summary(guides, ['c1']))
        self.assertIsNone(guide_anndata.ibar_umis_record(guides, ['c1']))
        self.assertIsNone(guide_anndata.cell_ibar_summary(None, ['c1']))

    def test_reader_makes_them_integers(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/'grna_cell_guides.tsv.gz'
            grna_io.write_dataframe_gz(path, self.guides(), sep='\t', columns=list(self.guides().columns))
            table = guide_anndata.read_guide_table(path)
        for column in self.COLUMNS:
            self.assertEqual(table[column].dtype, np.int64, column)

    @unittest.skipUnless(HAVE_ANNDATA, 'anndata is required for the H5AD round trip')
    def test_written_by_anndata(self):
        import anndata as ad
        cells = ['c1', 'c2', 'c3']
        obj = ad.AnnData(sparse.csr_matrix(np.ones((3, 1))), obs=pd.DataFrame(index=pd.Index(cells, dtype=object)))
        frame = guide_anndata.cell_ibar_summary(self.guides(), cells)
        for column in frame:
            obj.obs[column] = frame[column].to_numpy()
        obj.obs['ibar_seqs'] = np.array(['AAA', 'unassigned', 'AAA,CCC'], dtype=object)
        obj.uns['grna_calls'] = {'version': 1, 'ibar_umis': guide_anndata.ibar_umis_record(self.guides(), cells)}
        guide_anndata.plain_strings(obj)
        with tempfile.TemporaryDirectory() as tmp:
            output = Path(tmp)/'ibar.h5ad'
            obj.write_h5ad(output, convert_strings_to_categoricals=False)
            check = ad.read_h5ad(output)
        self.assertEqual(check.obs['grna_ibar_other_umis'].tolist(), [2, 4, 0])
        self.assertIsInstance(check.obs['ibar_seqs'].dtype, pd.CategoricalDtype)
        self.assertEqual(int(check.uns['grna_calls']['ibar_umis']['all']['umis']), 13)
        self.assertEqual(check.uns['grna_calls']['ibar_umis']['libraries']['L1']['own'], 6)


if __name__=='__main__':
    unittest.main()
