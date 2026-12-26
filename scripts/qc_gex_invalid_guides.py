#!/usr/bin/env python3
"""Length-independent raw-GEX guide scan after a lossless fixed-anchor seed gate."""
import argparse
import csv
import gzip
import json
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd
import yaml

from qc_grna_spacer_lengths import StructureScanner
from qc_gex_grna_contamination import make_barcode_corrector
from qc_grna_spacer_junctions import find_junction


def prepare(args,cfg,out):
    lib=next(r for r in cfg['libraries'] if r['sublibrary_name']==args.library)
    paths=sorted(Path(cfg['paths']['fastq_dir']).glob(f"*{lib['gex_prefix']}*_R1_*.fastq.gz"))
    if len(paths)!=1: raise ValueError('This pilot scanner expects one raw GEX lane per library')
    r1=paths[0];r2=Path(str(r1).replace('_R1_','_R2_'))
    if not r2.is_file(): raise FileNotFoundError(r2)
    seeds=[]
    s=cfg['grna_structure']
    for stem,tracr in [(s['fixed_seq_2'],s['fixed_seq_4']),(s['fixed_seq_3'],s['fixed_seq_5'])]:
        seeds.extend([stem[:9],stem[9:],tracr])
    (out/'seeds.txt').write_text('\n'.join(sorted(set(seeds)))+'\n')
    (out/'inputs.json').write_text(json.dumps(dict(r1=str(r1.resolve()),r2=str(r2.resolve()),
                  lossless_policy='Three disjoint blocks of 9+10 stem nt and 16 tracr nt: <=2 combined substitutions guarantees one exact seed.'),indent=2)+'\n')
    print(str(r1.resolve())+'\n'+str(r2.resolve()))


def finalize(args,cfg,out):
    paths=json.loads((out/'inputs.json').read_text())
    scan=json.loads((out/'raw_seed_summary.json').read_text())
    model=StructureScanner(cfg['grna_structure'])
    cfg['gex_grna_contamination_qc']=dict(molecule_estimation=dict(barcode_max_mismatches=1))
    corrector=make_barcode_corrector(cfg,str(args.config),args.library,[paths['r2']])
    lib=next(r for r in cfg['libraries'] if r['sublibrary_name']==args.library)
    same_sample=[r['sublibrary_name'] for r in cfg['libraries'] if r['sample_name']==lib['sample_name']]
    suffix='__s'+str(same_sample.index(args.library)+1)
    metadata=pd.read_csv(Path(cfg['paths']['output_dir'])/'gex_combined'/lib['sample_name']/'DGE_filtered/cell_metadata.csv')
    good=set(metadata.loc[metadata['bc_wells'].str.endswith(suffix)&metadata['species'].eq('hg38'),'bc_wells'].str[:-len(suffix)])
    references=list(csv.DictReader(open(cfg['paths']['grna_reference'])))
    lookup={(r['position'],r['ibar_seq']):r for r in references}
    guides=defaultdict(set)
    for ref in references:guides[ref['grna_seq']].add(ref['grna_name'])
    stats=Counter();profiles=Counter();rows=[];junctions=[]
    with gzip.open(out/'seed_candidates.tsv.gz','rt') as handle:
        for r in csv.DictReader(handle,delimiter='\t'):
            stats['seed_candidates_processed']+=1
            state,hits,_=model.scan(r['r1_seq'].encode())
            stats[state]+=1
            if state!='unique_full_structure':continue
            obs=hits[0];ref=lookup.get((obs['position'],obs['ibar']))
            hq=bool(obs['exact'] and min(r['r1_qual'][obs['tso_end']:obs['stem_start']])>='?')
            bc=corrector.call(r['r2_seq']);stats['valid_barcode_structure_reads']+=bc.valid
            is_good=bc.valid and bc.cell in good
            stats['gex_good_structure_reads']+=is_good
            invalid=obs['spacer_length'] not in model.expected
            exact_ref=bool(ref and obs['spacer']==ref['grna_seq'])
            if hq and obs['spacer_length']>=42:
                junction=find_junction(obs['spacer'],guides)
                if junction:
                    junctions.append(dict(read_id=r['read_id'],library=args.library,bc_wells=bc.cell if bc.valid else '',
                        umi=bc.umi if bc.valid else '',gex_good_cell=int(is_good),position=obs['position'],
                        ibar=obs['ibar'],spacer=obs['spacer'],spacer_length=obs['spacer_length'],**junction))
            stats['invalid_length_structure_reads']+=invalid
            stats['exact_reference_guide_reads']+=exact_ref
            profiles[(obs['position'],obs['spacer_length'],obs['exact'],int(hq),int(bc.valid),int(is_good),int(ref is not None))]+=1
            if not bc.valid:continue
            row=dict(read_id=r['read_id'],bc_wells=bc.cell,bc_bci=bc.barcode_indices,umi=bc.umi,
                     r1_seq=r['r1_seq'],r1_qual=r['r1_qual'],r2_seq=r['r2_seq'],r2_qual=r['r2_qual'],
                     source='GEX',library=args.library,barcode_max_distance=bc.max_distance,
                     gex_good_cell=int(is_good),position=obs['position'],ibar=obs['ibar'],spacer=obs['spacer'],
                     spacer_length=obs['spacer_length'],exact_anchors=obs['exact'],exact_anchors_q30=int(hq),
                     tso_edits=obs['tso_edits'],stem_mm=obs['stem_mm'],tracr_mm=obs['tracr_mm'],
                     invalid_spacer_length=int(invalid),exact_reference_guide=int(exact_ref),
                     pair_id=ref['pair_id'] if ref else '',guide=ref['grna_name'] if ref else '',
                     target_gene=ref['target_gene'] if ref else '',designed_spacer=ref['grna_seq'] if ref else '')
            rows.append(row)
    fields=['read_id','bc_wells','bc_bci','umi','r1_seq','r1_qual','r2_seq','r2_qual','source','library',
            'barcode_max_distance','gex_good_cell','position','ibar','spacer','spacer_length','exact_anchors',
            'exact_anchors_q30','tso_edits','stem_mm','tracr_mm','invalid_spacer_length','exact_reference_guide',
            'pair_id','guide','target_gene','designed_spacer']
    with gzip.open(out/'gex_guide_evidence.tsv.gz','wt') as handle:
        writer=csv.DictWriter(handle,fieldnames=fields,delimiter='\t');writer.writeheader();writer.writerows(rows)
    pd.DataFrame([dict(position=p,spacer_length=n,exact_anchors=e,exact_anchors_q30=q,valid_barcode=b,
                        gex_good_cell=g,unique_exact_ibar=k,reads=count)
                  for (p,n,e,q,b,g,k),count in profiles.items()]).to_csv(out/'gex_length_profile.csv',index=False)
    pd.DataFrame(junctions).to_csv(out/'gex_junction_reads.csv',index=False)
    summary=dict(library=args.library,raw_scan=scan,stats=dict(stats),barcode_policy='Persisted GEX barcode sets; calibration from raw R2 records 3M–4M; <=1 edit; same GEX-good cell namespace.',
                 barcode_perfect_threshold=corrector.perfect_count_threshold,
                 seeds_lossless_for_combined_anchor_substitutions=2)
    summary['exact_q30_spacer_stem_spacer_reads']=len(junctions)
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    (out/'_SUCCESS').write_text('complete\n')
    print(json.dumps(summary),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--mode',choices=['prepare','finalize'],required=True)
    p.add_argument('--config',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--library',required=True)
    a=p.parse_args();c=yaml.safe_load(a.config.read_text());o=a.output/a.library;o.mkdir(parents=True,exist_ok=True)
    {'prepare':prepare,'finalize':finalize}[a.mode](a,c,o)
