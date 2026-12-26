#!/usr/bin/env python3
"""Spacer-only identity audit with iBAR used solely as an optional check."""
import argparse
import csv
import gzip
import json
import re
import time
from collections import Counter,defaultdict
from pathlib import Path

import pandas as pd
import yaml
from qc_grna_5prime_audit import exact_observation
from qc_grna_spacer_lengths import StructureScanner
from qc_grna_invalid_constructs import load_step4


def run(a):
    root=Path(__file__).resolve().parents[1];cfg=yaml.safe_load((root/'config.yaml').read_text())
    data=Path(cfg['paths']['output_dir']);s=cfg['grna_structure']
    out=a.output/a.library;out.mkdir(parents=True,exist_ok=False)
    refs=list(csv.DictReader((root/'references/grna_ibar_reference.csv').open()))
    full=defaultdict(set);suffix=defaultdict(set);gene_map=defaultdict(set);ibars=defaultdict(set);pairs=defaultdict(set)
    for r in refs:
        p,g=r['position'],r['grna_seq'];full[p,g].add(g);gene_map[g].add(r['target_gene'])
        ibars[p,r['ibar_seq']].add(g);pairs[p,g].add(r['pair_id'])
        for loss in range(1,7):
            if len(g)-loss>=15:suffix[p,g[loss:]].add(g)
    assert all(len(v)==1 for v in gene_map.values())
    genes={g:next(iter(v)) for g,v in gene_map.items()}
    patterns=[(str(p),re.compile(s[f'fixed_seq_{st}']+'([ACGT]{7})'+s[f'fixed_seq_{tr}'])) for p,st,tr in ((1,2,4),(2,3,5))]
    stem_re=re.compile(s['fixed_seq_2']+'|'+s['fixed_seq_3'])
    scanner=StructureScanner(s)
    prefix=str([r['sublibrary_name'] for r in cfg['libraries']].index(a.library))+'_'
    meta=pd.read_csv(data/f'grna_gex_invalid_union_20261023_v3/{a.library}/cell_metadata.csv.gz',keep_default_na=False)
    good=set(meta.base_barcode)
    evidence=defaultdict(lambda:defaultdict(Counter));exclusions=defaultdict(Counter)
    identities={};stats=Counter();profile=Counter();started=time.monotonic()
    def observe(cell,umi,pos,spacer,ibar,source,hq,seq=None):
        if (pos,spacer) in full:
            evidence[cell,pos,spacer][umi]['normal_'+source]+=1
            exclusions[cell,genes[spacer]]['exact_normal_'+source]+=1
            return None
        hits=suffix.get((pos,spacer),set())
        if len(hits)!=1 or not hq:
            stats[source+'_nonunique_suffix']+=len(hits)>1
            return None
        g=next(iter(hits))
        if seq is not None:
            state,_,_=scanner.scan(seq.encode())
            if state!='unique_full_structure':
                stats[source+'_ambiguous_scaffold']+=1;return None
        linked=ibars.get((pos,ibar),set())
        status='agree' if linked=={g} else 'discordant' if linked else 'unknown_ibar'
        c=evidence[cell,pos,g][umi]
        c['short_'+source]+=1;c[status]+=1;c['loss_'+str(len(g)-len(spacer))]+=1
        if status=='agree':c['agree_loss_'+str(len(g)-len(spacer))]+=1
        profile[source,pos,len(spacer),len(g)-len(spacer),status]+=1
        return g
    with gzip.open(data/f'grna_barcodes/{a.library}_barcodes.tsv.gz','rt') as f:
        for row in csv.DictReader(f,delimiter='\t'):
            stats['barcode_rows']+=1
            if row['bc_wells'] not in good:continue
            cell=prefix+row['bc_wells'];seq=row['r1_seq']
            for m in stem_re.finditer(seq):
                for length in (20,21):
                    if m.start()>=length:
                        g=seq[m.start()-length:m.start()]
                        if g in genes:exclusions[cell,genes[g]]['raw_full_spacer_any_ibar_gRNA']+=1
            o=exact_observation(seq,s['fixed_seq_1'],patterns)
            if o:
                pos,spacer,ibar,_,te,ss,_=o
                g=observe(cell,row['umi'],pos,spacer,ibar,'gRNA',min(row['r1_qual'][te:ss])>='?',seq)
                if g:identities[row['read_id']]=(cell,genes[g])
            if stats['barcode_rows']%5000000==0:print(dict(stats,elapsed=round(time.monotonic()-started)),flush=True)
    with gzip.open(data/f'gex_invalid_guides_20261023/full/{a.library}/gex_guide_evidence.tsv.gz','rt') as f:
        for row in csv.DictReader(f,delimiter='\t'):
            if row['gex_good_cell']!='1':continue
            cell=prefix+row['bc_wells'];spacer=row['spacer']
            if spacer in genes:exclusions[cell,genes[spacer]]['raw_full_spacer_any_ibar_GEX']+=1
            if row['exact_anchors']=='1':observe(cell,row['umi'],row['position'],spacer,row['ibar'],'GEX',row['exact_anchors_q30']=='1')
    # Recognizable short physical reads are not normal evidence just because
    # the legacy matcher successfully corrected them to a 21-nt reference.
    with gzip.open(data/f'grna_matches/{a.library}_grna_matches.tsv.gz','rt') as f:
        for row in csv.DictReader(f,delimiter='\t'):
            if row['bc_wells'] not in good:continue
            cell=prefix+row['bc_wells'];target=row['target_gene'];short=identities.get(row['read_id'])
            if short==(cell,target):
                stats['production_matches_confirmed_physically_short']+=1
            else:
                exclusions[cell,target]['production_normal_or_unresolved']+=1
                if short:exclusions[short]['production_target_conflict']+=1
    cluster=load_step4()._directional_umi_cluster_map
    rows=[];mols=[]
    for (cell,pos,g),raw in evidence.items():
        weights={u:sum(c[k] for k in ('normal_gRNA','normal_GEX','short_gRNA','short_GEX')) for u,c in raw.items()}
        groups=defaultdict(Counter)
        for u,rep in cluster(weights,max_edits=1).items():groups[rep].update(raw[u])
        totals=sum(raw.values(),Counter())
        r=dict(bc_wells=cell,sublibrary=a.library,position=pos,designed_spacer=g,target_gene=genes[g],
            possible_constructs=len(pairs[pos,g]),**dict(totals))
        for policy in ('spacer_only','ibar_agreement'):
            for field in ('candidate_umis','candidate_without_normal_umis','mixed_normal_umis','retained18plus_umis','loss1_umis','loss2_3_umis','loss4_6_umis'):
                r[policy+'_'+field]=0
        for rep,c in groups.items():
            short=c['short_gRNA']+c['short_GEX'];normal=c['normal_gRNA']+c['normal_GEX']
            for policy in ('spacer_only','ibar_agreement'):
                passes=short>0 if policy=='spacer_only' else c['agree']>0
                r[policy+'_candidate_umis']+=passes
                r[policy+'_candidate_without_normal_umis']+=passes and not normal
                r[policy+'_mixed_normal_umis']+=passes and normal>0
                for label,losses in [('retained18plus',range(1,len(g)-17)),('loss1',(1,)),('loss2_3',(2,3)),('loss4_6',(4,5,6))]:
                    kind='loss_' if policy=='spacer_only' else 'agree_loss_'
                    r[policy+'_'+label+'_umis']+=passes and not normal and any(c[kind+str(d)]>0 for d in losses)
            if short:mols.append(dict(bc_wells=cell,position=pos,designed_spacer=g,representative_umi=rep,**dict(c)))
        rows.append(r)
    pd.DataFrame(rows).fillna(0).to_csv(out/'spacer_only_units.csv.gz',index=False)
    pd.DataFrame(mols).fillna(0).to_csv(out/'spacer_only_molecules.csv.gz',index=False)
    pd.DataFrame([dict(bc_wells=c,target_gene=g,**v) for (c,g),v in exclusions.items()]).fillna(0).to_csv(out/'normal_target_exclusions.csv.gz',index=False)
    pd.DataFrame([dict(source=source,position=pos,retained_length=l,bases_lost=d,ibar_status=status,reads=n) for (source,pos,l,d,status),n in profile.items()]).to_csv(out/'ibar_independent_read_counts.csv',index=False)
    (out/'summary.json').write_text(json.dumps(dict(library=a.library,stats=dict(stats),elapsed_seconds=time.monotonic()-started),indent=2)+'\n')
    (out/'_SUCCESS').write_text('complete\n')
    print(dict(stats,elapsed=round(time.monotonic()-started)),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--library',required=True);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args())
