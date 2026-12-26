#!/usr/bin/env python3
"""Reference masking benchmark for the pilot's unchanged default mapper."""
import csv
import importlib.util
import json
import re
from collections import Counter,defaultdict
from functools import lru_cache
from pathlib import Path

import pandas as pd
import yaml
from qc_grna_5prime_audit import classify,exact_observation
from benchmark_grna_recovery import _pipeline_config,matcher_spacers


def run():
    root=Path(__file__).resolve().parents[1]
    out=root/'output/grna_spacer_scan_20261023/fiveprime_20261104/benchmark'
    out.mkdir(parents=True,exist_ok=True)
    cfg=yaml.safe_load((root/'config.yaml').read_text());s=cfg['grna_structure']
    refs=list(csv.DictReader((root/'references/grna_ibar_reference.csv').open()))
    spec=importlib.util.spec_from_file_location('mapper',root/'scripts/03_match_grna_ibar.py')
    mapper=importlib.util.module_from_spec(spec);spec.loader.exec_module(mapper)
    # Step 3 matcher rules: current by default, v2.1 under grna_matching.compat.
    compat=_pipeline_config().guide_options(cfg)['grna_matching_compat']
    held=matcher_spacers(pd.DataFrame(refs),compat).to_dict('records')
    unique=list(dict.fromkeys(r['grna_seq'] for r in held));seq_names=defaultdict(list)
    for r in held:
        if r['grna_name'] not in seq_names[unique.index(r['grna_seq'])]:seq_names[unique.index(r['grna_seq'])].append(r['grna_name'])
    perguide=defaultdict(list)
    for r in refs:
        if r['ibar_seq'] not in perguide[r['grna_name']]:perguide[r['grna_name']].append(r['ibar_seq'])
    ibars=list(dict.fromkeys(r['ibar_seq'] for r in refs))
    mapper._init_worker(dict(tso_seq=s['fixed_seq_1'],stem1=s['fixed_seq_2'],stem2=s['fixed_seq_3'],
        tracr1=s['fixed_seq_4'],tracr2=s['fixed_seq_5'],grna_lengths=s['grna_lengths'],ibar_length=7,
        anchor_max_mm=2,tso_max_dist=3,max_lev_grna=3,max_lev_ibar=2,grna_seqs=unique,grna_names=list(range(len(unique))),
        seq_id_to_names=seq_names,ibar_seqs=ibars,ibar_names=ibars,
        combined_lookup={(r['grna_seq'],r['ibar_seq']):(r['grna_name'],r['target_gene'],r['pair_id'],r['target_combo']) for r in refs},
        ref_grna_to_target={r['grna_name']:r['target_gene'] for r in refs},grna_to_ibars=perguide,
        grna_name_to_position={r['grna_name']:int(r['position']) for r in refs},single_guide_mode=False,save_failed_reads=True,
        grna_matching_compat=compat))
    patterns=[(str(p),re.compile(s[f'fixed_seq_{st}']+'([ACGT]{7})'+s[f'fixed_seq_{tr}'])) for p,st,tr in ((1,2,4),(2,3,5))]
    lookup=defaultdict(list)
    for r in refs:lookup[r['position'],r['ibar_seq']].append(r)
    suffix_index=defaultdict(set)
    for r in refs:
        for length in range(15,22):
            if length<=len(r['grna_seq']):suffix_index[r['position'],r['grna_seq'][-length:]].add(r['grna_seq'])
    @lru_cache(maxsize=200000)
    def rescue(seq):
        obs=exact_observation(seq,s['fixed_seq_1'],patterns)
        if not obs:return None
        pos,spacer,ibar,*_=obs
        linked=lookup.get((pos,ibar),[])
        if len({(r['grna_seq'],r['pair_id']) for r in linked})!=1:return None
        r=linked[0];kind,lost=classify(spacer,r['grna_seq'])
        different=suffix_index[pos,spacer]
        if kind=='suffix' and 1<=lost<=6 and len(spacer)>=15 and len(different)==1:
            return r['pair_id'],r['position']
        return None
    tests=[];rows=[];truth={};negative=Counter()
    for i,r in enumerate(refs):
        pos=int(r['position']);stem=s['fixed_seq_'+str(1+pos)];tracr=s['fixed_seq_'+str(3+pos)]
        for loss in range(7):
            spacer=r['grna_seq'][loss:]
            seq='AAAAAAA'+s['fixed_seq_1']+spacer+stem+r['ibar_seq']+tracr+'TAAATAAGGCATCTAGTTT'
            rid=f'{i}_{loss}'
            rows.append((rid,'01_01_01','01_01_01','ACGTACGTAC',seq))
            truth[rid]=(r,loss,seq)
            if loss:
                expected=(r['pair_id'],r['position']) if len(spacer)>=15 else None
                assert rescue(seq)==expected,(i,loss,len(spacer),rescue(seq),expected)
                mutant=spacer[:-1]+next(b for b in 'ACGT' if b!=spacer[-1])
                assert rescue(seq.replace(spacer+stem,mutant+stem)) is None
                negative['mutant_suffix_rejected']+=1
                for other in refs:
                    if other['position']!=r['position'] or other['ibar_seq']==r['ibar_seq']:continue
                    swapped='AAAAAAA'+s['fixed_seq_1']+spacer+stem+other['ibar_seq']+tracr
                    hit=rescue(swapped)
                    if other['grna_seq']!=r['grna_seq']:
                        negative['different_spacer_wrong_ibar_tested']+=1
                        negative['different_spacer_wrong_ibar_accepted']+=hit is not None
                    else:
                        negative['same_spacer_wrong_ibar_tested']+=1
                        negative['same_spacer_wrong_ibar_accepted']+=hit is not None
    results,failed,stats=mapper._process_rows(rows)
    matched={r[0]:r for r in results}
    for rid,(r,loss,seq) in truth.items():
        m=matched.get(rid)
        tests.append(dict(reference_index=rid,guide=r['grna_name'],pair_id=r['pair_id'],position=r['position'],
            original_length=len(r['grna_seq']),bases_lost=loss,retained_length=len(r['grna_seq'])-loss,
            default_matched=int(m is not None),default_correct_spacer_identity=int(m is not None and m[4]==r['grna_name']),
            default_correct_ibar=int(m is not None and m[15]==r['ibar_seq']),
            proposed_rescue=int(rescue(seq)==(r['pair_id'],r['position'])),
            tso_overlap_compatible=int(loss>0 and s['fixed_seq_1'].endswith(r['grna_seq'][:loss]))))
    table=pd.DataFrame(tests);table.to_csv(out/'masking_by_design.csv',index=False)
    summary=table.groupby('bases_lost').agg(designs=('guide','size'),default_matched=('default_matched','sum'),
        default_correct_identity=('default_correct_spacer_identity','sum'),default_correct_ibar=('default_correct_ibar','sum'),
        proposed_rescue=('proposed_rescue','sum')).reset_index()
    summary.to_csv(out/'masking_summary.csv',index=False)
    assert negative['different_spacer_wrong_ibar_accepted']==0
    # Explicit failure boundaries and reference-relative 20/21-nt handling.
    assert classify('A'*20,'G'+'A'*20)==('suffix',1)
    assert classify('AACG','AATTCG')==('internal_deletion',2)
    (out/'negative_controls.json').write_text(json.dumps(dict(negative),indent=2)+'\n')
    (out/'_SUCCESS').write_text('complete\n')
    print(summary.to_string(index=False));print(json.dumps(dict(negative)))


if __name__=='__main__':run()
