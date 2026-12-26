#!/usr/bin/env python3
"""Pilot-only reference-relative spacer audit; never writes production calls.

Exact structural evidence and production-match evidence are separate. A normal
spacer at either position/any iBAR excludes target-level activity attribution.
"""
import argparse
import csv
import gzip
import hashlib
import json
import re
import time
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd
import yaml
from qc_grna_spacer_lengths import StructureScanner
from qc_grna_invalid_constructs import load_step4


def classify(spacer, design):
    if spacer == design:
        return 'normal', 0
    lost = len(design) - len(spacer)
    if lost > 0 and design.endswith(spacer):
        return 'suffix', lost
    if lost > 0 and design.startswith(spacer):
        return 'prefix', lost
    if lost > 0 and spacer in design:
        return 'internal_fragment', lost
    if lost > 0 and any(spacer == design[:i] + design[i+lost:] for i in range(1, len(spacer))):
        return 'internal_deletion', lost
    if design in spacer:
        return 'intact_extension', lost
    return 'other', lost


def exact_observation(seq, tso, patterns):
    start = seq.find(tso, 0, len(tso)+20)
    if start < 0:
        return None
    end = start + len(tso)
    hits = [(pos, m) for pos, pattern in patterns for m in pattern.finditer(seq, end+1)]
    if len(hits) != 1:
        return None
    pos, m = hits[0]
    spacer = seq[end:m.start()]
    if set(spacer) - set('ACGT'):
        return None
    return pos, spacer, m.group(1), start, end, m.start(), m.end()


def run(a):
    cfg = yaml.safe_load(a.config.read_text())
    project = Path(__file__).resolve().parents[1]
    root = Path(cfg['paths']['output_dir'])
    out = a.output/a.library
    out.mkdir(parents=True, exist_ok=False)
    refs_all = list(csv.DictReader(open(cfg['paths']['grna_reference'])))
    grouped = defaultdict(list)
    for r in refs_all:
        grouped[r['position'], r['ibar_seq']].append(r)
    refs = {k:v[0] for k,v in grouped.items() if len({(r['grna_seq'],r['pair_id']) for r in v}) == 1}
    genes_by_seq = defaultdict(set)
    for r in refs_all:
        genes_by_seq[r['grna_seq']].add(r['target_gene'])
    lib_index = [x['sublibrary_name'] for x in cfg['libraries']].index(a.library)
    prefix = str(lib_index)+'_'
    meta = pd.read_csv(root/f'grna_gex_invalid_union_20261023_v3/{a.library}/cell_metadata.csv.gz', keep_default_na=False)
    good = set(meta['base_barcode'])
    structure = cfg['grna_structure']
    scanner = StructureScanner(structure)
    patterns = [(str(p), re.compile(structure[f'fixed_seq_{s}']+'([ACGT]{7})'+structure[f'fixed_seq_{t}']))
                for p,s,t in ((1,2,4),(2,3,5))]
    stems = [structure['fixed_seq_2'], structure['fixed_seq_3']]
    # A small pilot reference: exact spacer immediately upstream of either stem
    # excludes a cell even if TSO, iBAR or tracr prevents production assignment.
    stem_pattern = re.compile('|'.join(stems))
    evidence = defaultdict(lambda: defaultdict(Counter))
    exclusions = defaultdict(Counter)
    candidates = defaultdict(Counter)
    candidate_ids = {}
    profiles = Counter()
    sequences = Counter()
    stats = Counter()
    start_time = time.monotonic()

    def record(cell, umi, pos, spacer, ibar, source, hq, boundary_unique=True):
        ref = refs.get((pos,ibar))
        kind, lost = classify(spacer,ref['grna_seq']) if ref else ('unknown_ibar',0)
        profiles[source,pos,len(spacer),kind,lost,int(hq)] += 1
        if ref is None:
            return None
        key = (cell,pos,ibar)
        label = kind if kind != 'suffix' else 'suffix_'+str(lost)
        c = evidence[key][umi]
        c[source+'|'+label] += 1
        if hq:
            c[source+'|hq|'+label] += 1
        sequences[source,pos,ibar,spacer,kind,lost,int(hq)] += 1
        if kind == 'normal':
            exclusions[cell,ref['target_gene']]['exact_structural_normal_'+source] += 1
        if kind == 'suffix' and 1 <= lost <= 6 and len(spacer) >= 15 and hq and boundary_unique:
            c[source+'|candidate|'+str(lost)] += 1
            candidates[key][umi] += 1
            return key
        return None

    with gzip.open(root/f'grna_barcodes/{a.library}_barcodes.tsv.gz','rt') as f:
        reader = csv.DictReader(f,delimiter='\t')
        for row in reader:
            stats['barcode_rows'] += 1
            if row['bc_wells'] not in good:
                continue
            stats['gex_good_rows'] += 1
            cell = prefix+row['bc_wells']
            seq = row['r1_seq']
            for match in stem_pattern.finditer(seq):
                for length in (20,21):
                    if match.start() >= length:
                        for gene in genes_by_seq.get(seq[match.start()-length:match.start()],()):
                            exclusions[cell,gene]['raw_normal_any_ibar_gRNA'] += 1
            obs = exact_observation(seq,structure['fixed_seq_1'],patterns)
            if obs:
                pos,spacer,ibar,ts,te,ss,ee = obs
                hq = min(row['r1_qual'][te:ss]) >= '?'
                ref = refs.get((pos,ibar))
                unique = True
                if ref and classify(spacer,ref['grna_seq'])[0] == 'suffix' and len(spacer)>=15 and hq:
                    state,hits,_ = scanner.scan(seq.encode())
                    unique = state == 'unique_full_structure'
                    stats['suffix_ambiguous_fuzzy_boundary'] += not unique
                key = record(cell,row['umi'],pos,spacer,ibar,'gRNA',hq,unique)
                if key:
                    candidate_ids[row['read_id']] = (key,row['umi'])
            if stats['barcode_rows'] % 2000000 == 0:
                print(json.dumps(dict(stats,elapsed=round(time.monotonic()-start_time))),flush=True)
            if a.max_reads and stats['barcode_rows'] >= a.max_reads:
                break
    gex_normal = defaultdict(Counter)
    gex_candidate = defaultdict(Counter)
    with gzip.open(root/f'gex_invalid_guides_20261023/full/{a.library}/gex_guide_evidence.tsv.gz','rt') as f:
        for row in csv.DictReader(f,delimiter='\t'):
            if row['gex_good_cell'] != '1':
                continue
            cell = prefix+row['bc_wells']
            for gene in genes_by_seq.get(row['spacer'],()):
                exclusions[cell,gene]['raw_normal_any_ibar_GEX'] += 1
            # The retained GEX table explicitly stores strict exact/Q30 status.
            if row['exact_anchors'] != '1':
                continue
            pos,spacer,ibar = row['position'],row['spacer'],row['ibar']
            key = record(cell,row['umi'],pos,spacer,ibar,'GEX',row['exact_anchors_q30']=='1')
            if key:
                gex_candidate[key][row['umi']] += 1
            ref = refs.get((pos,ibar))
            if ref and spacer == ref['grna_seq'] and row['exact_anchors_q30']=='1':
                gex_normal[cell,pos,ibar][row['umi']] += 1
    affected = set(candidates)
    production = defaultdict(Counter)
    overlap = defaultdict(Counter)
    production_identity = {(r['grna_name'],r['ibar_seq']): (r['position'],r['ibar_seq']) for r in refs.values()}
    conflicts = Counter()
    with gzip.open(root/f'grna_matches/{a.library}_grna_matches.tsv.gz','rt') as f:
        for row in csv.DictReader(f,delimiter='\t'):
            cell = prefix+row['bc_wells']
            if row['bc_wells'] not in good:
                continue
            exclusions[cell,row['target_gene']]['any_production_match'] += 1
            identity = production_identity.get((row['grna_name'],row.get('ibar_seq_corrected','')))
            key = (cell,*identity) if identity else None
            candidate = candidate_ids.get(row['read_id'])
            if key in affected:
                production[key][row['umi']] += 1
            if candidate:
                if candidate == (key,row['umi']):
                    overlap[key][row['umi']] += 1
                else:
                    conflicts[candidate[0]] += 1
    step4 = load_step4()
    cluster_map = step4._directional_umi_cluster_map
    units=[]
    molecules=[]
    for key,umis in evidence.items():
        cell,pos,ibar=key
        ref=refs[pos,ibar]
        counts=Counter()
        raw_counts={u:sum(n for label,n in c.items() if '|hq|' not in label and '|candidate|' not in label) for u,c in umis.items()}
        mapping=cluster_map(raw_counts,max_edits=1)
        clusters=defaultdict(Counter)
        for u,c in umis.items():
            clusters[mapping[u]].update(c)
            counts.update(c)
        unit=dict(bc_wells=cell,sublibrary=a.library,position=pos,ibar=ibar,pair_id=ref['pair_id'],
                  target_gene=ref['target_gene'],guide=ref['grna_name'],designed_spacer=ref['grna_seq'],
                  production_conflicting_candidate_reads=conflicts[key])
        for source in ('gRNA','GEX','union'):
            sources=('gRNA','GEX') if source=='union' else (source,)
            normal=sum(counts[s+'|normal'] for s in sources)
            abnormal=sum(n for label,n in counts.items() if any(label.startswith(s+'|') for s in sources)
                         and '|hq|' not in label and '|candidate|' not in label and not label.endswith('|normal'))
            unit[source+'_normal_reads']=normal
            unit[source+'_abnormal_reads']=abnormal
            unit[source+'_abnormal_fraction']=abnormal/(normal+abnormal) if normal+abnormal else -1
            unit[source+'_hq_normal_reads']=sum(counts[s+'|hq|normal'] for s in sources)
            unit[source+'_hq_abnormal_reads']=sum(n for label,n in counts.items() if any(label.startswith(s+'|hq|') for s in sources) and not label.endswith('|normal'))
            unit[source+'_suffix_reads']=sum(n for label,n in counts.items() if any(label.startswith(s+'|suffix_') for s in sources))
        for label in ('normal','abnormal','mixed','short_only','short_mixed_normal','candidate'):
            unit[label+'_clusters']=0
        unit['short_raw_umis']=sum(any('|suffix_' in x for x in c) for c in umis.values())
        unit['short_raw_umis_with_normal']=sum(any('|suffix_' in x for x in c) and any(x.endswith('|normal') and '|hq|' not in x for x in c) for c in umis.values())
        unit['hq_abnormal_clusters']=0
        unit['hq_candidate_clusters']=0
        unit['hq_other_abnormal_clusters']=0
        for rep,c in clusters.items():
            normal=sum(c[s+'|normal'] for s in ('gRNA','GEX'))
            short=sum(n for label,n in c.items() if '|suffix_' in label and '|hq|' not in label)
            abnormal=sum(n for label,n in c.items() if '|hq|' not in label and '|candidate|' not in label and not label.endswith('|normal'))
            cand=sum(n for label,n in c.items() if '|candidate|' in label)
            unit['normal_clusters']+=normal>0
            unit['abnormal_clusters']+=abnormal>0
            unit['mixed_clusters']+=normal>0 and abnormal>0
            unit['short_only_clusters']+=short>0 and normal==0
            unit['short_mixed_normal_clusters']+=short>0 and normal>0
            unit['candidate_clusters']+=cand>0
            hq_abnormal=sum(n for label,n in c.items() if '|hq|' in label and not label.endswith('|normal'))
            unit['hq_abnormal_clusters']+=hq_abnormal>0
            unit['hq_candidate_clusters']+=cand>0
            unit['hq_other_abnormal_clusters']+=hq_abnormal>0 and cand==0
            if short:
                molecules.append(dict(bc_wells=cell,position=pos,ibar=ibar,representative_umi=rep,
                    normal_reads=normal,abnormal_reads=abnormal,short_reads=short,candidate_reads=cand,evidence=json.dumps(dict(c),sort_keys=True)))
        if key in affected:
            for source_set in ('grna_only','union'):
                cand=Counter(candidates[key])
                if source_set=='grna_only':
                    cand.subtract(gex_candidate[key])
                gn=gex_normal[key] if source_set=='union' else Counter()
                union=Counter(production[key])+cand+gn
                union.subtract(overlap[key])
                union={u:n for u,n in union.items() if n>0}
                joint=defaultdict(Counter)
                for u,rep in cluster_map(union,max_edits=1).items():
                    joint[rep]['production']+=production[key][u]
                    joint[rep]['normal_gex']+=gn[u]
                    joint[rep]['candidate']+=max(0,cand[u])
                    for lost in range(1,7):
                        joint[rep]['loss_'+str(lost)]+=sum(umis.get(u,{}).get(s+'|candidate|'+str(lost),0) for s in (('gRNA',) if source_set=='grna_only' else ('gRNA','GEX')))
                unit[source_set+'_baseline_reconstructed']=len(set(cluster_map(production[key],max_edits=1).values()))
                unit[source_set+'_joint_umis']=len(joint)
                unit[source_set+'_production_containing']=sum(c['production']>0 for c in joint.values())
                unit[source_set+'_new_candidate_umis']=sum(c['candidate']>0 and not c['production'] and not c['normal_gex'] for c in joint.values())
                for lost in range(1,7):
                    unit[source_set+'_loss_'+str(lost)+'_exclusive']=sum(c['loss_'+str(lost)]>0 and not c['production'] and not c['normal_gex'] for c in joint.values())
                unit[source_set+'_candidate_mixed_normal']=sum(c['candidate']>0 and (c['production']>0 or c['normal_gex']>0) for c in joint.values())
                for tier,losses in [('loss1',(1,)),('loss2_3',(2,3)),('loss4_6',(4,5,6)),('retained18plus',tuple(i for i in range(1,7) if len(ref['grna_seq'])-i>=18)),('retained15_17',tuple(i for i in range(1,7) if 15<=len(ref['grna_seq'])-i<=17))]:
                    unit[source_set+'_'+tier+'_exclusive']=sum(any(c['loss_'+str(i)]>0 for i in losses) and not c['production'] and not c['normal_gex'] for c in joint.values())
        units.append(unit)
    pd.DataFrame(units).fillna(0).to_csv(out/'cell_ibar_units.csv.gz',index=False)
    pd.DataFrame(molecules).to_csv(out/'short_molecule_evidence.csv.gz',index=False)
    pd.DataFrame([dict(bc_wells=c,target_gene=g,**v) for (c,g),v in exclusions.items()]).fillna(0).to_csv(out/'normal_target_exclusions.csv.gz',index=False)
    pd.DataFrame([dict(source=s,position=p,spacer_length=l,form=f,bases_lost=d,q30=q,reads=n) for (s,p,l,f,d,q),n in profiles.items()]).to_csv(out/'read_profiles.csv',index=False)
    pd.DataFrame([dict(source=s,position=p,ibar=i,spacer=x,form=f,bases_lost=d,q30=q,reads=n) for (s,p,i,x,f,d,q),n in sequences.items()]).to_csv(out/'sequence_profiles.csv.gz',index=False)
    result=dict(library=a.library,stats=dict(stats),elapsed_seconds=time.monotonic()-start_time,
                candidate_reads=len(candidate_ids),candidate_units=len(affected),units=len(units),
                source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),max_reads=a.max_reads)
    (out/'summary.json').write_text(json.dumps(result,indent=2)+'\n')
    (out/'_SUCCESS').write_text('complete\n')
    print(json.dumps(result),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--config',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--library',required=True)
    p.add_argument('--max-reads',type=int,default=0)
    run(p.parse_args())
