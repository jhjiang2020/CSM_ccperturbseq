#!/usr/bin/env python3
"""Joint raw-UMI audit of abnormal guides from dedicated gRNA and GEX reads.

This diagnostic preserves production files. It recomputes directional UMI
clusters in affected guide units and compares dedicated-only, added normal GEX,
and added normal plus invalid-length GEX evidence. Inferred partners are an
explicit rescue pool in addition to unassigned cells.
"""
import argparse
import csv
import gzip
import json
import time
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd
import yaml
from qc_grna_invalid_constructs import load_step4, morphology
from qc_grna_spacer_lengths import StructureScanner

POLICIES=('production_structure','exact_anchors_q30','intact_hq')
VARIANTS=('grna_only','plus_gex_normal','plus_gex_all','plus_gex_exact_barcodes')


def new_attrs():
    return dict(hq_reads=0,intact_reads=0,intact_hq_reads=0,long_hq_reads=0,long_intact_hq_reads=0,ambiguous_identity_reads=0,
                forms=Counter(),sequences=Counter(),sources=Counter())


def add_invalid(counter, attributes, umi, spacer, designed, hq, source):
    counter[umi]+=1
    a=attributes[umi]; intact=morphology(spacer,designed).startswith('intact_')
    a['hq_reads']+=hq; a['intact_reads']+=intact; a['intact_hq_reads']+=hq and intact
    a['long_hq_reads']+=hq and len(spacer)>=25
    a['long_intact_hq_reads']+=hq and intact and len(spacer)>=25
    a['forms'][morphology(spacer,designed)]+=1; a['sequences'][spacer]+=1
    a['sources'][source]+=1


def joint_clusters(invalid, valid, overlap, gex_normal, gex_invalid, attrs, gex_attrs, cluster_map, max_edits=1,min_reads=1):
    counts=Counter(invalid)+Counter(valid)+Counter(gex_normal)+Counter(gex_invalid)
    counts.subtract(overlap)
    counts={u:n for u,n in counts.items() if n>=min_reads}
    mapping=cluster_map(counts,max_edits=max_edits)
    clusters=defaultdict(lambda:dict(baseline_reads=0,gex_normal_reads=0,invalid_reads=0,
                                   gex_invalid_reads=0,**new_attrs()))
    for umi, representative in mapping.items():
        c=clusters[representative]
        c['baseline_reads']+=valid[umi]; c['gex_normal_reads']+=gex_normal[umi]
        c['invalid_reads']+=invalid[umi]+gex_invalid[umi]; c['gex_invalid_reads']+=gex_invalid[umi]
        for source_attrs in (attrs,gex_attrs):
            a=source_attrs.get(umi)
            if a:
                for field in ('hq_reads','intact_reads','intact_hq_reads','long_hq_reads','long_intact_hq_reads','ambiguous_identity_reads'): c[field]+=a[field]
                for field in ('forms','sequences','sources'): c[field].update(a[field])
    return clusters


def run(a):
    cfg=yaml.safe_load(a.config.read_text()); root=Path(cfg['paths']['output_dir'])
    out=a.output/a.library; out.mkdir(parents=True,exist_ok=False)
    libraries={r['sublibrary_name']:(i,r) for i,r in enumerate(cfg['libraries'])}
    index,lib=libraries[a.library]; prefix=str(index)+'_'
    order=[r['sublibrary_name'] for r in cfg['libraries'] if r['sample_name']==lib['sample_name']]
    suffix='__s'+str(order.index(a.library)+1)
    metadata=pd.read_csv(root/'gex_combined'/lib['sample_name']/'DGE_filtered/cell_metadata.csv')
    metadata=metadata[metadata['bc_wells'].str.endswith(suffix)&metadata['species'].eq('hg38')].copy()
    metadata['base_barcode']=metadata['bc_wells'].str[:-len(suffix)]
    metadata['bc_wells']=prefix+metadata['base_barcode']; good=set(metadata['base_barcode'])
    assignments=pd.read_csv(root/'grna_assignment/grna_cell_assignment.csv',keep_default_na=False)
    assignments=assignments[assignments['bc_wells'].isin(metadata['bc_wells'])]
    assigned=set(assignments['bc_wells'])
    assigned_pairs=set(zip(assignments['bc_wells'],assignments['pair_id'].astype(str)))
    inferred=assignments[assignments['detection_status'].eq('inferred')]
    inferred_cells=set(inferred['bc_wells'])
    inferred_map={}
    for r in inferred.to_dict('records'):
        missing='1' if float(r['pos1_umi'])==0 else '2'
        inferred_map[(r['bc_wells'],str(r['pair_id']),missing)]=r
    baseline=pd.read_csv(root/'grna_assignment/grna_umi_counts.csv.gz',keep_default_na=False)
    baseline=baseline[baseline['sublibrary'].eq(a.library)&baseline['bc_wells'].isin(metadata['bc_wells'])]
    base_units=Counter();base_pairs=Counter();base_genes=Counter()
    for r in baseline.to_dict('records'):
        if not r['pair_id']:continue
        base_pairs[(r['bc_wells'],str(r['pair_id']))]+=int(r['umi_count'])
        base_genes[(r['bc_wells'],r['target_gene'])]+=int(r['umi_count'])
        if r['ibar_seq_corrected'] and str(r['position']) in ('1','1.0','2','2.0'):
            base_units[(r['bc_wells'],str(int(float(r['position']))),r['ibar_seq_corrected'])]+=int(r['umi_count'])
    evidence=set(baseline['bc_wells'])
    category={c:'inferred_partner' if c in inferred_cells else 'assigned_complete' if c in assigned
              else 'subthreshold_evidence' if c in evidence else 'no_matched_evidence' for c in metadata['bc_wells']}
    refs=defaultdict(list)
    with open(cfg['paths']['grna_reference']) as handle:
        for r in csv.DictReader(handle):refs[(r['position'],r['ibar_seq'])].append(r)
    refs={k:rs[0] for k,rs in refs.items() if len({(r['grna_seq'],r['pair_id']) for r in rs})==1}
    production_reference={(r['grna_name'],r['ibar_seq']):r for r in refs.values()}
    scanner=StructureScanner(cfg['grna_structure']);stats=Counter();started=time.monotonic()
    invalid=defaultdict(Counter);attrs=defaultdict(lambda:defaultdict(new_attrs));invalid_ids={}
    gnormal=defaultdict(Counter);ginvalid=defaultdict(Counter);gattrs=defaultdict(lambda:defaultdict(new_attrs))
    exact_normal=defaultdict(Counter);exact_invalid=defaultdict(Counter);exact_attrs=defaultdict(lambda:defaultdict(new_attrs))
    if a.gex_root:
        gp=a.gex_root/a.library
        if not (gp/'_SUCCESS').exists():raise RuntimeError(f'Incomplete GEX scan: {a.library}')
        with gzip.open(gp/'gex_guide_evidence.tsv.gz','rt') as h:
            for r in csv.DictReader(h,delimiter='\t'):
                if r['gex_good_cell']!='1' or not r['pair_id']:continue
                key=(prefix+r['bc_wells'],r['position'],r['ibar']);ref=refs.get(key[1:])
                if ref is None:continue
                if r['invalid_spacer_length']=='1':
                    add_invalid(ginvalid[key],gattrs[key],r['umi'],r['spacer'],ref['grna_seq'],r['exact_anchors_q30']=='1','GEX')
                    if r['barcode_max_distance']=='0':
                        add_invalid(exact_invalid[key],exact_attrs[key],r['umi'],r['spacer'],ref['grna_seq'],r['exact_anchors_q30']=='1','GEX')
                elif r['exact_reference_guide']=='1':
                    gnormal[key][r['umi']]+=1
                    if r['barcode_max_distance']=='0':exact_normal[key][r['umi']]+=1
    with gzip.open(root/'grna_barcodes'/f'{a.library}_barcodes.tsv.gz','rt') as h:
        for r in csv.DictReader(h,delimiter='\t'):
            stats['grna_barcode_rows']+=1
            if r['bc_wells'] not in good:continue
            state,hits,_=scanner.scan(r['r1_seq'].encode())
            if state!='unique_full_structure':continue
            o=hits[0]
            if o['spacer_length'] in scanner.expected:continue
            key=(prefix+r['bc_wells'],o['position'],o['ibar']);ref=refs.get(key[1:])
            if ref is None:continue
            hq=bool(o['exact'] and min(r['r1_qual'][o['tso_end']:o['stem_start']])>='?')
            add_invalid(invalid[key],attrs[key],r['umi'],o['spacer'],ref['grna_seq'],hq,'gRNA')
            invalid_ids[r['read_id']]=(key,r['umi']);stats['grna_invalid_known_ibar_reads']+=1
    affected=set(invalid)|set(gnormal)|set(ginvalid)
    valid=defaultdict(Counter);overlap=defaultdict(Counter)
    with gzip.open(root/'grna_matches'/f'{a.library}_grna_matches.tsv.gz','rt') as h:
        for r in csv.DictReader(h,delimiter='\t'):
            ibar=r.get('ibar_seq_corrected','')
            production_ref=production_reference.get((r['grna_name'],ibar))
            key=(prefix+r['bc_wells'],production_ref['position'],ibar) if production_ref else None
            invalid_identity=invalid_ids.get(r['read_id'])
            if invalid_identity and invalid_identity!=(key,r['umi']):
                invalid_key,invalid_umi=invalid_identity
                attrs[invalid_key][invalid_umi]['ambiguous_identity_reads']+=1
                stats['cross_unit_production_identity_reads']+=1
            if production_ref is None:
                stats['step3_reads_without_concordant_design_identity']+=1
                continue
            if key not in affected:continue
            valid[key][r['umi']]+=1
            overlap[key][r['umi']]+=invalid_identity==(key,r['umi'])
    step4=load_step4();unit_rows=[];calls=[];partner_rows=[];molecules=[];additional_pairs=[]
    reconstruction=[]
    for key in sorted(affected):
        raw={u:n for u,n in valid[key].items() if n>=cfg['guide_assignment'].get('min_reads_per_umi',1)}
        n=len(set(step4._directional_umi_cluster_map(raw,max_edits=cfg['guide_assignment'].get('max_umi_edits',1)).values()))
        if n!=base_units[key]:
            reconstruction.append(dict(bc_wells=key[0],position=key[1],ibar=key[2],
                production_umis=base_units[key],reconstructed_umis=n))
    pd.DataFrame(reconstruction,columns=['bc_wells','position','ibar','production_umis','reconstructed_umis']).to_csv(out/'baseline_reconstruction_differences.csv',index=False)
    threshold=cfg['guide_assignment']['min_umi_threshold']
    for variant in VARIANTS if a.gex_root else ('grna_only',):
        canon_pairs=Counter(base_pairs);canon_genes=Counter(base_genes);units=[]
        supports=defaultdict(Counter)
        for key in sorted(affected):
            cell,pos,ibar=key;ref=refs[(pos,ibar)];pair=ref['pair_id']
            gn=gnormal[key] if variant in ('plus_gex_normal','plus_gex_all') else exact_normal[key] if variant=='plus_gex_exact_barcodes' else Counter()
            gi=ginvalid[key] if variant=='plus_gex_all' else exact_invalid[key] if variant=='plus_gex_exact_barcodes' else Counter()
            ga=gattrs[key] if variant=='plus_gex_all' else exact_attrs[key] if variant=='plus_gex_exact_barcodes' else {}
            clusters=joint_clusters(invalid[key],valid[key],overlap[key],gn,gi,attrs[key],ga,
                    step4._directional_umi_cluster_map,cfg['guide_assignment'].get('max_umi_edits',1),
                    cfg['guide_assignment'].get('min_reads_per_umi',1))
            counts=Counter()
            for representative,c in clusters.items():
                canonical=bool(c['baseline_reads'] or c['gex_normal_reads'])
                counts['canonical_umis']+=canonical
                counts['baseline_containing_clusters']+=c['baseline_reads']>0
                counts['gex_normal_new_clusters']+=bool(c['gex_normal_reads'] and not c['baseline_reads'])
                if not c['invalid_reads']:continue
                counts['invalid_containing_umi_clusters']+=1
                counts['mixed_valid_invalid_clusters']+=canonical
                counts['ambiguous_identity_clusters']+=c['ambiguous_identity_reads']>0
                if not canonical and not c['ambiguous_identity_reads']:
                    counts['invalid_exclusive_umis']+=1
                    counts['invalid_exclusive_hq_umis']+=c['hq_reads']>0
                    counts['intact_exclusive_umis']+=c['intact_reads']>0
                    counts['intact_exclusive_hq_umis']+=c['intact_hq_reads']>0
                    counts['long_exclusive_hq_umis']+=c['long_hq_reads']>0
                    counts['long_intact_exclusive_hq_umis']+=c['long_intact_hq_reads']>0
                    counts['gex_invalid_new_clusters']+=c['gex_invalid_reads']>0
                    supports[(cell,pair)]['production_structure']+=1
                    supports[(cell,pair)]['exact_anchors_q30']+=c['hq_reads']>0
                    supports[(cell,pair)]['intact_hq']+=c['intact_hq_reads']>0
                if variant in ('grna_only','plus_gex_all'):
                    seq=c['sequences'].most_common(1)[0][0]
                    molecules.append(dict(variant=variant,bc_wells=cell,sublibrary=a.library,position=pos,ibar=ibar,
                        pair_id=pair,guide=ref['grna_name'],target_gene=ref['target_gene'],representative_umi=representative,
                        canonical_guide_reads=c['baseline_reads']+c['gex_normal_reads'],invalid_reads=c['invalid_reads'],
                        ambiguous_production_identity_reads=c['ambiguous_identity_reads'],
                        gex_invalid_reads=c['gex_invalid_reads'],hq_reads=c['hq_reads'],intact_hq_reads=c['intact_hq_reads'],
                        long_hq_reads=c['long_hq_reads'],long_intact_hq_reads=c['long_intact_hq_reads'],
                        major_spacer=seq,major_spacer_length=len(seq),major_form=morphology(seq,ref['grna_seq']),
                        forms=json.dumps(dict(c['forms']),sort_keys=True),sources=json.dumps(dict(c['sources']),sort_keys=True)))
            delta=counts['canonical_umis']-base_units[key]
            canon_pairs[(cell,pair)]+=delta;canon_genes[(cell,ref['target_gene'])]+=delta
            units.append(dict(variant=variant,bc_wells=cell,sublibrary=a.library,position=pos,ibar=ibar,pair_id=pair,
                guide=ref['grna_name'],target_gene=ref['target_gene'],designed_spacer=ref['grna_seq'],
                baseline_category=category[cell],original_production_umi_count=base_units[key],
                production_umi_count=counts['canonical_umis'],
                invalid_read_count=sum(invalid[key].values())+sum(gi.values()),
                gex_invalid_read_count=sum(gi.values()),**{k:counts[k] for k in (
                'canonical_umis','baseline_containing_clusters','gex_normal_new_clusters','gex_invalid_new_clusters',
                'invalid_containing_umi_clusters','mixed_valid_invalid_clusters','invalid_exclusive_umis',
                'invalid_exclusive_hq_umis','intact_exclusive_umis','intact_exclusive_hq_umis',
                'long_exclusive_hq_umis','long_intact_exclusive_hq_umis')}))
            units[-1]['ambiguous_identity_clusters']=counts['ambiguous_identity_clusters']
        for r in units:
            cell=r['bc_wells'];pair=r['pair_id'];pos=r['position']
            r['valid_target_gene_umis']=canon_genes[(cell,r['target_gene'])]
            if (cell,pair,pos) in inferred_map:
                original=inferred_map[(cell,pair,pos)]
                partner_rows.append(dict(r,baseline_combo_type=original['combo_type'],
                    baseline_pair_umis=base_pairs[(cell,pair)],canonical_pair_umis=canon_pairs[(cell,pair)],
                    missing_position=pos,normal_partner_detected=int(r['canonical_umis']>=1),
                    invalid_partner_detected=int(r['invalid_exclusive_umis']>=1),
                    hq_invalid_partner_detected=int(r['invalid_exclusive_hq_umis']>=1),
                    intact_hq_partner_detected=int(r['intact_exclusive_hq_umis']>=1)))
        unit_rows.extend(units)
        for cell,pair in set(canon_pairs)|set(supports):
            for policy in POLICIES:
                n=supports[(cell,pair)][policy];canonical=canon_pairs[(cell,pair)]
                if canonical+n>=threshold:
                    row=dict(variant=variant,bc_wells=cell,sublibrary=a.library,pair_id=pair,policy=policy,
                        baseline_valid_umis=base_pairs[(cell,pair)],canonical_umis=canonical,invalid_exclusive_umis=n,
                        augmented_pair_umis=canonical+n,invalid_support_alone_passes=int(n>=threshold),
                        invalid_required_to_pass=int(canonical<threshold),baseline_category=category[cell])
                    if cell not in assigned:calls.append(row)
                    elif (cell,pair) not in assigned_pairs:additional_pairs.append(row)
    pd.DataFrame(unit_rows).to_csv(out/'invalid_unit_umis.csv.gz',index=False)
    pd.DataFrame(molecules).to_csv(out/'invalid_molecule_evidence.csv.gz',index=False)
    pd.DataFrame(calls).to_csv(out/'rescue_pair_calls.csv',index=False)
    pd.DataFrame(additional_pairs,columns=list(calls[0]) if calls else []).to_csv(out/'assigned_additional_pair_calls.csv',index=False)
    pd.DataFrame(partner_rows).to_csv(out/'inferred_partner_calls.csv.gz',index=False)
    metadata['baseline_assigned']=metadata['bc_wells'].isin(assigned)
    metadata['baseline_category']=metadata['bc_wells'].map(category)
    metadata.to_csv(out/'cell_metadata.csv.gz',index=False)
    summary=dict(library=a.library,gex_good_cells=len(metadata),baseline_assigned=len(assigned),
        baseline_unassigned=len(metadata)-len(assigned),baseline_inferred_cells=len(inferred_cells),
        baseline_inferred_singlets=inferred.loc[inferred['combo_type'].eq('singlet'),'bc_wells'].nunique(),
        baseline_inferred_pair_assignments=len(inferred),stats=dict(stats),affected_units=len(affected),
        baseline_reconstruction_differences=len(reconstruction),
        threshold=threshold,elapsed_seconds=round(time.monotonic()-started,2))
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    (out/'_SUCCESS').write_text('complete\n');print(json.dumps(summary),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--config',type=Path,required=True)
    p.add_argument('--library',required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--gex-root',type=Path)
    run(p.parse_args())
