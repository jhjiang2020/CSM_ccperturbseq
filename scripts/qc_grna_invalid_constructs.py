#!/usr/bin/env python3
"""Audit invalid-length guide molecules and hypothetical T5 construct rescue.

Production calls stay frozen. New support must have a unique exact reference
iBAR and form a UMI cluster without any production-matched read. Joint UMI
clustering prevents abnormal/valid read mixtures from being counted twice.
"""
import argparse
import csv
import gzip
import importlib.util
import json
import time
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd
import yaml

from qc_grna_spacer_lengths import StructureScanner


def _shared_module(name):
    """Import a shared pipeline module (DESIGN.md section 14, item 10)."""
    try:
        return importlib.import_module(f'scripts.{name}')
    except ModuleNotFoundError as error:
        if error.name not in ('scripts', f'scripts.{name}'):
            raise
        return importlib.import_module(name)


def umi_cluster_map(umi_counts, max_edits=1):
    """`{umi: parent}` of one group: the one shared guide UMI collapse.

    `guide_umi.umi_cluster_map` (B2C section 4.1): UMIs ranked by reads, ties
    by sequence; a parent absorbs lower-ranked UMIs within `max_edits`
    (`guide_assignment.max_umi_edits`) with parent >= 2 * child - 1.
    """
    return _shared_module('guide_umi').umi_cluster_map(umi_counts, max_edits)


def require_single_read_detection(cfg, script):
    """Stop unless `guide_assignment.min_reads_per_umi` is 1.

    These QCs rebuild Step 4's collapsed UMI count of each cell-guide group
    from Step 3 reads and compare it with the ledger's `umi_count`, which
    counts every collapsed UMI (B2C section 4.1). At 2 the detection count is
    `umi_count_r2` (clusters with at least two reads), which these QCs do not
    model, so a run with that setting is refused rather than compared with
    the wrong baseline.
    """
    min_reads = _shared_module('pipeline_config').guide_options(cfg)['min_reads_per_umi']
    if min_reads != 1:
        raise ValueError(
            f"{script} supports config key guide_assignment.min_reads_per_umi: 1 only "
            f"(got {min_reads}); at 2 Step 4 detects on umi_count_r2, which this QC "
            "does not rebuild")
    return min_reads


def library_cells(cfg, library, root, species='hg38'):
    """GEX cells of one sublibrary from the Step 1b per-sample cell metadata.

    Reads `gex_combined/<sample>/DGE_filtered/cell_metadata.csv` of every
    sample of the library (`pipeline_config.library_samples`, so a v3 layout
    with several samples per sublibrary works) and keeps the rows of this
    sublibrary: those whose key ends in `__s<k>`, with `k` the 1-based rank of
    the sublibrary among the config-ordered libraries that carry the sample
    (DESIGN.md section 7.6), and, when the column exists, whose `sublibrary`
    is the library. `species` (None for all) filters on the species column.
    Adds `base_barcode` (the three-well key) and `sample`.
    """
    pipeline_config = _shared_module('pipeline_config')
    names = pipeline_config.library_names(cfg)
    frames = []
    for sample in pipeline_config.library_samples(cfg, library):
        carriers = [name for name in names
                    if sample in pipeline_config.library_samples(cfg, name)]
        suffix = f'__s{carriers.index(library) + 1}'
        path = Path(root)/'gex_combined'/sample/'DGE_filtered/cell_metadata.csv'
        frame = pd.read_csv(path, dtype={'bc_wells': str, 'sublibrary': str, 'sample': str})
        keep = frame['bc_wells'].str.endswith(suffix)
        if 'sublibrary' in frame.columns:
            keep &= frame['sublibrary'].eq(library)
        if species is not None:
            keep &= frame['species'].eq(species)
        frame = frame[keep].copy()
        frame['base_barcode'] = frame['bc_wells'].str[:-len(suffix)]
        frame['sample'] = sample
        frames.append(frame)
    return pd.concat(frames, ignore_index=True)


def load_step4():
    path = Path(__file__).resolve().with_name('04_assign_grna_to_cells.py')
    spec = importlib.util.spec_from_file_location('step4_invalid_audit', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def morphology(observed, designed):
    start = observed.find(designed)
    if start >= 0:
        if observed.count(designed) > 1:
            return 'intact_duplicated'
        if start == 0:
            return 'intact_3prime_extension'
        if start + len(designed) == len(observed):
            return 'intact_5prime_extension'
        return 'intact_both_extensions'
    return 'truncated' if len(observed) < len(designed) else 'corrupted_or_other_spacer'


def collapse_evidence(invalid, valid, overlap, attrs, cluster_map=umi_cluster_map, max_edits=1, min_reads=1):
    union = {u: invalid[u]+valid[u]-overlap[u] for u in set(invalid)|set(valid)}
    union = {u: n for u,n in union.items() if n >= min_reads}
    mapping = cluster_map(union, max_edits=max_edits)
    clusters = defaultdict(lambda: dict(invalid_reads=0, valid_reads=0, hq_reads=0,
                                        intact_reads=0, intact_hq_reads=0, forms=Counter(), sequences=Counter()))
    for umi, representative in mapping.items():
        c = clusters[representative]
        c['invalid_reads'] += invalid[umi]
        c['valid_reads'] += valid[umi]
        if umi in attrs:
            a = attrs[umi]
            for field in ('hq_reads','intact_reads','intact_hq_reads'):
                c[field] += a[field]
            c['forms'].update(a['forms'])
            c['sequences'].update(a['sequences'])
    return clusters


def run(args):
    cfg = yaml.safe_load(args.config.read_text())
    min_reads = require_single_read_detection(cfg, 'qc_grna_invalid_constructs.py')
    root = Path(cfg['paths']['output_dir'])
    out = args.output / args.library
    out.mkdir(parents=True, exist_ok=False)
    libraries = {r['sublibrary_name']: (i,r) for i,r in enumerate(cfg['libraries'])}
    global_index, lib = libraries[args.library]
    metadata = library_cells(cfg, args.library, root)
    metadata['bc_wells'] = str(global_index)+'_'+metadata['base_barcode']
    good = set(metadata['base_barcode'])
    good_global = set(metadata['bc_wells'])
    assignments = pd.read_csv(root/'grna_assignment/grna_cell_assignment.csv').fillna('')
    assigned = set(assignments['bc_wells']) & good_global
    baseline = pd.read_csv(root/'grna_assignment/grna_umi_counts.csv.gz', keep_default_na=False)
    baseline = baseline[(baseline['sublibrary']==args.library)&baseline['bc_wells'].isin(good_global)]
    baseline_pairs = Counter()
    baseline_groups = Counter()
    baseline_genes = Counter()
    for row in baseline.to_dict('records'):
        if row.get('pair_id'):
            baseline_pairs[(row['bc_wells'],str(row['pair_id']))] += int(row['umi_count'])
        if row.get('ibar_seq_corrected') and str(row.get('position')) in ('1','1.0','2','2.0'):
            baseline_groups[(row['bc_wells'],str(int(float(row['position']))),row['ibar_seq_corrected'])] += int(row['umi_count'])
        baseline_genes[(row['bc_wells'],row['target_gene'])] += int(row['umi_count'])
    evidence_cells = set(baseline['bc_wells'])
    category = {base: ('assigned' if glob in assigned else 'subthreshold_evidence' if glob in evidence_cells else 'no_matched_evidence')
                for base,glob in zip(metadata['base_barcode'],metadata['bc_wells'])}
    reference = list(csv.DictReader(open(cfg['paths']['grna_reference'])))
    lookup = defaultdict(list)
    for row in reference:
        lookup[(row['position'],row['ibar_seq'])].append(row)
    lookup = {key: rows[0] for key,rows in lookup.items()
              if len({(r['grna_seq'],r['pair_id']) for r in rows})==1}
    scanner = StructureScanner(cfg['grna_structure'])
    stats = Counter()
    profiles = Counter()
    invalid = defaultdict(Counter)
    attrs = defaultdict(lambda: defaultdict(lambda: dict(hq_reads=0,intact_reads=0,intact_hq_reads=0,
                                                        forms=Counter(),sequences=Counter())))
    invalid_ids = set()
    started = time.monotonic()
    source = root/'grna_barcodes'/f'{args.library}_barcodes.tsv.gz'
    with gzip.open(source,'rt') as handle:
        reader = csv.DictReader(handle,delimiter='\t')
        for row in reader:
            stats['barcode_rows'] += 1
            base = row['bc_wells']
            if base not in good:
                continue
            stats['gex_good_rows'] += 1
            state, observations, _ = scanner.scan(row['r1_seq'].encode())
            stats[state] += 1
            if state != 'unique_full_structure':
                continue
            obs = observations[0]
            length = obs['spacer_length']
            hq = bool(obs['exact'] and min(row['r1_qual'][obs['tso_end']:obs['stem_start']]) >= '?')
            ref = lookup.get((obs['position'],obs['ibar']))
            profiles[(category[base],obs['position'],length,obs['exact'],int(hq),int(ref is not None))] += 1
            if length in scanner.expected:
                continue
            stats['invalid_length_reads_gex_good'] += 1
            if ref is None:
                stats['invalid_length_without_unique_exact_ibar'] += 1
                continue
            cell = str(global_index)+'_'+base
            key = (cell,obs['position'],obs['ibar'])
            umi = row['umi']
            invalid[key][umi] += 1
            invalid_ids.add(row['read_id'])
            a = attrs[key][umi]
            form = morphology(obs['spacer'],ref['grna_seq'])
            intact = form.startswith('intact_')
            a['hq_reads'] += hq
            a['intact_reads'] += intact
            a['intact_hq_reads'] += intact and hq
            a['forms'][form] += 1
            a['sequences'][obs['spacer']] += 1
            if stats['gex_good_rows'] % 1_000_000 == 0:
                print(json.dumps(dict(stats,elapsed_seconds=round(time.monotonic()-started))),flush=True)
    valid = defaultdict(Counter)
    overlap = defaultdict(Counter)
    match_path = root/'grna_matches'/f'{args.library}_grna_matches.tsv.gz'
    with gzip.open(match_path,'rt') as handle:
        reader = csv.DictReader(handle,delimiter='\t')
        match_columns = reader.fieldnames
        for row in reader:
            base = row['bc_wells']
            cell = str(global_index)+'_'+base
            ibar = row.get('ibar_seq_corrected','')
            if not ibar:
                continue
            position = row.get('position','')
            if position not in ('1','2'):
                position = row.get('variant','')
                position = {'A':'1','B':'2'}.get(position,position)
            key = (cell,position,ibar)
            if key not in invalid:
                continue
            valid[key][row['umi']] += 1
            overlap[key][row['umi']] += row['read_id'] in invalid_ids
    unit_rows = []
    molecule_rows = []
    new_support = defaultdict(Counter)
    threshold = cfg['guide_assignment']['min_umi_threshold']
    for key, umi_counts in invalid.items():
        cell,position,ibar = key
        ref = lookup[(position,ibar)]
        clusters = collapse_evidence(umi_counts,valid[key],overlap[key],attrs[key],
                                     umi_cluster_map,
                                     cfg['guide_assignment'].get('max_umi_edits',1),
                                     min_reads)
        counts = Counter()
        for representative,c in clusters.items():
            if not c['invalid_reads']:
                continue
            counts['invalid_containing_umi_clusters'] += 1
            if c['valid_reads']:
                counts['mixed_valid_invalid_clusters'] += 1
            else:
                counts['invalid_exclusive_umis'] += 1
                counts['invalid_exclusive_hq_umis'] += c['hq_reads']>0
                counts['intact_exclusive_umis'] += c['intact_reads']>0
                counts['intact_exclusive_hq_umis'] += c['intact_hq_reads']>0
                new_support[(cell,ref['pair_id'])]['production_structure'] += 1
                new_support[(cell,ref['pair_id'])]['exact_anchors_q30'] += c['hq_reads']>0
                new_support[(cell,ref['pair_id'])]['intact_hq'] += c['intact_hq_reads']>0
            sequence,sequence_reads = c['sequences'].most_common(1)[0]
            molecule_rows.append(dict(bc_wells=cell,sublibrary=args.library,position=position,ibar=ibar,
                                      pair_id=ref['pair_id'],guide=ref['grna_name'],target_gene=ref['target_gene'],
                                      representative_umi=representative,invalid_reads=c['invalid_reads'],
                                      valid_production_reads=c['valid_reads'],hq_reads=c['hq_reads'],
                                      intact_reads=c['intact_reads'],intact_hq_reads=c['intact_hq_reads'],
                                      major_spacer=sequence,major_spacer_length=len(sequence),
                                      major_form=morphology(sequence,ref['grna_seq']),
                                      forms=json.dumps(dict(c['forms']),sort_keys=True)))
        unit_rows.append(dict(bc_wells=cell,sublibrary=args.library,position=position,ibar=ibar,
                              pair_id=ref['pair_id'],guide=ref['grna_name'],target_gene=ref['target_gene'],
                              designed_spacer=ref['grna_seq'],production_umi_count=baseline_groups[key],
                              valid_target_gene_umis=baseline_genes[(cell,ref['target_gene'])],
                              invalid_read_count=sum(umi_counts.values()),**{k:counts[k] for k in [
                                  'invalid_containing_umi_clusters','mixed_valid_invalid_clusters',
                                  'invalid_exclusive_umis','invalid_exclusive_hq_umis',
                                  'intact_exclusive_umis','intact_exclusive_hq_umis']}))
    pd.DataFrame(unit_rows).to_csv(out/'invalid_unit_umis.csv.gz',index=False)
    pd.DataFrame(molecule_rows).to_csv(out/'invalid_molecule_evidence.csv.gz',index=False)
    pd.DataFrame([dict(sublibrary=args.library,production_status=s,position=p,spacer_length=n,
                       exact_anchors=e,exact_anchors_and_q30=q,unique_exact_ibar=b,reads=count)
                  for (s,p,n,e,q,b),count in profiles.items()]).to_csv(out/'length_profile.csv',index=False)
    calls = []
    for (cell,pair),support in new_support.items():
        base_valid = baseline_pairs[(cell,pair)]
        if cell in assigned:
            continue
        for policy in ('production_structure','exact_anchors_q30','intact_hq'):
            if base_valid+support[policy] >= threshold:
                calls.append(dict(bc_wells=cell,sublibrary=args.library,pair_id=pair,policy=policy,
                                  baseline_valid_umis=base_valid,invalid_exclusive_umis=support[policy],
                                  augmented_pair_umis=base_valid+support[policy],
                                  invalid_support_alone_passes=int(support[policy]>=threshold),
                                  baseline_category=category[cell.split('_',1)[1]]))
    columns=['bc_wells','sublibrary','pair_id','policy','baseline_valid_umis','invalid_exclusive_umis',
             'augmented_pair_umis','invalid_support_alone_passes','baseline_category']
    pd.DataFrame(calls,columns=columns).to_csv(out/'rescue_pair_calls.csv',index=False)
    metadata['baseline_assigned'] = metadata['bc_wells'].isin(assigned)
    metadata['baseline_category'] = metadata['base_barcode'].map(category)
    metadata.to_csv(out/'cell_metadata.csv.gz',index=False)
    summary=dict(library=args.library,gex_good_cells=len(good),baseline_assigned=len(assigned),
                 baseline_unassigned=len(good)-len(assigned),baseline_categories=dict(Counter(category.values())),
                 threshold=threshold,stats=dict(stats),invalid_groups=len(invalid),
                 rescue_cells={p:len({r['bc_wells'] for r in calls if r['policy']==p})
                               for p in ('production_structure','exact_anchors_q30','intact_hq')},
                 match_columns=match_columns,elapsed_seconds=round(time.monotonic()-started,2))
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    (out/'_SUCCESS').write_text('complete\n')
    print(json.dumps(summary),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--config',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--library',required=True)
    run(p.parse_args())
