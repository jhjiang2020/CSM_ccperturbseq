#!/usr/bin/env python3
"""Jointly count validated dedicated recovery and archived GEX guide evidence.

This bounded refresh does not rerun GEX alignment or change expression counts.
The GEX archive is structurally selected; it is not a full Step-1c rerun.
"""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path

import pandas as pd
import yaml

try:
    from scripts.benchmark_grna_recovery import load, worker_config
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.benchmark_grna_recovery"):
        raise
    from benchmark_grna_recovery import load, worker_config
try:
    from scripts.grna_recovery import recovery_contract, settings
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.grna_recovery"):
        raise
    from grna_recovery import recovery_contract, settings
try:
    import scripts.relaxed_structure as relaxed_structure
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.relaxed_structure"):
        raise
    import relaxed_structure


def run(library, base, out):
    root = Path(__file__).resolve().parents[1]
    base, out = root/base, root/out/library
    out.mkdir(parents=True, exist_ok=False)
    cfg = yaml.safe_load((base/'config.yaml').read_text())
    step3 = load(root/'scripts/03_match_grna_ibar.py', 'refresh_step3')
    step4 = load(root/'scripts/04_assign_grna_to_cells.py', 'refresh_step4')
    # The reference is read as Steps 3 and 4 read it (`#` comments, a guide
    # named NA stays a name); the legacy assignment needs numeric positions.
    ref = step4.read_reference(cfg['paths']['grna_reference'])
    policy = relaxed_structure.load(cfg, ref)
    step1c = load(root/'scripts/01c_process_gex_grna.py', 'refresh_step1c')
    wc = worker_config(cfg, ref)
    relaxed_structure.apply_worker(wc, policy['design_contract'])
    wc.update(recovery_contract=recovery_contract(ref, cfg, policy['design_contract']),
              recovery_options=settings(cfg), recovery_policy=policy)
    step3._init_worker(wc)
    source = root/f'output/gex_invalid_guides_20261023/full/{library}/gex_guide_evidence.tsv.gz'
    good_path = root/f'output/grna_gex_invalid_union_20261023_v3/{library}/cell_metadata.csv.gz'
    good = set(pd.read_csv(good_path).base_barcode)
    rows = []
    with gzip.open(source, 'rt') as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            if row['bc_wells'] in good:
                rows.append(tuple(row[k] for k in ['read_id','bc_wells','bc_bci','umi','r1_seq','r1_qual']))
    matched, _, metrics = step3._process_rows(rows)
    gex = out/f'{library}_grna_matches.tsv.gz'
    with gzip.open(gex, 'wt') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(step3.OUTPUT_COLS + relaxed_structure.COLUMNS)
        writer.writerows(matched)
    _, _, strict = step1c.install_strict_match_product(gex, cfg, library)
    tech = base/'technical'/library
    assert (tech/'_SUCCESS').is_file(), 'Dedicated benchmark is incomplete'
    paths = [('baseline', tech/'baseline_matches.tsv.gz'),
             ('recovery', tech/'compact_delta.tsv.gz'), ('gex', gex)]
    cols = step4._determine_group_cols(paths[0][1], True)
    index = [v['sublibrary_name'] for v in cfg['libraries']].index(library)
    ga = cfg['guide_assignment']
    counts, stats = step4.stream_library_umi_dedup_sources(
        paths, library, cfg['libraries'][index].get('sample_name', ''), index, cols,
        ga.get('max_umi_edits',1), ga.get('min_reads_per_umi',1),
        require_resolved_ibar_sources={'gex'})
    available = [c for c in ['grna_name','pair_id','position','target_combo','target_version','gi_pair','gi_version'] if c in ref]
    annotation_ref = step4.read_reference(
        cfg['paths']['grna_reference'], numeric_position=True,
        dual_mode=bool(ga.get('dual_guide_counting_mode', False)))
    counts, calls = step4._annotate_and_assign(counts, annotation_ref, available, cols, ga)
    counts.to_csv(out/'combined_umi_counts.csv.gz', index=False)
    calls.to_csv(out/'combined_assignments.csv.gz', index=False)
    summaries = []
    pairs = {}
    for name, frame in [('baseline',pd.read_csv(tech/'baseline_assignments.csv.gz')),
                        ('recovered_dedicated',pd.read_csv(tech/'auto_assignments.csv.gz')),
                        ('combined', calls)]:
        pairs[name] = set(zip(frame.bc_wells, frame.pair_id))
        cells = frame.drop_duplicates('bc_wells')
        summaries.append(dict(library=library, revision=name, assigned_cells=len(cells),
                              cell_pairs=len(pairs[name]), complete_pairs=int((frame.detection_status=='complete').sum()),
                              singlets=int((cells.combo_type=='singlet').sum()),
                              multiplets=int((cells.combo_type=='multiplet').sum())))
    pd.DataFrame(summaries).to_csv(out/'summary.csv',index=False)
    changes=[]
    for name in ['baseline','recovered_dedicated']:
        changes.append(dict(reference=name, added_pairs=len(pairs['combined']-pairs[name]),
                            lost_pairs=len(pairs[name]-pairs['combined'])))
    sources=[Path(__file__),root/'scripts/03_match_grna_ibar.py',root/'scripts/04_assign_grna_to_cells.py',
             root/'scripts/01c_process_gex_grna.py',root/'scripts/relaxed_structure.py']
    manifest=dict(library=library, policy_fingerprint=policy['fingerprint'],
                  scope='validated dedicated recovery plus barcode-valid structurally selected GEX archive; not all raw GEX reads',
                  expression_changed=False, production_outputs_modified=False,
                  gex_good_archived_reads=len(rows), matcher_metrics=metrics, strict_filter=strict,
                  counting_stats=stats, assignment_changes=changes,
                  input_files=[dict(path=str(p.relative_to(root)),size=p.stat().st_size,mtime=p.stat().st_mtime)
                               for p in [source,good_path,*[p for _,p in paths[:2]],base/'config.yaml']],
                  code_sha256={str(p.relative_to(root)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sources})
    (out/'manifest.json').write_text(json.dumps(manifest,indent=2,default=str)+'\n')
    (out/'_SUCCESS').write_text('complete\n')
    print(pd.DataFrame(summaries).to_string(index=False),flush=True)


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--library',required=True,choices=['C1','C2','T1','T2'])
    parser.add_argument('--base',default='output/grna_spacer_scan_20261023/fiveprime_20261104/v2_1/shared_structure_20261104')
    parser.add_argument('--out',default='output/grna_spacer_scan_20261023/fiveprime_20261104/v2_1/merged_pilot_20261116')
    args=parser.parse_args(); run(args.library,Path(args.base),Path(args.out))
