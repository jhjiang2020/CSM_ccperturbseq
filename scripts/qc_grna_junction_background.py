#!/usr/bin/env python3
"""Count intact forms of candidate iBAR-defined constructs and target-cell guides."""
import argparse
import csv
import gzip
import json
from collections import Counter, defaultdict
from pathlib import Path

import yaml


def write_rows(path, rows):
    if not rows:
        path.write_text('no_candidates\n')
        return
    with path.open('w') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, required=True)
    parser.add_argument('--run', type=Path, required=True)
    parser.add_argument('--library', required=True)
    args = parser.parse_args()
    cfg = yaml.safe_load(args.config.read_text())
    root = args.run / args.library
    if not (root / '_JUNCTION_SUCCESS').exists():
        raise RuntimeError('Focused junction pass not complete')
    candidates = list(csv.DictReader((root / 'spacer_stem_spacer_candidates.csv').open()))
    molecules = list(csv.DictReader((root / 'spacer_stem_spacer_molecules.csv').open()))
    candidates = [r for r in candidates if 'spacer' in r]
    molecules = [r for r in molecules if 'bc_wells' in r]
    target_cells = {r['bc_wells'] for r in molecules}
    targets = {(r['position'], r['ibar']) for r in candidates}
    reference = list(csv.DictReader(open(cfg['paths']['grna_reference'])))
    by_tuple = defaultdict(list)
    for row in reference:
        by_tuple[(row['position'], row['grna_seq'], row['ibar_seq'])].append(row)
    structure = cfg['grna_structure']
    motifs = []
    for position, ibar in targets:
        for row in reference:
            if (row['position'], row['ibar_seq']) != (position, ibar):
                continue
            stem = structure['fixed_seq_2' if position == '1' else 'fixed_seq_3']
            tracr = structure['fixed_seq_4' if position == '1' else 'fixed_seq_5']
            motifs.append((position, ibar, row['grna_seq'],
                           structure['fixed_seq_1'] + row['grna_seq'] + stem + ibar + tracr))
    normal = defaultdict(lambda: dict(reads=0, molecules=set(), cells=set(), affected_molecules=set(), affected_cells=set()))
    cell_guides = defaultdict(lambda: dict(reads=0, umis=set()))
    cell_abnormal = defaultdict(Counter)
    if targets:
        from qc_grna_spacer_lengths import StructureScanner
        scanner = StructureScanner(structure)
        barcode_path = Path(cfg['paths']['output_dir']) / 'grna_barcodes' / f'{args.library}_barcodes.tsv.gz'
        with gzip.open(barcode_path, 'rt') as handle:
            for row in csv.DictReader(handle, delimiter='\t'):
                seq, qual = row['r1_seq'], row['r1_qual']
                cell, umi = row['bc_wells'], row['umi']
                for position, ibar, guide, motif in motifs:
                    start = seq.find(motif)
                    if 0 <= start <= 20 and min(qual[start+30:start+30+len(guide)]) >= '?':
                        key = (position, ibar, guide)
                        stats = normal[key]
                        stats['reads'] += 1
                        stats['molecules'].add((cell, umi))
                        stats['cells'].add(cell)
                        if cell in target_cells:
                            stats['affected_molecules'].add((cell, umi))
                            stats['affected_cells'].add(cell)
                if cell not in target_cells:
                    continue
                state, observations, _ = scanner.scan(seq.encode())
                if state != 'unique_full_structure':
                    continue
                obs = observations[0]
                if not obs['exact'] or min(qual[obs['tso_end']:obs['stem_start']]) < '?':
                    continue
                if obs['spacer_length'] not in scanner.expected:
                    cell_abnormal[(cell, obs['position'], obs['ibar'])][obs['spacer']] += 1
                    continue
                key = (cell, obs['position'], obs['spacer'], obs['ibar'])
                stats = cell_guides[key]
                stats['reads'] += 1
                stats['umis'].add(umi)
    backgrounds = []
    for position, ibar in sorted(targets):
        for row in reference:
            if (row['position'], row['ibar_seq']) != (position, ibar):
                continue
            stats = normal[(position, ibar, row['grna_seq'])]
            backgrounds.append(dict(library=args.library, position=position, ibar=ibar,
                                    guide=row['grna_name'], pair_id=row['pair_id'],
                                    intact_exact_q30_reads=stats['reads'],
                                    intact_barcode_raw_umis=len(stats['molecules']),
                                    intact_barcodes=len(stats['cells']),
                                    intact_umis_in_any_affected_cell=len(stats['affected_molecules']),
                                    affected_cells_with_intact_form=';'.join(sorted(stats['affected_cells']))))
    write_rows(root / 'junction_construct_background.csv', backgrounds)
    guide_rows = []
    for (cell, position, guide, ibar), stats in cell_guides.items():
        refs = by_tuple[(position, guide, ibar)]
        guide_rows.append(dict(library=args.library, bc_wells=cell, position=position,
                               spacer=guide, ibar=ibar, exact_q30_reads=stats['reads'],
                               raw_umis=len(stats['umis']), guide_names=';'.join(sorted({r['grna_name'] for r in refs})),
                               pair_ids=';'.join(sorted({r['pair_id'] for r in refs}))))
    guide_rows.sort(key=lambda r: (r['bc_wells'], -r['raw_umis']))
    write_rows(root / 'junction_affected_cell_guides.csv', guide_rows)
    abnormal_rows = []
    for (cell, position, ibar), spacers in cell_abnormal.items():
        for spacer, count in spacers.items():
            abnormal_rows.append(dict(library=args.library, bc_wells=cell, position=position,
                                      ibar=ibar, spacer=spacer, length=len(spacer), exact_q30_reads=count))
    write_rows(root / 'junction_affected_cell_abnormal.csv', abnormal_rows)
    (root / '_BACKGROUND_SUCCESS').write_text('complete\n')
    print(json.dumps(backgrounds), flush=True)


if __name__ == '__main__':
    main()
