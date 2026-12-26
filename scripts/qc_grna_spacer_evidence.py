#!/usr/bin/env python3
"""Annotate long-spacer scan hits and join recorded Step 2 barcode/UMI evidence."""
from __future__ import annotations

import argparse
import csv
import gzip
import json
from collections import Counter, defaultdict
from pathlib import Path

import yaml


def annotate(spacer, ibar, position, reference, designs):
    suffixes = [row for row in reference if row['position'] == position
                and len(row['grna_seq']) < len(spacer) and spacer.endswith(row['grna_seq'])]
    if not suffixes:
        return dict(classification='no_exact_reference_suffix', reference_spacer='',
                    guide_names='', extension='', extension_length='',
                    ibar_compatible=0, designed_upstream_match=0,
                    embedded_other_guides=';'.join(sorted({r['grna_name'] for r in reference
                                                         if r['grna_seq'] in spacer})))
    longest = max(len(row['grna_seq']) for row in suffixes)
    suffixes = [row for row in suffixes if len(row['grna_seq']) == longest]
    extension = spacer[:-longest]
    compatible = [row for row in suffixes if row['ibar_seq'] == ibar]
    designed_match = False
    for row in compatible:
        design = designs[int(row['design_row_index'])]
        guide = design[f'spacer_{position}']
        # Match full observed spacer immediately before its own designed scaffold.
        stem = 'GTTTGAGAGCTAAGCAGGA' if position == '1' else 'GTTTCAGAGCTATGCTGGA'
        needle = guide + stem + ibar
        start = design['oligo'].find(needle)
        if start >= len(extension) and design['oligo'][start-len(extension):start] == extension:
            designed_match = True
    other = sorted({r['grna_name'] for r in reference if r['grna_seq'] in extension})
    return dict(classification='reference_suffix_with_upstream_extension',
                reference_spacer=suffixes[0]['grna_seq'],
                guide_names=';'.join(sorted({r['grna_name'] for r in suffixes})),
                extension=extension, extension_length=len(extension),
                ibar_compatible=int(bool(compatible)), designed_upstream_match=int(designed_match),
                embedded_other_guides=';'.join(other))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, required=True)
    parser.add_argument('--run', type=Path, required=True)
    parser.add_argument('--library', required=True)
    args = parser.parse_args()
    cfg = yaml.safe_load(args.config.read_text())
    reference = list(csv.DictReader(open(cfg['paths']['grna_reference'])))
    designs = list(csv.DictReader(open(cfg['design']['design_file'])))
    root = args.run / args.library
    if not (root / '_SUCCESS').exists():
        raise RuntimeError(f'Raw scan not complete: {root}')
    groups = {}
    fields = None
    with (root / 'abnormal_sequences.csv').open() as handle:
        reader = csv.DictReader(handle)
        fields = reader.fieldnames
        for row in reader:
            if int(row['spacer_length']) <= 21:
                continue
            key = (row['position'], row['spacer'], row['ibar'])
            groups[key] = dict(row, **annotate(row['spacer'], row['ibar'], row['position'], reference, designs))
    # Retain candidate read IDs only; raw read and quality strings remain in the
    # scan evidence file. An ID maps to one unambiguous observed structure.
    wanted = {}
    exact_examples = {}
    with gzip.open(root / 'abnormal_reads.tsv.gz', 'rt') as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            if int(row['spacer_length']) > 21:
                key = (row['position'], row['spacer'], row['ibar'])
                wanted[row['read_id']] = (key, row['exact'] == '1', int(row['spacer_min_q']) >= 30)
                if row['exact'] == '1' and int(row['spacer_min_q']) >= 30 and key not in exact_examples:
                    exact_examples[key] = dict(example_exact_q30_read_id=row['read_id'],
                                               example_exact_q30_r1=row['r1_seq'],
                                               example_tso_start=row['tso_start'],
                                               example_spacer_min_q=row['spacer_min_q'],
                                               example_structure_min_q=row['structure_min_q'])
    support = defaultdict(lambda: dict(reads=0, exact_reads=0, exact_q30_reads=0,
                                       cells=set(), molecules=set(), exact_molecules=set(),
                                       exact_q30_molecules=set(), exact_q30_cells=set()))
    barcode_path = Path(cfg['paths']['output_dir']) / 'grna_barcodes' / f'{args.library}_barcodes.tsv.gz'
    total_barcode_rows = 0
    with gzip.open(barcode_path, 'rt') as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            total_barcode_rows += 1
            hit = wanted.get(row['read_id'])
            if hit is None:
                continue
            key, exact, q30 = hit
            group = support[key]
            cell, umi = row['bc_wells'], row['umi']
            molecule = (cell, umi)
            group['reads'] += 1
            group['exact_reads'] += exact
            group['exact_q30_reads'] += exact and q30
            group['cells'].add(cell)
            group['molecules'].add(molecule)
            if exact:
                group['exact_molecules'].add(molecule)
                if q30:
                    group['exact_q30_molecules'].add(molecule)
                    group['exact_q30_cells'].add(cell)
    extras = ['classification', 'reference_spacer', 'guide_names', 'extension', 'extension_length',
              'ibar_compatible', 'designed_upstream_match', 'embedded_other_guides',
              'barcode_valid_reads', 'barcode_valid_exact_reads', 'barcode_valid_exact_q30_reads',
              'distinct_barcodes', 'distinct_barcode_umis', 'exact_barcode_umis',
              'exact_q30_barcode_umis', 'exact_q30_barcodes',
              'example_exact_q30_read_id', 'example_exact_q30_r1', 'example_tso_start',
              'example_spacer_min_q', 'example_structure_min_q']
    annotated = []
    for key, row in groups.items():
        s = support[key]
        annotated.append(dict(row, **exact_examples.get(key, {}), barcode_valid_reads=s['reads'],
                              barcode_valid_exact_reads=s['exact_reads'],
                              barcode_valid_exact_q30_reads=s['exact_q30_reads'],
                              distinct_barcodes=len(s['cells']), distinct_barcode_umis=len(s['molecules']),
                              exact_barcode_umis=len(s['exact_molecules']),
                              exact_q30_barcode_umis=len(s['exact_q30_molecules']),
                              exact_q30_barcodes=len(s['exact_q30_cells'])))
    annotated.sort(key=lambda r: (-int(r['exact_q30_reads']), -int(r['reads'])))
    with (root / 'long_spacer_evidence.csv').open('w') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields + extras)
        writer.writeheader()
        writer.writerows(annotated)
    summaries = []
    for minimum, maximum, label in ((22, 24, '22-24'), (25, 10**6, '25+'), (22, 10**6, '22+')):
        selected = [r for r in annotated if minimum <= int(r['spacer_length']) <= maximum]
        summary = dict(library=args.library, length_group=label, sequences=len(selected),
                       reads=sum(int(r['reads']) for r in selected),
                       exact_reads=sum(int(r['exact_reads']) for r in selected),
                       exact_q30_reads=sum(int(r['exact_q30_reads']) for r in selected),
                       barcode_valid_exact_q30_reads=sum(r['barcode_valid_exact_q30_reads'] for r in selected),
                       distinct_sequence_barcode_umis=sum(r['exact_q30_barcode_umis'] for r in selected),
                       suffix_guide_exact_q30_reads=sum(int(r['exact_q30_reads']) for r in selected if r['reference_spacer']),
                       compatible_ibar_exact_q30_reads=sum(int(r['exact_q30_reads']) for r in selected if r['ibar_compatible']),
                       designed_upstream_exact_q30_reads=sum(int(r['exact_q30_reads']) for r in selected if r['designed_upstream_match']))
        summaries.append(summary)
    (root / 'evidence_summary.json').write_text(json.dumps(dict(
        library=args.library, barcode_path=str(barcode_path), barcode_rows=total_barcode_rows,
        candidate_read_ids=len(wanted), groups=summaries,
        molecule_definition='Distinct observed sequence + corrected Step 2 barcode + raw UMI; no directional UMI correction; not a validated-cell count.'), indent=2) + '\n')
    (root / '_EVIDENCE_SUCCESS').write_text('complete\n')
    print(json.dumps(summaries), flush=True)


if __name__ == '__main__':
    main()
