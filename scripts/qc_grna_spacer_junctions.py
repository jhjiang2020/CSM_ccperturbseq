#!/usr/bin/env python3
"""Resolve spacer–internal-stem–spacer candidates and within-UMI read mixtures."""
import argparse
import csv
import gzip
import json
from collections import Counter, defaultdict
from pathlib import Path

import yaml


STEMS = {'1': 'GTTTGAGAGCTAAGCAGGA', '2': 'GTTTCAGAGCTATGCTGGA'}


def tail_match(segment, guides, minimum=15, flexible=False):
    matches = []
    for guide, names in guides.items():
        orientations = [('+', guide)]
        if flexible:
            orientations.append(('-', guide.translate(str.maketrans('ACGT', 'TGCA'))[::-1]))
        for orientation, reference in orientations:
            for trailing in range(min(3, len(segment)-minimum) + 1 if flexible else 1):
                end = len(segment) - trailing
                for length in range(min(len(reference), end), minimum - 1, -1):
                    starts = range(len(reference)-length+1) if flexible else [len(reference)-length]
                    for start in starts:
                        mm = sum(a != b for a, b in zip(segment[end-length:end], reference[start:start+length]))
                        if mm <= 1:
                            matches.append((length - 3*mm - trailing, length, mm, guide, names,
                                            orientation, start, trailing))
    if not matches:
        return None
    best_score = max(row[0] for row in matches)
    best = [row for row in matches if row[0] == best_score]
    best.sort(key=lambda r: (-r[1], r[2], r[3]))
    _, length, mm, guide, _, orientation, reference_start, trailing = best[0]
    end = len(segment) - trailing
    return dict(guide=guide, guide_names=';'.join(sorted({n for row in best for n in row[4]})),
                guide_candidates=';'.join(sorted({row[3] for row in best})),
                matched_nt=length, mismatches=mm, prefix=segment[:end-length],
                suffix=segment[end:], orientation=orientation, reference_match_start=reference_start,
                observed_segment=segment, full_guide=int(length == len(guide)),
                ambiguous=int(len({row[3] for row in best}) > 1))


def find_junction(spacer, guides):
    candidates = []
    for start in range(15, len(spacer) - 12 - 15 + 1):
        for position, stem in STEMS.items():
            retained = 0
            while retained < 19 and spacer[start+retained:start+retained+1] == stem[retained:retained+1]:
                retained += 1
            choices = []
            if retained >= 12:
                choices.append((retained, 0, 'exact_prefix'))
            if start + 19 <= len(spacer):
                mm = sum(a != b for a, b in zip(stem, spacer[start:start+19]))
                if mm <= 2 and retained < 12:
                    choices.append((19, mm, 'substituted_full_stem'))
            for length, stem_mm, anchor in choices:
                left = tail_match(spacer[:start], guides)
                if left is None:
                    continue
                right = tail_match(spacer[start+length:], guides, flexible=True)
                if right is None:
                    continue
                score = (left['matched_nt'] + right['matched_nt']
                         - 4*(left['mismatches'] + right['mismatches'])
                         + length - 4*stem_mm)
                data = {f'left_{k}': v for k, v in left.items()}
                data.update({f'right_{k}': v for k, v in right.items()})
                data.update(internal_stem_position=position, internal_stem_start=start,
                            internal_stem_retained_nt=length, internal_stem_mm=stem_mm,
                            internal_stem_observed=spacer[start:start+length],
                            anchor_model=anchor, same_guide=int(left['guide'] == right['guide']),
                            inverted_second_guide=int(right['orientation'] == '-'))
                data['signature_class'] = (
                    'full_spacer_stem_full_spacer'
                    if left['full_guide'] and right['full_guide'] and
                    left['mismatches'] == right['mismatches'] == stem_mm == 0
                    and length >= 16 and not left['ambiguous'] and not right['ambiguous']
                    else 'supported_spacer_stem_spacer'
                    if min(left['matched_nt'], right['matched_nt']) >= 18
                    else 'partial_spacer_stem_spacer')
                candidates.append((score, data))
    if not candidates:
        return None
    return max(candidates, key=lambda row: row[0])[1]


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
    if not (root / '_EVIDENCE_SUCCESS').exists():
        raise RuntimeError(f'Incomplete evidence pass: {root}')
    ref = list(csv.DictReader(open(cfg['paths']['grna_reference'])))
    guides = defaultdict(set)
    allowed = defaultdict(set)
    for row in ref:
        guides[row['grna_seq']].add(row['grna_name'])
        allowed[row['grna_seq']].add((row['position'], row['ibar_seq']))
    candidates = {}
    scanned_groups = 0
    with (root / 'long_spacer_evidence.csv').open() as handle:
        for row in csv.DictReader(handle):
            if int(row['spacer_length']) < 25 or not int(row['exact_q30_reads']):
                continue
            scanned_groups += 1
            hit = find_junction(row['spacer'], guides)
            if hit is None:
                continue
            hit['ibar_matches_left'] = int((row['position'], row['ibar']) in allowed[hit['left_guide']])
            hit['ibar_matches_right'] = int((row['position'], row['ibar']) in allowed[hit['right_guide']])
            key = (row['position'], row['spacer'], row['ibar'])
            candidates[key] = dict(row, library=args.library, **hit)
    wanted = {}
    with gzip.open(root / 'abnormal_reads.tsv.gz', 'rt') as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            key = (row['position'], row['spacer'], row['ibar'])
            if key in candidates and row['exact'] == '1' and int(row['spacer_min_q']) >= 30:
                wanted[row['read_id']] = dict(row, bc_wells='', umi='')
    barcode_path = Path(cfg['paths']['output_dir']) / 'grna_barcodes' / f'{args.library}_barcodes.tsv.gz'
    molecule_candidates = defaultdict(set)
    with gzip.open(barcode_path, 'rt') as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            record = wanted.get(row['read_id'])
            if record is None:
                continue
            record['bc_wells'], record['umi'] = row['bc_wells'], row['umi']
            key = (record['position'], record['spacer'], record['ibar'])
            molecule_candidates[(row['bc_wells'], row['umi'])].add(key)
    molecule_counts = defaultdict(Counter)
    molecule_normal_examples = defaultdict(set)
    molecule_abnormal_reads = defaultdict(list)
    for row in wanted.values():
        if row['bc_wells']:
            molecule_abnormal_reads[(row['bc_wells'], row['umi'])].append(row['read_id'])
    # Only inspect sequence structure for the few candidate cell/UMI groups;
    # the rest of this second Step 2 pass is a streaming string-table read.
    from qc_grna_spacer_lengths import StructureScanner
    scanner = StructureScanner(cfg['grna_structure'])
    with gzip.open(barcode_path, 'rt') as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            molecule = (row['bc_wells'], row['umi'])
            if molecule not in molecule_candidates:
                continue
            counts = molecule_counts[molecule]
            counts['all_reads_same_barcode_umi'] += 1
            if row['read_id'] in wanted:
                counts['signature_reads'] += 1
                continue
            state, observations, _ = scanner.scan(row['r1_seq'].encode())
            if state != 'unique_full_structure':
                counts['other_or_unresolved_reads'] += 1
                continue
            obs = observations[0]
            if obs['spacer_length'] in scanner.expected:
                counts['normal_length_reads'] += 1
                same_ibar = normal_left = normal_right = False
                for key in molecule_candidates[molecule]:
                    candidate = candidates[key]
                    if obs['position'] == key[0] and obs['ibar'] == key[2]:
                        same_ibar = True
                        normal_left |= obs['spacer'] == candidate['left_guide']
                        normal_right |= obs['spacer'] == candidate['right_guide']
                counts['normal_length_same_ibar_reads'] += same_ibar
                counts['normal_left_guide_same_ibar_reads'] += normal_left
                counts['normal_right_guide_same_ibar_reads'] += normal_right
                molecule_normal_examples[molecule].add(obs['spacer'] + ':' + obs['ibar'])
            else:
                counts['other_abnormal_length_reads'] += 1
    output_rows = list(candidates.values())
    output_rows.sort(key=lambda row: (-int(row['exact_q30_barcode_umis']), -int(row['exact_q30_reads'])))
    write_rows(root / 'spacer_stem_spacer_candidates.csv', output_rows)
    read_rows = list(wanted.values())
    write_rows(root / 'spacer_stem_spacer_reads.csv', read_rows)
    molecule_rows = []
    counter_fields = ['all_reads_same_barcode_umi', 'signature_reads', 'normal_length_reads',
                      'normal_length_same_ibar_reads', 'normal_left_guide_same_ibar_reads',
                      'normal_right_guide_same_ibar_reads', 'other_abnormal_length_reads', 'other_or_unresolved_reads']
    for molecule, keys in molecule_candidates.items():
        counts = molecule_counts[molecule]
        molecule_rows.append(dict(library=args.library, bc_wells=molecule[0], umi=molecule[1],
                                  candidate_sequences=';'.join(sorted(key[1] for key in keys)),
                                  candidate_ibars=';'.join(sorted({key[2] for key in keys})),
                                  normal_guide_ibar_observations=';'.join(sorted(molecule_normal_examples[molecule])),
                                  example_signature_read=molecule_abnormal_reads[molecule][0],
                                  **{field: counts[field] for field in counter_fields}))
    write_rows(root / 'spacer_stem_spacer_molecules.csv', molecule_rows)
    summary = dict(library=args.library, scanned_extended_groups=scanned_groups,
                   candidate_sequence_ibar_groups=len(candidates),
                   exact_q30_signature_reads=len(wanted),
                   barcode_valid_signature_reads=sum(bool(row['bc_wells']) for row in wanted.values()),
                   distinct_barcode_umis=len(molecule_candidates),
                   barcode_umis_with_normal_reads=sum(bool(c['normal_length_reads']) for c in molecule_counts.values()),
                   barcode_umis_with_normal_same_ibar=sum(bool(c['normal_length_same_ibar_reads']) for c in molecule_counts.values()),
                   classes=dict(Counter(row['signature_class'] for row in output_rows)))
    (root / 'spacer_stem_spacer_summary.json').write_text(json.dumps(summary, indent=2)+'\n')
    (root / '_JUNCTION_SUCCESS').write_text('complete\n')
    print(json.dumps(summary), flush=True)


if __name__ == '__main__':
    main()
