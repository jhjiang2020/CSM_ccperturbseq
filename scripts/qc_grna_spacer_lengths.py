#!/usr/bin/env python3
"""Scan raw dedicated-guide R1s without imposing the designed spacer length.

Full structures require TSO + variable spacer + paired stem + fixed-length
iBAR + complete paired tracr. Exact and mismatch-tolerant evidence are kept
separate. This diagnostic never changes production guide assignments.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import re
import time
from collections import Counter, defaultdict
from pathlib import Path

import yaml


class StructureScanner:
    def __init__(self, structure):
        self.tso = structure['fixed_seq_1'].encode()
        self.profiles = [(str(p), structure[f'fixed_seq_{s}'].encode(),
                          structure[f'fixed_seq_{t}'].encode())
                         for p, s, t in ((1, 2, 4), (2, 3, 5))]
        self.ibar_length = structure['ibar_length']
        self.expected = set(structure['grna_lengths'])
        self.max_mm = structure.get('fixed_seq_max_mismatches', 2)
        self.max_tso_edits = structure.get('tso_max_edit_dist', 3)
        if not 0 <= self.max_mm <= 2:
            raise ValueError('This scanner supports 0–2 combined anchor mismatches')
        # Three disjoint seeds guarantee a hit for every <=2-substitution stem.
        self.seeds = defaultdict(list)
        for position, stem, tracr in self.profiles:
            for a, b in ((0, 6), (6, 12), (12, len(stem))):
                self.seeds[stem[a:b]].append((position, stem, tracr, a))
        self.seed_re = re.compile(b'(?=(' + b'|'.join(self.seeds) + b'))')
        import edlib
        self.align = edlib.align

    def tso_location(self, seq):
        start = seq.find(self.tso, 0, len(self.tso) + 20)
        if start >= 0:
            return start, start + len(self.tso), 0
        result = self.align(self.tso, seq[:50], mode='HW',
                            k=self.max_tso_edits, task='locations')
        if result['editDistance'] < 0:
            return None
        locations = [(a, b + 1, result['editDistance'])
                     for a, b in result['locations'] if a is not None and a <= 20]
        return locations[0] if locations else None

    def scan(self, seq):
        tso = self.tso_location(seq)
        if tso is None:
            return 'no_tso', [], None
        tso_start, end, tso_edits = tso
        candidates = []
        seen = set()
        for hit in self.seed_re.finditer(seq, end):
            for position, stem, tracr, offset in self.seeds[hit.group(1)]:
                start = hit.start() - offset
                if start <= end or (position, start) in seen:
                    continue
                seen.add((position, start))
                ibar_start = start + len(stem)
                tracr_start = ibar_start + self.ibar_length
                tracr_end = tracr_start + len(tracr)
                if tracr_end > len(seq):
                    continue
                observed_stem = seq[start:ibar_start]
                stem_mm = sum(a != b for a, b in zip(stem, observed_stem))
                if stem_mm > self.max_mm:
                    continue
                tracr_mm = sum(a != b for a, b in zip(tracr, seq[tracr_start:tracr_end]))
                if stem_mm + tracr_mm > self.max_mm:
                    continue
                spacer = seq[end:start]
                ibar = seq[ibar_start:tracr_start]
                if set(spacer + ibar) - set(b'ACGT'):
                    continue
                candidates.append(dict(position=position, spacer=spacer.decode(),
                                       spacer_length=len(spacer), ibar=ibar.decode(),
                                       tso_start=tso_start, tso_end=end,
                                       stem_start=start, tracr_end=tracr_end,
                                       tso_edits=tso_edits, stem_mm=stem_mm,
                                       tracr_mm=tracr_mm,
                                       exact=int(tso_edits == stem_mm == tracr_mm == 0)))
        if not candidates:
            return 'tso_no_full_structure', [], tso
        # Multiple accepted boundaries are retained as ambiguous, never selected
        # by closeness to the expected 20/21-nt spacer length.
        if len(candidates) > 1:
            return 'ambiguous_full_structure', candidates, tso
        return 'unique_full_structure', candidates, tso


def records(path):
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rb') as handle:
        ordinal = 0
        while True:
            header = handle.readline()
            if not header:
                return
            seq = handle.readline().rstrip(b'\r\n')
            plus = handle.readline()
            qual = handle.readline().rstrip(b'\r\n')
            ordinal += 1
            if not header.startswith(b'@') or not plus.startswith(b'+') or len(seq) != len(qual):
                raise ValueError(f'Malformed FASTQ: {path}, record {ordinal}')
            yield ordinal, header.split()[0][1:].decode(), seq, qual


def write_csv(path, rows, fields):
    with Path(path).open('w') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def scan_library(args):
    cfg_bytes = args.config.read_bytes()
    cfg = yaml.safe_load(cfg_bytes)
    library = next(row for row in cfg['libraries'] if row['sublibrary_name'] == args.library)
    paths = sorted(Path(cfg['paths']['fastq_dir']).glob(f"*{library['grna_prefix']}*_R1_*.fastq.gz"))
    if not paths:
        raise FileNotFoundError(f'No R1 FASTQs for {args.library}')
    scanner = StructureScanner(cfg['grna_structure'])
    out = args.output / args.library
    out.mkdir(parents=True, exist_ok=False)
    stats = Counter()
    lengths = Counter()
    groups = {}
    started = time.monotonic()
    fields = ['library', 'source', 'ordinal', 'read_id', 'position', 'spacer_length',
              'spacer', 'ibar', 'tso_start', 'tso_end', 'stem_start', 'tracr_end',
              'tso_edits', 'stem_mm', 'tracr_mm', 'exact', 'spacer_min_q',
              'spacer_mean_q', 'structure_min_q', 'prefix', 'r1_seq', 'r1_qual']
    with gzip.open(out / 'abnormal_reads.tsv.gz', 'wt') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t')
        writer.writeheader()
        for path in paths:
            for ordinal, read_id, seq, qual in records(path):
                if args.max_reads and stats['raw_reads'] >= args.max_reads:
                    break
                stats['raw_reads'] += 1
                state, candidates, tso = scanner.scan(seq)
                stats[state] += 1
                if tso:
                    stats['tso_found'] += 1
                    stats['tso_exact'] += tso[2] == 0
                if state != 'unique_full_structure':
                    continue
                row = candidates[0]
                spacer_q = qual[row['tso_end']:row['stem_start']]
                min_q = min(spacer_q) - 33
                structure_q = qual[row['tso_start']:row['tracr_end']]
                lengths[(row['position'], row['spacer_length'], row['exact'], min_q >= 30)] += 1
                if row['spacer_length'] in scanner.expected:
                    stats['expected_length'] += 1
                    continue
                stats['abnormal_length'] += 1
                if row['spacer_length'] > max(scanner.expected):
                    stats['long_spacer'] += 1
                    stats['long_spacer_exact'] += row['exact']
                    stats['long_spacer_exact_q30'] += row['exact'] and min_q >= 30
                key = (row['position'], row['spacer'], row['ibar'])
                if key not in groups:
                    groups[key] = dict(reads=0, exact_reads=0, q30_reads=0,
                                       exact_q30_reads=0, prefixes=set(), examples=[])
                group = groups[key]
                group['reads'] += 1
                group['exact_reads'] += row['exact']
                group['q30_reads'] += min_q >= 30
                group['exact_q30_reads'] += row['exact'] and min_q >= 30
                group['prefixes'].add(seq[:row['tso_start']].decode())
                if len(group['examples']) < 3:
                    group['examples'].append(read_id)
                writer.writerow(dict(row, library=args.library, source=path.name,
                                     ordinal=ordinal, read_id=read_id,
                                     spacer_min_q=min_q,
                                     spacer_mean_q=round(sum(q - 33 for q in spacer_q) / len(spacer_q), 2),
                                     structure_min_q=min(structure_q) - 33,
                                     prefix=seq[:row['tso_start']].decode(),
                                     r1_seq=seq.decode(), r1_qual=qual.decode()))
                if stats['raw_reads'] % 1_000_000 == 0:
                    print(json.dumps(dict(library=args.library, **stats,
                                          elapsed_seconds=round(time.monotonic() - started))), flush=True)
    write_csv(out / 'lengths.csv',
              [dict(position=p, spacer_length=n, exact=e, spacer_all_q30=int(q), reads=count)
               for (p, n, e, q), count in sorted(lengths.items())],
              ['position', 'spacer_length', 'exact', 'spacer_all_q30', 'reads'])
    group_rows = []
    for (position, spacer, ibar), group in groups.items():
        group_rows.append(dict(position=position, spacer_length=len(spacer), spacer=spacer,
                               ibar=ibar, reads=group['reads'], exact_reads=group['exact_reads'],
                               q30_reads=group['q30_reads'], exact_q30_reads=group['exact_q30_reads'],
                               distinct_capture_prefixes=len(group['prefixes']),
                               examples=';'.join(group['examples'])))
    group_rows.sort(key=lambda r: (-r['exact_q30_reads'], -r['reads']))
    write_csv(out / 'abnormal_sequences.csv', group_rows,
              ['position', 'spacer_length', 'spacer', 'ibar', 'reads', 'exact_reads',
               'q30_reads', 'exact_q30_reads', 'distinct_capture_prefixes', 'examples'])
    manifest = dict(library=args.library, stats=dict(stats),
                    elapsed_seconds=round(time.monotonic() - started, 2),
                    inputs=[dict(path=str(p.resolve()), size=p.stat().st_size) for p in paths],
                    config_sha256=hashlib.sha256(cfg_bytes).hexdigest(),
                    script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                    max_reads=args.max_reads, expected_lengths=sorted(scanner.expected),
                    policy='TSO <=3 edits, start <=20; paired stem+full tracr <=2 combined substitutions; 7nt iBAR; unique boundary; no spacer length filter',
                    caveats=['Capture-prefix diversity is not a deduplicated molecule/cell count.',
                             'Read-end censoring prevents complete validation of spacers beyond the R1 span.',
                             'Structure is evidence of an abnormal sequenced molecule, not proof of biological recombination.'])
    (out / 'summary.json').write_text(json.dumps(manifest, indent=2) + '\n')
    (out / '_SUCCESS').write_text('complete\n')
    print(json.dumps(manifest), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, required=True)
    parser.add_argument('--library', required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--max-reads', type=int, default=0)
    scan_library(parser.parse_args())


if __name__ == '__main__':
    main()
