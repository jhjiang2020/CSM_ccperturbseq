#!/usr/bin/env python3
"""Build a compact report from completed raw-spacer and barcode evidence scans."""
import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path


def internal_guide_stems(spacer, references):
    """Find a complete reference guide directly followed by an internal stem.

    The terminal/outer stem is excluded from spacer by the raw scanner. Thus
    a guide+stem inside this interval is additional sequence, not that anchor.
    """
    stems = {'1': 'GTTTGAGAGCTAAGCAGGA', '2': 'GTTTCAGAGCTATGCTGGA'}
    hits = []
    for guide, names in references.items():
        start = spacer.find(guide)
        while start >= 0:
            boundary = start + len(guide)
            if boundary + 19 <= len(spacer):
                for position, stem in stems.items():
                    observed = spacer[boundary:boundary + 19]
                    mm = sum(a != b for a, b in zip(stem, observed))
                    if mm <= 2:
                        hits.append(dict(internal_guide=guide, internal_guide_names=';'.join(sorted(names)),
                                         internal_stem_position=position, internal_stem_mm=mm,
                                         internal_stem=observed, internal_stem_start=boundary,
                                         sequence_after_internal_stem=spacer[boundary + 19:]))
            start = spacer.find(guide, start + 1)
    return hits


def write_csv(path, rows):
    with path.open('w') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run', type=Path, required=True)
    parser.add_argument('--reference', type=Path, default=Path(__file__).resolve().parents[1] / 'references/grna_ibar_reference.csv')
    args = parser.parse_args()
    libraries = ['C1', 'C2', 'T1', 'T2']
    rows, all_lengths, all_groups = [], [], []
    for library in libraries:
        root = args.run / 'full' / library
        if not (root / '_EVIDENCE_SUCCESS').exists():
            raise RuntimeError(f'Incomplete evidence pass: {library}')
        scan = json.loads((root / 'summary.json').read_text())
        evidence = json.loads((root / 'evidence_summary.json').read_text())
        summary = dict(library=library, raw_reads=scan['stats']['raw_reads'],
                       full_structure_reads=scan['stats']['unique_full_structure'])
        for group in evidence['groups']:
            prefix = {'22-24': 'mild', '25+': 'extended', '22+': 'all_long'}[group['length_group']]
            for key, value in group.items():
                if key not in ('library', 'length_group'):
                    summary[f'{prefix}_{key}'] = value
            summary[f'{prefix}_exact_q30_percent_raw'] = 100 * group['exact_q30_reads'] / summary['raw_reads']
        rows.append(summary)
        with (root / 'lengths.csv').open() as handle:
            all_lengths.extend(dict(r, library=library) for r in csv.DictReader(handle))
        with (root / 'long_spacer_evidence.csv').open() as handle:
            all_groups.extend(dict(r, library=library) for r in csv.DictReader(handle))
    expected = json.loads((args.run / 'submission_record.json').read_text())['expected_raw_counts']
    for row in rows:
        if row['raw_reads'] != expected[row['library']]:
            raise ValueError(f"Incomplete raw read count: {row['library']}")
    write_csv(args.run / 'library_summary.csv', rows)
    write_csv(args.run / 'length_distribution.csv', all_lengths)
    combined = {}
    for row in all_groups:
        if int(row['spacer_length']) < 25 or not int(row['exact_q30_reads']):
            continue
        key = (row['position'], row['spacer'])
        if key not in combined:
            combined[key] = dict(position=row['position'], spacer_length=row['spacer_length'],
                                 spacer=row['spacer'], guide_names=row['guide_names'],
                                 extension=row['extension'], reference_spacer=row['reference_spacer'],
                                 exact_q30_reads=0, barcode_valid_exact_q30_reads=0,
                                 distinct_sequence_barcode_umis=0, libraries=set(), ibars=set(),
                                 example_read=row['example_exact_q30_read_id'],
                                 example_r1=row['example_exact_q30_r1'],
                                 example_tso_start=row['example_tso_start'])
        item = combined[key]
        for field in ('exact_q30_reads', 'barcode_valid_exact_q30_reads'):
            item[field] += int(row[field])
        item['distinct_sequence_barcode_umis'] += int(row['exact_q30_barcode_umis'])
        item['libraries'].add(row['library'])
        item['ibars'].add(row['ibar'])
    ranked = sorted(combined.values(), key=lambda r: -r['exact_q30_reads'])
    for row in ranked:
        row['libraries'] = ','.join(sorted(row['libraries']))
        row['distinct_ibars'] = len(row.pop('ibars'))
    write_csv(args.run / 'extended_spacer_sequences.csv', ranked)
    references = defaultdict(set)
    for row in csv.DictReader(args.reference.open()):
        references[row['grna_seq']].add(row['grna_name'])
    rearrangements = []
    for row in all_groups:
        if int(row['spacer_length']) < 25 or not int(row['exact_q30_reads']):
            continue
        hits = internal_guide_stems(row['spacer'], references)
        if hits:
            best = min(hits, key=lambda hit: hit['internal_stem_mm'])
            rearrangements.append(dict(row, **best,
                                      exact_tandem_guide=int(bool(row['reference_spacer']) and
                                                            row['reference_spacer'] == best['internal_guide'])))
    rearrangements.sort(key=lambda r: (-int(r['exact_q30_barcode_umis']), -int(r['exact_q30_reads'])))
    if rearrangements:
        write_csv(args.run / 'rearrangement_candidates.csv', rearrangements)
        with (args.run / 'rearrangement_candidates.fasta').open('w') as handle:
            for row in rearrangements:
                handle.write(f">{row['library']}|{row['example_exact_q30_read_id']}|interval={row['spacer_length']}|ibar={row['ibar']}\n{row['example_exact_q30_r1']}\n")

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), constrained_layout=True)
    for library in libraries:
        counts = Counter()
        for row in all_lengths:
            if row['library'] == library and row['exact'] == row['spacer_all_q30'] == '1':
                counts[int(row['spacer_length'])] += int(row['reads'])
        raw = next(row['raw_reads'] for row in rows if row['library'] == library)
        xs = sorted(counts)
        axes[0].plot(xs, [counts[x]/raw*1e6 for x in xs], label=library, linewidth=1.4)
    axes[0].axvspan(19.5, 21.5, color='grey', alpha=.15)
    axes[0].set(yscale='log', xlabel='TSO-to-stem interval (nt)',
                ylabel='Reads per million raw R1s', title='Exact anchors, every interval base Q30+')
    axes[0].legend(frameon=False)
    x = list(range(4))
    axes[1].bar(x, [r['extended_exact_q30_percent_raw'] for r in rows], color='#3a798a')
    axes[1].set(xticks=x, xticklabels=libraries, ylabel='% of all raw gRNA R1s',
                title='Extended intervals ≥25 nt, exact anchors, Q30+')
    for i, row in enumerate(rows):
        axes[1].text(i, row['extended_exact_q30_percent_raw'],
                     f"{row['extended_exact_q30_reads']:,}", ha='center', va='bottom', fontsize=9)
    fig.savefig(args.run / 'spacer_lengths.png', dpi=180)
    plt.close(fig)
    total = sum(r['raw_reads'] for r in rows)
    extended = sum(r['extended_exact_q30_reads'] for r in rows)
    mild = sum(r['mild_exact_q30_reads'] for r in rows)
    matched = sum(r['extended_suffix_guide_exact_q30_reads'] for r in rows)
    compatible = sum(r['extended_compatible_ibar_exact_q30_reads'] for r in rows)
    molecules = sum(r['extended_distinct_sequence_barcode_umis'] for r in rows)
    rearranged_reads = sum(int(r['exact_q30_reads']) for r in rearrangements)
    rearranged_molecules = sum(int(r['exact_q30_barcode_umis']) for r in rearrangements)
    lines = ['# Four-library pilot: extended guide intervals', '', 'Date: 2026-10-23.', '',
             f'All **{total:,} raw dedicated-gRNA R1s** were scanned from C1, C2, T1 and T2. '
             f'**{extended:,} reads ({100*extended/total:.4f}%)** have a ≥25-nt interval '
             'between a complete exact TSO and an exact, correctly paired stem/tracr structure, '
             'with every interval base at Q30 or higher. The designed spacer length is 20–21 nt.', '',
             'These are real extended sequenced intervals. Their presence alone does not establish '
             'a longer functional spacer or DNA recombination: upstream transcript capture, '
             'incomplete processing, reverse-transcription/PCR chimeras and construct rearrangement '
             'cannot be separated by these R1s alone.', '',
             '| Library | Raw R1s | ≥25 nt, exact + Q30 | % raw R1s | 22–24 nt, exact + Q30 | ≥25 nt barcode/UMI signatures |',
             '|---|---:|---:|---:|---:|---:|']
    for row in rows:
        lines.append(f"| {row['library']} | {row['raw_reads']:,} | {row['extended_exact_q30_reads']:,} | "
                     f"{row['extended_exact_q30_percent_raw']:.4f}% | {row['mild_exact_q30_reads']:,} | "
                     f"{row['extended_distinct_sequence_barcode_umis']:,} |")
    lines += ['', f'The 22–24-nt category contributes another {mild:,} exact/Q30 reads; '
              'it is shown separately because small terminal additions are less diagnostic of a large rearrangement.', '',
              f'Of the ≥25-nt exact/Q30 reads, **{matched:,} ({100*matched/extended:.2f}%)** end in an exact '
              f'known spacer at the scaffold boundary, and **{compatible:,} ({100*compatible/extended:.2f}%)** '
              'also carry an iBAR assigned to that spacer and position in the design. '
              f'The Step 2 join yields **{molecules:,}** distinct observed-sequence/barcode/raw-UMI signatures. '
              'These counts preserve sequence and iBAR identity and are not directionally corrected molecule counts '
              'or counts of validated cells.', '', '![Spacer-length evidence](spacer_lengths.png)', '',
              '## Recurrent extended sequences', '',
              '| Position | Interval nt | Reference guide | Extension upstream of guide | Exact/Q30 reads | Libraries | iBARs |',
              '|---|---:|---|---|---:|---|---:|']
    for row in ranked[:12]:
        lines.append(f"| {row['position']} | {row['spacer_length']} | {row['guide_names'] or 'no exact suffix'} | "
                     f"`{row['extension'] or row['spacer']}` | {row['exact_q30_reads']:,} | {row['libraries']} | {row['distinct_ibars']} |")
    if ranked:
        top = ranked[0]
        seq = top['example_r1']
        start = int(top['example_tso_start'])
        end = start + 30
        stem = end + int(top['spacer_length'])
        lines += ['', 'One exact/Q30 raw-read example:', '', f"Read ID: `{top['example_read']}`.", '', '```text',
                  'capture prefix | TSO | interval | stem | iBAR | tracr | remaining read',
                  ' | '.join([seq[:start], seq[start:end], seq[end:stem], seq[stem:stem+19],
                              seq[stem+19:stem+26], seq[stem+26:stem+42], seq[stem+42:]]), '```']
    lines += ['', '## Candidates with an additional internal guide/scaffold', '',
              f'**{rearranged_reads:,} exact-anchor/Q30 reads** contain a complete known spacer immediately '
              'followed by a second stem-like sequence (≤2 substitutions over 19 nt) inside the measured interval, '
              'before the valid outer stem/iBAR/tracr. '
              f'They have **{rearranged_molecules:,}** distinct observed-sequence/barcode/raw-UMI signatures. '
              'These candidates are more specific for duplication/chimeric sequence than upstream extensions alone. '
              'The data do not identify whether the junction arose in the construct, reverse transcription or PCR.', '',
              '| Library | Interval nt | Internal guide | Internal stem mismatches | Exact/Q30 reads | Barcode/UMI signatures | Full same-guide tandem |',
              '|---|---:|---|---:|---:|---:|---:|']
    for row in rearrangements[:15]:
        lines.append(f"| {row['library']} | {row['spacer_length']} | {row['internal_guide_names']} | "
                     f"{row['internal_stem_mm']} | {row['exact_q30_reads']} | {row['exact_q30_barcode_umis']} | "
                     f"{row['exact_tandem_guide']} |")
    if rearrangements:
        example = next((row for row in rearrangements if row['exact_tandem_guide']), rearrangements[0])
        boundary = example['internal_stem_start']
        interval = example['spacer']
        lines += ['', 'Example of the extra structure inside the TSO-to-outer-stem interval:', '', '```text',
                  f"{interval[:boundary]} | {interval[boundary:boundary+19]} | {interval[boundary+19:]}",
                  'internal known guide | internal stem-like segment | remaining interval', '```', '',
                  f"Original read: `{example['example_exact_q30_read_id']}` ({example['library']}); "
                  f"outer structure is exact; minimum interval quality Q{example['example_spacer_min_q']}."]
    lines += ['', '## Method and limits', '',
              '- Inputs are the original dedicated-gRNA FASTQs, before Step 2 barcode filtering or Step 3 guide matching. Raw counts agree exactly with the independent pilot FASTQ-count manifests.',
              '- The search never assumes a 20/21-nt gap: it locates TSO, then searches the rest of R1 for either complete paired stem–7-nt iBAR–16-nt tracr layout. Multiple accepted boundaries are excluded as ambiguous.',
              '- The sensitivity scan allows TSO edit distance ≤3 and ≤2 combined stem/tracr substitutions. The principal numbers above require every fixed anchor to be exact, an A/C/G/T-only interval/iBAR, and every interval base Q30+.',
              '- A full tracr must fit in R1. At the typical 150-nt read length and 7-nt capture prefix, intervals longer than 71 nt cannot be completely validated; this is a read-span-limited scan.',
              '- Step 2 barcode/UMI support is joined by exact original read ID from the existing pilot barcode tables. Its inclusion does not imply that a barcode passes GEX cell QC.',
              '- Read abundance is affected by PCR, capture and sequencing; it is not a construct-frequency or recombination-rate estimate.', '',
              '## Files and reproduction', '',
              '- `library_summary.csv`: complete per-library counts and denominator definitions.',
              '- `length_distribution.csv`: all observed lengths, positions, exact-anchor flags and Q30 flags.',
              '- `extended_spacer_sequences.csv`: recurrent ≥25-nt intervals pooled across iBARs/libraries, with original read examples.',
              '- `rearrangement_candidates.csv` and `.fasta`: ≥25-nt exact/Q30 candidates containing an additional full reference guide followed by an internal scaffold, with sequence, iBAR, barcode/UMI and original read evidence.',
              '- `full/<library>/long_spacer_evidence.csv`: per-sequence/iBAR guide annotation and barcode/UMI support.',
              '- `full/<library>/abnormal_reads.tsv.gz`: original abnormal R1 sequences, qualities, read IDs, coordinates and structure scores.',
              '- `submission_record.json`, `full/logs/`, `smoke/logs/tests.log`: jobs, provenance and nine structural boundary tests. Five annotation/internal-scaffold tests also passed.', '',
              'From the repository root, use `submit/submit_grna_spacer_scan.sh` (four-library UGER array), '
              'then `submit/submit_grna_spacer_evidence.sh` with a successful scan prerequisite. '
              'Both require `PROJECT_ROOT` and a fresh `RUN_DIR` (the `full/` directory). '
              'Generate this report with `python scripts/qc_grna_spacer_report.py --run output/grna_spacer_scan_20261023`.', '']
    (args.run / 'report.md').write_text('\n'.join(lines))
    print(json.dumps(dict(raw_reads=total, extended_exact_q30_reads=extended,
                          extended_percent=100*extended/total, suffix_guide_reads=matched,
                          compatible_ibar_reads=compatible, barcode_umi_signatures=molecules,
                          internal_guide_scaffold_reads=rearranged_reads,
                          internal_guide_scaffold_barcode_umis=rearranged_molecules), indent=2))


if __name__ == '__main__':
    main()
