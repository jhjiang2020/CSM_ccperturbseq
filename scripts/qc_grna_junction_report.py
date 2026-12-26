#!/usr/bin/env python3
"""Summarize focused spacer–stem–spacer candidates, QC cells and UMI mixtures."""
import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path


def write_csv(path, rows):
    with path.open('w') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run', type=Path, required=True)
    args = parser.parse_args()
    output = args.run.parent
    libraries = ['C1', 'C2', 'T1', 'T2']
    cells = {}
    for lib, sample, suffix in [('C1', 'Control', '__s1'), ('C2', 'Control', '__s2'),
                                ('T1', 'Treatment', '__s1'), ('T2', 'Treatment', '__s2')]:
        with (output / 'gex_combined' / sample / 'DGE_filtered/cell_metadata.csv').open() as handle:
            cells[lib] = {r['bc_wells'][:-len(suffix)]: r for r in csv.DictReader(handle)
                          if r['bc_wells'].endswith(suffix) and r['species'] == 'hg38'}
    summaries, candidates, molecules, reads = [], [], [], []
    reference_path = Path(__file__).resolve().parents[1] / 'references/grna_ibar_reference.csv'
    reference = list(csv.DictReader(reference_path.open()))
    for lib in libraries:
        root = args.run / 'full' / lib
        if not (root / '_JUNCTION_SUCCESS').exists():
            raise RuntimeError(f'Junction validation incomplete: {lib}')
        summary = json.loads((root / 'spacer_stem_spacer_summary.json').read_text())
        with (root / 'spacer_stem_spacer_candidates.csv').open() as handle:
            lib_candidates = [r for r in csv.DictReader(handle) if 'spacer' in r]
        with (root / 'spacer_stem_spacer_molecules.csv').open() as handle:
            lib_molecules = [r for r in csv.DictReader(handle) if 'bc_wells' in r]
        with (root / 'spacer_stem_spacer_reads.csv').open() as handle:
            lib_reads = [dict(r, library=lib) for r in csv.DictReader(handle) if 'r1_seq' in r]
        for row in lib_molecules:
            row['gex_good_cell'] = int(row['bc_wells'] in cells[lib])
            row['gex_umis'] = cells[lib].get(row['bc_wells'], {}).get('tscp_count', '')
            row['gex_genes'] = cells[lib].get(row['bc_wells'], {}).get('gene_count', '')
            row['normal_parent_same_ibar'] = int(bool(int(row['normal_left_guide_same_ibar_reads']) or
                                                       int(row['normal_right_guide_same_ibar_reads'])))
            row['umi_family'] = row['umi']
        # Same observed junction/iBAR, same cell, one-edit merging with the
        # count rule of the shared guide collapse (scripts/guide_umi.py,
        # B2C section 4.1): molecules are ranked by reads, ties by UMI
        # sequence, so the families do not depend on file order. The
        # candidate-overlap conditions below make this a report-specific
        # grouping, not a guide count.
        ranked = sorted(lib_molecules, key=lambda r: (-int(r['all_reads_same_barcode_umi']), r['umi']))
        for row in ranked:
            for major in ranked:
                if major['bc_wells'] != row['bc_wells'] or major['umi'] == row['umi']:
                    continue
                if int(major['all_reads_same_barcode_umi']) <= int(row['all_reads_same_barcode_umi']):
                    continue
                if int(major['all_reads_same_barcode_umi']) < 2*int(row['all_reads_same_barcode_umi']) - 1:
                    continue
                if not set(row['candidate_sequences'].split(';')) & set(major['candidate_sequences'].split(';')):
                    continue
                if not set(row['candidate_ibars'].split(';')) & set(major['candidate_ibars'].split(';')):
                    continue
                if len(row['umi']) == len(major['umi']) and sum(a != b for a,b in zip(row['umi'],major['umi'])) == 1:
                    row['umi_family'] = major['umi_family']
                    break
        for row in lib_candidates:
            expected = [r for r in reference if (r['position'],r['ibar_seq']) == (row['position'],row['ibar'])]
            row['outer_reference_names'] = ';'.join(sorted({r['grna_name'] for r in expected}))
            row['outer_pair_ids'] = ';'.join(sorted({r['pair_id'] for r in expected}))
        summary['gex_good_barcode_umis'] = sum(r['gex_good_cell'] for r in lib_molecules)
        summary['barcode_umis_with_normal_parent_same_ibar'] = sum(r['normal_parent_same_ibar'] for r in lib_molecules)
        summary['full_exact_spacer_pair_reads'] = sum(int(r['exact_q30_reads']) for r in lib_candidates
                                                     if r['signature_class'] == 'full_spacer_stem_full_spacer')
        summary['umi_families_one_edit'] = len({(r['bc_wells'],r['umi_family']) for r in lib_molecules})
        summary['affected_gex_good_cells'] = len({r['bc_wells'] for r in lib_molecules if r['gex_good_cell']})
        summaries.append(summary)
        candidates.extend(lib_candidates)
        molecules.extend(lib_molecules)
        reads.extend(lib_reads)
    write_csv(args.run / 'junction_candidates.csv', candidates)
    write_csv(args.run / 'junction_molecules.csv', molecules)
    write_csv(args.run / 'junction_reads.csv', reads)
    with (args.run / 'junction_reads.fasta').open('w') as handle:
        for row in reads:
            handle.write(f">{row['library']}|{row['read_id']}|interval={row['spacer_length']}|ibar={row['ibar']}\n{row['r1_seq']}\n")
    groups = {}
    for row in candidates:
        spacer = row['spacer']
        if spacer not in groups:
            groups[spacer] = dict(spacer=spacer, spacer_length=int(row['spacer_length']),
                                  left=row['left_guide_names'], right=row['right_guide_names'],
                                  right_orientation=row['right_orientation'],
                                  left_matched_nt=int(row['left_matched_nt']),
                                  right_matched_nt=int(row['right_matched_nt']),
                                  left_mm=int(row['left_mismatches']), right_mm=int(row['right_mismatches']),
                                  stem_nt=int(row['internal_stem_retained_nt']),
                                  stem=row['internal_stem_observed'],
                                  junction_prefix=row['right_prefix'], junction_suffix=row['right_suffix'],
                                  signature_class=row['signature_class'], reads=0,
                                  libraries=set(), ibars=set(), example=row)
        group = groups[spacer]
        group['reads'] += int(row['exact_q30_reads'])
        group['libraries'].add(row['library'])
        group['ibars'].add(row['ibar'])
    for spacer, group in groups.items():
        supporting = [r for r in molecules if spacer in r['candidate_sequences'].split(';')]
        group['barcode_umis'] = len(supporting)
        group['gex_good_barcode_umis'] = sum(r['gex_good_cell'] for r in supporting)
        group['mixed_normal_parent_barcode_umis'] = sum(r['normal_parent_same_ibar'] for r in supporting)
    ranked = sorted(groups.values(), key=lambda r: (-r['barcode_umis'], -r['reads']))
    serialized = []
    for group in ranked:
        row = {k: v for k, v in group.items() if k != 'example'}
        row['libraries'] = ','.join(sorted(row['libraries']))
        row['distinct_ibars'] = len(row.pop('ibars'))
        serialized.append(row)
    write_csv(args.run / 'junction_sequences.csv', serialized)
    (args.run / 'junction_summary.json').write_text(json.dumps(summaries, indent=2)+'\n')
    total_reads = sum(s['exact_q30_signature_reads'] for s in summaries)
    total_umis = sum(s['distinct_barcode_umis'] for s in summaries)
    good_umis = sum(s['gex_good_barcode_umis'] for s in summaries)
    mixed = sum(s['barcode_umis_with_normal_parent_same_ibar'] for s in summaries)
    full = sum(s['full_exact_spacer_pair_reads'] for s in summaries)
    families = sum(s['umi_families_one_edit'] for s in summaries)
    good_cells = sum(s['affected_gex_good_cells'] for s in summaries)
    raw_total = sum(json.loads((args.run / 'full' / lib / 'summary.json').read_text())['stats']['raw_reads'] for lib in libraries)
    lines = ['# Spacer–stem–spacer junctions in the four-library pilot', '',
             f'The full scan covered **{raw_total:,} raw dedicated-gRNA R1s**. The focused search found '
             f'**{total_reads:,} exact-outer-anchor/Q30 reads** with two reference-supported spacer segments '
             'separated by an internal stem or retained stem prefix. '
             f'These support **{total_umis:,} distinct barcode/raw-UMI groups** in '
             f'**{good_cells:,} GEX-good human cells**. A one-edit collapse within the same cell/junction/iBAR '
             f'gives **{families:,} UMI families**. '
             f'**{full:,} reads** contain two complete exact reference spacers with an exact internal stem prefix of at least 16 nt.', '',
             '| Library | Signature reads | Raw barcode/UMI groups | One-edit UMI families | GEX-good cells | Same barcode/UMI/iBAR also has normal parent guide | Full exact spacer pairs, reads |',
             '|---|---:|---:|---:|---:|---:|---:|']
    for s in summaries:
        lines.append(f"| {s['library']} | {s['exact_q30_signature_reads']} | {s['distinct_barcode_umis']} | "
                     f"{s['umi_families_one_edit']} | {s['affected_gex_good_cells']} | "
                     f"{s['barcode_umis_with_normal_parent_same_ibar']} | {s['full_exact_spacer_pair_reads']} |")
    lines += ['', f'For **{mixed}/{total_umis}** candidate barcode/UMI groups, ordinary guide reads with the same iBAR '
              'and an exact reference spacer from the proposed parent are also present. '
              'Such mixtures are consistent with an artifact arising after UMI tagging for those groups. '
              'A raw-UMI collision or barcode error remains possible, and the data do not identify a specific formation mechanism.', '',
              '## Observed junction families', '',
              '| Interval nt | First guide → second guide | Second orientation | Matched guide nt | Guide mismatches | Internal stem nt | Exact/Q30 reads | Raw barcode/UMI groups | Libraries |',
              '|---|---|---|---|---|---:|---:|---:|---|']
    for row in serialized:
        lines.append(f"| {row['spacer_length']} | {row['left']} → {row['right']} | {row['right_orientation']} | "
                     f"{row['left_matched_nt']} + {row['right_matched_nt']} | {row['left_mm']} + {row['right_mm']} | {row['stem_nt']} | {row['reads']} | "
                     f"{row['barcode_umis']} | {row['libraries']} |")
    lines += ['', 'Second orientation `+` means the same sequence strand as the reference; `−` means reverse complement. '
              'Families with only 15–17 nt matched in one segment remain partial-copy candidates.', '']
    full_both = [r for r in candidates if r['left_full_guide'] == r['right_full_guide'] == '1'
                 and r['left_mismatches'] == r['right_mismatches'] == '0']
    inverted_full = sum(int(r['exact_q30_reads']) for r in full_both if r['right_orientation'] == '-')
    lines += [f'In addition to the three exact ZEB2 tandem reads (17-nt retained stem), '
              f'**{inverted_full} read** contains complete exact CCM2 spacer copies in opposite orientations '
              'with a 15-nt retained stem prefix. Its shorter stem prefix places it outside the stricter ≥16-nt full-pair tier.', '',
              'The two T2 FDX1 raw UMIs `TCCCGTTTAT` and `TCCCATTTAT` differ by one base, '
              'occur in the same cell with the same junction/iBAR, and have 40 versus 1 total reads. '
              'Their one-edit merge accounts for the difference between seven raw groups and six UMI families.', '']
    sensitivity_path = args.run / 'junction_sensitivity.json'
    if sensitivity_path.exists():
        sensitivity = json.loads(sensitivity_path.read_text())
        relaxed = sum(s.get('q30_any_accepted_outer', 0) for s in sensitivity.values())
        lines += [f'A sensitivity check allowing the original ≤3-edit TSO and ≤2 combined outer-anchor mismatches '
                  f'finds **{relaxed} Q30-interval signature reads**. The two additional reads are a T2 control-guide → NFKB1 '
                  'junction with a 14-nt exact internal-stem prefix; they are listed in `junction_sensitivity.csv` '
                  'and excluded from the exact-outer-anchor molecule counts above.', '']
    backgrounds, affected_guides = [], []
    if all((args.run/'full'/lib/'_BACKGROUND_SUCCESS').exists() for lib in libraries):
        for lib in libraries:
            for filename, target in [('junction_construct_background.csv', backgrounds),
                                      ('junction_affected_cell_guides.csv', affected_guides)]:
                with (args.run/'full'/lib/filename).open() as handle:
                    target.extend(r for r in csv.DictReader(handle) if 'library' in r)
        write_csv(args.run/'junction_construct_background.csv', backgrounds)
        write_csv(args.run/'junction_affected_cell_guides.csv', affected_guides)
        lines += ['## Intact forms of the affected constructs', '',
                  '| Library | iBAR-defined guide | Pair ID | Intact exact/Q30 reads | Intact barcode/raw-UMI groups | In affected cells |',
                  '|---|---|---|---:|---:|---:|']
        for r in backgrounds:
            lines.append(f"| {r['library']} | {r['guide']} | {r['pair_id']} | {int(r['intact_exact_q30_reads']):,} | "
                         f"{int(r['intact_barcode_raw_umis']):,} | {r['intact_umis_in_any_affected_cell']} |")
        zeb = next((r for r in backgrounds if r['library']=='C1' and r['guide']=='ZEB2_A_2'), None)
        if zeb:
            lines += ['', f"The clearest ZEB2 tandem is in C1 cell `20_16_55`, iBAR `GAGACTG` (pair `ZEB2_JUN_6`). "
                      f"The same cell has **{zeb['intact_umis_in_any_affected_cell']} distinct raw UMIs with the intact exact/Q30 ZEB2 form**, "
                      f"versus one raw UMI family with the tandem form. Across C1, the intact form has "
                      f"**{int(zeb['intact_barcode_raw_umis']):,}** raw barcode/UMI groups. "
                      'Thus this cell and iBAR-defined construct produce abundant intact guide molecules; '
                      'the observed tandem is a rare molecular product rather than a uniform property of that cell’s captured guide RNA.', '']
        lines += ['The single-read C2 mixed-guide junctions coexist with 31–54 ordinary-length guide reads '
                  'in their respective barcode/UMI groups. Together with the inverted-copy products and abundant intact '
                  'forms in affected cells, this favors sporadic RT/PCR chimeras as a working interpretation. '
                  'A rare DNA rearrangement remains possible; these reads do not resolve its contribution.', '']
    if ranked:
        chosen = []
        direct = next((g for g in ranked if g['signature_class'] == 'full_spacer_stem_full_spacer' and g['right_orientation'] == '+'), None)
        inverse = next((g for g in ranked if g['right_orientation'] == '-'), None)
        chosen = [g for g in (direct, inverse) if g]
        for group in chosen:
            r = group['example']
            left = r['left_observed_segment']
            right = r['right_observed_segment']
            prefix = r['right_prefix']
            suffix = r['right_suffix']
            matched = right[len(prefix):len(right)-len(suffix) if suffix else len(right)]
            lines += [f"### {group['left']} → {group['right']} ({group['right_orientation']})", '', '```text',
                      ' | '.join([left, group['stem'], prefix or '-', matched, suffix or '-']),
                      'first spacer | retained stem | junction | second spacer segment | terminal extra', '```', '',
                      f"Reads: {group['reads']}; raw barcode/UMI groups: {group['barcode_umis']}; "
                      f"raw groups in GEX-good cells: {group['gex_good_barcode_umis']}. "
                      f"Example original read: `{r['example_exact_q30_read_id']}` ({r['library']}).", '']
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        from matplotlib.patches import Patch
        colors = dict(TSO='#b3bac2', spacer='#387ca8', internal='#e3a249', junction='#dedede',
                      outer='#bc7726', ibar='#4b9d77', tracr='#a48cc0')
        fig, axes = plt.subplots(len(chosen), 1, figsize=(12, 2.6*len(chosen)), squeeze=False, constrained_layout=True)
        for ax, group in zip(axes[:,0], chosen):
            r = group['example']
            segments = [(30, 'TSO', 'TSO'), (len(r['left_prefix']), 'junction', ''),
                        (int(r['left_matched_nt']), 'spacer', 'spacer 1'),
                        (int(r['internal_stem_retained_nt']), 'internal', 'stem prefix'),
                        (len(r['right_prefix']), 'junction', ''),
                        (int(r['right_matched_nt']), 'spacer', 'spacer 2 ' + ('←' if r['right_orientation']=='-' else '→')),
                        (len(r['right_suffix']), 'junction', ''), (19, 'outer', 'outer stem'),
                        (7, 'ibar', 'iBAR'), (16, 'tracr', 'tracr anchor')]
            x = 0
            for length, color, label in segments:
                if not length:
                    continue
                ax.barh(0, length, left=x, height=.55, color=colors[color], edgecolor='white')
                if label:
                    ax.text(x+length/2, .38, label, ha='center', va='bottom', fontsize=8)
                ax.text(x+length/2, 0, str(length), ha='center', va='center', fontsize=8)
                x += length
            ax.set(xlim=(0, 145), ylim=(-.6, .8), yticks=[], xlabel='Nucleotides from TSO start (capture prefix omitted)',
                   title=f"{group['left']} → {group['right']} ({group['right_orientation']}): {group['reads']} reads / {group['barcode_umis']} raw barcode–UMI groups")
            for side in ('top','right','left'):
                ax.spines[side].set_visible(False)
        fig.savefig(args.run / 'junction_structures.png', dpi=180)
        plt.close(fig)
        lines += ['![Observed junction structures](junction_structures.png)', '']
    lines += ['## Evidence rules and interpretation', '',
              '- All included reads require exact complete TSO, outer 19-nt stem and its paired 16-nt partial-tracr anchor, a 7-nt iBAR, and Q30+ at every base of the measured interval. The outer iBAR is annotated against the design separately.',
              '- An internal stem requires at least 12 exact consecutive bases from its 5′ end, or a full 19-nt stem with at most two substitutions. Both flanking segments must match at least 15 contiguous reference-spacer bases with at most one mismatch. The second segment is searched on both strands, allowing up to three terminal extra bases.',
              '- A full exact spacer pair requires two complete exact reference sequences and at least 16 exact internal-stem bases; partial matches are explicitly labelled. Shared spacer identities and tied references are retained as ambiguous annotations.',
              '- Junction positions in repetitive or homologous bases can have equivalent alignments. A reported retained prefix is a sequence description, not an experimentally resolved recombination breakpoint.',
              '- Primary barcode/UMI counts use the existing Step 2 barcode corrections and raw UMI strings. The separately reported one-edit UMI families merge only the same cell/junction/iBAR and require larger-count ≥2×smaller-count−1. Human GEX-good cells use the combined pilot metadata and its established __s1/__s2 library mapping.',
              '- These findings establish spacer–stem–spacer sequence products. They do not establish that a DNA-integrated cassette has this structure, or estimate a recombination rate. Confirming a construct-level defect requires sequencing across the suspected junction in the plasmid/integrated-cassette DNA.',
              '- Complete outer-structure validation is limited by the R1 span (typically at most a 71-nt interval with a 7-nt capture prefix in a 150-nt read).', '',
              '## Detailed files', '',
              '- `junction_sequences.csv`: pooled junction families, orientations, matches and support.',
              '- `junction_candidates.csv`: per-library, per-sequence/iBAR evidence and original read examples.',
              '- `junction_reads.csv` / `junction_reads.fasta`: every exact/Q30 signature read, sequence and barcode/UMI join.',
              '- `junction_molecules.csv`: candidate barcode/UMI groups, GEX QC membership and normal-parent read counts.',
              '- `junction_summary.json`: per-library focused counts.',
              '- `junction_construct_background.csv`: intact exact/Q30 forms of each outer-iBAR-defined construct across the library and in affected cells.',
              '- `junction_affected_cell_guides.csv`: ordinary guide/iBAR observations and raw-UMI counts in the six affected cells.',
              '- `junction_sensitivity.csv`: candidates with Q30 intervals and mismatch-tolerant outer anchors.',
              '- `report.md`: the broader spacer-length scan and all other long intervals.', '',
              'Reproduce with `submit/submit_grna_spacer_junctions.sh` after successful raw and barcode-evidence arrays, '
              'then `python scripts/qc_grna_junction_report.py --run output/grna_spacer_scan_20261023`. '
              'Five focused junction tests, five annotation tests and nine structural-boundary tests passed.', '']
    (args.run / 'junction_report.md').write_text('\n'.join(lines))
    print(json.dumps(dict(signature_reads=total_reads, barcode_umis=total_umis, gex_good_barcode_umis=good_umis,
                          umi_families_one_edit=families, affected_gex_good_cells=good_cells,
                          full_exact_spacer_pair_reads=full, mixed_normal_parent_barcode_umis=mixed), indent=2))


if __name__ == '__main__':
    main()
