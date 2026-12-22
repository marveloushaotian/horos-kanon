#!/usr/bin/env python3
"""Collect the chromosome calls of the four callers that make them.

4CAC, geNomad, Platon and PlasMAAG each label contigs chromosomal. Each caller's
own canonical table is read, not a FASTA copy of its calls, and the output has
one row per called contig with the callers that called it.

Nothing here decides that a contig is a chromosome: the chromosome catalogue
needs a low Horos score as well, and a contig in the plasmid or virus catalogue
is accounted for there whatever a caller said.
"""

import argparse
import csv
import gzip
from collections import defaultdict
from pathlib import Path


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--sample', required=True)
    p.add_argument('--fourcac', type=Path, nargs='?')
    p.add_argument('--genomad', type=Path, nargs='?')
    p.add_argument('--platon', type=Path, nargs='?')
    p.add_argument('--plasmaag', type=Path, nargs='?')
    p.add_argument('--output', type=Path, required=True)
    return p.parse_args()


def rows(path, pattern=None, delimiter='\t'):
    if not path or not Path(path).exists():
        return
    path = Path(path)
    if path.is_dir():
        for found in sorted(path.glob(pattern or '*.tsv')):
            with found.open() as f:
                yield from csv.DictReader(f, delimiter=delimiter)
        return
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt') as f:
        yield from csv.DictReader(f, delimiter=delimiter)


def main():
    a = parse_args()
    callers = defaultdict(set)
    detail = defaultdict(dict)

    for row in rows(a.fourcac):
        name = row.get('contig') or row.get('seq_name')
        label = (row.get('class') or '').lower()
        if name and label.startswith(('pro', 'chr', 'bact')):
            callers[name].add('4cac')
            detail[name]['fourcac_class'] = row.get('class', '')
            # 4CAC labels some chromosome contigs eukaryotic only; they stay
            # chromosome contigs and the label is kept
            detail[name]['fourcac_eukarya_only'] = '1' if label.startswith('euk') else '0'

    for row in rows(a.genomad, pattern='*aggregated_classification.tsv'):
        name = row.get('seq_name')
        if not name:
            continue
        scores = {kind: float(row.get(f'{kind}_score', 0) or 0)
                  for kind in ('chromosome', 'plasmid', 'virus')}
        best = max(scores, key=scores.get)
        detail[name]['genomad_class'] = best
        if best == 'chromosome':
            callers[name].add('genomad')

    for row in rows(a.platon):
        name = row.get('ID') or row.get('id')
        # Platon's chromosome call is a negative replicon distribution score
        if name and row.get('RDS') not in (None, '') and float(row['RDS']) < 0:
            callers[name].add('platon')
            detail[name]['platon_rds'] = row['RDS']

    for row in rows(a.plasmaag, pattern='*classification.tsv'):
        name = row.get('contig')
        if name and (row.get('class') or '').lower().startswith('chr'):
            if row.get('sample') in (None, '', a.sample):
                callers[name].add('plasmaag')

    columns = ['contig', 'chromosome_steps', 'fourcac_class', 'fourcac_eukarya_only',
               'genomad_class', 'platon_rds']
    with a.output.open('w') as out:
        out.write('\t'.join(columns) + '\n')
        for contig in sorted(callers):
            row = detail[contig]
            out.write('\t'.join([
                contig, ','.join(sorted(callers[contig])),
                row.get('fourcac_class', 'NA'), row.get('fourcac_eukarya_only', 'NA'),
                row.get('genomad_class', 'NA'), row.get('platon_rds', 'NA'),
            ]) + '\n')


if __name__ == '__main__':
    main()
