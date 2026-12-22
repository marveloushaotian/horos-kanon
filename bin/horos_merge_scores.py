#!/usr/bin/env python3
"""Merge the per-sample Horos scores into the cohort tables the catalogues admit from.

Record ids carry the sample, the kind and the body: `S001|circ|f1387688e0b7` for
a circle and `S001|lin|NODE_1020_length_4776_cov_4.4` for a contig. Sample
first, kind explicit, body last, so circular and linear records separate without
a lookup, and only immutable facts go into an id -- tier, class and verdict
change when a rule changes and live in the tables.
"""

import argparse
import csv
import gzip
from collections import Counter
from pathlib import Path

KIND = {'linear': 'lin', 'circles': 'circ'}


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--linear-dir', type=Path, required=True)
    p.add_argument('--circles-dir', type=Path, required=True)
    p.add_argument('--called-dir', type=Path, required=True)
    p.add_argument('--linear-output', type=Path, required=True)
    p.add_argument('--circles-output', type=Path, required=True)
    p.add_argument('--sequence-output', type=Path, required=True)
    p.add_argument('--summary', type=Path, required=True)
    return p.parse_args()


def sample_of(path, suffix):
    return path.name[:-len(suffix)]


def merge(directory, suffix, kind, output):
    counts = Counter()
    files = sorted(directory.glob(f'*{suffix}'))
    with gzip.open(output, 'wt') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(['record_id', 'sample', 'record', 'length', 'score', 'length_bin', 'preset', 'chromosome'])
        for path in files:
            sample = sample_of(path, suffix)
            with gzip.open(path, 'rt') as f:
                for row in csv.DictReader(f, delimiter='\t'):
                    counts['records'] += 1
                    counts[row['preset']] += 1
                    writer.writerow([
                        f'{sample}|{kind}|{row["record"]}', sample, row['record'], row['length'],
                        row['score'], row['length_bin'], row['preset'], row['chromosome'],
                    ])
    counts['samples'] = len(files)
    return counts


def main():
    a = parse_args()
    linear = merge(a.linear_dir, '.scores_linear.tsv.gz', KIND['linear'], a.linear_output)
    circles = merge(a.circles_dir, '.scores_circles.tsv.gz', KIND['circles'], a.circles_output)

    written = 0
    with gzip.open(a.sequence_output, 'wt') as out:
        for path in sorted(a.called_dir.glob('*.called_*.fasta.gz')):
            name = path.name
            sample = name.split('.called_')[0]
            kind = KIND['circles'] if name.endswith('_circles.fasta.gz') else KIND['linear']
            with gzip.open(path, 'rt') as f:
                for line in f:
                    if line.startswith('>'):
                        written += 1
                        out.write(f'>{sample}|{kind}|{line[1:].split()[0]}\n')
                    else:
                        out.write(line)

    with a.summary.open('w') as f:
        f.write('kind\tsamples\trecords\tconservative\tdefault\trelaxed\tnone\n')
        for name, counts in (('linear', linear), ('circles', circles)):
            f.write('\t'.join(str(x) for x in [
                name, counts['samples'], counts['records'], counts['conservative'],
                counts['default'], counts['relaxed'], counts['none'],
            ]) + '\n')
        f.write(f'called_sequences\tNA\t{written}\tNA\tNA\tNA\tNA\n')


if __name__ == '__main__':
    main()
