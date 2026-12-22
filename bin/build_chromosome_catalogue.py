#!/usr/bin/env python3
"""One class for every contig of a sample, and the chromosome contigs as a FASTA.

This step runs no tool. Every caller wrote its verdict during the per-sample
band, Horos scored every record, and the two catalogues already took what they
took; this reads them and gives each contig exactly one class:

  in_plasmid_catalogue        the plasmid catalogue holds it
  in_virus_catalogue          the virus catalogue holds it
  accounted_for_by_a_circle   a circle of its own sample explains it end to end
  model_plasmid_call          Horos called it, but no catalogue admitted it
  undetermined                the score is between the chromosome cutoff and the
                              plasmid thresholds: the model cannot tell
  no_chromosome_call          below the cutoff, but no caller called it chromosome
  chromosome                  below the cutoff and called by at least one caller

The chromosome catalogue is contig level and sample-specific. It is not
dereplicated and it is not a genome catalogue: it exists so that reads from a
sample's own chromosomes compete for the fragments a plasmid record would
otherwise collect.
"""

import argparse
import csv
import gzip
from pathlib import Path

BINS = ((1000, 2000, '1-2 kb'), (2000, 5000, '2-5 kb'), (5000, 10000, '5-10 kb'), (10000, float('inf'), '>=10 kb'))


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--sample', required=True)
    p.add_argument('--contigs', type=Path, required=True)
    p.add_argument('--chromosome-candidates', type=Path, required=True)
    p.add_argument('--scores', type=Path, required=True)
    p.add_argument('--plasmid-table', type=Path, required=True)
    p.add_argument('--virus-records', type=Path, required=True)
    p.add_argument('--cutoffs', type=Path, required=True)
    p.add_argument('--min-length', type=int, required=True)
    p.add_argument('--fasta', type=Path, required=True)
    p.add_argument('--classes', type=Path, required=True)
    p.add_argument('--containment')
    return p.parse_args()


def opener(path, mode='rt'):
    return gzip.open(path, mode) if str(path).endswith('.gz') else open(path, mode)


def fasta_records(path):
    name, chunks = None, []
    with opener(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                if name is not None:
                    yield name, ''.join(chunks)
                name, chunks = line[1:].split()[0], []
            elif name is not None:
                chunks.append(line)
    if name is not None:
        yield name, ''.join(chunks)


def length_bin(length):
    for low, high, name in BINS:
        if low <= length < high:
            return name
    return None


def main():
    a = parse_args()

    cutoffs = {}
    with a.cutoffs.open() as f:
        for row in csv.DictReader(f, delimiter='\t'):
            if row['records'] == 'linear':
                cutoffs[row['length_bin']] = (float(row['chromosome_below']),
                                              float(row['relaxed_threshold']))

    callers = {}
    with a.chromosome_candidates.open() as f:
        for row in csv.DictReader(f, delimiter='\t'):
            callers[row['contig']] = row

    scores = {}
    with opener(a.scores) as f:
        for row in csv.DictReader(f, delimiter='\t'):
            scores[row['record']] = row

    in_plasmid = {}
    with opener(a.plasmid_table) as f:
        for row in csv.DictReader(f, delimiter='\t'):
            if row['sample'] != a.sample:
                continue
            body = row['record_id'].split('|', 2)[-1]
            in_plasmid[body] = row['confidence']

    in_virus = set()
    with opener(a.virus_records) as f:
        for row in csv.DictReader(f, delimiter='\t'):
            if row['sample'] == a.sample:
                in_virus.add(row['record_id'].split('|', 2)[-1].split('|prov')[0])

    accounted = set()
    if a.containment and Path(a.containment).exists():
        with opener(a.containment) as f:
            for row in csv.DictReader(f, delimiter='\t'):
                if row['sample'] == a.sample and row['outcome'] == 'contained':
                    accounted.add(row['record_id'].split('|', 2)[-1])

    below_floor = 0
    counts = {}
    with gzip.open(a.fasta, 'wt') as fasta, opener(a.classes, 'wt') as classes:
        writer = csv.writer(classes, delimiter='\t', lineterminator='\n')
        writer.writerow(['contig', 'length', 'class', 'score', 'tier', 'chromosome_steps',
                         'fourcac_eukarya_only'])
        for contig, sequence in fasta_records(a.contigs):
            length = len(sequence)
            row = scores.get(contig, {})
            score = row.get('score', 'NA')
            called = callers.get(contig, {})
            if contig in in_plasmid:
                label = 'in_plasmid_catalogue'
            elif contig in in_virus:
                label = 'in_virus_catalogue'
            elif contig in accounted:
                label = 'accounted_for_by_a_circle'
            elif length < a.min_length:
                # Below the floor the model does not score: counted only
                below_floor += 1
                continue
            elif row.get('preset', 'none') != 'none':
                label = 'model_plasmid_call'
            else:
                name = length_bin(length)
                cutoff, relaxed = cutoffs.get(name, (0.0, 1.0))
                value = float(score) if score not in ('NA', '') else 1.0
                if value >= cutoff:
                    label = 'undetermined'
                elif not called:
                    label = 'no_chromosome_call'
                else:
                    label = 'chromosome'
                    fasta.write(f'>{contig}\n')
                    for i in range(0, len(sequence), 60):
                        fasta.write(sequence[i:i + 60] + '\n')
            counts[label] = counts.get(label, 0) + 1
            writer.writerow([contig, length, label, score, in_plasmid.get(contig, 'NA'),
                             called.get('chromosome_steps', 'NA'),
                             called.get('fourcac_eukarya_only', 'NA')])

    print(f'{a.sample}: ' + ', '.join(f'{name} {n}' for name, n in sorted(counts.items()))
          + f', {below_floor} contigs below {a.min_length} bp counted only')


if __name__ == '__main__':
    main()
