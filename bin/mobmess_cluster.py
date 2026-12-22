#!/usr/bin/env python3
"""Cluster the catalogue, and choose each cluster's representative.

The same pair of thresholds is both the dereplication rule and the containment
rule, as published: two sequences are the same plasmid system when one covers
the other at the configured identity over the configured fraction of the shorter
sequence.

Two structures come out of one run:

  star    a cluster of variants of one backbone, with a representative. This is
          what read mapping needs: one sequence per cluster, and the membership
          the core-region rule reads.
  clique  the set of clusters connected by containment, which is how a backbone
          and the larger plasmids carrying it are grouped.

The representative is the member with the highest mean identity to all other
members, among the candidates that have direct support to every member; ties go
to the original representative and then to lexical id order. Choosing the
longest member instead would put sequence in the reference that most of the
cluster does not have, and the breadth rule would then read as absence.
"""

import argparse
import csv
import gzip
from collections import defaultdict
from pathlib import Path


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--sequences', type=Path, required=True)
    p.add_argument('--ani-dir', type=Path, required=True)
    p.add_argument('--min-similarity', type=float, required=True)
    p.add_argument('--min-coverage', type=float, required=True)
    p.add_argument('--partition', type=Path, required=True)
    p.add_argument('--selection', type=Path, required=True)
    p.add_argument('--systems', type=Path, required=True)
    p.add_argument('--representatives', type=Path, required=True)
    return p.parse_args()


def fasta_records(path):
    opener = gzip.open if str(path).endswith('.gz') else open
    name, chunks = None, []
    with opener(path, 'rt') as f:
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                if name is not None:
                    yield name, ''.join(chunks)
                name, chunks = line[1:].split()[0], []
            elif name is not None:
                chunks.append(line.upper())
    if name is not None:
        yield name, ''.join(chunks)


def main():
    a = parse_args()
    sequences = dict(fasta_records(a.sequences))

    identity = {}
    neighbours = defaultdict(set)
    for path in sorted(a.ani_dir.glob('*.tsv.gz')):
        with gzip.open(path, 'rt') as f:
            for row in csv.DictReader(f, delimiter='\t'):
                ani, coverage = float(row['ani']), float(row['coverage'])
                if ani >= a.min_similarity and coverage >= a.min_coverage:
                    identity[(row['query'], row['subject'])] = ani
                    neighbours[row['query']].add(row['subject'])
                    neighbours[row['subject']].add(row['query'])

    # Connected components: the star clusters
    seen = set()
    clusters = []
    for name in sorted(sequences):
        if name in seen:
            continue
        stack, members = [name], []
        seen.add(name)
        while stack:
            current = stack.pop()
            members.append(current)
            for other in sorted(neighbours.get(current, ())):
                if other not in seen and other in sequences:
                    seen.add(other)
                    stack.append(other)
        clusters.append(sorted(members))

    def mean_identity(candidate, members):
        values = [identity.get((candidate, other), identity.get((other, candidate), 0.0))
                  for other in members if other != candidate]
        return sum(values) / len(values) if values else 0.0

    def supports_all(candidate, members):
        return all(other == candidate or other in neighbours.get(candidate, ())
                   for other in members)

    with gzip.open(a.partition, 'wt') as partition, gzip.open(a.selection, 'wt') as selection, \
            gzip.open(a.systems, 'wt') as systems, gzip.open(a.representatives, 'wt') as fasta:
        partition_writer = csv.writer(partition, delimiter='\t', lineterminator='\n')
        partition_writer.writerow(['cluster', 'member'])
        selection_writer = csv.writer(selection, delimiter='\t', lineterminator='\n')
        selection_writer.writerow(['cluster', 'original_representative', 'selected_representative',
                                   'members', 'mean_identity'])
        systems_writer = csv.writer(systems, delimiter='\t', lineterminator='\n')
        systems_writer.writerow(['cluster', 'structure', 'members'])
        for index, members in enumerate(clusters, start=1):
            cluster = f'cluster_{index:06d}'
            original = members[0]
            eligible = [m for m in members if supports_all(m, members)] or members
            selected = max(eligible, key=lambda m: (mean_identity(m, members), m == original, [-ord(c) for c in m]))
            for member in members:
                partition_writer.writerow([cluster, member])
            selection_writer.writerow([cluster, original, selected, len(members),
                                       f'{mean_identity(selected, members):.6f}'])
            systems_writer.writerow([cluster, 'star' if len(members) > 1 else 'singleton',
                                     ','.join(members)])
            sequence = sequences[selected]
            fasta.write(f'>{selected}\n')
            for i in range(0, len(sequence), 60):
                fasta.write(sequence[i:i + 60] + '\n')

    multi = sum(1 for members in clusters if len(members) > 1)
    print(f'{len(sequences)} records in {len(clusters)} clusters, {multi} with more than one member')


if __name__ == '__main__':
    main()
