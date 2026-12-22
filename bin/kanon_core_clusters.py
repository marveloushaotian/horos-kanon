#!/usr/bin/env python3
"""The core region of every multi-member cluster's representative.

A cluster's representative carries sequence its members do not. A sample that
holds a member, not the representative, covers only the shared backbone, and a
breadth rule over the whole representative would call it absent. The core region
is the part every member of the cluster covers, and breadth over it is the
second way to pass the coverage screen.

A cluster with one member has no core region: its representative is the only
sequence, and the whole-record breadth is the only question. An object that
holds several representatives -- their sequences being identical, one a rotation
or identical after a terminal-repeat cut -- takes the union of their clusters,
since every member is a variant of that one sequence.
"""

import argparse
import csv
import gzip
import shutil
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--reference', type=Path, required=True)
    p.add_argument('--partition', type=Path, required=True, help='cluster, member')
    p.add_argument('--selection', type=Path, required=True, help='cluster, original, selected')
    p.add_argument('--catalogue', type=Path, required=True, help='the catalogue sequences')
    p.add_argument('--core-regions', type=Path, required=True)
    p.add_argument('--min-identity', type=float, default=0.90)
    p.add_argument('--threads', type=int, default=1)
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
                chunks.append(line.upper())
    if name is not None:
        yield name, ''.join(chunks)


def main():
    a = parse_args()

    # Which object holds each plasmid record
    held = {}
    with (a.reference / 'aliases.tsv').open() as f:
        for row in csv.DictReader(f, delimiter='\t'):
            if row['category'] == 'plasmid':
                if row['via'] != 'sequence':
                    raise SystemExit(f'A plasmid record is not held by its own sequence: {row["source_id"]}')
                held[row['source_id']] = row['reference_id']

    members = defaultdict(list)
    with opener(a.partition) as f:
        reader = csv.reader(f, delimiter='\t')
        for row in reader:
            if len(row) < 2 or row[0] == 'cluster':
                continue
            members[row[0]].append(row[1])

    selected = {}
    with opener(a.selection) as f:
        for row in csv.DictReader(f, delimiter='\t'):
            selected[row['cluster']] = row.get('selected_representative') or row.get('original_representative')

    # An object can hold more than one selected representative: take the union
    by_object = defaultdict(set)
    for cluster, representative in selected.items():
        reference = held.get(representative)
        if reference is None:
            continue
        by_object[reference].update(members.get(cluster, []))

    sequences = dict(fasta_records(a.catalogue))
    reference_sequences = dict(fasta_records(a.reference / 'reference.fasta'))

    rows = []
    if shutil.which('minimap2') is None:
        print('minimap2 is not available: no core regions are written')
    else:
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            for reference, cluster_members in sorted(by_object.items()):
                cluster_members = sorted(set(cluster_members))
                if len(cluster_members) < 2 or reference not in reference_sequences:
                    continue
                target = work / 'representative.fna'
                target.write_text(f'>{reference}\n{reference_sequences[reference]}\n')
                query = work / 'members.fna'
                with query.open('w') as f:
                    for member in cluster_members:
                        if member in sequences:
                            f.write(f'>{member}\n{sequences[member]}\n')
                if not query.stat().st_size:
                    continue
                result = subprocess.run(
                    ['minimap2', '-x', 'asm20', '-c', '-t', str(a.threads), str(target), str(query)],
                    capture_output=True, text=True)
                if result.returncode != 0:
                    raise SystemExit(f'minimap2 failed on {reference}: {result.stderr[:300]}')
                length = len(reference_sequences[reference])
                depth = [0] * length
                seen = defaultdict(list)
                for line in result.stdout.splitlines():
                    parts = line.split('\t')
                    if len(parts) < 12:
                        continue
                    member, start, end = parts[0], int(parts[7]), int(parts[8])
                    matches, block = int(parts[9]), int(parts[10])
                    if block and matches / block >= a.min_identity:
                        seen[member].append((start, min(end, length)))
                if len(seen) < len(cluster_members):
                    # A member that aligns nowhere leaves no shared backbone
                    continue
                for intervals in seen.values():
                    covered = [False] * length
                    for start, end in intervals:
                        for i in range(start, end):
                            covered[i] = True
                    for i, taken in enumerate(covered):
                        depth[i] += taken
                start = None
                for i, value in enumerate(depth + [0]):
                    if value == len(seen) and start is None:
                        start = i
                    elif value != len(seen) and start is not None:
                        rows.append((reference, start, i, len(seen)))
                        start = None

    with gzip.open(a.core_regions, 'wt') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(['reference_id', 'start', 'end', 'cluster_members'])
        writer.writerows(rows)
    print(f'{len(rows)} core regions on {len({row[0] for row in rows})} representatives')


if __name__ == '__main__':
    main()
