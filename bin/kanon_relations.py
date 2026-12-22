#!/usr/bin/env python3
"""The candidate seam positions of every plasmid record"""

import argparse
import csv
import gzip
import subprocess
from pathlib import Path


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--reference', type=Path, required=True, help='the prepared reference directory')
    p.add_argument('--catalogue', type=Path, required=True, help='the catalogue record table')
    p.add_argument('--identity', type=float, required=True)
    p.add_argument('--min-length', type=int, default=300)
    p.add_argument('--threads', type=int, default=1)
    p.add_argument('--seam-positions', type=Path, required=True)
    return p.parse_args()


def main():
    a = parse_args()
    fasta = a.reference / 'reference.fasta'
    if not fasta.exists():
        raise SystemExit(f'{fasta} does not exist')

    plasmid_objects = set()
    with (a.reference / 'objects.tsv').open() as f:
        for row in csv.DictReader(f, delimiter='\t'):
            if 'plasmid' in row['categories'].split(';'):
                plasmid_objects.add(row['reference_id'])

    # asm10 admits the divergence a 99%-identity rule has to see to reject it
    result = subprocess.run(
        ['minimap2', '-x', 'asm10', '-c', '-t', str(a.threads), '-N', '200',
         str(fasta), str(fasta)],
        capture_output=True, text=True)
    if result.returncode != 0:
        raise SystemExit(f'minimap2 failed: {result.stderr[:400]}')

    positions = {}
    for line in result.stdout.splitlines():
        parts = line.split('\t')
        if len(parts) < 12:
            continue
        query, _qlen, q_start, q_end, _strand, subject = parts[0], int(parts[1]), int(parts[2]), int(parts[3]), parts[4], parts[5]
        matches, block = int(parts[9]), int(parts[10])
        if query == subject or not block:
            continue
        if query not in plasmid_objects:
            continue
        identity = matches / block
        if block < a.min_length or identity < a.identity:
            continue

        # Both ends of the alignment: a junction is a place where the shared
        # stretch stops, so the position is informative at either end
        for position in (q_start, q_end):
            key = (query, position)
            if identity > positions.get(key, (0.0, ''))[0]:
                positions[key] = (identity, subject)

    with gzip.open(a.seam_positions, 'wt') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(['reference_id', 'position', 'identity', 'partner'])
        for (record, position), (identity, partner) in sorted(positions.items()):
            writer.writerow([record, position, f'{identity:.6f}', partner])

    print(f'{len(positions)} candidate seam positions on '
          f'{len({record for record, _p in positions})} plasmid objects')


if __name__ == '__main__':
    main()
