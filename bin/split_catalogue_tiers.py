#!/usr/bin/env python3
"""Turn Horos's presets into the catalogue's nested tiers, and set the conflicts aside.

The tiers are nested by construction: t1 is what the conservative preset
admitted, t2 adds the default preset, t3 adds the relaxed one. A record is in
every tier at or below the strictest one it reached, so a count at t2 includes
t1 and the three tiers are a single ladder rather than three sets.

Phage outranks plasmid: a called record the virus catalogue holds goes to the
conflict table as a possible phage-plasmid instead of into a tier. It is listed,
not deleted -- a phage-plasmid is a real thing and the conflict is the evidence
for it.
"""

import argparse
import csv
import gzip
from pathlib import Path

TIERS = (('t1', ('conservative',)),
         ('t2', ('conservative', 'default')),
         ('t3', ('conservative', 'default', 'relaxed')))


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--kind', required=True, choices=['linear', 'circles'])
    p.add_argument('--scores', type=Path, required=True)
    p.add_argument('--sequences', type=Path, required=True)
    p.add_argument('--virus-records', type=Path, required=True)
    p.add_argument('--virus-fasta', type=Path)
    p.add_argument('--table', type=Path, required=True)
    p.add_argument('--conflicts', type=Path, required=True)
    p.add_argument('--tier-prefix', required=True)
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


def main():
    a = parse_args()
    wanted_kind = 'circ' if a.kind == 'circles' else 'lin'

    # A virus record's id carries the contig it came from, so a plasmid call on
    # the same contig is the same sequence under another name
    viral = set()
    with opener(a.virus_records) as f:
        for row in csv.DictReader(f, delimiter='\t'):
            record = row['record_id']
            viral.add(record)
            body = record.split('|prov')[0]
            viral.add(body)
            parts = body.split('|')
            if len(parts) >= 3:
                viral.add(f'{parts[0]}|{wanted_kind}|{"|".join(parts[2:])}')

    admitted = {}
    conflicts = []
    with opener(a.scores) as f, opener(a.table, 'wt') as table:
        writer = csv.writer(table, delimiter='\t', lineterminator='\n')
        writer.writerow(['record_id', 'sample', 'sequence_kind', 'length', 'score',
                         'length_bin', 'preset', 'tier', 'decision'])
        for row in csv.DictReader(f, delimiter='\t'):
            record = row['record_id']
            if f'|{wanted_kind}|' not in record:
                continue
            preset = row['preset']
            if preset == 'none':
                writer.writerow([record, row['sample'], a.kind, row['length'], row['score'],
                                 row['length_bin'], preset, 'NA', 'not_called'])
                continue
            if record in viral:
                conflicts.append((record, row['sample'], row['score'], preset,
                                  'in_virus_catalogue'))
                writer.writerow([record, row['sample'], a.kind, row['length'], row['score'],
                                 row['length_bin'], preset, 'NA', 'phage_plasmid_conflict'])
                continue
            tier = next(name for name, presets in TIERS if preset in presets)
            admitted[record] = tier
            writer.writerow([record, row['sample'], a.kind, row['length'], row['score'],
                             row['length_bin'], preset, tier, 'admitted'])

    with opener(a.conflicts, 'wt') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(['record_id', 'sample', 'score', 'preset', 'reason'])
        writer.writerows(sorted(conflicts))

    # Nested: a record admitted at t1 is written to t1, t2 and t3
    order = {name: i for i, (name, _presets) in enumerate(TIERS)}
    handles = {name: gzip.open(f'{a.tier_prefix}_{name}.fasta.gz', 'wt') for name, _p in TIERS}
    try:
        for name, sequence in fasta_records(a.sequences):
            tier = admitted.get(name)
            if tier is None:
                continue
            for other in order:
                if order[other] >= order[tier]:
                    handles[other].write(f'>{name}\n')
                    for i in range(0, len(sequence), 60):
                        handles[other].write(sequence[i:i + 60] + '\n')
    finally:
        for handle in handles.values():
            handle.close()

    print(f'{len(admitted)} {a.kind} records admitted, {len(conflicts)} phage-plasmid conflicts')


if __name__ == '__main__':
    main()
