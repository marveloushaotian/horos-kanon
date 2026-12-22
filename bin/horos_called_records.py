#!/usr/bin/env python3
"""Write the sequences of the records Horos called at any preset.

The catalogue steps admit by preset, so they need the sequence of every record
that reached one. A record called at no preset keeps its score in the score
table and contributes no sequence.
"""

import argparse
import csv
import gzip
from pathlib import Path


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--scores', type=Path, required=True)
    p.add_argument('--sequences', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--sample', default='')
    return p.parse_args()


def opener(path, mode='rt'):
    return gzip.open(path, mode) if str(path).endswith('.gz') else open(path, mode)


def fasta_records(path):
    name, chunks = None, []
    with opener(path) as f:
        for line in f:
            line = line.rstrip('\n')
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
    called = set()
    with opener(a.scores) as f:
        for row in csv.DictReader(f, delimiter='\t'):
            if row['preset'] != 'none':
                called.add(row['record'])

    written = 0
    with gzip.open(a.output, 'wt') as out:
        if a.sequences.exists():
            for name, sequence in fasta_records(a.sequences):
                if name in called:
                    out.write(f'>{name}\n')
                    for i in range(0, len(sequence), 60):
                        out.write(sequence[i:i + 60] + '\n')
                    written += 1
    if written != len(called):
        # A called record with no sequence means the score table and the
        # sequences came from different runs
        raise SystemExit(f'{len(called) - written} called records have no sequence in {a.sequences}')


if __name__ == '__main__':
    main()
