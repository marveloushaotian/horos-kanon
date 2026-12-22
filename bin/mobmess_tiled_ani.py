#!/usr/bin/env python3
"""One shard of the all-against-all alignment the clustering reads.

The catalogue is large enough that one alignment job would not finish, so the
query sequences are split into shards by their sorted order. Sharding is exact:
each pair is aligned on its own and nothing is normalised across the input, so
the shard count changes wall clock only.

Reported per pair: average nucleotide identity over the merged alignment and
coverage of the shorter sequence, which is what the containment rule weighs.
"""

import argparse
import csv
import gzip
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--sequences', type=Path, required=True)
    p.add_argument('--shard', required=True)
    p.add_argument('--shards', type=int, required=True)
    p.add_argument('--min-similarity', type=float, required=True)
    p.add_argument('--min-coverage', type=float, required=True)
    p.add_argument('--threads', type=int, default=1)
    p.add_argument('--output', type=Path, required=True)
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
    names = sorted(sequences)
    index = int(a.shard) - 1
    queries = [name for i, name in enumerate(names) if i % a.shards == index]

    rows = []
    if queries:
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            query_fasta = work / 'query.fna'
            with query_fasta.open('w') as f:
                for name in queries:
                    f.write(f'>{name}\n{sequences[name]}\n')
            subject_fasta = work / 'subject.fna'
            with subject_fasta.open('w') as f:
                for name in names:
                    f.write(f'>{name}\n{sequences[name]}\n')
            result = subprocess.run(
                ['minimap2', '-x', 'asm10', '-c', '-N', '500', '-t', str(a.threads),
                 str(subject_fasta), str(query_fasta)],
                capture_output=True, text=True)
            if result.returncode != 0:
                raise SystemExit(f'minimap2 failed: {result.stderr[:400]}')
            pairs = defaultdict(lambda: [0.0, 0, []])
            for line in result.stdout.splitlines():
                parts = line.split('\t')
                if len(parts) < 12:
                    continue
                query, q_start, q_end, subject = parts[0], int(parts[2]), int(parts[3]), parts[5]
                matches, block = int(parts[9]), int(parts[10])
                if query == subject or not block:
                    continue
                entry = pairs[(query, subject)]
                entry[0] += matches
                entry[1] += block
                entry[2].append((q_start, q_end))
            for (query, subject), (matches, block, intervals) in pairs.items():
                merged = []
                for start, end in sorted(intervals):
                    if merged and start <= merged[-1][1]:
                        merged[-1][1] = max(merged[-1][1], end)
                    else:
                        merged.append([start, end])
                aligned = sum(end - start for start, end in merged)
                shorter = min(len(sequences[query]), len(sequences[subject]))
                identity = matches / block
                coverage = aligned / shorter if shorter else 0.0
                if identity >= a.min_similarity and coverage >= a.min_coverage:
                    rows.append((query, subject, f'{identity:.6f}', f'{min(coverage, 1.0):.6f}'))

    with gzip.open(a.output, 'wt') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(['query', 'subject', 'ani', 'coverage'])
        writer.writerows(sorted(rows))
    print(f'shard {a.shard}: {len(queries)} queries, {len(rows)} pairs above the thresholds')


if __name__ == '__main__':
    main()
