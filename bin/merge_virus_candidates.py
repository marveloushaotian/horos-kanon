#!/usr/bin/env python3
"""Collect the virus calls of four callers into one candidate set per sample.

4CAC, geNomad, VIBRANT and VirSorter2 each call viral sequences on the same
assembly. Every record takes its sequence from the assembly, so a call is a
contig or an interval of one, never a caller's own copy of the sequence.

A call is not always a whole contig: an excised provirus is an interval, one
contig can yield several, and the callers name them differently (a fragment
suffix, a `||N_partial` suffix). Intervals of one contig that overlap are
merged, and the record keeps the callers that produced it, so an absent or
excluded caller removes only its own evidence. This set is not a decision: it is
what CheckV scores, and only CheckV's grade admits a record to the catalogue.
"""

import argparse
import csv
import gzip
import re
from collections import defaultdict
from pathlib import Path


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--sample', required=True)
    p.add_argument('--contigs', type=Path, required=True)
    p.add_argument('--fourcac', type=Path, nargs='?')
    p.add_argument('--genomad', type=Path, nargs='?')
    p.add_argument('--vibrant', type=Path, nargs='?')
    p.add_argument('--virsorter2', type=Path, nargs='?')
    p.add_argument('--fasta', type=Path, required=True)
    p.add_argument('--table', type=Path, required=True)
    return p.parse_args()


def opener(path):
    return gzip.open(path, 'rt') if str(path).endswith('.gz') else open(path)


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


def rows(path, delimiter='\t'):
    if not path or not Path(path).exists():
        return
    if Path(path).is_dir():
        for found in sorted(Path(path).glob('*_virus_summary.tsv')):
            with open(found) as f:
                yield from csv.DictReader(f, delimiter='\t')
        return
    with opener(path) as f:
        yield from csv.DictReader(f, delimiter=delimiter)


def main():
    a = parse_args()
    lengths = {}
    sequences = {}
    for name, sequence in fasta_records(a.contigs):
        lengths[name] = len(sequence)
        sequences[name] = sequence

    # contig -> {(start, end): set of callers}; coordinates are 0-based, half open
    calls = defaultdict(lambda: defaultdict(set))

    for row in rows(a.fourcac):
        name = row.get('contig') or row.get('seq_name') or ''
        if name in lengths and (row.get('class') or '').lower().startswith(('vir', 'phage')):
            calls[name][(0, lengths[name])].add('4cac')

    for row in rows(a.genomad):
        name = (row.get('seq_name') or '').split('|provirus')[0]
        if name in lengths:
            start, end = 0, lengths[name]
            coordinates = row.get('coordinates') or ''
            if '-' in coordinates:
                first, last = coordinates.split('-')
                start, end = int(first) - 1, int(last)
            calls[name][(start, min(end, lengths[name]))].add('genomad')

    for row in rows(a.vibrant):
        name = (row.get('scaffold') or '').split('_fragment')[0]
        if name in lengths:
            calls[name][(0, lengths[name])].add('vibrant')

    for row in rows(a.virsorter2):
        raw = row.get('seqname') or ''
        name = raw.split('||')[0]
        if name not in lengths:
            continue
        start, end = 0, lengths[name]
        # ||N_partial is an excised provirus; ||full and ||lt2gene are whole contigs
        if '_partial' in raw:
            match = re.search(r'\|\|(\d+)_partial', raw)
            if match and (row.get('trim_bp_start') or '').isdigit():
                start = int(row['trim_bp_start']) - 1
                end = int(row.get('trim_bp_end') or lengths[name])
        calls[name][(start, min(end, lengths[name]))].add('virsorter2')

    written = 0
    with gzip.open(a.fasta, 'wt') as fasta, a.table.open('w') as table:
        table.write('record_id\tsample\tcontig\tstart\tend\tlength\tsources\trecord_class\n')
        for contig in sorted(calls):
            # Merge overlapping intervals of one contig, keeping every caller
            intervals = sorted(calls[contig].items())
            merged = []
            for (start, end), sources in intervals:
                if merged and start <= merged[-1][1]:
                    merged[-1][1] = max(merged[-1][1], end)
                    merged[-1][2] |= sources
                else:
                    merged.append([start, end, set(sources)])
            for index, (start, end, sources) in enumerate(merged, start=1):
                whole = start == 0 and end == lengths[contig]
                record = f'{a.sample}|vir|{contig}' if whole else f'{a.sample}|vir|{contig}|prov{index}'
                sequence = sequences[contig][start:end]
                fasta.write(f'>{record}\n')
                for i in range(0, len(sequence), 60):
                    fasta.write(sequence[i:i + 60] + '\n')
                table.write('\t'.join([
                    record, a.sample, contig, str(start), str(end), str(end - start),
                    ','.join(sorted(sources)), 'contig' if whole else 'provirus',
                ]) + '\n')
                written += 1
    if not written:
        # No call from any caller is a valid empty result
        pass


if __name__ == '__main__':
    main()
