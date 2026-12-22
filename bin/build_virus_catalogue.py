#!/usr/bin/env python3
"""The virus catalogue: the candidates CheckV placed at medium quality or better.

One rule decides membership -- CheckV's quality is Complete, High-quality or
Medium-quality -- and it is the same rule that bars a record from the plasmid
tiers, so the pipeline has one definition of viral.

A provirus is published trimmed to its viral region, so its host flanks reach no
annotation and no read mapping. Both files are written: `virus_catalogue.fasta`
holds whole records, which the containment search needs, and
`virus_catalogue_trimmed.fasta` holds the trimmed ones, which read mapping uses.

CheckV's `Complete` is a tool quality label, not a count of biologically
complete viral genomes: the circular candidates had their terminal overlap
removed upstream, which removes their direct-terminal-repeat evidence, while
other routes to `Complete` still apply. Circular origin and CheckV quality are
reported in separate columns for that reason.
"""

import argparse
import csv
import gzip
from pathlib import Path

ADMITTED = ('Complete', 'High-quality', 'Medium-quality')


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--candidates-dir', type=Path, required=True)
    p.add_argument('--checkv-dir', type=Path, required=True)
    p.add_argument('--fasta', type=Path, required=True)
    p.add_argument('--trimmed', type=Path, required=True)
    p.add_argument('--records', type=Path, required=True)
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
                chunks.append(line)
    if name is not None:
        yield name, ''.join(chunks)


def write(handle, name, sequence):
    handle.write(f'>{name}\n')
    for i in range(0, len(sequence), 60):
        handle.write(sequence[i:i + 60] + '\n')


def main():
    a = parse_args()

    quality = {}
    for path in sorted(a.checkv_dir.glob('*checkv_quality_summary.tsv.gz')):
        with gzip.open(path, 'rt') as f:
            for row in csv.DictReader(f, delimiter='\t'):
                quality[row['contig_id']] = row

    counts = dict(candidates=0, admitted=0, proviruses=0)
    with gzip.open(a.fasta, 'wt') as whole, gzip.open(a.trimmed, 'wt') as trimmed, \
            gzip.open(a.records, 'wt') as records:
        writer = csv.writer(records, delimiter='\t', lineterminator='\n')
        writer.writerow(['record_id', 'sample', 'record_class', 'provirus', 'checkv_quality',
                         'completeness', 'contamination', 'length', 'trimmed_length', 'sources'])
        for path in sorted(a.candidates_dir.glob('*.fasta.gz')):
            table = path.with_name(path.name.replace('.fasta.gz', '.tsv'))
            sources = {}
            if table.exists():
                with table.open() as f:
                    sources = {row['record_id']: row for row in csv.DictReader(f, delimiter='\t')}
            for name, sequence in fasta_records(path):
                counts['candidates'] += 1
                grade = quality.get(name)
                if not grade or grade['checkv_quality'] not in ADMITTED:
                    continue
                counts['admitted'] += 1
                provirus = grade.get('provirus', 'No') == 'Yes'
                counts['proviruses'] += provirus
                start, end = 0, len(sequence)
                region = grade.get('region_coords_bp') or ''
                if provirus and '-' in region:
                    first, last = region.split('-')[:2]
                    start, end = max(int(first) - 1, 0), min(int(last), len(sequence))
                source = sources.get(name, {})
                record = f'{name}|prov1' if provirus else name
                write(whole, record, sequence)
                write(trimmed, record, sequence[start:end])
                writer.writerow([
                    record, source.get('sample', name.split('|')[0]),
                    source.get('record_class', 'contig'), 'Yes' if provirus else 'No',
                    grade['checkv_quality'], grade.get('completeness', 'NA'),
                    grade.get('contamination', 'NA'), len(sequence), end - start,
                    source.get('sources', 'NA'),
                ])

    print(f"{counts['admitted']} of {counts['candidates']} candidates admitted, "
          f"{counts['proviruses']} of them trimmed proviruses")


if __name__ == '__main__':
    main()
