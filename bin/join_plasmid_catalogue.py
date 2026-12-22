#!/usr/bin/env python3
"""Join the circular and linear tiers into one plasmid catalogue.

This step decides nothing of its own. Every record keeps the tier its owning step
gave it, `confidence` is the strictest tier it reached and `sequence_kind` keeps
circles and linear contigs apart.

Nothing is deduplicated: the same plasmid seen in 40 subjects is 40
observations, and collapsing them would turn a prevalence into a one.

A record whose only genes are ribosomal RNA is flagged `rna_only` and goes no
further: it is a fragment of a ribosomal operon, not a plasmid, and the flag
rather than a deletion keeps the record and its evidence.
"""

import argparse
import csv
import gzip
import shutil
import subprocess
import tempfile
from pathlib import Path

TIERS = ('t1', 't2', 't3')


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--circular-table', type=Path, required=True)
    p.add_argument('--circular-dir', type=Path, required=True)
    p.add_argument('--linear-table', type=Path, required=True)
    p.add_argument('--linear-dir', type=Path, required=True)
    p.add_argument('--table', type=Path, required=True)
    p.add_argument('--tier-prefix', required=True)
    p.add_argument('--threads', type=int, default=1)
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


def read_table(path):
    with gzip.open(path, 'rt') as f:
        return {row['record_id']: row for row in csv.DictReader(f, delimiter='\t')
                if row['decision'] == 'admitted'}


def tier_file(directory, tier):
    found = sorted(Path(directory).glob(f'*_{tier}.fasta.gz'))
    return found[0] if found else None


def rna_only_records(sequences, threads):
    """Records with a 16S or 23S rRNA and no predicted protein."""
    if shutil.which('barrnap') is None or shutil.which('prodigal') is None:
        return set()
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        fasta = work / 'records.fna'
        with fasta.open('w') as f:
            for name, sequence in sequences.items():
                f.write(f'>{name}\n{sequence}\n')
        rrna = subprocess.run(['barrnap', '--threads', str(threads), str(fasta)],
                              capture_output=True, text=True)
        with_rrna = set()
        for line in rrna.stdout.splitlines():
            if line.startswith('#') or '\t' not in line:
                continue
            parts = line.split('\t')
            if any(gene in parts[8] for gene in ('16S', '23S')):
                with_rrna.add(parts[0])
        genes = subprocess.run(['prodigal', '-i', str(fasta), '-p', 'meta', '-f', 'sco',
                                '-o', str(work / 'genes.sco'), '-q'],
                               capture_output=True, text=True)
        with_protein = set()
        current = None
        if genes.returncode == 0:
            for line in (work / 'genes.sco').read_text().splitlines():
                if line.startswith('# Sequence Data'):
                    for field in line.split(';'):
                        if field.strip().startswith('seqhdr='):
                            current = field.split('=', 1)[1].strip().strip('"').split()[0]
                elif line.startswith('>') and current:
                    with_protein.add(current)
        return with_rrna - with_protein


def main():
    a = parse_args()
    circular = read_table(a.circular_table)
    linear = read_table(a.linear_table)

    sequences = {}
    kinds = {}
    for kind, directory in (('circular', a.circular_dir), ('linear', a.linear_dir)):
        path = tier_file(directory, 't3')
        if path:
            for name, sequence in fasta_records(path):
                sequences[name] = sequence
                kinds[name] = kind

    flagged = rna_only_records(sequences, a.threads)

    with gzip.open(a.table, 'wt') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(['record_id', 'sample', 'sequence_kind', 'length', 'score',
                         'confidence', 'rna_only'])
        for source in (circular, linear):
            for record, row in sorted(source.items()):
                if record not in sequences:
                    continue
                writer.writerow([record, row['sample'], kinds[record], row['length'],
                                 row['score'], row['tier'], '1' if record in flagged else '0'])

    # The tiers as one catalogue per tier, the flagged records left out of all
    # three because nothing downstream reads them
    for tier in TIERS:
        with gzip.open(f'{a.tier_prefix}_{tier}.fasta.gz', 'wt') as out:
            for directory in (a.circular_dir, a.linear_dir):
                path = tier_file(directory, tier)
                if not path:
                    continue
                for name, sequence in fasta_records(path):
                    if name in flagged:
                        continue
                    out.write(f'>{name}\n')
                    for i in range(0, len(sequence), 60):
                        out.write(sequence[i:i + 60] + '\n')

    print(f'{len(circular)} circular and {len(linear)} linear records, '
          f'{len(flagged)} flagged rna_only')


if __name__ == '__main__':
    main()
