#!/usr/bin/env python3
"""Every special handling of a catalogue record, in one table.

One row per record and one column per handling, so the catalogues stay as built
and the reference knows what to do with each record:

  phix_control         the sequencing spike-in control, found by aligning each
                       record to phiX174: at least 95% of its length at 97%
                       identity. It leaves the reference.
  terminal_repeat_bp   a linear record whose longest terminal repeat lies within
  relabelled_circular  the configured bounds is treated as circular: the repeat
                       is an assembly artefact of a closed molecule, and leaving
                       it in would double-count the reads over it.
  votu                 virus records clustered at the species-level standard
  votu_representative  (95% ANI over 85% of the shorter record). Read mapping
                       enters the representatives only, because the catalogue
                       keeps near-identical copies the alignment cannot separate.
  rna_only             carried from the plasmid catalogue.

A column that does not apply to a record's catalogue holds NA.
"""

import argparse
import csv
import gzip
import shutil
import subprocess
import tempfile
from pathlib import Path

FIELDS = ['record_id', 'catalog', 'phix_control', 'terminal_repeat_bp', 'relabelled_circular',
          'votu', 'votu_representative', 'rna_only']
PHIX_ACCESSION = 'NC_001422.1'


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--plasmid-table', type=Path, required=True)
    p.add_argument('--plasmid-fasta', type=Path, required=True)
    p.add_argument('--virus-records', type=Path, required=True)
    p.add_argument('--virus-fasta', type=Path, required=True)
    p.add_argument('--phix-fasta', type=Path, help=f'phiX174 ({PHIX_ACCESSION}); without it the control is not marked')
    p.add_argument('--votu-min-ani', type=float, required=True)
    p.add_argument('--votu-min-tcov', type=float, required=True)
    p.add_argument('--terminal-repeat-min', type=int, required=True)
    p.add_argument('--terminal-repeat-max', type=int, required=True)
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


def longest_terminal_repeat(sequence, limit):
    for k in range(min(limit, len(sequence) // 2), 0, -1):
        if sequence[:k] == sequence[-k:]:
            return k
    return 0


def phix_controls(sequences, phix, threads):
    """Records that are the spike-in control: >= 95% of their length at 97% identity."""
    if not phix or not Path(phix).exists() or shutil.which('minimap2') is None:
        return set()
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        query = work / 'records.fna'
        with query.open('w') as f:
            for name, sequence in sequences.items():
                f.write(f'>{name}\n{sequence}\n')
        result = subprocess.run(['minimap2', '-x', 'asm5', '-t', str(threads), str(phix), str(query)],
                                capture_output=True, text=True)
        found = set()
        for line in result.stdout.splitlines():
            parts = line.split('\t')
            if len(parts) < 11:
                continue
            name, query_length, matches, block = parts[0], int(parts[1]), int(parts[9]), int(parts[10])
            if block and matches / block >= 0.97 and block / query_length >= 0.95:
                found.add(name)
        return found


def votu_clusters(sequences, min_ani, min_tcov, threads):
    """Greedy species-level clusters: the longest record of a cluster represents it."""
    if shutil.which('blastn') is None or len(sequences) < 2:
        return {name: name for name in sequences}
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        fasta = work / 'virus.fna'
        with fasta.open('w') as f:
            for name, sequence in sequences.items():
                f.write(f'>{name}\n{sequence}\n')
        subprocess.run(['makeblastdb', '-in', str(fasta), '-dbtype', 'nucl', '-out', str(work / 'db')],
                       check=True, capture_output=True)
        result = subprocess.run(
            ['blastn', '-query', str(fasta), '-db', str(work / 'db'), '-outfmt',
             '6 qseqid sseqid pident length qstart qend', '-max_target_seqs', '10000',
             '-num_threads', str(threads), '-perc_identity', str(min_ani - 5)],
            capture_output=True, text=True, check=True)
    pairs = {}
    for line in result.stdout.splitlines():
        query, subject, identity, length, _qs, _qe = line.split('\t')[:6]
        if query == subject:
            continue
        key = (query, subject)
        matched, aligned = pairs.get(key, (0.0, 0))
        pairs[key] = (matched + float(identity) / 100 * int(length), aligned + int(length))
    neighbours = {}
    for (query, subject), (matched, aligned) in pairs.items():
        if not aligned:
            continue
        ani = 100 * matched / aligned
        coverage = 100 * aligned / max(len(sequences[query]), 1)
        if ani >= min_ani and coverage >= min_tcov:
            neighbours.setdefault(query, set()).add(subject)
    representative = {}
    for name in sorted(sequences, key=lambda n: (-len(sequences[n]), n)):
        if name in representative:
            continue
        representative[name] = name
        for other in neighbours.get(name, ()):
            representative.setdefault(other, name)
    return representative


def main():
    a = parse_args()
    if not 0 < a.terminal_repeat_min <= a.terminal_repeat_max:
        raise SystemExit('Terminal repeat bounds must be 0 < min <= max')

    plasmid_flags = {}
    with gzip.open(a.plasmid_table, 'rt') as f:
        for row in csv.DictReader(f, delimiter='\t'):
            plasmid_flags[row['record_id']] = row.get('rna_only', '0')

    plasmids = dict(fasta_records(a.plasmid_fasta))
    viruses = dict(fasta_records(a.virus_fasta))

    phix = phix_controls({**plasmids, **viruses}, a.phix_fasta, a.threads)
    representative = votu_clusters(viruses, a.votu_min_ani, a.votu_min_tcov, a.threads)

    with gzip.open(a.output, 'wt') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(FIELDS)
        for catalog, sequences in (('plasmid', plasmids), ('virus', viruses)):
            for name, sequence in sorted(sequences.items()):
                repeat = longest_terminal_repeat(sequence, a.terminal_repeat_max)
                relabelled = a.terminal_repeat_min <= repeat <= a.terminal_repeat_max
                writer.writerow([
                    name, catalog,
                    '1' if name in phix else '0',
                    repeat if relabelled else 0,
                    '1' if relabelled else '0',
                    representative.get(name, 'NA') if catalog == 'virus' else 'NA',
                    ('1' if representative.get(name) == name else '0') if catalog == 'virus' else 'NA',
                    plasmid_flags.get(name, 'NA') if catalog == 'plasmid' else 'NA',
                ])

    print(f'{len(plasmids)} plasmid and {len(viruses)} virus records; '
          f'{len(phix)} spike-in controls, '
          f'{len(set(representative.values()))} vOTUs')


if __name__ == '__main__':
    main()
