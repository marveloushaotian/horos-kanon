#!/usr/bin/env python3
"""The IMG/PR plasmid criteria for one sample's circles, and their score.

Five criteria, each a yes or no about one circle, and their sum:

  mobility        a plasmid mobility gene: a relaxase, a coupling protein, a
                  type IV secretion ATPase or a replication initiator
  hallmark        a viral hallmark gene, which counts against the circle
  spacers         a CRISPR spacer matches it: something met this sequence
  terminal_repeat a direct terminal repeat, which a phage genome often has
  gene_sharing    proteins shared with a curated plasmid collection

The geNomad pass runs per sample, on that sample's circles alone, because its
score calibration estimates composition from its whole input: scores calibrated
on one sample's circles are what the model was trained on, and the same circles
inside a cohort-wide run would get different scores.

Each reference is a fixed release, named by the parameter that points at it, so
a score can be reproduced.
"""

import argparse
import csv
import gzip
import shutil
import subprocess
import tempfile
from pathlib import Path

FIELDS = ['circle_id', 'length', 'imgpr_mobility', 'imgpr_hallmark', 'imgpr_spacers',
          'imgpr_terminal_repeat', 'imgpr_gene_sharing', 'imgpr_score',
          'g12_chromosome', 'g12_plasmid', 'g12_virus', 'g12_fdr']
MOBILITY = ('relaxase', 'mob', 'tra', 'virb4', 'vird4', 't4cp', 'repa', 'rep_', 'parA')


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--sample', required=True)
    p.add_argument('--circles', type=Path, required=True)
    p.add_argument('--genomad-db', required=True)
    p.add_argument('--spacer-db', required=True)
    p.add_argument('--orit-db', required=True)
    p.add_argument('--plsdb-db', required=True)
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


def terminal_repeat(sequence, limit=1000, minimum=20):
    for k in range(min(limit, len(sequence) // 2), minimum - 1, -1):
        if sequence[:k] == sequence[-k:]:
            return k
    return 0


def main():
    a = parse_args()
    circles = dict(fasta_records(a.circles))
    if not circles:
        with gzip.open(a.output, 'wt') as handle:
            csv.writer(handle, delimiter='\t', lineterminator='\n').writerow(FIELDS)
        return

    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        fasta = work / 'circles.fna'
        with fasta.open('w') as f:
            for name, sequence in circles.items():
                f.write(f'>{name}\n{sequence}\n')

        # geNomad on this sample's circles alone
        genomad = {}
        hallmark = set()
        if shutil.which('genomad'):
            result = subprocess.run(
                ['genomad', 'end-to-end', '--composition', 'auto', '--cleanup',
                 '--threads', str(a.threads), str(fasta), str(work / 'genomad'), a.genomad_db],
                capture_output=True, text=True)
            if result.returncode != 0:
                raise SystemExit(f'geNomad failed: {result.stderr[-600:]}')
            for path in (work / 'genomad').rglob('*aggregated_classification.tsv'):
                with path.open() as f:
                    for row in csv.DictReader(f, delimiter='\t'):
                        genomad[row['seq_name']] = row
            for path in (work / 'genomad').rglob('*_virus_summary.tsv'):
                with path.open() as f:
                    for row in csv.DictReader(f, delimiter='\t'):
                        if int(row.get('n_hallmarks') or 0) > 0:
                            hallmark.add(row['seq_name'])

        # Spacers: one hit is the criterion, so the search stops at one per circle
        spacers = set()
        if shutil.which('blastn'):
            result = subprocess.run(
                ['blastn', '-task', 'blastn-short', '-query', a.spacer_db, '-subject', str(fasta),
                 '-perc_identity', '95', '-qcov_hsp_perc', '95', '-max_target_seqs', '100000',
                 '-num_threads', str(a.threads), '-outfmt', '6 sseqid'],
                capture_output=True, text=True)
            spacers.update(line.strip() for line in result.stdout.splitlines() if line.strip())

        # oriT, and proteins shared with the plasmid collection
        orit = set()
        if shutil.which('blastn'):
            result = subprocess.run(
                ['blastn', '-query', a.orit_db, '-subject', str(fasta), '-perc_identity', '90',
                 '-num_threads', str(a.threads), '-outfmt', '6 sseqid'],
                capture_output=True, text=True)
            orit.update(line.strip() for line in result.stdout.splitlines() if line.strip())

        shared = set()
        mobility = set()
        if shutil.which('prodigal') and shutil.which('blastp'):
            proteins = work / 'proteins.faa'
            subprocess.run(['prodigal', '-i', str(fasta), '-p', 'meta', '-a', str(proteins),
                            '-o', str(work / 'genes.gff'), '-q'], capture_output=True, text=True)
            if proteins.exists() and proteins.stat().st_size:
                result = subprocess.run(
                    ['blastp', '-query', str(proteins), '-subject', a.plsdb_db, '-evalue', '1e-10',
                     '-num_threads', str(a.threads), '-outfmt', '6 qseqid sseqid pident'],
                    capture_output=True, text=True)
                for line in result.stdout.splitlines():
                    query, subject = line.split('\t')[:2]
                    circle = query.rsplit('_', 1)[0]
                    shared.add(circle)
                    if any(key in subject.lower() for key in MOBILITY):
                        mobility.add(circle)

    with gzip.open(a.output, 'wt') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(FIELDS)
        for name, sequence in sorted(circles.items()):
            row = genomad.get(name, {})
            repeat = terminal_repeat(sequence)
            criteria = dict(
                mobility=int(name in mobility or name in orit),
                hallmark=int(name in hallmark),
                spacers=int(name in spacers),
                terminal_repeat=int(repeat > 0),
                gene_sharing=int(name in shared),
            )
            # The hallmark counts against the circle; the others for it
            score = (criteria['mobility'] + criteria['spacers'] + criteria['gene_sharing']
                     - criteria['hallmark'] - criteria['terminal_repeat'])
            writer.writerow([
                name, len(sequence), criteria['mobility'], criteria['hallmark'],
                criteria['spacers'], criteria['terminal_repeat'], criteria['gene_sharing'], score,
                row.get('chromosome_score', ''), row.get('plasmid_score', ''),
                row.get('virus_score', ''), row.get('fdr', ''),
            ])

    print(f'{a.sample}: {len(circles)} circles scored')


if __name__ == '__main__':
    main()
