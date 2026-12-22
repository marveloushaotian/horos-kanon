#!/usr/bin/env python3
"""CRISPR spacer hits per record, over a batch of co-abundance windows.

A spacer is a record of a past infection: a host that carries a spacer matching a
sequence met that sequence. Spacers match plasmids as well as phages, so the
count is evidence that the sequence is mobile, not that it is viral.

The collection is streamed as reads through one index of all the windows'
representatives, so the whole collection is read once per batch rather than once
per window. The search is `--end-to-end --score-min L,-6,0 -N 1 -L 20 -k 100`:
a spacer is short, so the alignment must be end to end, and a few mismatches are
expected because a protospacer drifts.

`-k 100` caps the alignments kept per spacer. The cap is part of the feature,
not an implementation limit: the model was trained on counts with the same cap,
and a record at the cap is reported as being at the cap rather than as having
exactly 100 spacers.
"""

import argparse
import gzip
import shutil
import subprocess
from collections import defaultdict
from pathlib import Path

CAP = 100


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--batch', required=True)
    p.add_argument('--coabundance-dir', type=Path, required=True)
    p.add_argument('--spacer-db', type=Path, required=True, help='FASTA of non-redundant spacers')
    p.add_argument('--threads', type=int, default=1)
    p.add_argument('--out-dir', type=Path, required=True)
    return p.parse_args()


def main():
    a = parse_args()
    staging = Path(str(a.out_dir) + '.staging')
    if staging.exists():
        shutil.rmtree(staging)
    staging.mkdir(parents=True)
    work = staging / 'work'
    work.mkdir()
    log = staging / 'spacers.log'

    windows = sorted(d for d in a.coabundance_dir.iterdir() if d.is_dir())
    subjects = work / 'subjects.fna'
    members = []
    lengths = {}
    with subjects.open('w') as out:
        for window in windows:
            name = window.name.replace('_coabundance', '')
            fasta = window / 'representatives.fna.gz'
            if not fasta.exists():
                raise SystemExit(f'{window} has no representatives')
            current = None
            with gzip.open(fasta, 'rt') as f:
                for line in f:
                    if line.startswith('>'):
                        current = f'{name}|{line[1:].split()[0]}'
                        lengths[current] = 0
                        out.write(f'>{current}\n')
                    else:
                        lengths[current] = lengths.get(current, 0) + len(line.strip())
                        out.write(line)
            table = window / 'members.tsv'
            for row in table.read_text().splitlines()[1:]:
                member, representative = row.split('\t')
                members.append((member, f'{name}|{representative}'))

    def run(command):
        with log.open('a') as handle:
            handle.write('$ ' + ' '.join(str(x) for x in command) + '\n')
            handle.flush()
            result = subprocess.run([str(x) for x in command], stdout=handle, stderr=handle)
        if result.returncode != 0:
            raise SystemExit(f'Failed: {" ".join(str(x) for x in command)} (see {log})')

    run(['bowtie2-build', '--threads', a.threads, subjects, work / 'index'])

    hits = defaultdict(set)
    perfect = defaultdict(set)
    capped = set()
    per_spacer = defaultdict(int)
    with log.open('a') as handle:
        reader = subprocess.Popen(['zcat', '-f', str(a.spacer_db)], stdout=subprocess.PIPE, stderr=handle)
        search = subprocess.Popen(
            ['bowtie2', '-x', str(work / 'index'), '-f', '-U', '-', '--end-to-end',
             '--score-min', 'L,-6,0', '-N', '1', '-L', '20', '-k', str(CAP),
             '--no-unal', '--no-hd', '-p', str(a.threads)],
            stdin=reader.stdout, stdout=subprocess.PIPE, stderr=handle, text=True)
        reader.stdout.close()
        for line in search.stdout:
            parts = line.rstrip('\n').split('\t')
            if len(parts) < 12:
                continue
            spacer, subject = parts[0], parts[2]
            edits = next((int(f[5:]) for f in parts[11:] if f.startswith('NM:i:')), None)
            hits[subject].add(spacer)
            per_spacer[spacer] += 1
            if per_spacer[spacer] >= CAP:
                capped.add(spacer)
            if edits == 0:
                perfect[subject].add(spacer)
        if search.wait() or reader.wait():
            raise SystemExit(f'The spacer search failed (see {log})')

    by_sample = defaultdict(list)
    for member, representative in members:
        sample, contig = member.split('__', 1)
        count = len(hits.get(representative, ()))
        length = lengths.get(representative, 0)
        by_sample[sample].append((contig, count,
                                 f'{1000 * count / length:.4f}' if length else '',
                                 len(perfect.get(representative, ())),
                                 '1' if any(s in capped for s in hits.get(representative, ())) else '0'))

    for sample, rows in by_sample.items():
        with (staging / f'{sample}.spacers.tsv').open('w') as handle:
            handle.write('contig\tspacers\tspacers_per_kb\tperfect_spacers\tat_alignment_cap\n')
            for row in sorted(rows):
                handle.write('\t'.join(str(x) for x in row) + '\n')

    with (staging / 'done.tsv').open('w') as handle:
        handle.write(f'batch\t{a.batch}\nwindows\t{len(windows)}\n'
                     f'samples\t{len(by_sample)}\nrepresentatives\t{len(lengths)}\n'
                     f'alignment_cap\t{CAP}\n')

    shutil.rmtree(work)
    if a.out_dir.exists():
        shutil.rmtree(a.out_dir)
    staging.rename(a.out_dir)
    hit = sum(1 for value in hits.values() if value)
    print(f'batch {a.batch}: {hit} of {len(lengths)} representatives hit by at least one spacer')


if __name__ == '__main__':
    main()
