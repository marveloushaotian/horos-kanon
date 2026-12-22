#!/usr/bin/env python3
"""Run plasmidCC once over a batch of samples and split its hits back per sample.

plasmidCC classifies each record on its own, but loading its Centrifuge index
costs about 55 GB whatever the input, so one run covers a batch and every record
gets the call a per-sample run would have given it. Records are named
`<sample>__<record>` for the run and the names are stripped afterwards.

Input traps this works around: the input file must end in .fasta, the output
directory must exist before the run, and `-l 999` is what keeps 1,000 bp contigs
(the option is exclusive).
"""

import argparse
import csv
import gzip
import shutil
import subprocess
from pathlib import Path


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--samples', required=True, help='comma-separated')
    p.add_argument('--linear-dir', type=Path, required=True)
    p.add_argument('--circles-dir', type=Path, required=True)
    p.add_argument('--db', required=True)
    p.add_argument('--threads', type=int, default=1)
    p.add_argument('--out-root', type=Path, required=True)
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


def find(directory, sample):
    for pattern in (f'{sample}.*', f'{sample}_*'):
        found = sorted(Path(directory).glob(pattern))
        if found:
            return found[0]
    return None


def main():
    a = parse_args()
    samples = [s for s in a.samples.split(',') if s]
    work = a.out_root.parent / f'{a.out_root.name}_work'
    if work.exists():
        shutil.rmtree(work)
    (work / 'out').mkdir(parents=True)

    counts = {}
    combined = work / 'all.fasta'
    with combined.open('w') as out:
        for sample in samples:
            counts[sample] = dict(linear=0, circles=0)
            for kind, directory in (('linear', a.linear_dir), ('circles', a.circles_dir)):
                path = find(directory, sample)
                if path is None:
                    raise SystemExit(f'No {kind} FASTA for {sample}')
                for name, sequence in fasta_records(path):
                    # A circle's name carries its hash last; the prefix keeps the
                    # two kinds apart when the hits are split back
                    body = name.split('|')[-1]
                    label = f'{sample}__circ_{body}' if kind == 'circles' else f'{sample}__{name}'
                    out.write(f'>{label}\n{sequence}\n')
                    counts[sample][kind] += 1

    result = subprocess.run(
        ['plasmidCC', '-i', str(combined), '-o', str(work / 'out'), '-n', 'all',
         '-p', a.db, '-t', str(a.threads), '-l', '999', '-k'],
        capture_output=True, text=True)
    if result.returncode != 0:
        raise SystemExit(f'plasmidCC failed: {result.stderr[-800:]}')

    results = work / 'out' / 'all'
    tables = {}
    for name in ('centrifuge_classified', 'centrifuge_results'):
        path = results / f'all_{name}.txt'
        if not path.exists():
            raise SystemExit(f'plasmidCC wrote no {name} table')
        with path.open() as f:
            reader = csv.reader(f, delimiter='\t')
            header = next(reader)
            tables[name] = (header, list(reader))

    for sample in samples:
        for kind in ('linear', 'circles'):
            target = a.out_root / sample / kind
            target.mkdir(parents=True, exist_ok=True)
            written = 0
            for name, (header, rows) in tables.items():
                with (target / f'{name}.tsv').open('w') as out:
                    writer = csv.writer(out, delimiter='\t', lineterminator='\n')
                    writer.writerow(header)
                    prefix = f'{sample}__'
                    for row in rows:
                        if not row or not row[0].startswith(prefix):
                            continue
                        body = row[0][len(prefix):]
                        is_circle = body.startswith('circ_')
                        if (kind == 'circles') != is_circle:
                            continue
                        writer.writerow([body] + row[1:])
                        if name == 'centrifuge_classified':
                            written += 1
            expected = counts[sample][kind]
            if written != expected:
                raise SystemExit(f'{sample} {kind}: plasmidCC classified {written} of {expected} records')
            with (target / 'done.tsv').open('w') as out:
                out.write(f'sample\t{sample}\nkind\t{kind}\nrecords\t{expected}\ndatabase\t{a.db}\n')

    shutil.rmtree(work)
    print(f'{len(samples)} samples, '
          f'{sum(c["linear"] + c["circles"] for c in counts.values())} records')


if __name__ == '__main__':
    main()
