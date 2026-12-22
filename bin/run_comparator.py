#!/usr/bin/env python3
"""Run one k-mer or pseudoalignment comparator at its published defaults.

Each tool is run as its own documentation says to run it, and its own statistic
is reported: Salmon's read count, sylph's containment ANI, Mash screen's
containment and KMA's template coverage. Nothing is re-scaled to look like
breadth of coverage, because a method's detection rule is part of the method.

Salmon reports no breadth of coverage. It therefore enters the comparison at one
point -- its published threshold of one read -- rather than as a line, and the
benchmark says so instead of inventing a sweep for it.
"""

import argparse
import csv
import gzip
import shutil
import subprocess
from pathlib import Path


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--tool', required=True, choices=['salmon', 'sylph', 'mash_screen', 'kma'])
    p.add_argument('--unit', required=True)
    p.add_argument('--r1', type=Path, required=True)
    p.add_argument('--r2', type=Path, required=True)
    p.add_argument('--reference', type=Path, required=True)
    p.add_argument('--threads', type=int, default=1)
    p.add_argument('--output', type=Path, required=True)
    return p.parse_args()


def need(tool):
    if shutil.which(tool) is None:
        raise SystemExit(f'{tool} is not on PATH')


def run(command, **kwargs):
    result = subprocess.run([str(x) for x in command], capture_output=True, text=True, **kwargs)
    if result.returncode != 0:
        raise SystemExit(f'{command[0]} failed: {result.stderr[-600:]}')
    return result.stdout


def write(path, rows):
    with gzip.open(path, 'wt') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(['record', 'statistic', 'estimate', 'length'])
        writer.writerows(rows)


def main():
    a = parse_args()
    work = Path(f'{a.unit}_{a.tool}')
    work.mkdir(exist_ok=True)
    rows = []

    if a.tool == 'salmon':
        need('salmon')
        run(['salmon', 'index', '-t', a.reference, '-i', work / 'index', '-p', a.threads])
        run(['salmon', 'quant', '-i', work / 'index', '-l', 'A', '-1', a.r1, '-2', a.r2,
             '-o', work / 'quant', '-p', a.threads, '--validateMappings'])
        with (work / 'quant' / 'quant.sf').open() as f:
            for row in csv.DictReader(f, delimiter='\t'):
                reads = float(row['NumReads'])
                rows.append([row['Name'], reads, reads, row['Length']])

    elif a.tool == 'sylph':
        need('sylph')
        run(['sylph', 'sketch', '-i', a.reference, '-o', work / 'db', '-t', a.threads])
        output = run(['sylph', 'profile', str(work / 'db.syldb'), '-1', str(a.r1), '-2', str(a.r2),
                      '-t', str(a.threads)])
        for line in output.splitlines():
            if line.startswith('Sample') or not line.strip():
                continue
            parts = line.split('\t')
            if len(parts) > 3:
                rows.append([parts[1], float(parts[2]) / 100, float(parts[3]), ''])

    elif a.tool == 'mash_screen':
        need('mash')
        run(['mash', 'sketch', '-i', a.reference, '-o', work / 'reference', '-p', a.threads])
        output = run(['mash', 'screen', '-p', str(a.threads), str(work / 'reference.msh'),
                      str(a.r1), str(a.r2)])
        for line in output.splitlines():
            parts = line.split('\t')
            if len(parts) >= 5:
                shared, total = parts[1].split('/')
                rows.append([parts[4].split()[0], float(shared) / float(total), float(parts[0]), ''])

    elif a.tool == 'kma':
        need('kma')
        run(['kma', 'index', '-i', a.reference, '-o', work / 'index'])
        run(['kma', '-ipe', a.r1, a.r2, '-o', work / 'result', '-t_db', work / 'index',
             '-t', a.threads, '-1t1'])
        with (work / 'result.res').open() as f:
            for row in csv.DictReader(f, delimiter='\t'):
                name = (row.get('#Template') or '').strip()
                if name:
                    rows.append([name, float(row['Template_Coverage']) / 100,
                                 float(row['Depth']), row['Template_length']])

    write(a.output, rows)
    print(f'{a.unit} {a.tool}: {len(rows)} records reported')


if __name__ == '__main__':
    main()
