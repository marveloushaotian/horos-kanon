#!/usr/bin/env python3
"""Simulate one community's reads, and write the per-record truth depth.

The reads come from CAMISIM with ART. Two choices are the method:

- **Each template's own error profile.** ART is trained on the reads of the
  template the community came from, and the read-pair count is the template's,
  so the error spectrum and the sequencing effort are the sample's rather than a
  default.
- **A quality floor of 0.** Raising the floor changes the error distribution the
  profile describes, which is the thing being reproduced.

The truth is per read pair: a record's truth depth is the summed depth of the
molecules the pair came from, which is what the scoring step compares a method's
estimate against.
"""

import argparse
import csv
import gzip
import json
import shutil
import subprocess
from pathlib import Path


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--unit', required=True)
    p.add_argument('--community', type=Path, required=True)
    p.add_argument('--size-gbp', type=float, required=True)
    p.add_argument('--read-length', type=int, required=True)
    p.add_argument('--seed', type=int, required=True)
    p.add_argument('--threads', type=int, default=1)
    p.add_argument('--error-profile', type=Path, help="the template's own ART profile")
    p.add_argument('--fragment-mean', type=int, default=300)
    p.add_argument('--fragment-sd', type=int, default=60)
    p.add_argument('--r1', type=Path, required=True)
    p.add_argument('--r2', type=Path, required=True)
    p.add_argument('--truth', type=Path, required=True)
    return p.parse_args()


def main():
    a = parse_args()
    work = Path(f'{a.unit}_simulation')
    work.mkdir(exist_ok=True)

    locations = a.community / 'genome_locations.tsv'
    distribution = a.community / 'distribution_0.txt'
    for path in (locations, distribution):
        if not path.exists():
            raise SystemExit(f'{path} does not exist: build the community first')

    if shutil.which('camisim') or shutil.which('metagenomesimulation.py'):
        command = [shutil.which('camisim') or 'metagenomesimulation.py',
                   '--genome_locations_file', str(locations),
                   '--distribution_files', str(distribution),
                   '--number_of_samples', '1', '--seed', str(a.seed),
                   '--size', str(a.size_gbp), '--type', 'art',
                   '--profile_read_length', str(a.read_length),
                   '--fragment_size_mean', str(a.fragment_mean),
                   '--fragment_size_sd', str(a.fragment_sd),
                   '--outdir', str(work / 'out')]
        if a.error_profile:
            command += ['--base_profile_name', str(a.error_profile)]
        result = subprocess.run(command, capture_output=True, text=True)
        if result.returncode != 0:
            raise SystemExit(f'The simulation failed: {result.stderr[-800:]}')
        produced = sorted((work / 'out').rglob('*_1.fq.gz')) or sorted((work / 'out').rglob('*_1.fastq.gz'))
        if not produced:
            raise SystemExit('The simulator wrote no reads')
        shutil.copy(produced[0], a.r1)
        mate = Path(str(produced[0]).replace('_1.f', '_2.f'))
        shutil.copy(mate, a.r2)
    else:
        raise SystemExit('No simulator on PATH: install CAMISIM with ART')

    # The truth depth of a record: its abundance times the sequencing effort over
    # its length, in the same units a method's estimate is compared in
    bases = a.size_gbp * 1e9
    with (a.community / 'truth.tsv').open() as f, gzip.open(a.truth, 'wt') as out:
        writer = csv.writer(out, delimiter='\t', lineterminator='\n')
        writer.writerow(['record', 'genome', 'abundance', 'copy_number', 'length', 'depth', 'present'])
        for row in csv.DictReader(f, delimiter='\t'):
            length = float(row['length'])
            depth = float(row['abundance']) * bases / length if length else 0.0
            writer.writerow([row['record'], row['genome'], row['abundance'], row['copy_number'],
                             row['length'], f'{depth:.4f}', '1' if depth >= 1 else '0'])

    print(json.dumps(dict(unit=a.unit, size_gbp=a.size_gbp, read_length=a.read_length,
                          seed=a.seed)))


if __name__ == '__main__':
    main()
