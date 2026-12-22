#!/usr/bin/env python3
"""Co-abundance across a window of one subject's samples.

A plasmid and its host rise and fall together, and a plasmid shared between
hosts does not. The feature is the behaviour of a contig's abundance across the
samples of one subject, which is why the unit is a window of that subject's time
series and not a single sample.

Three steps:

1. The window's contigs are pooled and dereplicated by containment with
   `cd-hit-est -c 0.99 -aS 0.9`: a contig joins a longer representative it is at
   least 99% identical to over at least 90% of its own length. Without this the
   same contig assembled at two time points would be two series. The memory
   limit is set rather than left at 0, because an unlimited word table makes
   some pools run for hours.
2. Every sample's reads are counted on the representatives.
3. The features are computed per representative and given to each member: how
   many samples of the window carry it, its mean and maximum depth there, how
   its depth correlates with the window's total, and how far its depth is from
   the sample's median -- the quantity that separates a multi-copy plasmid from
   the chromosome it sits beside.
"""

import argparse
import csv
import gzip
import shutil
import statistics
import subprocess
from collections import defaultdict
from pathlib import Path


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--window', required=True)
    p.add_argument('--samples', required=True, help='comma-separated, in timepoint order')
    p.add_argument('--features-dir', type=Path, required=True)
    p.add_argument('--reads-dir', type=Path, required=True)
    p.add_argument('--cdhit-memory-mb', type=int, required=True)
    p.add_argument('--threads', type=int, default=1)
    p.add_argument('--out-dir', type=Path, required=True)
    return p.parse_args()


def run(command, log):
    with Path(log).open('a') as handle:
        handle.write('$ ' + ' '.join(str(x) for x in command) + '\n')
        handle.flush()
        result = subprocess.run([str(x) for x in command], stdout=handle, stderr=handle)
    if result.returncode != 0:
        raise SystemExit(f'Failed: {" ".join(str(x) for x in command)} (see {log})')


def find(directory, *patterns):
    for pattern in patterns:
        found = sorted(Path(directory).glob(pattern))
        if found:
            return found[0]
    return None


def main():
    a = parse_args()
    samples = [s for s in a.samples.split(',') if s]
    staging = Path(str(a.out_dir) + '.staging')
    if staging.exists():
        shutil.rmtree(staging)
    (staging / 'coabundance').mkdir(parents=True)
    work = staging / 'work'
    work.mkdir()
    log = staging / 'coabundance.log'

    # The pool, each contig named <sample>__<contig> so a member keeps its sample
    pool = work / 'pool.fna'
    contigs = {}
    with pool.open('w') as out:
        for sample in samples:
            fasta = find(a.features_dir, f'{sample}_features/contigs.min*.fna', f'{sample}/contigs.min*.fna')
            if fasta is None:
                raise SystemExit(f'No contigs for {sample} in {a.features_dir}')
            name = None
            for line in fasta.read_text().splitlines():
                if line.startswith('>'):
                    name = line[1:].split()[0]
                    contigs[f'{sample}__{name}'] = sample
                    out.write(f'>{sample}__{name}\n')
                else:
                    out.write(line + '\n')

    representatives = work / 'representatives.fna'
    run(['cd-hit-est', '-i', pool, '-o', representatives, '-c', '0.99', '-aS', '0.9', '-n', '10',
         '-M', a.cdhit_memory_mb, '-T', a.threads, '-d', '0'], log)

    members = {}
    cluster_members = defaultdict(list)
    current, names = None, []
    for line in Path(str(representatives) + '.clstr').read_text().splitlines():
        if line.startswith('>Cluster'):
            if names:
                if current is None:
                    raise SystemExit('A cd-hit cluster has no representative')
                for member in names:
                    members[member] = current
                    cluster_members[current].append(member)
            current, names = None, []
            continue
        name = line.split('>', 1)[1].split('...', 1)[0]
        names.append(name)
        if line.rstrip().endswith('*'):
            current = name
    if names:
        for member in names:
            members[member] = current
            cluster_members[current].append(member)

    # Read counts of every sample on the representatives
    counts = defaultdict(dict)
    lengths = {}
    for sample in samples:
        reads = sorted(a.reads_dir.glob(f'{sample}_qc_*.fastq.gz')) or sorted(a.reads_dir.glob(f'{sample}*_[12].fastq.gz'))
        if len(reads) < 2:
            raise SystemExit(f'No read pair for {sample} in {a.reads_dir}')
        table = work / f'{sample}.coverm.tsv'
        run(['coverm', 'contig', '--reference', representatives, '-1', reads[0], '-2', reads[1],
             '-m', 'length', 'count', 'mean', 'covered_bases', '--contig-end-exclusion', '75',
             '--min-read-percent-identity', '97', '-t', a.threads, '--output-file', table], log)
        with table.open() as f:
            for row in csv.reader(f, delimiter='\t'):
                if not row or row[0] in ('Contig', 'contig'):
                    continue
                name, length, count, mean, covered = row[0], int(float(row[1])), float(row[2]), float(row[3]), float(row[4])
                lengths[name] = length
                counts[name][sample] = dict(count=count, mean=mean, covered=covered)

    # Per sample, the median depth over the representatives it covers
    medians = {}
    for sample in samples:
        values = [entry[sample]['mean'] for entry in counts.values()
                  if sample in entry and entry[sample]['mean'] > 0]
        medians[sample] = statistics.median(values) if values else 0.0

    totals = {sample: sum(entry.get(sample, {}).get('mean', 0.0) for entry in counts.values())
              for sample in samples}

    columns = ['coab_samples', 'coab_mean_depth', 'coab_max_depth', 'coab_depth_cv',
               'coab_depth_ratio_median', 'coab_correlation_with_total', 'coab_window_size']
    rows = {}
    for representative, per_sample in counts.items():
        depths = [per_sample.get(sample, {}).get('mean', 0.0) for sample in samples]
        present = [d for d in depths if d > 0]
        ratios = [d / medians[s] for s, d in zip(samples, depths) if medians[s]]
        correlation = ''
        if len(samples) > 2 and len(set(depths)) > 1:
            total_series = [totals[s] for s in samples]
            if len(set(total_series)) > 1:
                correlation = f'{statistics.correlation(depths, total_series):.4f}'
        rows[representative] = dict(
            coab_samples=len(present),
            coab_mean_depth=f'{statistics.fmean(depths):.4f}',
            coab_max_depth=f'{max(depths):.4f}' if depths else '0',
            coab_depth_cv=f'{statistics.pstdev(depths) / statistics.fmean(depths):.4f}'
            if depths and statistics.fmean(depths) else '',
            coab_depth_ratio_median=f'{statistics.median(ratios):.4f}' if ratios else '',
            coab_correlation_with_total=correlation,
            coab_window_size=len(samples),
        )

    for sample in samples:
        with (staging / 'coabundance' / f'{sample}.coabundance.tsv').open('w') as handle:
            handle.write('\t'.join(['contig'] + columns) + '\n')
            for member, representative in sorted(members.items()):
                if contigs.get(member) != sample:
                    continue
                values = rows.get(representative, {})
                contig = member.split('__', 1)[1]
                handle.write('\t'.join([contig] + [str(values.get(name, '')) for name in columns]) + '\n')

    with (staging / 'members.tsv').open('w') as handle:
        handle.write('member\trepresentative\n')
        for member, representative in sorted(members.items()):
            handle.write(f'{member}\t{representative}\n')
    with gzip.open(staging / 'representatives.fna.gz', 'wt') as out:
        out.write(representatives.read_text())
    with (staging / 'done.tsv').open('w') as handle:
        handle.write(f'window\t{a.window}\nsamples\t{len(samples)}\n'
                     f'representatives\t{len(cluster_members)}\n')

    shutil.rmtree(work)
    if a.out_dir.exists():
        shutil.rmtree(a.out_dir)
    staging.rename(a.out_dir)
    print(f'{a.window}: {len(samples)} samples, {len(cluster_members)} representatives')


if __name__ == '__main__':
    main()
