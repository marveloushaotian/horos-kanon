#!/usr/bin/env python3
"""Which linear records a circle from their own sample already accounts for.

Each sample's linear records are searched against that same sample's circles --
the admitted plasmid circles and the virus catalogue's circles in one pass --
with every circle doubled, so a contig spanning the circle's origin aligns
contiguously instead of as two partial hits.

Four points, each of them a decision:

- **One pass over both kinds of circle.** Searching only the plasmid circles
  would leave a contig that is part of a viral circle in the tiers as a plasmid
  candidate. One pass lets the circle that matches it best explain it, and
  `best_circular_class` says which kind did.
- **Within one sample only.** The catalogue's unit is one record per sample, and
  another sample's circle is a different sampling event, so letting it remove a
  record would destroy an observation rather than a duplicate. In a longitudinal
  cohort part of what a cross-sample rule removes is the same subject at another
  time point, which is persistence, not redundancy. The restriction is applied
  in the search itself, not to its output, because -max_target_seqs truncates by
  rank during the search.
- **Two identity numbers, deliberately different.** --blast-identity is a search
  prefilter that drops weak local alignments; the decision is average nucleotide
  identity over the whole merged alignment (--min-ani), which is what "95% ANI"
  means in the species-level standards. The prefilter must stay below the
  decision or it removes the alignments the average exists to weigh.
- **Four outcomes.** contained (both thresholds pass), partial (only part of the
  contig aligns: a chimera, a mosaic sharing one module, or a plasmid-chromosome
  junction), divergent (aligns end to end but too far apart in sequence: a
  relative, not the same molecule) and independent (nothing aligned). Only
  `contained` leaves the tiers.
"""

import argparse
import csv
import gzip
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path

TIERS = ('t1', 't2', 't3')
FIELDS = ['query_id', 'subject_id', 'identity', 'alignment_length', 'mismatches', 'gaps',
          'q_start', 'q_end', 's_start', 's_end', 'evalue', 'bitscore']


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--linear', type=Path, required=True, help='the t3 linear records')
    p.add_argument('--circles-dir', type=Path, required=True, help='the admitted circle tiers')
    p.add_argument('--virus-fasta', type=Path, required=True)
    p.add_argument('--min-ani', type=float, required=True)
    p.add_argument('--min-coverage', type=float, required=True)
    p.add_argument('--blast-identity', type=float, required=True)
    p.add_argument('--threads', type=int, default=1)
    p.add_argument('--containment', type=Path, required=True)
    p.add_argument('--tier-prefix', required=True)
    p.add_argument('--max-target-seqs', type=int, default=10000)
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


def sample_of(record):
    return record.split('|')[0]


def merged_identity(hits, query_length):
    """Average nucleotide identity over the merged alignment, and its coverage.

    Overlapping local alignments are merged on the query, so a base counted
    twice does not inflate either number; identity is weighted by aligned length.
    """
    intervals = sorted((min(h['q_start'], h['q_end']), max(h['q_start'], h['q_end']), h) for h in hits)
    covered = []
    matched = aligned = 0.0
    for start, end, hit in intervals:
        if covered and start <= covered[-1][1] + 1:
            covered[-1][1] = max(covered[-1][1], end)
        else:
            covered.append([start, end])
        length = hit['alignment_length']
        aligned += length
        matched += length * hit['identity'] / 100.0
    coverage = sum(end - start + 1 for start, end in covered) / query_length
    return (matched / aligned if aligned else 0.0), min(coverage, 1.0)


def main():
    a = parse_args()
    if a.blast_identity >= a.min_ani * 100:
        raise SystemExit('--blast-identity must stay below --min-ani')

    linear = dict(fasta_records(a.linear))
    by_sample = defaultdict(dict)
    for record, sequence in linear.items():
        by_sample[sample_of(record)][record] = sequence

    # The circles of each sample, both kinds, doubled for the search
    circles = defaultdict(dict)
    circle_class = {}
    tier_fasta = sorted(a.circles_dir.glob('*_t3.fasta.gz')) or sorted(a.circles_dir.glob('*.fasta.gz'))
    for path in tier_fasta:
        for record, sequence in fasta_records(path):
            circles[sample_of(record)][record] = sequence
            circle_class[record] = 'plasmid'
    for record, sequence in fasta_records(a.virus_fasta):
        circles[sample_of(record)][record] = sequence
        circle_class.setdefault(record, 'virus')

    outcomes = {}
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        for sample, records in sorted(by_sample.items()):
            own = circles.get(sample, {})
            if not own:
                # No circle of its own: every record can only come out independent
                for record in records:
                    outcomes[record] = ('independent', 0.0, 0.0, 'NA')
                continue
            query = work / 'query.fna'
            subject = work / 'subject.fna'
            with query.open('w') as f:
                for record, sequence in records.items():
                    f.write(f'>{record}\n{sequence}\n')
            with subject.open('w') as f:
                for record, sequence in own.items():
                    f.write(f'>{record}\n{sequence}{sequence}\n')
            result = subprocess.run(
                ['blastn', '-task', 'megablast', '-query', str(query), '-subject', str(subject),
                 '-perc_identity', str(a.blast_identity), '-max_target_seqs', str(a.max_target_seqs),
                 '-num_threads', str(a.threads), '-outfmt', '6 ' + ' '.join(
                     ['qseqid', 'sseqid', 'pident', 'length', 'mismatch', 'gapopen',
                      'qstart', 'qend', 'sstart', 'send', 'evalue', 'bitscore'])],
                capture_output=True, text=True)
            if result.returncode != 0:
                raise SystemExit(f'blastn failed for {sample}: {result.stderr[:400]}')
            hits = defaultdict(lambda: defaultdict(list))
            for line in result.stdout.splitlines():
                parts = line.split('\t')
                row = dict(zip(FIELDS, parts))
                hits[row['query_id']][row['subject_id']].append(dict(
                    identity=float(row['identity']), alignment_length=int(row['alignment_length']),
                    q_start=int(row['q_start']), q_end=int(row['q_end'])))
            for record, sequence in records.items():
                best = ('independent', 0.0, 0.0, 'NA')
                for circle, group in hits.get(record, {}).items():
                    ani, coverage = merged_identity(group, len(sequence))
                    if ani >= a.min_ani and coverage >= a.min_coverage:
                        outcome = 'contained'
                    elif ani >= a.min_ani:
                        outcome = 'partial'
                    elif coverage >= a.min_coverage:
                        outcome = 'divergent'
                    else:
                        outcome = 'partial'
                    rank = {'contained': 3, 'partial': 1, 'divergent': 2, 'independent': 0}
                    if rank[outcome] > rank[best[0]] or (outcome == best[0] and ani > best[1]):
                        best = (outcome, ani, coverage, circle_class.get(circle, 'NA'))
                outcomes[record] = best

    with gzip.open(a.containment, 'wt') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(['record_id', 'sample', 'outcome', 'ani', 'coverage', 'best_circular_class'])
        for record in sorted(linear):
            outcome, ani, coverage, kind = outcomes.get(record, ('independent', 0.0, 0.0, 'NA'))
            writer.writerow([record, sample_of(record), outcome, f'{ani:.4f}', f'{coverage:.4f}', kind])

    # Nothing is deleted: both sides are published, and the containment table
    # says which is which. Only `contained` leaves the tiers.
    kept = {record for record, (outcome, *_rest) in outcomes.items() if outcome != 'contained'}
    for tier in TIERS:
        source = a.linear.parent / a.linear.name.replace('_t3.fasta.gz', f'_{tier}.fasta.gz')
        target = f'{a.tier_prefix}_{tier}.fasta.gz'
        with gzip.open(target, 'wt') as out:
            if source.exists():
                for record, sequence in fasta_records(source):
                    if record in kept:
                        out.write(f'>{record}\n')
                        for i in range(0, len(sequence), 60):
                            out.write(sequence[i:i + 60] + '\n')

    contained = len(linear) - len(kept)
    print(f'{contained} of {len(linear)} linear records are accounted for by a circle of their own sample')


if __name__ == '__main__':
    main()
