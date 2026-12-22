#!/usr/bin/env python3
"""Score every method on the same positives and the same negatives.

The unit is one (sample, reference record) pair. A record is present in the
truth when the molecules it came from were simulated at a depth of at least
--truth-depth, so a record nobody sequenced deeply enough to see is not counted
as a miss.

Two things make the comparison a comparison:

- **The same pairs.** Every method is scored over the pairs the reference and
  the truth define, not over the pairs it happens to report. A method that
  reports nothing for a record is calling it absent.
- **A sweep, not a cutoff.** Each method is re-judged at every threshold of its
  own statistic, and the threshold it was published with is marked. A difference
  between two methods at their published thresholds is then separable from a
  difference between the methods themselves -- and when two recipes trace the
  same line, the line says they are the same recipe at different cutoffs.

Abundance error is compared pairwise and only on the records both methods
called: a method cannot be penalised for the abundance of a record it did not
report, and the median relative error |estimate / truth - 1| and the bias
median(log2(estimate / truth)) are reported separately, because a method can be
precise and systematically low at once.
"""

import argparse
import csv
import gzip
import json
import statistics
from collections import defaultdict
from pathlib import Path

SWEEP = [round(x / 100, 2) for x in range(0, 50, 10)] + \
        [round(x / 100, 2) for x in range(50, 91, 5)] + [0.92, 0.95, 0.97, 0.99]


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--part', required=True)
    p.add_argument('--truth-dir', type=Path, required=True)
    p.add_argument('--kanon-dir', type=Path, required=True)
    p.add_argument('--coverage-dir', type=Path, required=True)
    p.add_argument('--kmer-dir', type=Path, required=True)
    p.add_argument('--recipes', type=Path, required=True)
    p.add_argument('--truth-depth', type=float, required=True)
    p.add_argument('--sweep', type=Path, required=True)
    p.add_argument('--abundance', type=Path, required=True)
    p.add_argument('--summary', type=Path, required=True)
    return p.parse_args()


def opener(path, mode='rt'):
    return gzip.open(path, mode) if str(path).endswith('.gz') else open(path, mode)


def sample_of(path, *suffixes):
    name = path.name
    for suffix in suffixes:
        if name.endswith(suffix):
            return name[:-len(suffix)]
    return path.stem


def read_truth(directory, depth):
    """{sample: {record: truth depth}} for records above the depth, and every record seen."""
    truth = {}
    everything = set()
    for path in sorted(directory.glob('*truth.tsv.gz')):
        sample = sample_of(path, '.truth.tsv.gz')
        present = {}
        with opener(path) as f:
            for row in csv.DictReader(f, delimiter='\t'):
                record = row.get('record') or row.get('reference_id')
                value = float(row.get('depth') or 0)
                everything.add(record)
                if value >= depth:
                    present[record] = value
        truth[sample] = present
    return truth, everything


def read_kanon(directory):
    """{sample: {record: (called, estimate)}}"""
    out = {}
    for path in sorted(directory.iterdir()):
        table = path / 'abundance.tsv.gz' if path.is_dir() else path
        if not Path(table).exists():
            continue
        sample = path.name.replace('_quantify', '') if path.is_dir() else sample_of(path, '.tsv.gz')
        rows = {}
        with opener(table) as f:
            for row in csv.DictReader(f, delimiter='\t'):
                if 'chromosome' in row['categories']:
                    continue
                # Kanon's own rule: the screen, the seam rule and the boundary
                # test. Its sweep below re-judges the screen's threshold only.
                called = row.get('high_coverage_screen') == '1' and row.get('passes_seam_rule') in ('1', 'not_tested')
                rows[row['reference_id']] = dict(
                    called=called,
                    statistic=float(row.get('global_breadth') or 0),
                    estimate=float(row.get('refit_assigned_fragments') or 0),
                    length=float(row.get('length') or 1),
                )
        out[sample] = rows
    return out


def read_coverage(directory):
    """{sample: {record: {'breadth_of_coverage': x, 'mean_depth': y}}}"""
    out = {}
    for path in sorted(directory.glob('*coverage.tsv.gz')):
        sample = sample_of(path, '.coverage.tsv.gz')
        rows = {}
        with opener(path) as f:
            for row in csv.DictReader(f, delimiter='\t'):
                name = row.get('contig') or row.get('Contig')
                length = float(row.get('length') or row.get('Length') or 1)
                covered = float(row.get('covered_bases') or 0)
                rows[name] = dict(breadth_of_coverage=covered / length if length else 0.0,
                                  mean_depth=float(row.get('mean') or 0), length=length)
        out[sample] = rows
    return out


def read_kmer(directory):
    """{tool: {sample: {record: {'statistic': x, 'estimate': y}}}}"""
    out = defaultdict(dict)
    for path in sorted(directory.glob('*.tsv.gz')):
        parts = path.name.split('.')
        sample, tool = parts[0], parts[1] if len(parts) > 2 else 'unknown'
        rows = {}
        with opener(path) as f:
            for row in csv.DictReader(f, delimiter='\t'):
                name = row.get('record') or row.get('reference_id') or row.get('Name')
                rows[name] = dict(statistic=float(row.get('statistic') or row.get('estimate') or 0),
                                  estimate=float(row.get('estimate') or 0),
                                  length=float(row.get('length') or 1))
        out[tool][sample] = rows
    return out


def confusion(truth, calls, records):
    tp = fp = fn = 0
    for sample, present in truth.items():
        sample_calls = calls.get(sample, {})
        for record in records:
            called = bool(sample_calls.get(record))
            if record in present:
                tp += called
                fn += not called
            else:
                fp += called
    return tp, fp, fn


def main():
    a = parse_args()
    with a.recipes.open() as f:
        recipes = list(csv.DictReader(f, delimiter='\t'))

    truth, records = read_truth(a.truth_dir, a.truth_depth)
    kanon = read_kanon(a.kanon_dir)
    coverage = read_coverage(a.coverage_dir)
    kmer = read_kmer(a.kmer_dir)
    # Only the records the truth knows about: a reference record no simulation
    # could have produced is neither a positive nor a negative here
    records = sorted(records)

    rows = []

    def add(method, threshold, calls, published):
        tp, fp, fn = confusion(truth, calls, records)
        precision = tp / (tp + fp) if tp + fp else float('nan')
        recall = tp / (tp + fn) if tp + fn else float('nan')
        rows.append(dict(method=method, threshold=threshold, true_positive=tp, false_positive=fp,
                         false_negative=fn,
                         precision=f'{100 * precision:.2f}' if tp + fp else 'NA',
                         recall=f'{100 * recall:.2f}' if tp + fn else 'NA',
                         published='1' if published else '0'))

    # Kanon: its own rules, re-judged over the breadth threshold
    for threshold in SWEEP:
        calls = {sample: {record: row['called'] and row['statistic'] >= threshold
                          for record, row in rows_of.items()}
                 for sample, rows_of in kanon.items()}
        add('Kanon', threshold, calls, threshold == 0.95)

    # The published recipes: the same alignments, each at every threshold
    for recipe in recipes:
        name, kind, statistic = recipe['name'], recipe['kind'], recipe['statistic']
        published = float(recipe['published_threshold'])
        if kind == 'mapping' and statistic == 'breadth_of_coverage':
            source = coverage
        else:
            source = kmer.get(name.lower(), kmer.get(name, {}))
        if not source:
            continue
        thresholds = sorted(set(SWEEP) | {published})
        if statistic == 'reads':
            # A method with no coverage statistic enters at one point
            thresholds = [published]
        for threshold in thresholds:
            calls = {}
            for sample, rows_of in source.items():
                calls[sample] = {}
                for record, row in rows_of.items():
                    value = row.get(statistic, row.get('statistic', 0))
                    if statistic == 'reads':
                        value = row.get('estimate', 0)
                    calls[sample][record] = value >= threshold
            add(name, threshold, calls, threshold == published)

    with a.sweep.open('w') as handle:
        writer = csv.DictWriter(handle, delimiter='\t', lineterminator='\n',
                                fieldnames=['method', 'threshold', 'true_positive', 'false_positive',
                                            'false_negative', 'precision', 'recall', 'published'])
        writer.writeheader()
        writer.writerows(rows)

    # Abundance, pairwise, on the records both called at their published rule
    def estimates(source, statistic, threshold):
        out = {}
        for sample, rows_of in source.items():
            for record, row in rows_of.items():
                value = row.get(statistic, row.get('statistic', 0))
                if statistic == 'reads':
                    value = row.get('estimate', 0)
                if value >= threshold:
                    depth = row.get('mean_depth')
                    if depth is None:
                        depth = row.get('estimate', 0) * 150 / max(row.get('length', 1), 1)
                    out[(sample, record)] = depth
        return out

    kanon_called = {}
    for sample, rows_of in kanon.items():
        for record, row in rows_of.items():
            if row['called'] and row['statistic'] >= 0.95:
                kanon_called[(sample, record)] = row['estimate'] * 150 / max(row['length'], 1)

    with a.abundance.open('w') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(['method', 'paired_records', 'method_median_relative_error',
                         'kanon_median_relative_error', 'method_bias_log2', 'kanon_bias_log2'])
        for recipe in recipes:
            name, statistic = recipe['name'], recipe['statistic']
            source = coverage if statistic == 'breadth_of_coverage' else kmer.get(name.lower(), {})
            if not source:
                continue
            other = estimates(source, statistic, float(recipe['published_threshold']))
            shared = [key for key in other if key in kanon_called and
                      truth.get(key[0], {}).get(key[1], 0) > 0]
            if not shared:
                continue
            def error(values):
                return statistics.median([abs(values[key] / truth[key[0]][key[1]] - 1) for key in shared])

            def bias(values):
                import math
                return statistics.median([math.log2(max(values[key], 1e-9) / truth[key[0]][key[1]])
                                          for key in shared])
            writer.writerow([name, len(shared), f'{100 * error(other):.1f}',
                             f'{100 * error(kanon_called):.1f}', f'{bias(other):.2f}',
                             f'{bias(kanon_called):.2f}'])

    a.summary.write_text(json.dumps(dict(
        part=a.part,
        samples=len(truth),
        scored_records=len(records),
        present_pairs=sum(len(present) for present in truth.values()),
        methods=sorted({row['method'] for row in rows}),
        note='Precision and recall hold for these simulated communities only',
    ), indent=2) + '\n')


if __name__ == '__main__':
    main()
