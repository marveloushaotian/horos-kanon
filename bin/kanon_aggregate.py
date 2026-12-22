#!/usr/bin/env python3
"""Join every sample's abundance and presence test into one sparse table, with the calls.

Four columns are added to each sample's abundance fields:
  structurally_divergent  1 for a record the seam rule tested, that passed the
                          coverage screen and failed the rule: something nearly
                          identical to it is in the sample, but at least one of
                          its junctions is not.
  on_sample_chromosome    1 when a screened virus record's sequence sits on one
                          of the sample's own chromosome contigs. The mark is
                          positive only: 0 is not evidence of a free phage.
  passes_boundary_lrt     from the sample's presence test, for a plasmid-only
                          screened record; not_tested otherwise.
  called                  present in the sample. A plasmid-only record passes
                          all three rules; any other plasmid or virus record
                          passes the screen and the seam rule. not_determined
                          when the sample's EM or presence test did not
                          converge, not_applicable on chromosome rows.

A record a sample's table lacks has no estimate there, which is not a zero. A
sample whose status is not complete has no calls.
"""

import argparse
import csv
import gzip
import json
from pathlib import Path

ADDED_FIELDS = ['structurally_divergent', 'on_sample_chromosome', 'passes_boundary_lrt', 'called']
NOT_PROCESSED = ('excluded', 'missing_reads', 'missing_chromosome_catalogue')


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--quantify-dir', type=Path, required=True)
    p.add_argument('--lrt-dir', type=Path, required=True)
    p.add_argument('--samples', type=Path, required=True, help='TSV: sample, input_status')
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--summary', type=Path, required=True)
    return p.parse_args()


def sample_name(path, suffix):
    return path.name[:-len(suffix)] if path.name.endswith(suffix) else path.stem


def main():
    a = parse_args()
    with a.samples.open() as f:
        statuses = {r['sample']: r['input_status'] for r in csv.DictReader(f, delimiter='\t')}

    quantify = {d.name.replace('_quantify', ''): d for d in sorted(a.quantify_dir.iterdir()) if d.is_dir()}
    lrt = {sample_name(f, '.presence_lrt.tsv.gz'): f for f in sorted(a.lrt_dir.glob('*.presence_lrt.tsv.gz'))}

    counts = dict(samples=0, rows=0, called=0, structurally_divergent=0,
                  not_determined=0, not_processed=0)
    header_written = False
    with gzip.open(a.output, 'wt') as out:
        writer = None
        for sample, status in sorted(statuses.items()):
            if status in NOT_PROCESSED or sample not in quantify:
                counts['not_processed'] += 1
                continue
            directory = quantify[sample]
            summary = json.loads((directory / 'summary.json').read_text())
            complete = summary.get('quality') == 'complete'

            tests = {}
            if sample in lrt:
                with gzip.open(lrt[sample], 'rt') as f:
                    tests = {r['reference_id']: r['passes_boundary_lrt'] for r in csv.DictReader(f, delimiter='\t')}

            on_chromosome = {}
            path = directory / 'virus_on_chromosome.tsv.gz'
            if path.exists():
                with gzip.open(path, 'rt') as f:
                    on_chromosome = {r['reference_id']: r['on_sample_chromosome']
                                     for r in csv.DictReader(f, delimiter='\t')}

            with gzip.open(directory / 'abundance.tsv.gz', 'rt') as f:
                reader = csv.DictReader(f, delimiter='\t')
                if not header_written:
                    writer = csv.writer(out, delimiter='\t', lineterminator='\n')
                    writer.writerow(['sample'] + reader.fieldnames + ADDED_FIELDS)
                    header_written = True
                for row in reader:
                    categories = row['categories'].split(';')
                    screened = row['high_coverage_screen'] == '1'
                    seam = row['passes_seam_rule']
                    divergent = '1' if screened and seam == '0' else '0'
                    boundary = tests.get(row['reference_id'], 'not_tested')
                    if 'chromosome' in categories:
                        called = 'not_applicable'
                        chromosome_mark = 'not_applicable'
                    elif not complete:
                        called = 'not_determined'
                        chromosome_mark = on_chromosome.get(row['reference_id'], 'not_applicable')
                    else:
                        chromosome_mark = (on_chromosome.get(row['reference_id'], '0')
                                           if 'virus' in categories and screened else 'not_applicable')
                        if categories == ['plasmid']:
                            if boundary == 'not_determined':
                                called = 'not_determined'
                            else:
                                called = '1' if (screened and seam == '1' and boundary == '1') else '0'
                        else:
                            called = '1' if (screened and seam in ('1', 'not_tested')) else '0'
                    counts['rows'] += 1
                    counts['called'] += called == '1'
                    counts['structurally_divergent'] += divergent == '1'
                    counts['not_determined'] += called == 'not_determined'
                    writer.writerow([sample] + [row[name] for name in reader.fieldnames]
                                    + [divergent, chromosome_mark, boundary, called])
            counts['samples'] += 1

    if not header_written:
        with gzip.open(a.output, 'wt') as out:
            out.write('sample\treference_id\tcategories\tcalled\n')
    a.summary.write_text(json.dumps(dict(
        counts,
        note='A record a sample lacks has no estimate there; it is not a zero',
    ), indent=2) + '\n')


if __name__ == '__main__':
    main()
