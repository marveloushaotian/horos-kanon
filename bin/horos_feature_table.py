#!/usr/bin/env python3
"""Assemble one sample's Horos feature table from everything computed about it.

The model's features come from six places, each with its own unit of work:
  the sample      sequence composition, coding structure, depth, RNA genes,
                  single-copy markers, assembly-graph structure, and the
                  per-contig classifiers (geNomad, 4CAC, PlasX, PLASMe, Platon,
                  RFPlasmid, DeepMicroClass)
  a group         PlasMAAG, which normalises across samples
  a window        co-abundance across one subject's samples
  a batch         CRISPR spacer hits
  a batch         plasmidCC
  the candidates  CheckV, plasmidVerify, viralVerify and IMG/PR, for circles
This step only joins them, on the record id, and writes the columns the feature
list names in the order it names them. A source that did not run for this sample
leaves its columns empty, which the scoring step reads as NaN -- the value it had
in training.
"""

import argparse
import csv
import gzip
from pathlib import Path

RECORD_KEY = {'linear': 'contig', 'circles': 'circle_id'}


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--sample', required=True)
    p.add_argument('--kind', required=True, choices=sorted(RECORD_KEY))
    p.add_argument('--features', type=Path, required=True, help="the sample's feature directory")
    p.add_argument('--coabundance', type=Path, required=True)
    p.add_argument('--spacers', type=Path, required=True)
    p.add_argument('--plasmidcc', type=Path, required=True)
    p.add_argument('--evidence', type=Path, nargs='+', required=True,
                   help='CheckV, plasmidVerify, viralVerify and IMG/PR tables')
    p.add_argument('--feature-list', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    return p.parse_args()


def read_rows(path, key_names, delimiter='\t'):
    """{record: row} for the first key column the file has; {} when it is absent."""
    if path is None or not Path(path).exists():
        return {}
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt') as f:
        reader = csv.DictReader(f, delimiter=delimiter)
        if not reader.fieldnames:
            return {}
        key = next((name for name in key_names if name in reader.fieldnames), reader.fieldnames[0])
        return {row[key]: row for row in reader if row.get(key)}


def first_existing(directory, *patterns):
    for pattern in patterns:
        found = sorted(Path(directory).glob(pattern))
        if found:
            return found[0]
    return None


def main():
    a = parse_args()
    key = RECORD_KEY[a.kind]
    features = a.feature_list.read_text().split()

    base_name = 'basic.tsv' if a.kind == 'linear' else 'circles.tsv'
    base = read_rows(a.features / 'features' / base_name, [key, 'contig', 'circle_id'])
    if not base:
        # No record of this kind: an explicit empty table, not a missing file
        with gzip.open(a.output, 'wt') as out:
            csv.writer(out, delimiter='\t', lineterminator='\n').writerow([key, 'length'] + features)
        return

    sources = [base]
    if a.kind == 'linear':
        sources.append(read_rows(a.features / 'features' / 'graph.tsv', [key]))
        sources.append(read_rows(first_existing(a.features / 'genomad', '*aggregated_classification.tsv'), ['seq_name']))
        sources.append(read_rows(a.features / 'rfplasmid' / 'prediction.csv', ['contig'], delimiter=','))
        sources.append(read_rows(first_existing(a.features / 'deepmicroclass', '*hybrid.tsv'), ['Sequence Name']))
        sources.append(read_rows(a.coabundance / 'coabundance' / f'{a.sample}.coabundance.tsv', [key]))
        sources.append(read_rows(a.spacers / f'{a.sample}.spacers.tsv', [key]))
        sources.append(read_rows(a.plasmidcc / a.sample / 'linear' / 'centrifuge_results.tsv', [key]))
    else:
        sources.append(read_rows(first_existing(a.features / 'circle_genomad', '*aggregated_classification.tsv'), ['seq_name']))
        sources.append(read_rows(a.plasmidcc / a.sample / 'circles' / 'centrifuge_results.tsv', [key]))
        for path in a.evidence:
            delimiter = ',' if str(path).endswith(('.csv', '.csv.gz')) else '\t'
            sources.append(read_rows(path, ['circle_id', 'contig_id', 'Contig name'], delimiter=delimiter))

    with gzip.open(a.output, 'wt') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow([key, 'length'] + features)
        for record, row in base.items():
            merged = {}
            for source in sources:
                merged.update(source.get(record, {}))
            writer.writerow([record, row.get('length', '')]
                            + [merged.get(name, '') for name in features])


if __name__ == '__main__':
    main()
