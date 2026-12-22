#!/usr/bin/env python3
"""Estimate every reference source of one sample jointly, and run the coverage screen.

The estimate is one joint EM over plasmid, virus and chromosome objects, so a
fragment that fits a plasmid and a chromosome equally well is divided between
them instead of being given to whichever won a tie-break. The first fit removes
individually assessed objects below --minimum-fragments; objects the data cannot
separate keep their uncertainty; one refit follows.

Three columns are decisions and three are not:
  high_coverage_screen   breadth over the whole record, or over the core region
                         of a multi-member cluster's representative, reaches the
                         record's threshold, with at least one assigned fragment
  passes_seam_rule       carried from the evidence bundle's seam.tsv.gz
  individually_supported the first fit gave the record its own fragments
A call is made by kanon_aggregate.py, which has the boundary test as well.
"""

import argparse
import collections
import csv
import gzip
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from kanon_em import fit, identifiability  # noqa: E402

ABUNDANCE_FIELDS = [
    'reference_id', 'categories', 'length', 'circular', 'global_breadth', 'core_breadth',
    'first_assigned_fragments', 'refit_assigned_fragments', 'input_fragment_fraction',
    'fragments_per_kb_per_million_input', 'all_reference_length_normalized_fraction',
    'all_reference_tpm', 'within_category_length_normalized_fraction', 'identifiability',
    'high_coverage_screen', 'passes_seam_rule', 'individually_supported', 'sample_status',
]


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--evidence', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--plasmid-breadth-threshold', type=float, required=True)
    p.add_argument('--virus-breadth-threshold', type=float, required=True)
    p.add_argument('--minimum-fragments', type=float, required=True)
    p.add_argument('--max-iterations', type=int, required=True)
    p.add_argument('--tolerance', type=float, required=True)
    a = p.parse_args()
    if not 0 < a.plasmid_breadth_threshold <= 1 or not 0 < a.virus_breadth_threshold <= 1:
        p.error('Breadth thresholds are fractions in (0, 1]')
    if a.minimum_fragments < 0 or a.max_iterations <= 0 or a.tolerance <= 0:
        p.error('Invalid fragment count or EM parameters')
    return a


def read_json_gz(path):
    with gzip.open(path, 'rt') as f:
        return json.load(f)


def read_tsv_gz(path, key):
    with gzip.open(path, 'rt') as f:
        return {row[key]: row for row in csv.DictReader(f, delimiter='\t')}


def main():
    a = parse_args()
    a.output.mkdir(parents=True, exist_ok=False)

    data = read_json_gz(a.evidence / 'classes.json.gz')
    rows = read_tsv_gz(a.evidence / 'evidence.tsv.gz', 'reference_id')
    seam = {n: r['passes_seam_rule'] for n, r in read_tsv_gz(a.evidence / 'seam.tsv.gz', 'reference_id').items()}
    summary = json.loads((a.evidence / 'evidence_summary.json').read_text())
    lengths, classes = data['lengths'], data['classes']
    input_fragments = summary['input_fragments']

    first = fit(classes, lengths, max_iterations=a.max_iterations, tolerance=a.tolerance)
    components, _deficient = identifiability(classes, lengths, set(first['assigned']))
    statuses = {n: component['status'] for component in components for n in component['members']}
    ambiguous = {n for n, s in statuses.items() if s != 'full_rank'}

    # An ambiguous object is kept whatever its share: the estimate belongs to its
    # group, so removing a member would move its fragments to an arbitrary one
    kept = {n for n, x in first['assigned'].items() if x >= a.minimum_fragments} | ambiguous
    refit = fit(classes, lengths, allowed=kept, max_iterations=a.max_iterations,
                tolerance=a.tolerance, initial=first['assigned'])

    for name, result in (('first', first), ('refit', refit)):
        if not math.isclose(sum(result['assigned'].values()), result['assignable_fragments'],
                            rel_tol=1e-9, abs_tol=1e-5):
            raise ValueError('Fragment allocation is not conserved')
        with gzip.open(a.output / f'{name}.json.gz', 'wt') as f:
            json.dump(result, f)

    converged = first['converged'] and refit['converged']
    has_chromosome = any(r['categories'] == 'chromosome' for r in rows.values())
    quality = ('complete' if converged and has_chromosome
               else 'em_not_converged' if not converged else 'no_chromosome_decoy')

    # Densities for the length-normalised fractions, and one denominator per
    # exact label set, so a plasmid;virus object is not counted twice
    category_density = collections.Counter()
    for n, x in refit['assigned'].items():
        category_density[rows[n]['categories']] += x / lengths[n]
    total_density = sum(category_density.values())

    screened = 0
    with gzip.open(a.output / 'abundance.tsv.gz', 'wt') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(ABUNDANCE_FIELDS)
        for name, row in rows.items():
            refit_x = refit['assigned'].get(name, 0.0)
            first_x = first['assigned'].get(name, 0.0)
            breadth = float(row['global_breadth'])
            if not first_x and not breadth:
                # Nothing aligned anywhere near it: no row, which is not a zero
                continue
            categories = row['categories'].split(';')
            threshold = (a.plasmid_breadth_threshold if 'plasmid' in categories
                         else a.virus_breadth_threshold)
            core = float(row['core_breadth']) if row['core_breadth'] not in ('', 'NA') else 0.0
            length = lengths[name]
            density = refit_x / length
            individually_supported = first_x >= a.minimum_fragments
            screen = (max(breadth, core) >= threshold and refit_x > 0
                      and 'chromosome' not in categories)
            screened += bool(screen)
            writer.writerow([
                name,
                row['categories'],
                length,
                row['circular'],
                f'{breadth:.6f}',
                f'{core:.6f}' if row['core_breadth'] not in ('', 'NA') else 'NA',
                f'{first_x:.6f}',
                f'{refit_x:.6f}',
                f'{refit_x / input_fragments:.10f}' if input_fragments else 'NA',
                # FPKM with an explicit input denominator: 1e9 * C / (L * N)
                f'{1e9 * refit_x / (length * input_fragments):.6f}' if input_fragments else 'NA',
                f'{density / total_density:.10f}' if total_density else 'NA',
                # Length-normalised TPM over all references, before the screen
                f'{1e6 * density / total_density:.6f}' if total_density else 'NA',
                f'{density / category_density[row["categories"]]:.10f}'
                if category_density[row['categories']] else 'NA',
                statuses.get(name, 'unassessed'),
                '1' if screen else '0',
                seam.get(name, 'not_tested'),
                '1' if individually_supported else '0',
                quality,
            ])

    (a.output / 'summary.json').write_text(json.dumps(dict(
        quality=quality,
        input_fragments=input_fragments,
        assignable_fragments=refit['assignable_fragments'],
        unassignable_fragments=refit['unassignable_fragments'],
        high_coverage_screen=screened,
        first_em=dict(converged=first['converged'], updates=first['em_updates'],
                      residual=first['residual'], log_likelihood=first['log_likelihood']),
        refit=dict(converged=refit['converged'], updates=refit['em_updates'],
                   residual=refit['residual'], log_likelihood=refit['log_likelihood']),
        note='Missing, excluded and unconverged samples are never zero abundance',
    ), indent=2) + '\n')


if __name__ == '__main__':
    main()
