#!/usr/bin/env python3
"""Draw one simulated community from a real metagenome template"""

import argparse
import csv
import json
import random
from pathlib import Path

STRAINS = (1, 2, 3)
PROPHAGE_INDUCTION = 0.011
SPIKE_IN_FRACTION = 0.001


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--unit', required=True)
    p.add_argument('--template', type=Path, required=True,
                   help='TSV: species, relative_abundance, from a real metagenome')
    p.add_argument('--genomes', type=Path, required=True,
                   help='TSV: species, genome_id, path, plasmids, scored')
    p.add_argument('--seed', type=int, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--copy-number-table', type=Path,
                   help='TSV: length_bin, copy_number; measured distribution')
    return p.parse_args()


def read_tsv(path):
    with Path(path).open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


def copy_number(rng, table, length):
    if not table:
        # Without a measured table every plasmid enters at one copy, which the
        # output states rather than hides
        return 1.0
    candidates = [row for row in table if float(row.get('min_length', 0)) <= length < float(row.get('max_length', 1e12))]
    if not candidates:
        return 1.0
    return float(rng.choice(candidates)['copy_number'])


def main():
    a = parse_args()

    # The seed is the unit's, so a unit is reproducible on its own
    rng = random.Random(a.seed)

    template = read_tsv(a.template)
    genomes = {}
    for row in read_tsv(a.genomes):
        genomes.setdefault(row['species'], []).append(row)
    copies = read_tsv(a.copy_number_table) if a.copy_number_table else []

    a.output.mkdir(parents=True, exist_ok=True)
    chosen = []
    unfilled = 0
    for row in template:
        species = row['species']
        abundance = float(row['relative_abundance'])
        available = genomes.get(species, [])
        complete = [g for g in available if g.get('scored') == '1']
        if complete:
            picked = rng.sample(complete, min(len(complete), rng.choice(STRAINS)))
            scored = True
        elif available:
            picked = [rng.choice(available)]
            scored = False
        else:
            unfilled += 1
            continue
        share = abundance / len(picked)
        for genome in picked:
            chosen.append(dict(genome, abundance=share, scored='1' if scored else '0'))

    total = sum(entry['abundance'] for entry in chosen)
    if total <= 0:
        raise SystemExit(f'{a.unit}: the template left no genome to simulate')

    truth = []
    with (a.output / 'genome_locations.tsv').open('w') as locations, \
            (a.output / 'distribution_0.txt').open('w') as distribution:
        locations.write('genome_id\tpath\tabundance\tscored\n')
        for entry in chosen:
            abundance = entry['abundance'] / total
            locations.write('\t'.join([entry['genome_id'], entry['path'],
                                       f'{abundance:.10f}', entry['scored']]) + '\n')
            distribution.write(f'{entry["genome_id"]}\t{abundance:.10f}\n')
            plasmids = [p for p in (entry.get('plasmids') or '').split(',') if p]
            if not plasmids or entry['scored'] != '1':
                continue

            # A host carrying several scored plasmids divides its abundance
            # between them before the copy numbers apply
            per_plasmid = abundance / len(plasmids)
            for plasmid in plasmids:
                name, _, length = plasmid.partition(':')
                length = float(length or 5000)
                factor = copy_number(rng, copies, length)
                truth.append(dict(record=name, genome=entry['genome_id'],
                                  abundance=per_plasmid * factor, copy_number=factor,
                                  length=length))

    with (a.output / 'truth.tsv').open('w') as handle:
        handle.write('record\tgenome\tabundance\tcopy_number\tlength\n')
        for row in truth:
            handle.write('\t'.join(str(row[name]) for name in
                                   ('record', 'genome', 'abundance', 'copy_number', 'length')) + '\n')

    (a.output / 'community.json').write_text(json.dumps(dict(
        unit=a.unit, seed=a.seed, genomes=len(chosen),
        scored_genomes=sum(1 for entry in chosen if entry['scored'] == '1'),
        background_genomes=sum(1 for entry in chosen if entry['scored'] == '0'),
        species_without_a_genome=unfilled,
        plasmid_records=len(truth),
        prophage_induction=PROPHAGE_INDUCTION,
        spike_in_fraction=SPIKE_IN_FRACTION,
        note='Background genomes compete for reads and are not scored',
    ), indent=2) + '\n')
    print(f'{a.unit}: {len(chosen)} genomes, {len(truth)} scored plasmid records')


if __name__ == '__main__':
    main()
