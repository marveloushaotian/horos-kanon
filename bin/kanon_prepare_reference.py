#!/usr/bin/env python3
"""Build Kanon's reference: exact sequence objects with shared category provenance.

A reference object is a sequence, not a record. Identical sequences become one
object -- in either strand, and in any rotation for circles -- so an exact
plasmid-virus duplicate is one object carrying both labels instead of two
records competing for the same reads. The estimate is then of the sequence, and
`aliases.tsv` says which record each object stands for.

Topology comes first, because it decides what "identical" means: a record is
circular if its own step called it circular, or after cutting a terminal repeat
whose length lies within the configured bounds. A trimmed provirus keeps its
ends and stays linear -- its ends are the host junction, not an origin.

Three handlings come from the record flags:
  phix_control  the spike-in control leaves the reference entirely
  votu          a virus record that is not its vOTU representative is redirected
                to the representative's object; an object with a plasmid member
                always stays
  terminal repeat as above

Outputs: reference.fasta, objects.tsv (id, length, circular, categories, members),
aliases.tsv (source_id, reference_id, category, via) and reference_summary.json.
"""

import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path

COMPLEMENT = str.maketrans('ACGTNacgtn', 'TGCANtgcan')


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--plasmids', type=Path, required=True, help='the cluster representatives')
    p.add_argument('--plasmid-catalogue', type=Path, required=True)
    p.add_argument('--virus-fasta', type=Path, required=True, help='the trimmed viral sequences')
    p.add_argument('--virus-records', type=Path, required=True)
    p.add_argument('--record-flags', type=Path, required=True)
    p.add_argument('--terminal-repeat-min', type=int, required=True)
    p.add_argument('--terminal-repeat-max', type=int, required=True)
    p.add_argument('--output', type=Path, required=True)
    return p.parse_args()


def opener(path, mode='rt'):
    return gzip.open(path, mode) if str(path).endswith('.gz') else open(path, mode)


def fasta_records(path):
    name, chunks = None, []
    with opener(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                if name is not None:
                    yield name, ''.join(chunks)
                name, chunks = line[1:].split()[0], []
            elif name is not None:
                chunks.append(line.upper())
    if name is not None:
        yield name, ''.join(chunks)


def longest_terminal_repeat(sequence, limit):
    for k in range(min(limit, len(sequence) // 2), 0, -1):
        if sequence[:k] == sequence[-k:]:
            return k
    return 0


def topology(sequence, flagged_circular, provirus, repeat_min, repeat_max):
    """(sequence, circular, bases removed). A provirus keeps its ends and stays linear."""
    if provirus:
        return sequence, False, 0
    if flagged_circular:
        return sequence, True, 0
    repeat = longest_terminal_repeat(sequence, repeat_max)
    if repeat_min <= repeat <= repeat_max:
        return sequence[:-repeat], True, repeat
    return sequence, False, 0


def linear_digest(sequence):
    """Strand-independent digest of a linear sequence."""
    reverse = sequence.translate(COMPLEMENT)[::-1]
    return hashlib.sha256(min(sequence, reverse).encode()).hexdigest()


def circular_digest(sequence):
    """Rotation- and strand-independent digest of a circle."""
    def smallest(text):
        doubled = text + text
        return min(doubled[i:i + len(text)] for i in range(len(text)))
    reverse = sequence.translate(COMPLEMENT)[::-1]
    return hashlib.sha256(min(smallest(sequence), smallest(reverse)).encode()).hexdigest()


def main():
    a = parse_args()
    if not 0 < a.terminal_repeat_min <= a.terminal_repeat_max:
        raise SystemExit('Terminal repeat bounds must be 0 < min <= max')

    with opener(a.record_flags) as f:
        flags = {row['record_id']: row for row in csv.DictReader(f, delimiter='\t')}
    with opener(a.virus_records) as f:
        viral = {row['record_id']: row for row in csv.DictReader(f, delimiter='\t')}
    with opener(a.plasmid_catalogue) as f:
        plasmid_rows = {row['record_id']: row for row in csv.DictReader(f, delimiter='\t')}

    entries = {}
    members = []
    dropped = []

    def add(record, sequence, category, circular_flag, provirus, representative, sample):
        prepared, circular, removed = topology(sequence, circular_flag, provirus,
                                               a.terminal_repeat_min, a.terminal_repeat_max)
        key = circular_digest(prepared) if circular else linear_digest(prepared)
        entry = entries.setdefault(key, dict(sequence=prepared, circular=circular, members=[]))
        entry['circular'] = entry['circular'] or circular
        entry['members'].append(dict(source_id=record, category=category, sample=sample,
                                     removed_repeat_bp=removed, representative=representative))
        members.append((record, key, category))

    for record, sequence in fasta_records(a.plasmids):
        flag = flags.get(record, {})
        if flag.get('phix_control') == '1':
            # The plasmid side is the representatives, so a control here would be
            # a catalogue error rather than something to drop quietly
            raise SystemExit(f'{record} is marked as the spike-in control but is a plasmid representative')
        row = plasmid_rows.get(record, {})
        add(record, sequence, 'plasmid', row.get('sequence_kind') == 'circular', False, True,
            row.get('sample', record.split('|')[0]))

    for record, sequence in fasta_records(a.virus_fasta):
        flag = flags.get(record, {})
        row = viral.get(record.split('|prov')[0], viral.get(record, {}))
        if flag.get('phix_control') == '1':
            dropped.append(record)
            continue
        add('VIR__' + record, sequence, 'virus',
            row.get('record_class') == 'circular' and row.get('provirus') == 'No',
            row.get('provirus') == 'Yes',
            flag.get('votu_representative') == '1',
            row.get('sample', ''))

    # An object is named after its first plasmid member, else its first vOTU
    # representative: a plasmid object keeps its cluster id, and a virus-only
    # object keeps its representative's id.
    kept = {}
    for key, entry in entries.items():
        names = [m for m in entry['members'] if m['category'] == 'plasmid']
        if not names:
            names = [m for m in entry['members'] if m['representative']]
        if not names:
            continue
        entry['id'] = names[0]['source_id']
        kept[key] = entry

    object_of = {record: key for record, key, _category in members}
    redirected = []
    for key, entry in entries.items():
        if key in kept:
            continue
        for member in entry['members']:
            source = member['source_id'][len('VIR__'):]
            target_record = 'VIR__' + flags.get(source, {}).get('votu', '')
            target = object_of.get(target_record)
            if target is None or target not in kept:
                raise SystemExit(f'The vOTU representative of {source} is not in the reference')
            redirected.append((member['source_id'], kept[target]['id'], member['category']))

    a.output.mkdir(parents=True, exist_ok=True)
    bases = circular = dual = 0
    with (a.output / 'reference.fasta').open('w') as fasta, \
            (a.output / 'objects.tsv').open('w') as objects, \
            (a.output / 'aliases.tsv').open('w') as aliases:
        objects.write('reference_id\tlength\tcircular\tcategories\tmembers\n')
        aliases.write('source_id\treference_id\tcategory\tvia\n')
        for key, entry in sorted(kept.items(), key=lambda item: item[1]['id']):
            categories = sorted({m['category'] for m in entry['members']})
            sequence = entry['sequence']
            fasta.write(f'>{entry["id"]}\n')
            for i in range(0, len(sequence), 60):
                fasta.write(sequence[i:i + 60] + '\n')
            bases += len(sequence)
            circular += bool(entry['circular'])
            dual += len(categories) > 1
            objects.write('\t'.join([entry['id'], str(len(sequence)), '1' if entry['circular'] else '0',
                                     ';'.join(categories),
                                     ','.join(m['source_id'] for m in entry['members'])]) + '\n')
            for member in entry['members']:
                aliases.write('\t'.join([member['source_id'], entry['id'], member['category'], 'sequence']) + '\n')
        for source, target, category in sorted(redirected):
            aliases.write(f'{source}\t{target}\t{category}\tvotu\n')
        for record in sorted(dropped):
            aliases.write(f'VIR__{record}\tNA\tvirus\tphix_control\n')

    (a.output / 'reference_summary.json').write_text(json.dumps(dict(
        objects=len(kept),
        bases=bases,
        circular_objects=circular,
        dual_labelled_objects=dual,
        redirected_to_votu_representative=len(redirected),
        dropped_phix_controls=len(dropped),
        note='An object is a sequence; aliases.tsv says which records it stands for',
    ), indent=2) + '\n')
    print(f'{len(kept)} objects, {bases} bases, {dual} carrying both labels')


if __name__ == '__main__':
    main()
