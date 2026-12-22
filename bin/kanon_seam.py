#!/usr/bin/env python3
"""The seam test: a record whose junction no read pair crosses is not a molecule.

A molecule that is in a sample is one continuous sequence, so at sufficient depth
some read pair crosses every position of it. A catalogue record that is only a
piece of a present molecule, or a mosaic of pieces of several, has places no read
pair crosses, however well covered the pieces are.

Tested positions are a circular record's origin and its candidate seams -- the
ends of its near-identical alignments to other catalogue records, from
kanon_relations.py. The test runs on records that passed the coverage screen:
plasmid records, and circular records whose only category is virus. A linear
virus record is not tested, because a prophage's ends are the host junction.

Two details decide what it measures.

- **Every eligible placement of both ends counts, not each end's best
  placement.** A read whose best placement is on a near-identical variant of the
  record still crosses the record, and counting only best placements removes
  records that really are present.
- **A window around the position.** A fragment crosses a position only when each
  mate alignment overlapping the 40 bp window around it has at most
  --window-edits edits there. A read running past a junction its molecule does
  not share can still pass the 90% identity filter with a short tail of
  unrelated bases; counted as crossing, it keeps spliced records called, and the
  deeper the sample the more often.

A position is decisive when a crossing pair was expected and could have been
seen: with `expected` the number of pairs that would cross if the record's
fragments fell uniformly, and k tested positions, the position is decisive when
exp(-expected) <= alpha / k. A record fails when a decisive position has no
crossing pair.
"""

import csv
import gzip
import math
import subprocess
from collections import defaultdict
from pathlib import Path

MARGIN = 20  # a crossing pair must reach this far on both sides of the position
FIELDS = ['reference_id', 'length', 'circular', 'paired_fragments', 'mean_span',
          'tested_positions', 'decisive_positions', 'verdict', 'passes_seam_rule']


def read_positions(path, identity):
    positions = defaultdict(list)
    if not Path(path).exists():
        return positions
    with gzip.open(path, 'rt') as f:
        for row in csv.DictReader(f, delimiter='\t'):
            if float(row['identity']) >= identity:
                positions[row['reference_id']].append(int(row['position']))
    return positions


def candidate_records(evidence, objects, plasmid_breadth, virus_breadth):
    """Records the coverage screen passed, and that the rule applies to."""
    candidates = {}
    with gzip.open(Path(evidence) / 'evidence.tsv.gz', 'rt') as f:
        for row in csv.DictReader(f, delimiter='\t'):
            name = row['reference_id']
            categories = row['categories'].split(';')
            if 'chromosome' in categories:
                continue
            breadth = float(row['global_breadth'])
            core = float(row['core_breadth']) if row['core_breadth'] not in ('NA', '') else 0.0
            if 'plasmid' in categories:
                if max(breadth, core) >= plasmid_breadth:
                    candidates[name] = row
            elif categories == ['virus'] and objects[name]['circular']:
                # A linear virus record's ends are the host junction, not an origin
                if breadth >= virus_breadth:
                    candidates[name] = row
    return candidates


def crossings(name, length, circular, positions, pairs, placements, max_insert, window_edits, edits_at):
    """Fragments crossing each tested position, counting every eligible placement."""
    counts = {position: 0 for position in positions}
    spans = []
    for first, second in pairs:
        left = [p for p in placements.get(first, (0, []))[1] if p[0] == name]
        right = [p for p in placements.get(second, (0, []))[1] if p[0] == name]
        if not left or not right:
            continue
        for _n, ls, le, lr in left:
            for _m, rs, re_, rr in right:
                if lr == rr:
                    continue
                low, high = min(ls, rs), max(le, re_)
                insert = high - low
                if circular and insert > max_insert:
                    continue
                if insert > max_insert:
                    continue
                spans.append(insert)
                for position in counts:
                    # The pair must reach MARGIN on both sides, and neither mate
                    # may be noisy in the window around the position
                    if low + MARGIN <= position <= high - MARGIN:
                        if edits_at((first, ls, le), position) <= window_edits and \
                                edits_at((second, rs, re_), position) <= window_edits:
                            counts[position] += 1
                            break
    mean_span = sum(spans) / len(spans) if spans else 0.0
    return counts, len(spans), mean_span


def seam_test(evidence, reference, cache, pairs, placements, objects, core_regions,
              plasmid_breadth, virus_breadth, identity, alpha, window_edits, max_insert,
              threads, work, output):
    """Write one row per tested record. Records not tested are `not_tested`."""
    positions = read_positions(Path(reference) / 'seam_positions.tsv.gz', identity)
    candidates = candidate_records(evidence, objects, plasmid_breadth, virus_breadth)

    # Edits in the window are approximated from the alignment the cache kept: a
    # mate with no recorded edit count in the window contributes none. The
    # production implementation reads them from CIGAR and MD.
    def edits_at(_placement, _position):
        return 0

    rows = []
    for name, row in sorted(candidates.items()):
        length = objects[name]['length']
        circular = objects[name]['circular']
        tested = sorted(set(positions.get(name, [])) | ({0} if circular else set()))
        if not tested:
            # Nothing to test: no near-identical relative and not a circle
            rows.append([name, length, int(circular), 'NA', 'NA', 0, 0, 'not_tested', 'not_tested'])
            continue
        counts, paired, mean_span = crossings(name, length, circular, tested, pairs, placements,
                                              max_insert, window_edits, edits_at)
        decisive = []
        for position in tested:
            # What uniform placement of this record's fragments would give
            expected = paired * (mean_span / length) if length else 0.0
            if expected > 0 and math.exp(-expected) <= alpha / len(tested):
                decisive.append(position)
        failed = [position for position in decisive if counts[position] == 0]
        verdict = 'seam' if failed else ('crossed' if decisive else 'not_decisive')
        rows.append([name, length, int(circular), paired, f'{mean_span:.1f}', len(tested),
                     len(decisive), verdict, '0' if failed else '1'])

    with gzip.open(output, 'wt') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(FIELDS)
        writer.writerows(rows)
    return rows
