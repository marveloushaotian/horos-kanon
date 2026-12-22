#!/usr/bin/env python3
"""Collapse the three circular assemblers' output into one candidate set per sample.

Four things happen here, and each of them is a decision:

1. **The terminal repeat comes off first.** metaplasmidSPAdes emits the circle
   plus k bases; SCAPP and DomCycle emit the bare circle. Without the strip the
   same circle from two tools never collapses, because their sequences differ by
   that overhang.
2. **The circle is canonicalised** by rotation and strand: of every rotation of
   the sequence and of its reverse complement, the lexicographically smallest is
   the identity. Two assemblers that opened the same circle at different places
   then give the same hash.
3. **A floor.** Circles shorter than --min-length, measured after the strip, are
   dropped and counted. Both gene-content verifiers classify by gene content, so
   a record with no gene is uncertain by construction.
4. **The circle is reopened** in its largest gene-free stretch, found with one
   Prodigal pass, because no downstream tool accepts a circular input and
   whichever base comes first loses the gene spanning it. Identity is
   unaffected: the id stays on the canonical form, and the rotation is recorded
   as publication_offset.

Each source is independent: a missing or empty assembler removes only its own
evidence, and a sample with no circle is a valid empty result.
"""

import argparse
import gzip
import hashlib
import shutil
import subprocess
import tempfile
from pathlib import Path

COMPLEMENT = str.maketrans('ACGTNacgtn', 'TGCANtgcan')
# metaplasmidSPAdes emits the circle plus k bases, with k the last k of its
# assembly; SCAPP and DomCycle emit the bare circle.
OVERHANG = {'metaplasmidspades': 'k', 'scapp': 0, 'domcycle': 0}


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--sample', required=True)
    p.add_argument('--metaplasmidspades', type=Path, required=True)
    p.add_argument('--scapp', type=Path, required=True)
    p.add_argument('--domcycle', type=Path, required=True)
    p.add_argument('--min-length', type=int, required=True)
    p.add_argument('--fasta', type=Path, required=True)
    p.add_argument('--sequence-map', type=Path, required=True)
    p.add_argument('--support', type=Path, required=True)
    p.add_argument('--summary', type=Path, required=True)
    p.add_argument('--max-k', type=int, default=127, help='largest k to test for a terminal repeat')
    return p.parse_args()


def fasta_records(path):
    if not path.exists():
        return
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
                chunks.append(line.upper())
    if name is not None:
        yield name, ''.join(chunks)


def strip_terminal_repeat(sequence, max_k):
    """Remove the assembler's overhang: the longest prefix that repeats at the end."""
    limit = min(max_k, len(sequence) // 2)
    for k in range(limit, 0, -1):
        if sequence[:k] == sequence[-k:]:
            return sequence[:-k], k
    return sequence, 0


def canonical(sequence):
    """The lexicographically smallest rotation of the sequence or its reverse complement."""
    doubled = sequence + sequence
    best = min(doubled[i:i + len(sequence)] for i in range(len(sequence)))
    reverse = sequence.translate(COMPLEMENT)[::-1]
    doubled = reverse + reverse
    best_reverse = min(doubled[i:i + len(reverse)] for i in range(len(reverse)))
    return min(best, best_reverse)


def gene_free_opening(sequence, work):
    """The midpoint of the largest stretch with no predicted gene.

    One Prodigal pass over the doubled sequence, so a gene spanning the origin is
    seen as one gene and not as two fragments.
    """
    if shutil.which('prodigal') is None or len(sequence) < 200:
        return 0
    doubled = sequence + sequence
    fasta = work / 'circle.fna'
    fasta.write_text(f'>circle\n{doubled}\n')
    result = subprocess.run(
        ['prodigal', '-i', str(fasta), '-f', 'sco', '-o', str(work / 'genes.sco'),
         '-p', 'meta', '-q'],
        capture_output=True, text=True)
    if result.returncode != 0:
        return 0
    covered = [False] * len(sequence)
    for line in (work / 'genes.sco').read_text().splitlines():
        if not line.startswith('>'):
            continue
        parts = line[1:].split('_')
        start, end = int(parts[1]) - 1, int(parts[2])
        for i in range(start, min(end, len(doubled))):
            covered[i % len(sequence)] = True
    best_start = best_length = current_start = current_length = 0
    for i, taken in enumerate(covered + covered):
        if taken:
            current_length = 0
            current_start = i + 1
        else:
            if current_length == 0:
                current_start = i
            current_length += 1
            if current_length > best_length:
                best_length, best_start = current_length, current_start
        if i >= len(sequence) and best_length >= len(sequence):
            break
    if best_length == 0:
        return 0
    return (best_start + best_length // 2) % len(sequence)


def main():
    a = parse_args()
    sources = {
        'metaplasmidspades': a.metaplasmidspades,
        'scapp': a.scapp,
        'domcycle': a.domcycle,
    }

    circles = {}
    support = []
    dropped = 0
    read = 0
    for step, path in sources.items():
        for name, sequence in fasta_records(path):
            read += 1
            stripped, removed = (strip_terminal_repeat(sequence, a.max_k)
                                 if OVERHANG[step] == 'k' else (sequence, 0))
            if len(stripped) < a.min_length:
                dropped += 1
                continue
            key = hashlib.sha256(canonical(stripped).encode()).hexdigest()
            circle_id = f'{a.sample}|circ|{key[:12]}'
            entry = circles.setdefault(circle_id, dict(sequence=stripped, length=len(stripped),
                                                       removed=removed, names=[]))
            # The same circle from two assemblers keeps the longer sequence only
            # if they disagree, which means the strip was wrong; record both names
            entry['names'].append(f'{step}:{name}')
            support.append((circle_id, step, name, len(stripped), removed))

    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        with gzip.open(a.fasta, 'wt') as fasta, a.sequence_map.open('w') as mapping:
            mapping.write('circle_id\tsource_names\tlength\tremoved_terminal_repeat_bp\tpublication_offset\n')
            for circle_id, entry in sorted(circles.items()):
                offset = gene_free_opening(entry['sequence'], work)
                published = entry['sequence'][offset:] + entry['sequence'][:offset]
                fasta.write(f'>{circle_id}\n')
                for i in range(0, len(published), 60):
                    fasta.write(published[i:i + 60] + '\n')
                mapping.write('\t'.join([circle_id, ','.join(entry['names']), str(entry['length']),
                                         str(entry['removed']), str(offset)]) + '\n')

    with a.support.open('w') as handle:
        handle.write('circle_id\tsource_step\tsource_name\tlength\tremoved_terminal_repeat_bp\n')
        for row in sorted(support):
            handle.write('\t'.join(str(x) for x in row) + '\n')

    with a.summary.open('w') as handle:
        handle.write('sample\tsources_read\tcircles\tdropped_below_floor\tmin_length\n')
        handle.write(f'{a.sample}\t{read}\t{len(circles)}\t{dropped}\t{a.min_length}\n')


if __name__ == '__main__':
    main()
