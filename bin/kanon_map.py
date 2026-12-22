#!/usr/bin/env python3
"""Align one sample's reads and write the compact fragment evidence Kanon estimates from.

Six things happen here, in this order.

1. **Cache the distinct read sequences.** Metagenomes repeat reads, and a read
   sequence has the same placements wherever it came from, so each distinct
   sequence is searched once and every fragment keeps its multiplicity. The
   cached copy carries flat Q40, because the placement set, not the base quality,
   is what is reused.
2. **Search both ends independently** with Bowtie2 `-a`, against the plasmid and
   virus objects and against the sample's own chromosome contigs. The first pass
   admits exact matches only; the ends it leaves unplaced get a second, relaxed
   search. Mate pairing is applied afterwards, because an end whose mate failed
   is still evidence about the object it aligns to.
3. **Filter to eligible alignments**: at least 80 aligned bases, at least 90%
   identity over the aligned part, and at most a fifth of the read soft-clipped.
4. **Compare best scores globally.** An end's placements are the ones at its best
   eligible score across all three sources together, with every tie kept. This
   is the step a per-read tie-break gets wrong: a read that fits a plasmid and a
   chromosome equally well belongs to both until the mixture says otherwise.
5. **Build fragment compatibility classes.** A fragment's class is the set of
   objects where both ends can sit in a compatible orientation within the insert
   limit, with the multiplicity of compatible placements per object. Fragments
   with the same class are counted together.
6. **Breadth and the seam test.** Breadth is the fraction of the object covered
   by the spans of eligible placements, globally and over the core region. The
   seam test then counts, for every tested position of every screened record,
   the read pairs that cross it -- while the cached sequences still exist.

A best score is the best alignment the search found: `-a` does not prove
exhaustive enumeration, and the output says so rather than implying it.
"""

import argparse
import gzip
import json
import math
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from kanon_seam import seam_test  # noqa: E402

MIN_ALIGNED = 80
MIN_IDENTITY = 0.9
MAX_CLIP_FRACTION = 0.2
# Lowest Bowtie2 end-to-end score an eligible read can reach under the cache's
# Q40 qualities: at most 0.1 edits per base, each costing at most 8
RELAXED_FLOOR = 'L,0,-0.8'


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ('r1', 'r2', 'reference', 'chr-index', 'output'):
        p.add_argument('--' + name, type=Path, required=True)
    p.add_argument('--threads', type=int, default=1)
    p.add_argument('--max-insert', type=int, required=True)
    p.add_argument('--plasmid-breadth-threshold', type=float, required=True)
    p.add_argument('--virus-breadth-threshold', type=float, required=True)
    p.add_argument('--seam-identity', type=float, required=True)
    p.add_argument('--seam-alpha', type=float, required=True)
    p.add_argument('--seam-window-edits', type=int, required=True)
    return p.parse_args()


def read_objects(reference):
    objects = {}
    with (reference / 'objects.tsv').open() as f:
        header = f.readline().rstrip('\n').split('\t')
        for line in f:
            row = dict(zip(header, line.rstrip('\n').split('\t')))
            objects[row['reference_id']] = dict(length=int(row['length']),
                                                circular=row['circular'] == '1',
                                                categories=row['categories'])
    return objects


def read_core_regions(path):
    regions = defaultdict(list)
    if not path.exists():
        return regions
    with gzip.open(path, 'rt') as f:
        header = f.readline().rstrip('\n').split('\t')
        for line in f:
            row = dict(zip(header, line.rstrip('\n').split('\t')))
            regions[row['reference_id']].append((int(row['start']), int(row['end'])))
    return regions


def chromosome_lengths(index, threads):
    """The sample's own chromosome contigs, from the index itself."""
    result = subprocess.run(['bowtie2-inspect', '-s', str(index)], capture_output=True, text=True)
    if result.returncode != 0:
        raise SystemExit(f'bowtie2-inspect failed: {result.stderr[:300]}')
    lengths = {}
    for line in result.stdout.splitlines():
        if line.startswith('Sequence-'):
            _label, name, length = line.split()
            lengths['CHR__' + name] = int(length)
    if not lengths:
        raise SystemExit('The chromosome index is empty')
    return lengths


def cache_reads(r1, r2, work):
    """Distinct read sequences, and the pair of sequence ids of every fragment."""
    def opened(path):
        return gzip.open(path, 'rt') if str(path).endswith('.gz') else open(path)

    ids = {}
    pairs = []
    fastq = work / 'cache.fastq'
    with opened(r1) as f1, opened(r2) as f2, fastq.open('w') as out:
        while True:
            a = [f1.readline() for _ in range(4)]
            b = [f2.readline() for _ in range(4)]
            if not a[0] and not b[0]:
                break
            if not all(a) or not all(b):
                raise SystemExit('Truncated or unequal FASTQ pairs')
            pair = []
            for lines in (a, b):
                sequence = lines[1].strip()
                if sequence not in ids:
                    index = len(ids)
                    ids[sequence] = index
                    out.write(f'@Q{index}\n{sequence}\n+\n' + 'I' * len(sequence) + '\n')
                pair.append(ids[sequence])
            pairs.append(tuple(pair))
    return fastq, pairs, len(ids)


def eligible(record):
    if record.is_unmapped or record.is_qcfail:
        return False
    aligned = sum(n for op, n in record.cigartuples if op in (0, 1, 2, 7, 8))
    clipped = sum(n for op, n in record.cigartuples if op == 4)
    length = record.infer_query_length() or 0
    if not length or aligned < MIN_ALIGNED:
        return False
    edits = record.get_tag('NM') if record.has_tag('NM') else 0
    return (aligned - edits) >= MIN_IDENTITY * aligned and clipped <= MAX_CLIP_FRACTION * length


def align(fastq, index, prefix, floor, threads, work, label):
    """Eligible placements per cached read: {read: (best score, [(object, start, end, reverse)])}."""
    import pysam

    command = ['bowtie2', '-x', str(index), '-U', str(fastq), '-a', '--reorder',
               '-p', str(threads), '--no-unal']
    if floor:
        command += ['--score-min', floor]
    log = (work / f'{label}.log').open('w')
    process = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=log)
    placements = {}
    with pysam.AlignmentFile(process.stdout, 'r') as sam:
        for record in sam:
            if not eligible(record):
                continue
            read = int(record.query_name[1:])
            score = record.get_tag('AS')
            best = placements.get(read)
            if best is None or score > best[0]:
                placements[read] = (score, [])
                best = placements[read]
            elif score < best[0]:
                continue
            start = record.reference_start - record.query_alignment_start
            end = start + (record.infer_query_length() or 0)
            best[1].append((prefix + sam.get_reference_name(record.reference_id), start, end,
                            record.is_reverse))
    returncode = process.wait()
    log.close()
    if returncode:
        raise SystemExit(f'bowtie2 failed in {label}: see {work / (label + ".log")}')
    return placements


def merge_best(*sources):
    """One placement set per read, at its best score across all sources."""
    merged = {}
    for source in sources:
        for read, (score, placements) in source.items():
            best = merged.get(read)
            if best is None or score > best[0]:
                merged[read] = (score, list(placements))
            elif score == best[0]:
                best[1].extend(placements)
    return merged


def covered_fraction(intervals, length, regions=None):
    if not intervals or not length:
        return 0.0
    merged = []
    for start, end in sorted(intervals):
        start, end = max(start, 0), min(end, length)
        if end <= start:
            continue
        if merged and start <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    if regions is None:
        return sum(end - start for start, end in merged) / length
    total = sum(end - start for start, end in regions)
    if not total:
        return 0.0
    inside = 0
    for region_start, region_end in regions:
        for start, end in merged:
            inside += max(0, min(end, region_end) - max(start, region_start))
    return min(inside / total, 1.0)


def main():
    a = parse_args()
    a.output.mkdir(parents=True, exist_ok=False)
    work = a.output / 'work'
    work.mkdir()

    objects = read_objects(a.reference)
    core_regions = read_core_regions(a.reference / 'core_regions.tsv.gz')
    for name, length in chromosome_lengths(a.chr_index, a.threads).items():
        objects[name] = dict(length=length, circular=False, categories='chromosome')

    fastq, pairs, distinct = cache_reads(a.r1, a.r2, work)

    # Exact first, then one relaxed pass for the ends it left unplaced
    exact = merge_best(
        align(fastq, a.reference / 'index', '', 'C,0', a.threads, work, 'exact_pv'),
        align(fastq, a.chr_index, 'CHR__', 'C,0', a.threads, work, 'exact_chr'),
    )
    unresolved = {read for pair in pairs for read in pair} - set(exact)
    if unresolved:
        remaining = work / 'relaxed.fastq'
        with fastq.open() as source, remaining.open('w') as out:
            while True:
                block = [source.readline() for _ in range(4)]
                if not block[0]:
                    break
                if int(block[0].strip()[2:]) in unresolved:
                    out.writelines(block)
        relaxed = merge_best(
            align(remaining, a.reference / 'index', '', RELAXED_FLOOR, a.threads, work, 'relaxed_pv'),
            align(remaining, a.chr_index, 'CHR__', RELAXED_FLOOR, a.threads, work, 'relaxed_chr'),
        )
        exact.update(relaxed)

    # Fragment compatibility classes: both ends on one object, in opposite
    # orientation, within the insert limit
    classes = defaultdict(float)
    spans = defaultdict(list)
    unassignable = 0
    for first, second in pairs:
        left = exact.get(first, (0, []))[1]
        right = exact.get(second, (0, []))[1]
        if not left and not right:
            unassignable += 1
            continue
        multiplicity = defaultdict(int)
        by_object = defaultdict(lambda: ([], []))
        for name, start, end, reverse in left:
            by_object[name][0].append((start, end, reverse))
        for name, start, end, reverse in right:
            by_object[name][1].append((start, end, reverse))
        for name, (ends_left, ends_right) in by_object.items():
            length = objects[name]['length']
            circular = objects[name]['circular']
            compatible = 0
            for ls, le, lr in ends_left:
                for rs, re_, rr in ends_right:
                    if lr == rr:
                        continue
                    low, high = min(ls, rs), max(le, re_)
                    insert = high - low
                    if circular and insert > a.max_insert:
                        insert = min(insert, length - insert)
                    if insert <= a.max_insert:
                        compatible += 1
                        spans[name].append((low, high))
            if compatible:
                multiplicity[name] = compatible
            else:
                # One end only: the fragment still says the object was there
                for start, end, _reverse in ends_left + ends_right:
                    spans[name].append((start, end))
                multiplicity[name] = max(multiplicity[name], 1)
        if multiplicity:
            classes[tuple(sorted(multiplicity.items()))] += 1
        else:
            unassignable += 1

    lengths = {name: entry['length'] for name, entry in objects.items()}
    class_rows = [dict(count=count, members=[[name, m] for name, m in members])
                  for members, count in classes.items()]
    with gzip.open(a.output / 'classes.json.gz', 'wt') as f:
        json.dump(dict(classes=class_rows, lengths=lengths), f)

    with gzip.open(a.output / 'evidence.tsv.gz', 'wt') as handle:
        handle.write('reference_id\tcategories\tlength\tcircular\tglobal_breadth\tcore_breadth\tspans\n')
        for name, entry in sorted(objects.items()):
            intervals = spans.get(name, [])
            if not intervals:
                continue
            breadth = covered_fraction(intervals, entry['length'])
            regions = core_regions.get(name)
            core = covered_fraction(intervals, entry['length'], regions) if regions else ''
            handle.write('\t'.join([
                name, entry['categories'], str(entry['length']), '1' if entry['circular'] else '0',
                f'{breadth:.6f}', f'{core:.6f}' if regions else 'NA', str(len(intervals)),
            ]) + '\n')

    (a.output / 'evidence_summary.json').write_text(json.dumps(dict(
        input_fragments=len(pairs),
        distinct_read_sequences=distinct,
        fragment_classes=len(class_rows),
        stats=dict(model_fragments=sum(classes.values()) + unassignable,
                   unassignable_fragments=unassignable),
        note='A best score is the best alignment the search found; -a does not prove exhaustive enumeration',
    ), indent=2) + '\n')

    # The seam test, while the cached sequences still exist
    seam_test(
        evidence=a.output,
        reference=a.reference,
        cache=fastq,
        pairs=pairs,
        placements=exact,
        objects=objects,
        core_regions=core_regions,
        plasmid_breadth=a.plasmid_breadth_threshold,
        virus_breadth=a.virus_breadth_threshold,
        identity=a.seam_identity,
        alpha=a.seam_alpha,
        window_edits=a.seam_window_edits,
        max_insert=a.max_insert,
        threads=a.threads,
        work=work,
        output=a.output / 'seam.tsv.gz',
    )

    print(f'{len(pairs)} fragments, {distinct} distinct read sequences, '
          f'{len(class_rows)} fragment classes, {unassignable} unassignable')


if __name__ == '__main__':
    main()
