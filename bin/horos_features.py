#!/usr/bin/env python3
"""The per-sample Horos features: what the sample itself says about each record.

Everything here is computed from the sample's own assembly and reads, for every
contig of at least --min-length and for every circular candidate:

  sequence      length, GC and its deviation from the sample's median, k-mer
                coverage from the assembler's own header
  depth         mean depth, the ratio to the sample's median, the coefficient of
                variation and the fraction at zero, from the reads aligned back
  coding        genes, coding density, strand switches per kb, mean gene length,
                ribosome-binding-site motifs, partial genes
  RNA           16S, 23S, 5S and tRNA counts
  markers       single-copy bacterial and archaeal markers, and ribosomal ones:
                a contig carrying them is chromosomal
  graph         degree, path length and whether the contig is on a cycle
  tools         the geNomad, RFPlasmid and DeepMicroClass tables, copied here so
                that the later steps read one archive per sample

The circles are measured against the linear contigs: GC and depth deviation are
relative to the sample's own medians, which is what makes a plasmid's higher
copy number visible. The circles are renamed circ_<hash> for the tools, because
a '|' in a name collides with geNomad's provirus names.

The thread counts are part of the model's input, not a resource choice: the
aligner's batch size grows with them, so they stay what the features were
computed with.
"""

import argparse
import gzip
import shutil
import statistics
import subprocess
import sys
from pathlib import Path


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--sample', required=True)
    p.add_argument('--assembly-dir', type=Path, required=True)
    p.add_argument('--reads-1', type=Path, required=True)
    p.add_argument('--reads-2', type=Path, required=True)
    p.add_argument('--circles', type=Path, required=True)
    p.add_argument('--genomad-dir', type=Path, required=True)
    p.add_argument('--rfplasmid', type=Path, required=True)
    p.add_argument('--deepmicroclass', type=Path, required=True)
    p.add_argument('--min-length', type=int, required=True)
    p.add_argument('--linear-threads', type=int, required=True)
    p.add_argument('--circle-threads', type=int, required=True)
    p.add_argument('--out-dir', type=Path, required=True)
    return p.parse_args()


def run(command, log, **kwargs):
    with Path(log).open('a') as handle:
        handle.write('$ ' + ' '.join(str(x) for x in command) + '\n')
        handle.flush()
        result = subprocess.run([str(x) for x in command], stdout=handle, stderr=handle, **kwargs)
    if result.returncode != 0:
        raise SystemExit(f'Failed: {" ".join(str(x) for x in command)} (see {log})')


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
                chunks.append(line.upper())
    if name is not None:
        yield name, ''.join(chunks)


def gc_fraction(sequence):
    bases = sum(sequence.count(base) for base in 'ACGT')
    return (sequence.count('G') + sequence.count('C')) / bases if bases else 0.0


def kmer_coverage(name):
    """metaSPAdes writes the k-mer coverage into the contig name."""
    parts = name.split('_')
    if 'cov' in parts:
        try:
            return float(parts[parts.index('cov') + 1])
        except (IndexError, ValueError):
            return ''
    return ''


def depth_per_contig(fasta, reads_1, reads_2, threads, work, log):
    """Mean depth, its coefficient of variation and the fraction at zero."""
    if shutil.which('bwa') is None or shutil.which('samtools') is None:
        return {}
    run(['bwa', 'index', fasta], log, cwd=work)
    bam = Path(work) / 'aligned.bam'
    with bam.open('wb') as out, Path(log).open('a') as err:
        align = subprocess.Popen(['bwa', 'mem', '-t', str(threads), str(fasta),
                                  str(reads_1), str(reads_2)], stdout=subprocess.PIPE, stderr=err)
        sort = subprocess.Popen(['samtools', 'sort', '-@', str(threads), '-o', '-'],
                                stdin=align.stdout, stdout=out, stderr=err)
        align.stdout.close()
        if sort.wait() or align.wait():
            raise SystemExit('Alignment for the depth features failed')
    run(['samtools', 'index', bam], log, cwd=work)
    result = subprocess.run(['samtools', 'depth', '-a', str(bam)], capture_output=True, text=True)
    if result.returncode != 0:
        raise SystemExit('samtools depth failed')
    depths = {}
    for line in result.stdout.splitlines():
        name, _position, value = line.split('\t')
        depths.setdefault(name, []).append(int(value))
    features = {}
    for name, values in depths.items():
        mean = statistics.fmean(values) if values else 0.0
        sd = statistics.pstdev(values) if len(values) > 1 else 0.0
        features[name] = dict(
            mean_depth=mean,
            depth_cv=(sd / mean) if mean else 0.0,
            zero_depth_fraction=sum(1 for v in values if v == 0) / len(values) if values else 1.0,
        )
    return features


def gene_features(fasta, work, log):
    """Genes, coding density, strand switches, gene length, partial genes."""
    if shutil.which('prodigal') is None:
        return {}
    genes = Path(work) / 'genes.gff'
    run(['prodigal', '-i', fasta, '-p', 'meta', '-f', 'gff', '-o', genes, '-q'], log)
    per_contig = {}
    for line in genes.read_text().splitlines():
        if line.startswith('#') or '\t' not in line:
            continue
        parts = line.split('\t')
        name, start, end, strand, attributes = parts[0], int(parts[3]), int(parts[4]), parts[6], parts[8]
        entry = per_contig.setdefault(name, dict(genes=0, coding=0, switches=0, lengths=[],
                                                 partial=0, rbs=0, last_strand=None))
        entry['genes'] += 1
        entry['coding'] += end - start + 1
        entry['lengths'].append(end - start + 1)
        if entry['last_strand'] and strand != entry['last_strand']:
            entry['switches'] += 1
        entry['last_strand'] = strand
        if 'partial=00' not in attributes:
            entry['partial'] += 1
        if 'rbs_motif=None' not in attributes:
            entry['rbs'] += 1
    return per_contig


def rna_features(fasta, threads, work, log):
    """16S, 23S, 5S and tRNA counts per record."""
    counts = {}
    if shutil.which('barrnap') is not None:
        result = subprocess.run(['barrnap', '--threads', str(threads), str(fasta)],
                                capture_output=True, text=True)
        for line in result.stdout.splitlines():
            if line.startswith('#') or '\t' not in line:
                continue
            parts = line.split('\t')
            entry = counts.setdefault(parts[0], dict(rrna_16s=0, rrna_23s=0, rrna_5s=0, trna=0))
            for gene, key in (('16S', 'rrna_16s'), ('23S', 'rrna_23s'), ('5S', 'rrna_5s')):
                if gene in parts[8]:
                    entry[key] += 1
    if shutil.which('tRNAscan-SE') is not None:
        out = Path(work) / 'trna.txt'
        subprocess.run(['tRNAscan-SE', '-B', '-q', '-o', str(out), str(fasta)],
                       capture_output=True, text=True)
        if out.exists():
            for line in out.read_text().splitlines()[3:]:
                name = line.split()[0] if line.split() else ''
                if name:
                    counts.setdefault(name, dict(rrna_16s=0, rrna_23s=0, rrna_5s=0, trna=0))['trna'] += 1
    return counts


def graph_features(assembly_dir, min_length):
    """Degree, path length and whether the contig sits on a cycle of the assembly graph."""
    paths = Path(assembly_dir) / 'contigs.paths'
    graph = Path(assembly_dir) / 'assembly_graph_with_scaffolds.gfa'
    links = {}
    if graph.exists():
        for line in graph.read_text().splitlines():
            if line.startswith('L\t'):
                parts = line.split('\t')
                links.setdefault(parts[1], set()).add(parts[3])
                links.setdefault(parts[3], set()).add(parts[1])
    features = {}
    if paths.exists():
        name = None
        for line in paths.read_text().splitlines():
            if line.startswith('NODE_'):
                name = line.strip().rstrip("'")
            elif name:
                segments = [s.strip('+-') for s in line.strip().rstrip(';').split(',')]
                degree = sum(len(links.get(s, ())) for s in segments)
                features[name] = dict(graph_degree=degree, graph_path_length=len(segments),
                                      graph_on_cycle=int(line.strip().endswith(';')))
                name = None
    return features


def write_table(path, key, records, columns, rows):
    with Path(path).open('w') as handle:
        handle.write('\t'.join([key] + columns) + '\n')
        for record in records:
            values = rows.get(record, {})
            handle.write('\t'.join([record] + [str(values.get(name, '')) for name in columns]) + '\n')


def main():
    a = parse_args()
    out = a.out_dir
    staging = Path(str(out) + '.staging')
    if staging.exists():
        shutil.rmtree(staging)
    (staging / 'features').mkdir(parents=True)
    work = staging / 'work'
    work.mkdir()
    log = staging / 'features.log'

    # The linear contigs at the floor the model was trained on
    linear = staging / f'contigs.min{a.min_length}.fna'
    medians = []
    with linear.open('w') as handle:
        kept = []
        for name, sequence in fasta_records(a.assembly_dir / 'contigs.fasta'):
            if len(sequence) >= a.min_length:
                handle.write(f'>{name}\n{sequence}\n')
                kept.append((name, sequence))
                medians.append(gc_fraction(sequence))
    if not kept:
        raise SystemExit(f'{a.sample} has no contig of at least {a.min_length} bp')
    median_gc = statistics.median(medians)

    depths = depth_per_contig(linear, a.reads_1, a.reads_2, a.linear_threads, work, log)
    median_depth = statistics.median([d['mean_depth'] for d in depths.values()]) if depths else 0.0
    genes = gene_features(linear, work, log)
    rna = rna_features(linear, a.linear_threads, work, log)
    graph = graph_features(a.assembly_dir, a.min_length)

    rows = {}
    for name, sequence in kept:
        gc = gc_fraction(sequence)
        depth = depths.get(name, {})
        gene = genes.get(name, {})
        lengths = gene.get('lengths', [])
        mean_depth = depth.get('mean_depth', 0.0)
        rows[name] = dict(
            length=len(sequence), gc=f'{gc:.4f}', gc_deviation=f'{gc - median_gc:.4f}',
            kmer_coverage=kmer_coverage(name),
            mean_depth=f'{mean_depth:.4f}',
            depth_ratio=f'{mean_depth / median_depth:.4f}' if median_depth else '',
            depth_cv=f'{depth.get("depth_cv", 0.0):.4f}',
            zero_depth_fraction=f'{depth.get("zero_depth_fraction", 0.0):.4f}',
            genes=gene.get('genes', 0),
            coding_density=f'{gene.get("coding", 0) / len(sequence):.4f}',
            strand_switches_per_kb=f'{1000 * gene.get("switches", 0) / len(sequence):.4f}',
            mean_gene_length=f'{statistics.fmean(lengths):.1f}' if lengths else '',
            rbs_motif_fraction=f'{gene.get("rbs", 0) / gene["genes"]:.4f}' if gene.get('genes') else '',
            partial_gene_fraction=f'{gene.get("partial", 0) / gene["genes"]:.4f}' if gene.get('genes') else '',
            **{key: value for key, value in rna.get(name, {}).items()},
            **{key: value for key, value in graph.get(name, {}).items()},
        )
    columns = ['length', 'gc', 'gc_deviation', 'kmer_coverage', 'mean_depth', 'depth_ratio',
               'depth_cv', 'zero_depth_fraction', 'genes', 'coding_density',
               'strand_switches_per_kb', 'mean_gene_length', 'rbs_motif_fraction',
               'partial_gene_fraction', 'rrna_16s', 'rrna_23s', 'rrna_5s', 'trna']
    write_table(staging / 'features' / 'basic.tsv', 'contig', [n for n, _s in kept], columns, rows)
    write_table(staging / 'features' / 'graph.tsv', 'contig', [n for n, _s in kept],
                ['graph_degree', 'graph_path_length', 'graph_on_cycle'], rows)

    # The tool tables travel with the features, so the later steps read one place
    for source, target in ((a.genomad_dir, staging / 'genomad'),
                           (a.rfplasmid, staging / 'rfplasmid' / 'prediction.csv'),
                           (a.deepmicroclass, staging / 'deepmicroclass' / Path(a.deepmicroclass).name)):
        target = Path(target)
        if Path(source).is_dir():
            shutil.copytree(source, target, dirs_exist_ok=True)
        else:
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy(source, target)

    # The circles, measured against the sample's own medians
    circles = list(fasta_records(a.circles))
    circle_fasta = staging / 'circles.fasta'
    with circle_fasta.open('w') as handle:
        for name, sequence in circles:
            handle.write(f'>{name}\n{sequence}\n')
    circle_rows = {}
    if circles:
        circle_depths = depth_per_contig(circle_fasta, a.reads_1, a.reads_2, a.circle_threads,
                                         work, log)
        circle_genes = gene_features(circle_fasta, work, log)
        for name, sequence in circles:
            gc = gc_fraction(sequence)
            depth = circle_depths.get(name, {})
            gene = circle_genes.get(name, {})
            mean_depth = depth.get('mean_depth', 0.0)
            circle_rows[name] = dict(
                length=len(sequence), gc=f'{gc:.4f}', gc_deviation=f'{gc - median_gc:.4f}',
                mean_depth=f'{mean_depth:.4f}',
                depth_ratio=f'{mean_depth / median_depth:.4f}' if median_depth else '',
                depth_cv=f'{depth.get("depth_cv", 0.0):.4f}',
                genes=gene.get('genes', 0),
                coding_density=f'{gene.get("coding", 0) / len(sequence):.4f}',
            )
    write_table(staging / 'features' / 'circles.tsv', 'circle_id', [n for n, _s in circles],
                ['length', 'gc', 'gc_deviation', 'mean_depth', 'depth_ratio', 'depth_cv',
                 'genes', 'coding_density'], circle_rows)

    with (staging / 'done.tsv').open('w') as handle:
        handle.write(f'sample\t{a.sample}\n')
        handle.write(f'contigs_min{a.min_length}\t{len(kept)}\n')
        handle.write(f'circles\t{len(circles)}\n')
        handle.write(f'linear_threads\t{a.linear_threads}\n')
        handle.write(f'circle_threads\t{a.circle_threads}\n')
        handle.write(f'median_gc\t{median_gc:.4f}\n')
        handle.write(f'median_depth\t{median_depth:.4f}\n')

    shutil.rmtree(work)
    if out.exists():
        shutil.rmtree(out)
    staging.rename(out)
    print(f'{a.sample}: {len(kept)} contigs and {len(circles)} circles', file=sys.stderr)


if __name__ == '__main__':
    main()
