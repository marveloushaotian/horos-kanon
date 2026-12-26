#!/usr/bin/env bash
# Run the whole graph with placeholders instead of tools, to check the wiring

set -euo pipefail

root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
outdir="${1:-${TMPDIR:-/tmp}/horos_kanon_stub}"
rm -rf "${outdir}"
mkdir -p "${outdir}"

# Two subjects, so the co-abundance windows have something to group
data="${root}/tests/data"
mkdir -p "${data}/db"
: > "${data}/db/spacers.fna.gz"
: > "${data}/db/orit.fna"
: > "${data}/db/plsdb.faa"
for name in S001 S002 S003 S004; do
    for mate in 1 2; do
        printf '@r1\nACGT\n+\nIIII\n' | gzip > "${data}/${name}_${mate}.fastq.gz"
    done
done
{
    echo 'sample,subject,timepoint,reads_1,reads_2'
    echo "S001,P01,30,${data}/S001_1.fastq.gz,${data}/S001_2.fastq.gz"
    echo "S002,P01,90,${data}/S002_1.fastq.gz,${data}/S002_2.fastq.gz"
    echo "S003,P02,30,${data}/S003_1.fastq.gz,${data}/S003_2.fastq.gz"
    echo "S004,P02,90,${data}/S004_1.fastq.gz,${data}/S004_2.fastq.gz"
} > "${data}/samplesheet.csv"

# An existing catalogue for KANON, and two simulated communities for BENCHMARK
catalogue="${data}/catalogue"
mkdir -p "${catalogue}/chromosomes"
printf '>S001|linear|NODE_1\nACGT\n' | gzip > "${catalogue}/plasmid.fasta.gz"
printf '>S001|virus|NODE_2\nACGT\n' | gzip > "${catalogue}/virus.fasta.gz"
printf 'record\tlength\n' | gzip > "${catalogue}/plasmid.tsv.gz"
printf 'record\tlength\n' | gzip > "${catalogue}/virus_records.tsv.gz"
printf 'record\n' | gzip > "${catalogue}/record_flags.tsv.gz"
for name in S001 S002 S003 S004 B001 B002; do
    printf '>NODE_3\nACGT\n' | gzip > "${catalogue}/chromosomes/${name}.chromosome.fasta.gz"
done
printf 'species\trelative_abundance\n' > "${data}/template.tsv"
printf 'species\tgenome_id\tpath\tplasmids\tscored\n' > "${data}/genomes.tsv"
{
    echo 'id,part,seed,template,genomes'
    echo "B001,simulation,1,${data}/template.tsv,${data}/genomes.tsv"
    echo "B002,simulation,2,${data}/template.tsv,${data}/genomes.tsv"
} > "${data}/design.csv"

# Each run has its own launch directory, because two cannot share one session lock
declare -a pids=() entries=(HOROS ALL KANON BENCHMARK)
for entry in "${entries[@]}"; do
    launch="${outdir}/${entry}"
    mkdir -p "${launch}"
    (
        cd "${launch}"
        nextflow run "${root}/main.nf" -entry "${entry}" -profile test,stub -stub-run \
            --outdir "${launch}/results" -ansi-log false > "${launch}/run.log" 2>&1
    ) &
    pids+=($!)
done

failed=0
for i in "${!entries[@]}"; do
    if wait "${pids[$i]}"; then
        echo "${entries[$i]}: ok"
    else
        echo "${entries[$i]}: failed, see ${outdir}/${entries[$i]}/run.log" >&2
        failed=1
    fi
done
exit "${failed}"
