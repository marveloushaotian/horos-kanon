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

cd "${root}"
nextflow run main.nf -entry HOROS -profile test,stub --outdir "${outdir}/horos" -ansi-log false
nextflow run main.nf -profile test,stub --outdir "${outdir}/all" -ansi-log false

echo "Stub outputs are in ${outdir}"
