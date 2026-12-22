// Quality control: adapter and quality trimming, then host read removal.
// Every later step reads these reads, and the fragment count of the QC output is
// the denominator of Kanon's abundance.

process QC {
    tag "${meta.sample}"
    conda 'bioconda::fastp=0.24.0 bioconda::bowtie2=2.5.5 bioconda::samtools=1.21'

    input:
    tuple val(meta), path(reads)
    val host_index

    output:
    tuple val(meta), path("${meta.sample}_qc_{1,2}.fastq.gz"), emit: reads
    tuple val(meta), path("${meta.sample}.qc.json")          , emit: summary
    path "${meta.sample}.qc.log"                             , emit: log

    script:
    def host = host_index ? "${host_index}" : ''
    """
    fastp \\
        --in1 ${reads[0]} --in2 ${reads[1]} \\
        --out1 trimmed_1.fastq.gz --out2 trimmed_2.fastq.gz \\
        --detect_adapter_for_pe --cut_tail --cut_tail_mean_quality 20 \\
        --length_required 60 --thread ${task.cpus} \\
        --json ${meta.sample}.fastp.json --html /dev/null \\
        > ${meta.sample}.qc.log 2>&1

    if [ -n "${host}" ]; then
        # Keep pairs where neither end aligns to the host
        bowtie2 -x ${host} -1 trimmed_1.fastq.gz -2 trimmed_2.fastq.gz \\
            --very-sensitive -p ${task.cpus} \\
            --un-conc-gz ${meta.sample}_qc_%.fastq.gz \\
            -S /dev/null >> ${meta.sample}.qc.log 2>&1
        mv ${meta.sample}_qc_1.fastq.gz host_removed_1.fastq.gz
        mv ${meta.sample}_qc_2.fastq.gz host_removed_2.fastq.gz
        mv host_removed_1.fastq.gz ${meta.sample}_qc_1.fastq.gz
        mv host_removed_2.fastq.gz ${meta.sample}_qc_2.fastq.gz
    else
        mv trimmed_1.fastq.gz ${meta.sample}_qc_1.fastq.gz
        mv trimmed_2.fastq.gz ${meta.sample}_qc_2.fastq.gz
    fi

    # The mates must stay in the same order: the alignment stage pairs them by position
    n1=\$(( \$(zcat ${meta.sample}_qc_1.fastq.gz | wc -l) / 4 ))
    n2=\$(( \$(zcat ${meta.sample}_qc_2.fastq.gz | wc -l) / 4 ))
    if [ "\$n1" -ne "\$n2" ]; then
        echo "[ERROR] mates differ: \$n1 vs \$n2" >> ${meta.sample}.qc.log
        exit 1
    fi
    printf '{"sample": "%s", "qc_fragments": %d}\\n' "${meta.sample}" "\$n1" > ${meta.sample}.qc.json
    """

    stub:
    """
    printf '@r1\\nACGT\\n+\\nIIII\\n' | gzip > ${meta.sample}_qc_1.fastq.gz
    printf '@r1\\nACGT\\n+\\nIIII\\n' | gzip > ${meta.sample}_qc_2.fastq.gz
    printf '{"sample": "${meta.sample}", "qc_fragments": 1}\\n' > ${meta.sample}.qc.json
    touch ${meta.sample}.qc.log
    """
}
