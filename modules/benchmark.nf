// The benchmark's simulation, its comparators and its scoring

process SIMULATE_COMMUNITY {
    tag "${unit.id}"
    conda 'conda-forge::python=3.12 conda-forge::numpy'

    input:
    val unit
    path genomes
    path template

    output:
    tuple val(unit), path("${unit.id}_community"), emit: community

    script:
    """
    # Species with no complete genome are filled with background genomes that
    # compete for reads and are not scored, as docs/METHODS.md explains
    build_community.py --unit ${unit.id} --template ${template} \\
        --genomes ${genomes} --seed ${unit.seed} \\
        --output ${unit.id}_community
    """

    stub:
    """
    mkdir -p ${unit.id}_community
    printf 'genome\\tpath\\tabundance\\tscored\\n' > ${unit.id}_community/genome_locations.tsv
    printf 'record\\tgenome\\tdepth\\n' > ${unit.id}_community/truth.tsv
    """
}

process SIMULATE_READS {
    tag "${unit.id}"
    conda 'bioconda::art=2016.06.05 conda-forge::python=3.12'

    input:
    tuple val(unit), path(community)
    val depth_gbp
    val read_length

    output:
    tuple val(unit), path("${unit.id}_{1,2}.fastq.gz"), path("${unit.id}.truth.tsv.gz"), emit: reads

    script:
    """
    # The error profile and the read-pair count come from the template itself,
    # so neither is a default
    simulate_reads.py --unit ${unit.id} --community ${community} \\
        --size-gbp ${depth_gbp} --read-length ${read_length} --seed ${unit.seed} \\
        --threads ${task.cpus} \\
        --r1 ${unit.id}_1.fastq.gz --r2 ${unit.id}_2.fastq.gz \\
        --truth ${unit.id}.truth.tsv.gz
    """

    stub:
    """
    printf '@r1\\nACGT\\n+\\nIIII\\n' | gzip > ${unit.id}_1.fastq.gz
    printf '@r1\\nACGT\\n+\\nIIII\\n' | gzip > ${unit.id}_2.fastq.gz
    printf 'record\\tdepth\\tpresent\\n' | gzip > ${unit.id}.truth.tsv.gz
    """
}

// Every published recipe is a coverage threshold over the same alignments, so
// one alignment per sample serves the whole sweep
process COMPARATOR_MAPPING {
    tag "${unit.id}"
    conda 'bioconda::bowtie2=2.5.5 bioconda::coverm=0.6.1 bioconda::samtools=1.21'

    input:
    tuple val(unit), path(reads), path(truth)
    path reference
    path recipes

    output:
    tuple val(unit), path("${unit.id}.coverage.tsv.gz"), emit: coverage

    script:
    """
    bowtie2-build --threads ${task.cpus} ${reference} ref > build.log 2>&1
    bowtie2 -x ref -1 ${reads[0]} -2 ${reads[1]} -p ${task.cpus} 2> map.log \\
        | samtools sort -@ ${task.cpus} -o aln.bam -
    samtools index aln.bam
    coverm contig --bam-files aln.bam -m length count mean covered_bases \\
        --output-file ${unit.id}.coverage.tsv -t ${task.cpus} >> map.log 2>&1
    gzip ${unit.id}.coverage.tsv
    """

    stub:
    """
    printf 'contig\\tlength\\tcount\\tmean\\tcovered_bases\\n' | gzip > ${unit.id}.coverage.tsv.gz
    """
}

process COMPARATOR_KMER {
    tag "${unit.id} ${tool}"
    conda 'bioconda::salmon=1.10.3 bioconda::sylph=0.8.0 bioconda::mash=2.3 bioconda::kma=1.4.15'

    input:
    tuple val(unit), path(reads), path(truth), val(tool)
    path reference

    output:
    tuple val(unit), val(tool), path("${unit.id}.${tool}.tsv.gz"), emit: estimate

    script:
    """
    # Salmon reports no breadth of coverage, so it enters the comparison at one
    # point rather than as a line
    run_comparator.py --tool ${tool} --unit ${unit.id} \\
        --r1 ${reads[0]} --r2 ${reads[1]} --reference ${reference} \\
        --threads ${task.cpus} --output ${unit.id}.${tool}.tsv.gz
    """

    stub:
    """
    printf 'record\\testimate\\n' | gzip > ${unit.id}.${tool}.tsv.gz
    """
}

process SCORE_METHODS {
    tag "${part}"
    conda 'conda-forge::python=3.12 conda-forge::numpy'

    input:
    tuple val(part), path(truth, stageAs: 'truth/*'), path(kanon, stageAs: 'kanon/*'), path(coverage, stageAs: 'coverage/*'), path(kmer, stageAs: 'kmer/*')
    path recipes
    val truth_depth

    output:
    tuple val(part), path("${part}.threshold_sweep.tsv"), emit: sweep
    tuple val(part), path("${part}.abundance_error.tsv"), emit: abundance
    tuple val(part), path("${part}.summary.json")       , emit: summary

    script:
    """
    # Every method is scored on exactly the same pairs and over a sweep of its own
    # threshold, so a difference between methods is not a difference of cutoffs
    score_benchmark.py --part ${part} \\
        --truth-dir truth --kanon-dir kanon \\
        --coverage-dir coverage --kmer-dir kmer \\
        --recipes ${recipes} --truth-depth ${truth_depth} \\
        --sweep ${part}.threshold_sweep.tsv \\
        --abundance ${part}.abundance_error.tsv \\
        --summary ${part}.summary.json
    """

    stub:
    """
    printf 'method\\tthreshold\\ttrue_positive\\tfalse_positive\\tfalse_negative\\tprecision\\trecall\\tpublished\\n' \\
        > ${part}.threshold_sweep.tsv
    printf 'method\\tpaired_records\\tmethod_median_error\\tkanon_median_error\\tmethod_bias_log2\\n' \\
        > ${part}.abundance_error.tsv
    printf '{"part": "${part}", "scored_pairs": 0}\\n' > ${part}.summary.json
    """
}

process PLOT_BENCHMARK {
    tag "${part}"
    conda 'conda-forge::r-base=4.4 conda-forge::r-ggplot2 conda-forge::r-readr conda-forge::r-dplyr'

    input:
    tuple val(part), path(sweep), path(abundance)

    output:
    path "${part}.precision_recall.png", emit: figure

    script:
    """
    # One line per method across its own thresholds, one point at its published one
    plot_precision_recall.R --sweep ${sweep} --abundance ${abundance} \\
        --output ${part}.precision_recall.png
    """

    stub:
    """
    touch ${part}.precision_recall.png
    """
}
