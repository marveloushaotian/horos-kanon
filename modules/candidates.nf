// The candidate sets: what the three circular assemblers closed, what the virus
// callers called, and what any classifier called chromosome. A candidate set is
// evidence, not a decision; Horos decides.

process CIRCULAR_CANDIDATES {
    tag "${meta.sample}"
    conda 'bioconda::prodigal=2.6.3 conda-forge::python=3.12'

    input:
    tuple val(meta), path(metaplasmid), path(scapp), path(domcycle)
    val min_length

    output:
    tuple val(meta), path("${meta.sample}.circular_candidates.fasta.gz"), emit: circles
    tuple val(meta), path("${meta.sample}.circular_sequence_map.tsv")   , emit: map
    tuple val(meta), path("${meta.sample}.circular_source_support.tsv") , emit: support
    path "${meta.sample}.circular_candidates_summary.tsv"               , emit: summary

    script:
    """
    # Each assembler's terminal repeat is stripped first: metaplasmidSPAdes emits
    # the circle plus k bases, SCAPP and DomCycle the bare circle, and without the
    # strip the same circle from two tools never collapses. The circle is then
    # canonicalised by rotation and strand, collapsed within the sample, and
    # reopened in its largest gene-free stretch so a downstream linear tool does
    # not lose the gene spanning the first base.
    build_circular_candidates.py \\
        --sample ${meta.sample} \\
        --metaplasmidspades ${metaplasmid} \\
        --scapp ${scapp} \\
        --domcycle ${domcycle} \\
        --min-length ${min_length} \\
        --fasta ${meta.sample}.circular_candidates.fasta.gz \\
        --sequence-map ${meta.sample}.circular_sequence_map.tsv \\
        --support ${meta.sample}.circular_source_support.tsv \\
        --summary ${meta.sample}.circular_candidates_summary.tsv
    """

    stub:
    """
    : | gzip > ${meta.sample}.circular_candidates.fasta.gz
    printf 'circle_id\\tsource_name\\tlength\\tpublication_offset\\n' > ${meta.sample}.circular_sequence_map.tsv
    printf 'circle_id\\tsource_step\\tlayer\\n' > ${meta.sample}.circular_source_support.tsv
    printf 'sample\\tcircles\\tdropped_below_floor\\n${meta.sample}\\t0\\t0\\n' > ${meta.sample}.circular_candidates_summary.tsv
    """
}

process VIRUS_CANDIDATES {
    tag "${meta.sample}"
    conda 'conda-forge::python=3.12'

    input:
    tuple val(meta), path(contigs), path(fourcac), path(genomad), path(vibrant), path(virsorter2)

    output:
    tuple val(meta), path("${meta.sample}.virus_candidates.fasta.gz"), emit: candidates
    tuple val(meta), path("${meta.sample}.virus_candidates.tsv")     , emit: table

    script:
    """
    # Every record takes its sequence from the assembly. Each source is
    # independent: a missing source removes only its own evidence, and an
    # excised provirus keeps its caller's coordinates.
    merge_virus_candidates.py \\
        --sample ${meta.sample} --contigs ${contigs} \\
        --fourcac ${fourcac} --genomad ${genomad} \\
        --vibrant ${vibrant} --virsorter2 ${virsorter2} \\
        --fasta ${meta.sample}.virus_candidates.fasta.gz \\
        --table ${meta.sample}.virus_candidates.tsv
    """

    stub:
    """
    : | gzip > ${meta.sample}.virus_candidates.fasta.gz
    printf 'record_id\\tcontig\\tsources\\tstart\\tend\\n' > ${meta.sample}.virus_candidates.tsv
    """
}

process CHROMOSOME_CANDIDATES {
    tag "${meta.sample}"
    conda 'conda-forge::python=3.12'

    input:
    tuple val(meta), path(fourcac), path(genomad), path(platon), path(plasmaag)

    output:
    tuple val(meta), path("${meta.sample}.chromosome_candidates.tsv"), emit: table

    script:
    """
    # The four callers' chromosome calls, read from each caller's own canonical
    # table rather than from a FASTA copy of its calls. One row per called
    # contig, with the callers that called it.
    merge_chromosome_candidates.py \\
        --sample ${meta.sample} \\
        --fourcac ${fourcac} --genomad ${genomad} \\
        --platon ${platon} --plasmaag ${plasmaag} \\
        --output ${meta.sample}.chromosome_candidates.tsv
    """

    stub:
    """
    printf 'contig\\tchromosome_steps\\tfourcac_class\\tgenomad_class\\n' > ${meta.sample}.chromosome_candidates.tsv
    """
}
