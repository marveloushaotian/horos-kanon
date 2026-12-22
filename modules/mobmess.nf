// Clustering of the plasmid catalogue, which gives Kanon its reference

process MOBMESS_ANI {
    tag "shard ${shard}"
    conda 'bioconda::blast=2.16.0 bioconda::mummer4=4.0.0 conda-forge::python=3.12'

    input:
    tuple val(shard), val(shards), path(sequences)
    val min_similarity
    val min_coverage

    output:
    tuple val(shard), path("ani_${shard}.tsv.gz"), emit: ani

    script:
    """
    # One shard of the sequence pairs, so a whole catalogue does not need one job
    mobmess_tiled_ani.py --sequences ${sequences} \\
        --shard ${shard} --shards ${shards} \\
        --min-similarity ${min_similarity} --min-coverage ${min_coverage} \\
        --threads ${task.cpus} --output ani_${shard}.tsv.gz
    """

    stub:
    """
    printf 'query\\tsubject\\tani\\tcoverage\\n' | gzip > ani_${shard}.tsv.gz
    """
}

process MOBMESS_CLUSTER {
    tag "cohort"
    conda 'conda-forge::python=3.12 conda-forge::networkx'

    input:
    path sequences
    path ani, stageAs: 'ani/*'
    val min_similarity
    val min_coverage

    output:
    path 'mobmess_star_partition.tsv.gz'  , emit: partition
    path 'mobmess_star_selection.tsv.gz'  , emit: selection
    path 'mobmess_systems.tsv.gz'         , emit: systems
    path 'mobmess_representatives.fasta.gz', emit: representatives

    script:
    """
    # The representative is the member closest to all the others, not the longest:
    # the longest would put sequence in the reference most of the cluster lacks
    mobmess_cluster.py --sequences ${sequences} --ani-dir ani \\
        --min-similarity ${min_similarity} --min-coverage ${min_coverage} \\
        --partition mobmess_star_partition.tsv.gz \\
        --selection mobmess_star_selection.tsv.gz \\
        --systems mobmess_systems.tsv.gz \\
        --representatives mobmess_representatives.fasta.gz
    """

    stub:
    """
    printf 'cluster\\tmember\\n' | gzip > mobmess_star_partition.tsv.gz
    printf 'cluster\\toriginal_representative\\tselected_representative\\n' | gzip > mobmess_star_selection.tsv.gz
    printf 'cluster\\tsystem\\tmembers\\n' | gzip > mobmess_systems.tsv.gz
    : | gzip > mobmess_representatives.fasta.gz
    """
}
