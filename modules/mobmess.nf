// MobMess clustering of the plasmid catalogue, at the published thresholds. It
// gives Kanon its reference: one representative per cluster, and the cluster
// membership the core-region rule needs.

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
    # Tiled all-against-all alignment: one shard of the sequence pairs, so the
    # cohort's catalogue does not need one job.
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
    # ${min_similarity} identity over ${min_coverage} of the shorter sequence is
    # both the dereplication and the containment rule, as published. One run
    # produces both structures, star and clique. Each cluster's representative
    # is the member with the highest mean stored identity to all other members,
    # among candidates with direct support to every member; ties go to the
    # original representative and then to lexical id order.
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
