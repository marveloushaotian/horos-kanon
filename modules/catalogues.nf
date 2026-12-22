// The virus, plasmid and chromosome catalogues, and the record flags the reference reads

process VIRUS_CATALOGUE {
    tag "cohort"
    conda 'conda-forge::python=3.12'

    input:
    path candidates, stageAs: 'candidates/*'
    path checkv, stageAs: 'checkv/*'

    output:
    path 'virus_catalogue.fasta.gz'        , emit: fasta
    path 'virus_catalogue_trimmed.fasta.gz', emit: trimmed
    path 'virus_catalogue_records.tsv.gz'  , emit: records

    script:
    """
    # A provirus is published trimmed, so its host flanks reach no read mapping
    build_virus_catalogue.py --candidates-dir candidates --checkv-dir checkv \\
        --fasta virus_catalogue.fasta.gz --trimmed virus_catalogue_trimmed.fasta.gz \\
        --records virus_catalogue_records.tsv.gz
    """

    stub:
    """
    : | gzip > virus_catalogue.fasta.gz
    : | gzip > virus_catalogue_trimmed.fasta.gz
    printf 'record_id\\tsample\\trecord_class\\tprovirus\\tcheckv_quality\\n' | gzip > virus_catalogue_records.tsv.gz
    """
}

process CIRCULAR_PLASMID_CATALOGUE {
    tag "cohort"
    conda 'conda-forge::python=3.12'

    input:
    path scores
    path sequences
    path virus_records
    path virus_fasta

    output:
    path 'circular_plasmid_catalogue.tsv.gz', emit: table
    path 'circular_plasmid_{t1,t2,t3}.fasta.gz', emit: tiers
    path 'circular_conflicts.tsv.gz'        , emit: conflicts

    script:
    """
    # A called circle the virus catalogue holds goes to the conflict table, not a tier
    split_catalogue_tiers.py --kind circles \\
        --scores ${scores} --sequences ${sequences} \\
        --virus-records ${virus_records} --virus-fasta ${virus_fasta} \\
        --table circular_plasmid_catalogue.tsv.gz \\
        --conflicts circular_conflicts.tsv.gz \\
        --tier-prefix circular_plasmid
    """

    stub:
    """
    printf 'record\\tsample\\tscore\\ttier\\n' | gzip > circular_plasmid_catalogue.tsv.gz
    for t in t1 t2 t3; do : | gzip > circular_plasmid_\$t.fasta.gz; done
    printf 'record\\tsample\\treason\\n' | gzip > circular_conflicts.tsv.gz
    """
}

process LINEAR_PLASMID_CATALOGUE {
    tag "cohort"
    conda 'bioconda::blast=2.16.0 conda-forge::python=3.12'

    input:
    path scores
    path sequences
    path circular_tiers, stageAs: 'circular/*'
    path virus_records
    path virus_fasta
    val min_ani
    val min_coverage
    val blast_identity

    output:
    path 'linear_plasmid_catalogue.tsv.gz'  , emit: table
    path 'linear_plasmid_{t1,t2,t3}.fasta.gz', emit: tiers
    path 'linear_plasmid_containment.tsv.gz', emit: containment
    path 'linear_plasmid_conflicts.tsv.gz'  , emit: conflicts

    script:
    """
    # Within one sample only, applied in the search itself because
    # -max_target_seqs truncates by rank during the search
    split_catalogue_tiers.py --kind linear \\
        --scores ${scores} --sequences ${sequences} \\
        --virus-records ${virus_records} --virus-fasta ${virus_fasta} \\
        --table linear_plasmid_catalogue.tsv.gz \\
        --conflicts linear_plasmid_conflicts.tsv.gz \\
        --tier-prefix linear_plasmid_all

    containment_against_own_circles.py \\
        --linear linear_plasmid_all_t3.fasta.gz \\
        --circles-dir circular --virus-fasta ${virus_fasta} \\
        --min-ani ${min_ani} --min-coverage ${min_coverage} \\
        --blast-identity ${blast_identity} --threads ${task.cpus} \\
        --containment linear_plasmid_containment.tsv.gz \\
        --tier-prefix linear_plasmid
    """

    stub:
    """
    printf 'record\\tsample\\tscore\\ttier\\n' | gzip > linear_plasmid_catalogue.tsv.gz
    for t in t1 t2 t3; do : | gzip > linear_plasmid_\$t.fasta.gz; done
    printf 'record\\toutcome\\tani\\tcoverage\\tbest_circular_class\\n' | gzip > linear_plasmid_containment.tsv.gz
    printf 'record\\tsample\\treason\\n' | gzip > linear_plasmid_conflicts.tsv.gz
    """
}

process PLASMID_CATALOGUE {
    tag "cohort"
    conda 'conda-forge::python=3.12 bioconda::barrnap=0.9 bioconda::hmmer=3.4'

    input:
    path circular_table
    path circular_tiers, stageAs: 'circular/*'
    path linear_table
    path linear_tiers, stageAs: 'linear/*'

    output:
    path 'plasmid_catalogue.tsv.gz'      , emit: table
    path 'plasmid_catalogue_{t1,t2,t3}.fasta.gz', emit: tiers

    script:
    """
    # This step decides nothing of its own, and nothing is deduplicated: one
    # plasmid seen in many subjects is many observations
    join_plasmid_catalogue.py \\
        --circular-table ${circular_table} --circular-dir circular \\
        --linear-table ${linear_table} --linear-dir linear \\
        --threads ${task.cpus} \\
        --table plasmid_catalogue.tsv.gz --tier-prefix plasmid_catalogue
    """

    stub:
    """
    printf 'record\\tsample\\tsequence_kind\\tconfidence\\trna_only\\n' | gzip > plasmid_catalogue.tsv.gz
    for t in t1 t2 t3; do : | gzip > plasmid_catalogue_\$t.fasta.gz; done
    """
}

process CHROMOSOME_CATALOGUE {
    tag "${meta.sample}"
    conda 'conda-forge::python=3.12'

    input:
    tuple val(meta), path(contigs), path(chromosome_candidates), path(scores)
    path plasmid_table
    path virus_records
    path model_dir
    val min_length

    output:
    tuple val(meta), path("${meta.sample}.chromosome.fasta.gz")    , emit: fasta
    tuple val(meta), path("${meta.sample}.contig_classes.tsv.gz")  , emit: classes

    script:
    """
    # Contig level and sample-specific, so it is not a genome catalogue
    build_chromosome_catalogue.py \\
        --sample ${meta.sample} --contigs ${contigs} \\
        --chromosome-candidates ${chromosome_candidates} --scores ${scores} \\
        --plasmid-table ${plasmid_table} --virus-records ${virus_records} \\
        --cutoffs ${model_dir}/chromosome_cutoffs.tsv --min-length ${min_length} \\
        --fasta ${meta.sample}.chromosome.fasta.gz \\
        --classes ${meta.sample}.contig_classes.tsv.gz
    """

    stub:
    """
    : | gzip > ${meta.sample}.chromosome.fasta.gz
    printf 'contig\\tclass\\tscore\\ttier\\n' | gzip > ${meta.sample}.contig_classes.tsv.gz
    """
}

process RECORD_FLAGS {
    tag "cohort"
    conda 'bioconda::minimap2=2.30 bioconda::blast=2.16.0 bioconda::checkv=1.0.3 conda-forge::python=3.12'

    input:
    path plasmid_table
    path plasmid_fasta
    path virus_records
    path virus_fasta
    val votu_min_ani
    val votu_min_tcov
    val repeat_min
    val repeat_max

    output:
    path 'record_flags.tsv.gz', emit: flags

    script:
    """
    # One row per record and one column per handling, so the catalogues stay as
    # built; a column that does not apply to a record's catalogue holds NA
    build_record_flags.py \\
        --plasmid-table ${plasmid_table} --plasmid-fasta ${plasmid_fasta} \\
        --virus-records ${virus_records} --virus-fasta ${virus_fasta} \\
        --votu-min-ani ${votu_min_ani} --votu-min-tcov ${votu_min_tcov} \\
        --terminal-repeat-min ${repeat_min} --terminal-repeat-max ${repeat_max} \\
        --threads ${task.cpus} --output record_flags.tsv.gz
    """

    stub:
    """
    printf 'record_id\\tcatalog\\tphix_control\\tterminal_repeat_bp\\trelabelled_circular\\tvotu\\tvotu_representative\\trna_only\\n' \\
        | gzip > record_flags.tsv.gz
    """
}
