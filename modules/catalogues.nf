// The catalogues. One rule decides what is viral, and it is the same rule that
// bars a record from the plasmid catalogue, so the pipeline has one definition
// of viral. Phage outranks plasmid; a conflict is published, not deleted.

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
    # Members are the records CheckV placed at Complete, High-quality or
    # Medium-quality. A provirus is published trimmed to its viral region, so
    # its host flanks reach no annotation and no read mapping.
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
    # Nested tiers: t1 conservative, t2 adds default, t3 adds relaxed. A called
    # circle the virus catalogue holds goes to the conflict table as a possible
    # phage-plasmid instead of a tier.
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
    # Each sample's t3 contigs are searched against that same sample's circles
    # -- the admitted plasmid circles and the virus catalogue's circles in one
    # pass -- each circle doubled so an origin-spanning contig aligns
    # contiguously. Within one sample only: another sample's circle is a
    # different sampling event, and removing a record by it would destroy an
    # observation rather than a duplicate. The restriction is applied in the
    # search itself, because -max_target_seqs truncates by rank during the search.
    #
    # Two identity numbers, deliberately different: the BLAST identity
    # (${blast_identity}) is a prefilter that drops weak HSPs, and the decision
    # is average nucleotide identity over the whole merged alignment
    # (${min_ani}). Coverage (${min_coverage}) is of the contig's own length and
    # is not 1.0, because assembly ends carry ragged sequence.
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
    # This step decides nothing of its own: every record keeps the tier its
    # owning step gave it, confidence is the strictest tier it reached, and
    # sequence_kind keeps circles and linear contigs apart. Nothing is
    # deduplicated: the same plasmid seen in 40 subjects is 40 observations.
    # Records whose only genes are rRNA are flagged rna_only and go no further.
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
    # Every contig gets one class: in_plasmid_catalogue, in_virus_catalogue,
    # accounted_for_by_a_circle, model_plasmid_call, undetermined,
    # no_chromosome_call or chromosome. A chromosome contig needs a low Horos
    # score (below the length bin's chromosome cutoff) and a chromosome call
    # from at least one caller. This runs no tool. It is contig level and
    # sample-specific: it is not a genome catalogue.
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
    # Every special handling of a catalogue record sits in one table, one row per
    # record and one column per handling; the catalogues stay as built.
    #   phix_control         the sequencing spike-in control
    #   terminal_repeat_bp   a linear record whose longest terminal repeat lies
    #   relabelled_circular  within ${repeat_min}-${repeat_max} bp is treated as circular
    #   votu                 vOTUs at ${votu_min_ani}% ANI over ${votu_min_tcov}% coverage (MIUViG)
    # A column that does not apply to a record's catalogue holds NA.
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
