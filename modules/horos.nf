// Horos: the features, and the score. Four stages, because the features have
// three different natural units -- the sample, a window of one subject's
// samples, and a batch of windows -- and the score needs all of them.

process HOROS_FEATURES {
    tag "${meta.sample}"
    conda 'bioconda::bwa=0.7.18 bioconda::samtools=1.21 bioconda::prodigal=2.6.3 bioconda::barrnap=0.9 bioconda::trnascan-se=2.0.12 bioconda::hmmer=3.4 conda-forge::python=3.12 conda-forge::numpy'

    input:
    tuple val(meta), path(assembly), path(reads), path(circles), path(genomad), path(rfplasmid), path(deepmicroclass)
    val min_length
    val linear_threads
    val circle_threads

    output:
    tuple val(meta), path("${meta.sample}_features"), emit: features
    path "${meta.sample}.horos_features.log", emit: log

    script:
    """
    # The thread counts are part of the model's input, not a resource choice:
    # bwa mem's batch size grows with the thread count, so they stay the ones
    # the model's features were computed with.
    horos_features.py \\
        --sample ${meta.sample} \\
        --assembly-dir ${assembly} \\
        --reads-1 ${reads[0]} --reads-2 ${reads[1]} \\
        --circles ${circles} \\
        --genomad-dir ${genomad} \\
        --rfplasmid ${rfplasmid} \\
        --deepmicroclass ${deepmicroclass} \\
        --min-length ${min_length} \\
        --linear-threads ${linear_threads} --circle-threads ${circle_threads} \\
        --out-dir ${meta.sample}_features \\
        > ${meta.sample}.horos_features.log 2>&1
    """

    stub:
    """
    mkdir -p ${meta.sample}_features/features
    printf 'contig\\tlength\\tgc\\tmean_depth\\n' > ${meta.sample}_features/features/basic.tsv
    printf 'contig\\tgraph_degree\\n' > ${meta.sample}_features/features/graph.tsv
    printf 'circle_id\\tlength\\tgc\\tmean_depth\\n' > ${meta.sample}_features/features/circles.tsv
    printf 'sample\\t${meta.sample}\\n' > ${meta.sample}_features/done.tsv
    cp ${assembly}/contigs.fasta ${meta.sample}_features/contigs.min${min_length}.fna 2>/dev/null || touch ${meta.sample}_features/contigs.min${min_length}.fna
    touch ${meta.sample}.horos_features.log
    """
}

// Co-abundance over a window of one subject's samples. Two of its features are
// counts that grow with the window, so the window stays the size the model was
// trained with rather than a whole subject.
process HOROS_COABUNDANCE {
    tag "${window}"
    conda 'bioconda::cd-hit=4.8.1 bioconda::coverm=0.6.1 conda-forge::python=3.12'

    input:
    tuple val(window), val(samples), path(features, stageAs: 'features/*'), path(reads, stageAs: 'reads/*')
    val cdhit_memory_mb

    output:
    tuple val(window), val(samples), path("${window}_coabundance"), emit: coabundance
    path "${window}.horos_coabundance.log", emit: log

    script:
    """
    # The window's contigs are dereplicated by containment (cd-hit-est -c 0.99
    # -aS 0.9: a contig joins a longer representative it is >= 99% identical to
    # over >= 90% of its own length), every sample's reads are counted on the
    # representatives, and a member contig takes its representative's counts.
    # -M is set, not 0: without a limit some pools collapse the word table and
    # run for hours.
    horos_coabundance.py \\
        --window ${window} --samples '${samples.collect { it.sample }.join(",")}' \\
        --features-dir features --reads-dir reads \\
        --cdhit-memory-mb ${cdhit_memory_mb} --threads ${task.cpus} \\
        --out-dir ${window}_coabundance \\
        > ${window}.horos_coabundance.log 2>&1
    """

    stub:
    """
    mkdir -p ${window}_coabundance/coabundance
    : | gzip > ${window}_coabundance/representatives.fna.gz
    printf 'member\\trepresentative\\n' > ${window}_coabundance/members.tsv
    for s in ${samples.collect { it.sample }.join(' ')}; do
        printf 'contig\\tcoab_samples\\tcoab_correlation\\n' > ${window}_coabundance/coabundance/\$s.coabundance.tsv
    done
    printf 'window\\t${window}\\n' > ${window}_coabundance/done.tsv
    touch ${window}.horos_coabundance.log
    """
}

// One spacer job per batch of windows: the spacer collection is streamed once
// through one index rather than once per window.
process HOROS_SPACERS {
    tag "batch ${batch}"
    conda 'bioconda::bowtie2=2.5.5 conda-forge::python=3.12'

    input:
    tuple val(batch), val(windows), val(samples), path(coabundance, stageAs: 'coab/*')
    val spacer_db

    output:
    tuple val(batch), val(samples), path("spacers_${batch}"), emit: spacers
    path "spacers_${batch}.log", emit: log

    script:
    """
    # bowtie2 --end-to-end --score-min L,-6,0 -N 1 -L 20 -k 100, the search the
    # model was trained with. -k 100 caps the alignments kept per spacer and
    # says nothing about the rest; the cap is part of the feature.
    horos_spacers.py \\
        --batch ${batch} --coabundance-dir coab \\
        --spacer-db ${spacer_db} --threads ${task.cpus} \\
        --out-dir spacers_${batch} > spacers_${batch}.log 2>&1
    """

    stub:
    """
    mkdir -p spacers_${batch}
    for s in ${samples.collect { it.sample }.join(' ')}; do
        printf 'contig\\tspacers\\tspacers_per_kb\\tperfect_spacers\\n' > spacers_${batch}/\$s.spacers.tsv
    done
    touch spacers_${batch}.log
    """
}

process HOROS_SCORE {
    tag "${meta.sample}"
    conda 'conda-forge::python=3.12 conda-forge::numpy conda-forge::py-xgboost=3.2.0'

    input:
    tuple val(meta), path(features), path(coabundance), path(spacers), path(plasmidcc), path(evidence)
    path model_dir

    output:
    tuple val(meta), path("${meta.sample}.scores_linear.tsv.gz") , emit: linear
    tuple val(meta), path("${meta.sample}.scores_circles.tsv.gz"), emit: circles
    tuple val(meta), path("${meta.sample}.called_{linear,circles}.fasta.gz"), emit: called
    path "${meta.sample}.horos_score.log", emit: log

    script:
    """
    # Two feature tables are assembled from everything that was computed about
    # this sample, then scored with the frozen models. A sample that was in no
    # PlasMAAG group is scored with the PlasMAAG columns missing: missing values
    # are NaN here, as they were in training.
    horos_feature_table.py --sample ${meta.sample} --kind linear \\
        --features ${features} --coabundance ${coabundance} --spacers ${spacers} \\
        --plasmidcc ${plasmidcc} --evidence ${evidence} \\
        --feature-list ${model_dir}/linear_features.txt \\
        --output table_linear.tsv.gz > ${meta.sample}.horos_score.log 2>&1
    horos_feature_table.py --sample ${meta.sample} --kind circles \\
        --features ${features} --coabundance ${coabundance} --spacers ${spacers} \\
        --plasmidcc ${plasmidcc} --evidence ${evidence} \\
        --feature-list ${model_dir}/circle_features.txt \\
        --output table_circles.tsv.gz >> ${meta.sample}.horos_score.log 2>&1

    for kind in linear circles; do
        horos_score.py --kind \$kind --model-dir ${model_dir} \\
            --features table_\$kind.tsv.gz \\
            --output ${meta.sample}.scores_\$kind.tsv.gz >> ${meta.sample}.horos_score.log 2>&1
    done

    # The sequences of every record called at any preset, for the catalogues
    horos_called_records.py --scores ${meta.sample}.scores_linear.tsv.gz \\
        --sequences ${features}/contigs.min1000.fna \\
        --output ${meta.sample}.called_linear.fasta.gz >> ${meta.sample}.horos_score.log 2>&1
    horos_called_records.py --scores ${meta.sample}.scores_circles.tsv.gz \\
        --sequences ${features}/circles.fasta \\
        --output ${meta.sample}.called_circles.fasta.gz >> ${meta.sample}.horos_score.log 2>&1
    """

    stub:
    """
    for kind in linear circles; do
        printf 'record\\tscore\\tlength_bin\\tpreset\\tchromosome\\n' | gzip > ${meta.sample}.scores_\$kind.tsv.gz
        : | gzip > ${meta.sample}.called_\$kind.fasta.gz
    done
    touch ${meta.sample}.horos_score.log
    """
}

process HOROS_MERGE_SCORES {
    tag "cohort"
    conda 'conda-forge::python=3.12'

    input:
    path linear, stageAs: 'linear/*'
    path circles, stageAs: 'circles/*'
    path called, stageAs: 'called/*'

    output:
    path 'horos_scores_linear.tsv.gz' , emit: linear
    path 'horos_scores_circles.tsv.gz', emit: circles
    path 'horos_called.fasta.gz'      , emit: called
    path 'horos_score_summary.tsv'    , emit: summary

    script:
    """
    horos_merge_scores.py --linear-dir linear --circles-dir circles --called-dir called \\
        --linear-output horos_scores_linear.tsv.gz \\
        --circles-output horos_scores_circles.tsv.gz \\
        --sequence-output horos_called.fasta.gz \\
        --summary horos_score_summary.tsv
    """

    stub:
    """
    printf 'sample\\trecord\\tscore\\tpreset\\n' | gzip > horos_scores_linear.tsv.gz
    printf 'sample\\trecord\\tscore\\tpreset\\n' | gzip > horos_scores_circles.tsv.gz
    : | gzip > horos_called.fasta.gz
    printf 'samples\\trecords\\tcalled\\n0\\t0\\t0\\n' > horos_score_summary.tsv
    """
}
