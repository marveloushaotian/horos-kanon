// Evidence about the candidates that Horos reads. None of these tools
// normalises anything across its input, so sharding them changes wall clock
// only -- except IMG/PR scoring, whose geNomad pass is calibrated on one
// sample's circles and therefore runs per sample.

process CHECKV {
    tag "${meta.sample}"
    conda 'bioconda::checkv=1.0.3'

    input:
    tuple val(meta), path(sequences)
    val checkv_db

    output:
    tuple val(meta), path("${meta.sample}.checkv_quality_summary.tsv.gz"), emit: quality
    path "${meta.sample}.checkv.log", emit: log

    script:
    """
    # One pass over both populations: the virus candidates and the circles. It
    # is the virus line's only filter; viralVerify belongs to the plasmid line.
    zcat ${sequences} > input.fna
    if [ ! -s input.fna ]; then
        printf 'contig_id\\tcontig_length\\tprovirus\\tcheckv_quality\\tcompleteness\\tcontamination\\tviral_genes\\thost_genes\\n' \\
            | gzip > ${meta.sample}.checkv_quality_summary.tsv.gz
        touch ${meta.sample}.checkv.log
        exit 0
    fi
    checkv end_to_end input.fna out -t ${task.cpus} -d ${checkv_db} \\
        > ${meta.sample}.checkv.log 2>&1
    gzip -c out/quality_summary.tsv > ${meta.sample}.checkv_quality_summary.tsv.gz
    """

    stub:
    """
    printf 'contig_id\\tcontig_length\\tprovirus\\tcheckv_quality\\tcompleteness\\tcontamination\\tviral_genes\\thost_genes\\n' \\
        | gzip > ${meta.sample}.checkv_quality_summary.tsv.gz
    touch ${meta.sample}.checkv.log
    """
}

process PLASMIDVERIFY {
    tag "${meta.sample}"
    conda 'bioconda::viralverify=1.1 bioconda::prodigal=2.6.3 bioconda::hmmer=3.4'

    input:
    tuple val(meta), path(circles)
    val pfam_hmm

    output:
    tuple val(meta), path("${meta.sample}.plasmidverify.tsv.gz"), emit: table
    path "${meta.sample}.plasmidverify.log", emit: log

    script:
    """
    zcat ${circles} > circles.fasta
    plasmidverify.py -f circles.fasta -o out --hmm ${pfam_hmm} -t ${task.cpus} \\
        > ${meta.sample}.plasmidverify.log 2>&1
    gzip -c out/circles_result_table.csv > ${meta.sample}.plasmidverify.tsv.gz
    """

    stub:
    """
    printf 'Contig name,Prediction,Log-likelihood\\n' | gzip > ${meta.sample}.plasmidverify.tsv.gz
    touch ${meta.sample}.plasmidverify.log
    """
}

process VIRALVERIFY {
    tag "${meta.sample}"
    conda 'bioconda::viralverify=1.1'

    input:
    tuple val(meta), path(circles)
    val pfam_hmm

    output:
    tuple val(meta), path("${meta.sample}.viralverify.tsv.gz"), emit: table
    path "${meta.sample}.viralverify.log", emit: log

    script:
    """
    # viralVerify can return Plasmid only for a record that hit a model it was
    # trained on, so a record with no gene is Uncertain by construction.
    zcat ${circles} > circles.fasta
    viralverify -f circles.fasta -o out --hmm ${pfam_hmm} -t ${task.cpus} -p \\
        > ${meta.sample}.viralverify.log 2>&1
    gzip -c out/circles_result_table.csv > ${meta.sample}.viralverify.tsv.gz
    """

    stub:
    """
    printf 'Contig name,Prediction,Score,Pfam hits\\n' | gzip > ${meta.sample}.viralverify.tsv.gz
    touch ${meta.sample}.viralverify.log
    """
}

process IMGPR_SCORE {
    tag "${meta.sample}"
    conda 'bioconda::genomad=1.12.0 bioconda::blast=2.16.0 bioconda::hmmer=3.4 bioconda::minced=0.4.2'

    input:
    tuple val(meta), path(circles)
    val genomad_db
    val spacer_db
    val orit_db
    val plsdb_db

    output:
    tuple val(meta), path("${meta.sample}.imgpr_score.tsv.gz"), emit: table
    path "${meta.sample}.imgpr_score.log", emit: log

    script:
    """
    # One job per sample: geNomad's score calibration estimates composition from
    # its whole input, and the model reads scores calibrated on one sample's
    # circles. The criteria are IMG/PR's -- mobility genes, hallmarks, spacer
    # hits, terminal repeats, gene sharing with a plasmid protein set -- each
    # against a fixed reference release.
    score_imgpr_candidates.py \\
        --sample ${meta.sample} --circles ${circles} \\
        --genomad-db ${genomad_db} --spacer-db ${spacer_db} \\
        --orit-db ${orit_db} --plsdb-db ${plsdb_db} \\
        --threads ${task.cpus} --output ${meta.sample}.imgpr_score.tsv.gz \\
        > ${meta.sample}.imgpr_score.log 2>&1
    """

    stub:
    """
    printf 'circle_id\\timgpr_mobility\\timgpr_hallmark\\timgpr_spacers\\timgpr_terminal_repeat\\timgpr_gene_sharing\\timgpr_score\\n' \\
        | gzip > ${meta.sample}.imgpr_score.tsv.gz
    touch ${meta.sample}.imgpr_score.log
    """
}

// plasmidCC classifies each record on its own but loads a ~55 GB Centrifuge
// index, so one run covers a batch of samples and the hits are split back.
process PLASMIDCC {
    tag "batch ${batch}"
    conda 'bioconda::plasmidcc=1.0.1'

    input:
    tuple val(batch), val(samples), path(linear, stageAs: 'linear/*'), path(circles, stageAs: 'circles/*')
    val plasmidcc_db

    output:
    tuple val(batch), val(samples), path("plasmidcc_${batch}"), emit: results
    path "plasmidcc_${batch}.log", emit: log

    script:
    """
    # Input traps: the input must end in .fasta, -o must exist, and -l 999 keeps
    # 1,000 bp contigs.
    plasmidcc_batch.py --samples '${samples.collect { it.sample }.join(",")}' \\
        --linear-dir linear --circles-dir circles \\
        --db ${plasmidcc_db} --threads ${task.cpus} \\
        --out-root plasmidcc_${batch} > plasmidcc_${batch}.log 2>&1
    """

    stub:
    """
    mkdir -p plasmidcc_${batch}
    for s in ${samples.collect { it.sample }.join(' ')}; do
        mkdir -p plasmidcc_${batch}/\$s/linear plasmidcc_${batch}/\$s/circles
        printf 'contig\\tscore\\tprediction\\n' > plasmidcc_${batch}/\$s/linear/centrifuge_results.tsv
        printf 'contig\\tscore\\tprediction\\n' > plasmidcc_${batch}/\$s/circles/centrifuge_results.tsv
    done
    touch plasmidcc_${batch}.log
    """
}
