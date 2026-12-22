// The per-contig classifiers whose scores Horos reads. Each runs on the same
// contig set, at the same length floor, so their calls can be reconciled contig
// by contig. None of them decides anything on its own.

process GENOMAD {
    tag "${meta.sample}"
    conda 'bioconda::genomad=1.13.0'

    input:
    tuple val(meta), path(contigs)
    val genomad_db
    val min_length

    output:
    tuple val(meta), path("${meta.sample}_genomad"), emit: results
    path "${meta.sample}.genomad.log", emit: log

    script:
    """
    # One end-to-end run with score calibration: the relaxed and conservative
    # presets are derived from the same calibrated classification, so the three
    # presets differ only in their cutoffs.
    zcat ${contigs} | awk -v m=${min_length} '/^>/ { keep = 0; n = \$0; next }
        { if (!keep && length(\$0) >= m) { print n; keep = 1 } ; if (keep) print }' > input.fna
    genomad end-to-end \\
        --composition auto --cleanup --threads ${task.cpus} \\
        input.fna ${meta.sample}_genomad ${genomad_db} \\
        > ${meta.sample}.genomad.log 2>&1

    for kind in plasmid virus; do
        if ! ls ${meta.sample}_genomad/*_summary/*_\${kind}_summary.tsv > /dev/null 2>&1; then
            echo "[ERROR] geNomad wrote no \$kind summary" >> ${meta.sample}.genomad.log
            exit 1
        fi
    done
    """

    stub:
    """
    mkdir -p ${meta.sample}_genomad/input_summary
    for kind in plasmid virus; do
        printf 'seq_name\\tlength\\ttopology\\tn_genes\\tgenetic_code\\t\${kind}_score\\tfdr\\tn_hallmarks\\n' \\
            > ${meta.sample}_genomad/input_summary/input_\${kind}_summary.tsv
    done
    printf 'seq_name\\tchromosome_score\\tplasmid_score\\tvirus_score\\n' \\
        > ${meta.sample}_genomad/input_aggregated_classification.tsv
    touch ${meta.sample}.genomad.log
    """
}

process FOURCAC {
    tag "${meta.sample}"
    conda 'bioconda::4cac=1.0'

    input:
    tuple val(meta), path(assembly)

    output:
    tuple val(meta), path("${meta.sample}.4cac.tsv.gz"), emit: table
    path "${meta.sample}.4cac.log", emit: log

    script:
    """
    # 4CAC classifies on the assembly graph, so it takes the graph, not a FASTA
    4CAC.py --assembler spades --assembly-dir ${assembly} --out-dir out --threads ${task.cpus} \\
        > ${meta.sample}.4cac.log 2>&1
    gzip -c out/4CAC_classification.fasta.classification > ${meta.sample}.4cac.tsv.gz
    """

    stub:
    """
    printf 'contig\\tclass\\tplasmid\\tviral\\tprokaryote\\teukaryote\\n' | gzip > ${meta.sample}.4cac.tsv.gz
    touch ${meta.sample}.4cac.log
    """
}

process PLASX {
    tag "${meta.sample}"
    conda 'bioconda::plasx=1.1.0'

    input:
    tuple val(meta), path(contigs)
    val plasx_db

    output:
    tuple val(meta), path("${meta.sample}.plasx.tsv.gz"), emit: table
    path "${meta.sample}.plasx.log", emit: log

    script:
    """
    zcat ${contigs} > contigs.fasta
    plasx search_de_novo_families -i contigs.fasta -o families.txt --threads ${task.cpus} \\
        --db ${plasx_db} > ${meta.sample}.plasx.log 2>&1
    plasx predict -i families.txt -o scores.txt --model ${plasx_db}/model >> ${meta.sample}.plasx.log 2>&1
    gzip -c scores.txt > ${meta.sample}.plasx.tsv.gz
    """

    stub:
    """
    printf 'contig\\tscore\\n' | gzip > ${meta.sample}.plasx.tsv.gz
    touch ${meta.sample}.plasx.log
    """
}

process PLASME {
    tag "${meta.sample}"
    conda 'bioconda::plasme=1.1'

    input:
    tuple val(meta), path(contigs)
    val plasme_db

    output:
    tuple val(meta), path("${meta.sample}.plasme.tsv.gz"), emit: table
    path "${meta.sample}.plasme.log", emit: log

    script:
    """
    # The reported layer uses PLASMe's production thresholds; the table keeps
    # every candidate's scores so a stricter layer needs no rerun.
    zcat ${contigs} > contigs.fasta
    PLASMe.py contigs.fasta ${meta.sample}.plasme.fna \\
        -d ${plasme_db} -c 0.9 -i 0.9 -p 0.5 -t ${task.cpus} \\
        > ${meta.sample}.plasme.log 2>&1
    gzip -c ${meta.sample}.plasme.fna_report.csv > ${meta.sample}.plasme.tsv.gz
    """

    stub:
    """
    printf 'contig\\tidentity\\tcoverage\\tprobability\\treported\\n' | gzip > ${meta.sample}.plasme.tsv.gz
    touch ${meta.sample}.plasme.log
    """
}

process PLATON {
    tag "${meta.sample}"
    conda 'bioconda::platon=1.7'

    input:
    tuple val(meta), path(contigs)

    output:
    tuple val(meta), path("${meta.sample}.platon.tsv.gz"), emit: table
    path "${meta.sample}.platon.log", emit: log

    script:
    """
    zcat ${contigs} > contigs.fasta
    platon --db \$PLATON_DB --threads ${task.cpus} --output out contigs.fasta \\
        > ${meta.sample}.platon.log 2>&1
    gzip -c out/contigs.tsv > ${meta.sample}.platon.tsv.gz
    """

    stub:
    """
    printf 'ID\\tLength\\tRDS\\tCircular\\tConjugation\\tReplication\\n' | gzip > ${meta.sample}.platon.tsv.gz
    touch ${meta.sample}.platon.log
    """
}

process RFPLASMID {
    tag "${meta.sample}"
    conda 'bioconda::rfplasmid=0.0.18'

    input:
    tuple val(meta), path(contigs)

    output:
    tuple val(meta), path("${meta.sample}.rfplasmid.csv"), emit: table
    path "${meta.sample}.rfplasmid.log", emit: log

    script:
    """
    mkdir -p input && zcat ${contigs} > input/${meta.sample}.fasta
    rfplasmid --species Generic --input input --threads ${task.cpus} --out out \\
        > ${meta.sample}.rfplasmid.log 2>&1
    cp out/prediction.csv ${meta.sample}.rfplasmid.csv
    """

    stub:
    """
    printf 'contig,votes_plasmid,votes_chromosome,prediction\\n' > ${meta.sample}.rfplasmid.csv
    touch ${meta.sample}.rfplasmid.log
    """
}

process DEEPMICROCLASS {
    tag "${meta.sample}"
    conda 'bioconda::deepmicroclass=1.0.3'

    input:
    tuple val(meta), path(contigs)
    val model

    output:
    tuple val(meta), path("${meta.sample}.deepmicroclass.tsv"), emit: table
    path "${meta.sample}.deepmicroclass.log", emit: log

    script:
    """
    zcat ${contigs} > contigs.fasta
    DeepMicroClass predict -i contigs.fasta -o out -m hybrid -d ${model} \\
        > ${meta.sample}.deepmicroclass.log 2>&1
    cp out/contigs.fasta_pred_one-hot_hybrid.tsv ${meta.sample}.deepmicroclass.tsv
    """

    stub:
    """
    printf 'Sequence Name\\tEukaryote\\tEukaryoteVirus\\tPlasmid\\tProkaryote\\tProkaryoteVirus\\n' \\
        > ${meta.sample}.deepmicroclass.tsv
    touch ${meta.sample}.deepmicroclass.log
    """
}

// PlasMAAG normalises across a group of samples, so it runs per group and its
// output is turned back into contig-level evidence for each member.
process PLASMAAG {
    tag "${group}"
    conda 'bioconda::vamb=4.1.3'

    input:
    tuple val(group), val(samples), path(contigs, stageAs: 'contigs/*'), path(reads, stageAs: 'reads/*')
    val min_length

    output:
    tuple val(group), val(samples), path("${group}_plasmaag"), emit: results
    path "${group}.plasmaag.log", emit: log

    script:
    """
    # PlasMAAG keeps its own published contig floor (${min_length} bp),
    # independently of the pipeline's 1 kb.
    vamb bin plasmaag --outdir ${group}_plasmaag --fasta_dir contigs --reads_dir reads \\
        -m ${min_length} -p ${task.cpus} \\
        > ${group}.plasmaag.log 2>&1
    """

    stub:
    """
    mkdir -p ${group}_plasmaag
    printf 'contig\\tsample\\tclass\\tscore\\n' > ${group}_plasmaag/contig_classification.tsv
    touch ${group}.plasmaag.log
    """
}

process VIBRANT {
    tag "${meta.sample}"
    conda 'bioconda::vibrant=1.2.1'

    input:
    tuple val(meta), path(contigs)
    val vibrant_db

    output:
    tuple val(meta), path("${meta.sample}.vibrant.tsv.gz"), emit: table
    path "${meta.sample}.vibrant.log", emit: log

    script:
    """
    # The tool's own floors, -l 1000 -o 4, and no -virome: raising -l is exactly
    # equivalent to filtering the output afterwards, and -virome admitted
    # contigs the classifier had called plasmid.
    zcat ${contigs} > contigs.fasta
    VIBRANT_run.py -i contigs.fasta -t ${task.cpus} -l 1000 -o 4 -no_plot -d ${vibrant_db} \\
        -folder out > ${meta.sample}.vibrant.log 2>&1
    gzip -c out/VIBRANT_contigs/VIBRANT_results_contigs/VIBRANT_genome_quality_contigs.tsv \\
        > ${meta.sample}.vibrant.tsv.gz
    """

    stub:
    """
    printf 'scaffold\\ttype\\tQuality\\n' | gzip > ${meta.sample}.vibrant.tsv.gz
    touch ${meta.sample}.vibrant.log
    """
}

process VIRSORTER2 {
    tag "${meta.sample}"
    conda 'bioconda::virsorter=2.2.4'

    input:
    tuple val(meta), path(contigs)
    val virsorter2_db

    output:
    tuple val(meta), path("${meta.sample}.virsorter2.tsv.gz"), emit: table
    tuple val(meta), path("${meta.sample}.virsorter2.fasta.gz"), emit: fasta
    path "${meta.sample}.virsorter2.log", emit: log

    script:
    """
    # 0.5 is the author's deliberately loose cutoff, because CheckV follows.
    # --keep-original-seq leaves the untrimmed sequence in the FASTA, so lengths
    # are read from the FASTA and not from the score table's length column.
    zcat ${contigs} > contigs.fasta
    virsorter run -i contigs.fasta -w out --min-length 1000 --min-score 0.5 \\
        --include-groups dsDNAphage,ssDNA --keep-original-seq -j ${task.cpus} \\
        --db-dir ${virsorter2_db} all > ${meta.sample}.virsorter2.log 2>&1
    gzip -c out/final-viral-score.tsv > ${meta.sample}.virsorter2.tsv.gz
    gzip -c out/final-viral-combined.fa > ${meta.sample}.virsorter2.fasta.gz
    """

    stub:
    """
    printf 'seqname\\tmax_score\\tmax_score_group\\tlength\\thallmark\\n' | gzip > ${meta.sample}.virsorter2.tsv.gz
    : | gzip > ${meta.sample}.virsorter2.fasta.gz
    touch ${meta.sample}.virsorter2.log
    """
}
