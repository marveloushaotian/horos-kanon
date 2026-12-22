// Assembly. METASPADES is the assembly every other step reads; the three
// circular assemblers recover closed sequences the contig graph does not report.

process METASPADES {
    tag "${meta.sample}"
    conda 'bioconda::spades=4.0.0'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.sample}_assembly"), emit: assembly
    tuple val(meta), path("${meta.sample}.contigs.fasta.gz"), emit: contigs
    path "${meta.sample}.metaspades.log", emit: log

    script:
    """
    metaspades.py \\
        -1 ${reads[0]} -2 ${reads[1]} \\
        -o ${meta.sample}_assembly \\
        -t ${task.cpus} -m ${(task.memory.toGiga() * 0.9) as int} \\
        > ${meta.sample}.metaspades.log 2>&1

    # The graph and the paths are features of the model, not only the contigs
    for name in contigs.fasta contigs.paths assembly_graph_with_scaffolds.gfa; do
        if [ ! -s ${meta.sample}_assembly/\$name ]; then
            echo "[ERROR] metaSPAdes wrote no \$name" >> ${meta.sample}.metaspades.log
            exit 1
        fi
    done
    gzip -c ${meta.sample}_assembly/contigs.fasta > ${meta.sample}.contigs.fasta.gz
    rm -rf ${meta.sample}_assembly/corrected ${meta.sample}_assembly/tmp ${meta.sample}_assembly/K*
    """

    stub:
    """
    mkdir -p ${meta.sample}_assembly
    printf '>NODE_1_length_1500_cov_10.5\\n%s\\n' "\$(head -c 1500 /dev/zero | tr '\\0' 'A')" > ${meta.sample}_assembly/contigs.fasta
    printf 'NODE_1_length_1500_cov_10.5\\n1+\\n' > ${meta.sample}_assembly/contigs.paths
    printf 'H\\tVN:Z:1.0\\nS\\t1\\tAAAA\\tLN:i:4\\n' > ${meta.sample}_assembly/assembly_graph_with_scaffolds.gfa
    gzip -c ${meta.sample}_assembly/contigs.fasta > ${meta.sample}.contigs.fasta.gz
    touch ${meta.sample}.metaspades.log
    """
}

process METAPLASMIDSPADES {
    tag "${meta.sample}"
    conda 'bioconda::spades=4.0.0'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.sample}.metaplasmidspades.fasta.gz"), emit: circles
    path "${meta.sample}.metaplasmidspades.log", emit: log

    script:
    """
    # metaplasmidSPAdes emits the circle plus k bases; the candidate step strips that repeat
    if metaplasmidspades.py -1 ${reads[0]} -2 ${reads[1]} -o out \\
        -t ${task.cpus} -m ${(task.memory.toGiga() * 0.9) as int} \\
        > ${meta.sample}.metaplasmidspades.log 2>&1; then
        gzip -c out/contigs.fasta > ${meta.sample}.metaplasmidspades.fasta.gz
    elif grep -q 'no putative plasmid' ${meta.sample}.metaplasmidspades.log; then
        # A sample with no putative plasmid is an empty result, not a failure
        : | gzip > ${meta.sample}.metaplasmidspades.fasta.gz
    else
        exit 1
    fi
    """

    stub:
    """
    printf '>NODE_1_length_2000_cov_30_component_1\\nACGT\\n' | gzip > ${meta.sample}.metaplasmidspades.fasta.gz
    touch ${meta.sample}.metaplasmidspades.log
    """
}

process SCAPP {
    tag "${meta.sample}"
    conda 'bioconda::scapp=0.1.4'

    input:
    tuple val(meta), path(assembly), path(reads)

    output:
    tuple val(meta), path("${meta.sample}.scapp.fasta.gz"), emit: circles
    path "${meta.sample}.scapp.log", emit: log

    script:
    """
    scapp \\
        -g ${assembly}/assembly_graph.fastg \\
        -o scapp_out -k 77 -p ${task.cpus} \\
        -r1 ${reads[0]} -r2 ${reads[1]} \\
        > ${meta.sample}.scapp.log 2>&1

    # The widest layer: the candidate step filters, so a tool's own strict layer
    # would only remove what that filter removes anyway
    gzip -c scapp_out/intermediate_files/assembly_graph.cycs.fasta > ${meta.sample}.scapp.fasta.gz
    """

    stub:
    """
    printf '>RNODE_1_length_2000_cov_30\\nACGT\\n' | gzip > ${meta.sample}.scapp.fasta.gz
    touch ${meta.sample}.scapp.log
    """
}

process DOMCYCLE {
    tag "${meta.sample}"
    conda 'bioconda::domcycle=1.0'

    input:
    tuple val(meta), path(contigs), path(reads)

    output:
    tuple val(meta), path("${meta.sample}.domcycle.fasta.gz"), emit: circles
    path "${meta.sample}.domcycle.log", emit: log

    script:
    """
    zcat ${contigs} > contigs.fasta
    domcycle \\
        -contigs contigs.fasta -r1 ${reads[0]} -r2 ${reads[1]} \\
        -odir domcycle_out -threads ${task.cpus} \\
        > ${meta.sample}.domcycle.log 2>&1

    # all_cycles, not the dominant subset: the same reason as SCAPP's widest layer
    gzip -c domcycle_out/all_cycles/cycle_sequences.fasta > ${meta.sample}.domcycle.fasta.gz
    """

    stub:
    """
    printf '>cycle_1\\nACGT\\n' | gzip > ${meta.sample}.domcycle.fasta.gz
    touch ${meta.sample}.domcycle.log
    """
}
