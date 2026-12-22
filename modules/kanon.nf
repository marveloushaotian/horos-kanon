// Kanon's reference, alignment, joint estimate and presence rules

process KANON_REFERENCE {
    tag "reference"
    conda 'bioconda::bowtie2=2.5.5 bioconda::minimap2=2.30 bioconda::samtools=1.21 conda-forge::python=3.12'

    input:
    path plasmid_representatives
    path plasmid_catalogue
    path virus_trimmed
    path virus_records
    path record_flags
    path mobmess_partition
    path mobmess_selection
    val repeat_min
    val repeat_max
    val seam_identity

    output:
    path 'reference', emit: reference
    path 'reference/reference_summary.json', emit: summary

    script:
    """
    # Identical sequences become one object, so an exact plasmid-virus duplicate
    # carries both labels instead of competing with itself for reads
    kanon_prepare_reference.py \\
        --plasmids ${plasmid_representatives} --plasmid-catalogue ${plasmid_catalogue} \\
        --virus-fasta ${virus_trimmed} --virus-records ${virus_records} \\
        --record-flags ${record_flags} \\
        --terminal-repeat-min ${repeat_min} --terminal-repeat-max ${repeat_max} \\
        --output reference

    # The seam positions and the core regions are what the presence rules read
    kanon_relations.py --reference reference --catalogue ${plasmid_catalogue} \\
        --identity ${seam_identity} --threads ${task.cpus} \\
        --seam-positions reference/seam_positions.tsv.gz
    kanon_core_clusters.py --reference reference \\
        --partition ${mobmess_partition} --selection ${mobmess_selection} \\
        --catalogue ${plasmid_catalogue} \\
        --core-regions reference/core_regions.tsv.gz

    bowtie2-build --threads ${task.cpus} reference/reference.fasta reference/index \\
        > reference/bowtie2_build.log 2>&1
    samtools faidx reference/reference.fasta
    """

    stub:
    """
    mkdir -p reference
    printf '>obj_1\\nACGT\\n' > reference/reference.fasta
    printf 'reference_id\\tlength\\tcircular\\tcategories\\nobj_1\\t4\\t0\\tplasmid\\n' > reference/objects.tsv
    printf 'source_id\\treference_id\\tcategory\\tvia\\n' > reference/aliases.tsv
    printf 'reference_id\\tposition\\tidentity\\n' | gzip > reference/seam_positions.tsv.gz
    printf 'reference_id\\tstart\\tend\\n' | gzip > reference/core_regions.tsv.gz
    printf '{"objects": 1, "bases": 4}\\n' > reference/reference_summary.json
    touch reference/index.1.bt2 reference/reference.fasta.fai
    """
}

// The sample's own chromosome contigs compete for reads as a sample-specific index
process KANON_MAP {
    tag "${meta.sample}"
    conda 'bioconda::bowtie2=2.5.5 bioconda::samtools=1.21 conda-forge::python=3.12 conda-forge::numpy conda-forge::pysam'

    input:
    tuple val(meta), path(reads), path(chromosomes)
    path reference
    val max_insert
    val plasmid_breadth
    val virus_breadth
    val seam_identity
    val seam_alpha
    val seam_window_edits

    output:
    tuple val(meta), path("${meta.sample}_evidence"), emit: evidence
    path "${meta.sample}.kanon_map.log", emit: log

    script:
    """
    zcat ${chromosomes} > chromosomes.fasta
    if [ ! -s chromosomes.fasta ]; then
        echo "[ERROR] the sample has an empty chromosome catalogue" >&2
        exit 1
    fi
    bowtie2-build --threads ${task.cpus} chromosomes.fasta chr_index \\
        > ${meta.sample}.kanon_map.log 2>&1

    # Best scores are compared globally across all three sources with every tie
    # kept, and the seam test runs while the cached read sequences still exist
    kanon_map.py \\
        --r1 ${reads[0]} --r2 ${reads[1]} \\
        --reference ${reference} --chr-index chr_index \\
        --max-insert ${max_insert} \\
        --plasmid-breadth-threshold ${plasmid_breadth} \\
        --virus-breadth-threshold ${virus_breadth} \\
        --seam-identity ${seam_identity} --seam-alpha ${seam_alpha} \\
        --seam-window-edits ${seam_window_edits} \\
        --threads ${task.cpus} --output ${meta.sample}_evidence \\
        >> ${meta.sample}.kanon_map.log 2>&1
    """

    stub:
    """
    mkdir -p ${meta.sample}_evidence
    printf 'reference_id\\tcategories\\tlength\\tcircular\\tglobal_breadth\\tcore_breadth\\n' | gzip \\
        > ${meta.sample}_evidence/evidence.tsv.gz
    printf 'reference_id\\tpasses_seam_rule\\n' | gzip > ${meta.sample}_evidence/seam.tsv.gz
    printf '{"classes": [], "lengths": {}}\\n' | gzip > ${meta.sample}_evidence/classes.json.gz
    printf '{"stats": {"model_fragments": 0}, "input_fragments": 0}\\n' > ${meta.sample}_evidence/evidence_summary.json
    touch ${meta.sample}.kanon_map.log
    """
}

process KANON_QUANTIFY {
    tag "${meta.sample}"
    conda 'conda-forge::python=3.12 conda-forge::numpy'

    input:
    tuple val(meta), path(evidence)
    val plasmid_breadth
    val virus_breadth
    val minimum_fragments
    val max_iterations
    val tolerance

    output:
    tuple val(meta), path("${meta.sample}_quantify"), emit: quantify
    path "${meta.sample}.kanon_quantify.log", emit: log

    script:
    """
    # Objects the data cannot separate keep their uncertainty, and an unconverged
    # fit stays explicitly incomplete rather than becoming a zero
    kanon_quantify.py --evidence ${evidence} \\
        --plasmid-breadth-threshold ${plasmid_breadth} \\
        --virus-breadth-threshold ${virus_breadth} \\
        --minimum-fragments ${minimum_fragments} \\
        --max-iterations ${max_iterations} --tolerance ${tolerance} \\
        --output ${meta.sample}_quantify \\
        > ${meta.sample}.kanon_quantify.log 2>&1
    """

    stub:
    """
    mkdir -p ${meta.sample}_quantify
    printf 'reference_id\\tcategories\\tlength\\thigh_coverage_screen\\tpasses_seam_rule\\n' | gzip \\
        > ${meta.sample}_quantify/abundance.tsv.gz
    printf '{"quality": "complete"}\\n' > ${meta.sample}_quantify/summary.json
    touch ${meta.sample}.kanon_quantify.log
    """
}

process KANON_PRESENCE_LRT {
    tag "${meta.sample}"
    conda 'conda-forge::python=3.12 conda-forge::numpy'

    input:
    tuple val(meta), path(evidence), path(quantify)
    val critical_value
    val tolerance
    val max_updates

    output:
    tuple val(meta), path("${meta.sample}.presence_lrt.tsv.gz"), emit: lrt
    path "${meta.sample}.kanon_presence_lrt.log", emit: log

    script:
    """
    # Only plasmid-only records are assessed, because the virus catalogue keeps
    # near-identical copies the test cannot separate
    kanon_presence_lrt.py --evidence ${evidence} --quantify ${quantify} \\
        --critical-value ${critical_value} --tolerance ${tolerance} \\
        --max-updates ${max_updates} \\
        --output ${meta.sample}.presence_lrt.tsv.gz \\
        > ${meta.sample}.kanon_presence_lrt.log 2>&1
    """

    stub:
    """
    printf 'reference_id\\tstatistic\\tpasses_boundary_lrt\\n' | gzip > ${meta.sample}.presence_lrt.tsv.gz
    touch ${meta.sample}.kanon_presence_lrt.log
    """
}

process KANON_AGGREGATE {
    tag "cohort"
    conda 'conda-forge::python=3.12'

    input:
    path quantify, stageAs: 'quantify/*'
    path lrt, stageAs: 'lrt/*'
    path samples

    output:
    path 'abundance.tsv.gz'       , emit: abundance
    path 'aggregate_summary.json' , emit: summary

    script:
    """
    # A record a sample's table lacks has no estimate there, and missing or
    # failed samples are never zeros
    kanon_aggregate.py --quantify-dir quantify --lrt-dir lrt --samples ${samples} \\
        --output abundance.tsv.gz --summary aggregate_summary.json
    """

    stub:
    """
    printf 'sample\\treference_id\\tcategories\\tcalled\\tfragments_per_kb_per_million_input\\n' | gzip > abundance.tsv.gz
    printf '{"samples": 0, "rows": 0}\\n' > aggregate_summary.json
    """
}
