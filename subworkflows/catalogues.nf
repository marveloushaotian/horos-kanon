// The three catalogues, in the order their decisions depend on each other:
// virus first, then the plasmid tiers that it bars records from, then the
// chromosome contigs that are what neither catalogue accounts for.

include { VIRUS_CATALOGUE; CIRCULAR_PLASMID_CATALOGUE; LINEAR_PLASMID_CATALOGUE; PLASMID_CATALOGUE; CHROMOSOME_CATALOGUE; RECORD_FLAGS } from '../modules/catalogues.nf'

workflow CATALOGUES {

    take:
    virus_candidates      // [ meta, candidates ]
    checkv                // [ meta, quality summary ]
    linear_scores         // cohort table
    circle_scores         // cohort table
    called_sequences      // cohort FASTA
    contigs               // [ meta, contigs ]
    chromosome_candidates // [ meta, table ]
    sample_scores         // [ meta, scores_linear, scores_circles ]
    model_dir

    main:
    VIRUS_CATALOGUE(
        virus_candidates.map { _meta, f -> f }.collect(),
        checkv.map { _meta, f -> f }.collect(),
    )

    CIRCULAR_PLASMID_CATALOGUE(
        circle_scores,
        called_sequences,
        VIRUS_CATALOGUE.out.records,
        VIRUS_CATALOGUE.out.fasta,
    )

    LINEAR_PLASMID_CATALOGUE(
        linear_scores,
        called_sequences,
        CIRCULAR_PLASMID_CATALOGUE.out.tiers,
        VIRUS_CATALOGUE.out.records,
        VIRUS_CATALOGUE.out.fasta,
        params.containment_min_ani,
        params.containment_min_coverage,
        params.containment_blast_identity,
    )

    PLASMID_CATALOGUE(
        CIRCULAR_PLASMID_CATALOGUE.out.table,
        CIRCULAR_PLASMID_CATALOGUE.out.tiers,
        LINEAR_PLASMID_CATALOGUE.out.table,
        LINEAR_PLASMID_CATALOGUE.out.tiers,
    )

    CHROMOSOME_CATALOGUE(
        contigs
            .join(chromosome_candidates)
            .join(sample_scores.map { meta, linear, _circles -> [meta, linear] }),
        // Value channels, so every sample's task reads the same catalogue
        PLASMID_CATALOGUE.out.table.first(),
        VIRUS_CATALOGUE.out.records.first(),
        model_dir,
        params.min_contig_length,
    )

    // The tier the pipeline takes downstream, as one FASTA
    tier = PLASMID_CATALOGUE.out.tiers
        .flatten()
        .filter { f -> f.name.endsWith("_${params.catalogue_tier}.fasta.gz") }

    RECORD_FLAGS(
        PLASMID_CATALOGUE.out.table,
        tier,
        VIRUS_CATALOGUE.out.records,
        VIRUS_CATALOGUE.out.fasta,
        params.votu_min_ani,
        params.votu_min_tcov,
        params.terminal_repeat_min_bp,
        params.terminal_repeat_max_bp,
    )

    emit:
    virus_records     = VIRUS_CATALOGUE.out.records
    virus_fasta       = VIRUS_CATALOGUE.out.fasta
    virus_trimmed     = VIRUS_CATALOGUE.out.trimmed
    plasmid_table     = PLASMID_CATALOGUE.out.table
    plasmid_tiers     = PLASMID_CATALOGUE.out.tiers
    plasmid_tier      = tier
    chromosomes       = CHROMOSOME_CATALOGUE.out.fasta
    contig_classes    = CHROMOSOME_CATALOGUE.out.classes
    record_flags      = RECORD_FLAGS.out.flags
}
