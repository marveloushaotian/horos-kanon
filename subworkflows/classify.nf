// Every classifier Horos reads, over the same contig set, plus the two virus
// callers. PlasMAAG normalises across a group of samples, so it takes groups.

include { GENOMAD; FOURCAC; PLASX; PLASME; PLATON; RFPLASMID; DEEPMICROCLASS; PLASMAAG; VIBRANT; VIRSORTER2 } from '../modules/classifiers.nf'
include { VIRUS_CANDIDATES; CHROMOSOME_CANDIDATES } from '../modules/candidates.nf'

workflow CLASSIFY {

    take:
    contigs           // [ meta, contigs.fasta.gz ]
    assembly          // [ meta, assembly dir ]
    reads             // [ meta, [ reads_1, reads_2 ] ]
    groups            // [ group, [ samples ], [ contigs ], [ reads ] ]

    main:
    GENOMAD(contigs, params.genomad_db, params.min_contig_length)
    FOURCAC(assembly)
    PLASX(contigs, params.plasx_db)
    PLASME(contigs, params.plasme_db)
    PLATON(contigs)
    RFPLASMID(contigs)
    DEEPMICROCLASS(contigs, params.deepmicroclass_model ?: '')

    plasmaag = params.skip_plasmaag
        ? channel.empty()
        : PLASMAAG(groups, params.plasmaag_min_contig_length).results
            // Group output back to contig-level evidence, one entry per member
            .flatMap { _group, samples, dir -> samples.collect { sample -> [sample, dir] } }

    if (params.skip_virus_callers) {
        vibrant     = channel.empty()
        virsorter2  = channel.empty()
    }
    else {
        vibrant    = VIBRANT(contigs, params.vibrant_db ?: '').table
        virsorter2 = VIRSORTER2(contigs, params.virsorter2_db ?: '').table
    }

    // A missing source removes only its own evidence, so an absent caller is
    // joined as an empty file rather than dropping the sample
    VIRUS_CANDIDATES(
        contigs
            .join(FOURCAC.out.table)
            .join(GENOMAD.out.results)
            .join(vibrant, remainder: true)
            .join(virsorter2, remainder: true)
            .map { row -> row.collect { it ?: [] } }
    )

    CHROMOSOME_CANDIDATES(
        FOURCAC.out.table
            .join(GENOMAD.out.results)
            .join(PLATON.out.table)
            .join(plasmaag, remainder: true)
            .map { row -> row.collect { it ?: [] } }
    )

    emit:
    genomad              = GENOMAD.out.results
    fourcac              = FOURCAC.out.table
    plasx                = PLASX.out.table
    plasme               = PLASME.out.table
    platon               = PLATON.out.table
    rfplasmid            = RFPLASMID.out.table
    deepmicroclass       = DEEPMICROCLASS.out.table
    plasmaag             = plasmaag
    virus_candidates     = VIRUS_CANDIDATES.out.candidates
    virus_table          = VIRUS_CANDIDATES.out.table
    chromosome_candidates = CHROMOSOME_CANDIDATES.out.table
}
