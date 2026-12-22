// Evidence about the candidates. CheckV scores the virus candidates and the
// circles in one pass: the virus line admits from both, and Horos reads the
// circles' grades as features.

include { CHECKV; PLASMIDVERIFY; VIRALVERIFY; IMGPR_SCORE; PLASMIDCC } from '../modules/evidence.nf'

workflow EVIDENCE {

    take:
    circles            // [ meta, circular candidates ]
    virus_candidates   // [ meta, virus candidates ]
    linear_contigs     // [ meta, contigs >= min length ]
    batches            // [ batch, [ samples ], [ linear ], [ circles ] ]
    pfam_hmm

    main:
    CHECKV(
        circles.join(virus_candidates).map { meta, c, v -> [meta, [c, v]] },
        params.checkv_db,
    )
    PLASMIDVERIFY(circles, pfam_hmm)
    VIRALVERIFY(circles, pfam_hmm)
    IMGPR_SCORE(
        circles,
        params.genomad_db,
        params.imgpr_spacer_db,
        params.imgpr_orit_db,
        params.imgpr_plsdb_db,
    )
    PLASMIDCC(batches, params.plasmidcc_db)

    // One directory of circle evidence per sample, the way the scoring step
    // reads it: the cohort-level tables are split by sample once, never per record
    plasmidcc = PLASMIDCC.out.results
        .flatMap { _batch, samples, dir -> samples.collect { sample -> [sample, dir] } }

    bundle = CHECKV.out.quality
        .join(PLASMIDVERIFY.out.table)
        .join(VIRALVERIFY.out.table)
        .join(IMGPR_SCORE.out.table)
        .map { meta, checkv, pv, vv, imgpr -> [meta, [checkv, pv, vv, imgpr]] }

    emit:
    checkv    = CHECKV.out.quality
    bundle    = bundle
    plasmidcc = plasmidcc
}
