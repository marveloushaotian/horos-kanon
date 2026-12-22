// Reads to assembly: QC, metaSPAdes, and the three circular assemblers whose
// closed sequences the contig graph does not report.

include { QC } from '../modules/qc.nf'
include { METASPADES; METAPLASMIDSPADES; SCAPP; DOMCYCLE } from '../modules/assemble.nf'
include { CIRCULAR_CANDIDATES } from '../modules/candidates.nf'

workflow ASSEMBLY {

    take:
    samples          // [ meta, [ reads_1, reads_2 ] ]
    host_index
    circular_min_length

    main:
    QC(samples, host_index)
    METASPADES(QC.out.reads)

    METAPLASMIDSPADES(QC.out.reads)
    SCAPP(METASPADES.out.assembly.join(QC.out.reads))
    DOMCYCLE(METASPADES.out.contigs.join(QC.out.reads))

    CIRCULAR_CANDIDATES(
        METAPLASMIDSPADES.out.circles
            .join(SCAPP.out.circles)
            .join(DOMCYCLE.out.circles),
        circular_min_length,
    )

    emit:
    reads      = QC.out.reads
    qc_summary = QC.out.summary
    assembly   = METASPADES.out.assembly
    contigs    = METASPADES.out.contigs
    circles    = CIRCULAR_CANDIDATES.out.circles
    circle_map = CIRCULAR_CANDIDATES.out.map
    support    = CIRCULAR_CANDIDATES.out.support
}
