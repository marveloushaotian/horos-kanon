// Kanon. MobMess clusters the catalogue, the reference is built once, and every
// sample is mapped, estimated and tested against it with its own chromosomes.

include { MOBMESS_ANI; MOBMESS_CLUSTER } from '../modules/mobmess.nf'
include { KANON_REFERENCE; KANON_MAP; KANON_QUANTIFY; KANON_PRESENCE_LRT; KANON_AGGREGATE } from '../modules/kanon.nf'

workflow KANON {

    take:
    plasmid_tier      // the tier taken downstream, one FASTA
    plasmid_table     // the catalogue's record table
    virus_trimmed     // trimmed viral sequences
    virus_records     // the viral record table
    record_flags      // one row per record, one column per handling
    reads             // [ meta, [ reads_1, reads_2 ] ]
    chromosomes       // [ meta, the sample's own chromosome contigs ]
    ani_shards

    main:
    shards = channel.of(1..(ani_shards as int))
        .map { shard -> [String.format('%04d', shard), ani_shards, null] }
        .combine(plasmid_tier)
        .map { shard, total, _placeholder, fasta -> [shard, total, fasta] }

    MOBMESS_ANI(shards, params.mobmess_min_similarity, params.mobmess_min_coverage)

    MOBMESS_CLUSTER(
        plasmid_tier,
        MOBMESS_ANI.out.ani.map { _shard, f -> f }.collect(),
        params.mobmess_min_similarity,
        params.mobmess_min_coverage,
    )

    KANON_REFERENCE(
        MOBMESS_CLUSTER.out.representatives,
        plasmid_table,
        virus_trimmed,
        virus_records,
        record_flags,
        MOBMESS_CLUSTER.out.partition,
        MOBMESS_CLUSTER.out.selection,
        params.terminal_repeat_min_bp,
        params.terminal_repeat_max_bp,
        params.kanon_seam_identity,
    )

    KANON_MAP(
        reads.join(chromosomes),
        // .first() makes the one reference a value channel: without it every
        // sample's task would consume it and only the first sample would run
        KANON_REFERENCE.out.reference.first(),
        params.kanon_max_insert,
        params.kanon_plasmid_breadth,
        params.kanon_virus_breadth,
        params.kanon_seam_identity,
        params.kanon_seam_alpha,
        params.kanon_seam_window_edits,
    )

    KANON_QUANTIFY(
        KANON_MAP.out.evidence,
        params.kanon_plasmid_breadth,
        params.kanon_virus_breadth,
        params.kanon_minimum_fragments,
        params.kanon_max_iterations,
        params.kanon_tolerance,
    )

    KANON_PRESENCE_LRT(
        KANON_MAP.out.evidence.join(KANON_QUANTIFY.out.quantify),
        params.kanon_lrt_critical_value,
        params.kanon_lrt_tolerance,
        params.kanon_lrt_max_updates,
    )

    // The sample list is written out so the aggregate can tell a sample with no
    // matching read from a sample that was never processed
    sample_list = KANON_QUANTIFY.out.quantify
        .map { meta, _dir -> "${meta.sample}\tcomplete" }
        .collectFile(name: 'kanon_samples.tsv', newLine: true, seed: 'sample\tinput_status')

    KANON_AGGREGATE(
        KANON_QUANTIFY.out.quantify.map { _meta, dir -> dir }.collect(),
        KANON_PRESENCE_LRT.out.lrt.map { _meta, f -> f }.collect(),
        sample_list,
    )

    emit:
    reference = KANON_REFERENCE.out.reference
    quantify  = KANON_QUANTIFY.out.quantify
    abundance = KANON_AGGREGATE.out.abundance
    summary   = KANON_AGGREGATE.out.summary
}
