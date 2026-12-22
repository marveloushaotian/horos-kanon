// The read-mapping benchmark: simulate, run every method on the same reads
// against the same reference, score them on the same (sample, record) pairs.

include { SIMULATE_COMMUNITY; SIMULATE_READS; COMPARATOR_MAPPING; COMPARATOR_KMER; SCORE_METHODS; PLOT_BENCHMARK } from '../modules/benchmark.nf'
include { KANON } from './kanon.nf'

workflow BENCHMARK {

    take:
    design          // [ id, part, seed, template, genomes ]
    reference       // the catalogue the methods are scored against
    plasmid_table
    virus_trimmed
    virus_records
    record_flags
    chromosomes     // [ meta, chromosome contigs ] for the simulated samples

    main:
    units = design.map { row ->
        [
            [id: row.id, part: row.part, seed: row.seed as Integer],
            file(row.template, checkIfExists: true),
            file(row.genomes, checkIfExists: true),
        ]
    }

    SIMULATE_COMMUNITY(
        units.map { unit, _template, _genomes -> unit },
        units.map { _unit, _template, genomes -> genomes },
        units.map { _unit, template, _genomes -> template },
    )
    SIMULATE_READS(SIMULATE_COMMUNITY.out.community, params.benchmark_depth_gbp, params.benchmark_read_length)

    simulated = SIMULATE_READS.out.reads

    // Kanon runs exactly as it does in production, on the simulated reads
    KANON(
        reference,
        plasmid_table,
        virus_trimmed,
        virus_records,
        record_flags,
        simulated.map { unit, reads, _truth -> [[sample: unit.id, subject: unit.id, timepoint: 0], reads] },
        chromosomes,
        params.kanon_relations_shards ?: 8,
    )

    recipes = file(params.benchmark_comparators, checkIfExists: true)

    // The five published recipes are coverage thresholds over the same
    // alignments, so they share one mapping per sample
    COMPARATOR_MAPPING(simulated, reference, recipes)

    kmer_tools = channel.of('salmon', 'sylph', 'mash_screen', 'kma')
    COMPARATOR_KMER(simulated.combine(kmer_tools), reference)

    // One scoring job per part of the benchmark
    scored = simulated.map { unit, _reads, truth -> [unit.part, truth] }
        .groupTuple()
        .join(
            KANON.out.quantify.map { meta, dir -> [meta.sample, dir] }
                .join(simulated.map { unit, _reads, _truth -> [unit.id, unit.part] })
                .map { _id, dir, part -> [part, dir] }
                .groupTuple()
        )
        .join(
            COMPARATOR_MAPPING.out.coverage.map { unit, f -> [unit.part, f] }.groupTuple()
        )
        .join(
            COMPARATOR_KMER.out.estimate.map { unit, _tool, f -> [unit.part, f] }.groupTuple()
        )

    SCORE_METHODS(scored, recipes, params.benchmark_truth_depth)
    PLOT_BENCHMARK(SCORE_METHODS.out.sweep.join(SCORE_METHODS.out.abundance))

    emit:
    sweep     = SCORE_METHODS.out.sweep
    abundance = SCORE_METHODS.out.abundance
    figures   = PLOT_BENCHMARK.out.figure
}
