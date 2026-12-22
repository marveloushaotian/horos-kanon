// Horos. The features have three natural units -- the sample, a window of one
// subject's samples, and a batch of windows -- and the score needs all three.

include { HOROS_FEATURES; HOROS_COABUNDANCE; HOROS_SPACERS; HOROS_SCORE; HOROS_MERGE_SCORES } from '../modules/horos.nf'

workflow HOROS {

    take:
    features_input   // [ meta, assembly, reads, circles, genomad, rfplasmid, deepmicroclass ]
    reads            // [ meta, [ reads_1, reads_2 ] ]
    plasmidcc        // [ meta, plasmidcc dir ]
    evidence         // [ meta, [ checkv, plasmidverify, viralverify, imgpr ] ]
    model_dir

    main:
    HOROS_FEATURES(
        features_input,
        params.min_contig_length,
        params.horos_linear_threads,
        params.horos_circle_threads,
    )

    // Co-abundance over windows of one subject's samples, dealt out so that
    // every window spans the whole time series rather than one end of it
    windows = HOROS_FEATURES.out.features
        .join(reads)
        .map { meta, dir, pair -> [meta.subject, [meta, dir, pair]] }
        .groupTuple()
        .flatMap { subject, entries -> coabundanceWindows(subject, entries, params.horos_coabundance_window) }

    HOROS_COABUNDANCE(windows, params.horos_cdhit_memory_mb)

    // Spacer batches: the collection is streamed once per batch, not per window
    spacer_batches = HOROS_COABUNDANCE.out.coabundance
        .collect(flat: false)
        .flatMap { entries -> spacerBatches(entries, params.horos_spacer_batch) }

    HOROS_SPACERS(spacer_batches, params.spacer_db)

    coabundance = HOROS_COABUNDANCE.out.coabundance
        .flatMap { _window, samples, dir -> samples.collect { sample -> [sample, dir] } }
    spacers = HOROS_SPACERS.out.spacers
        .flatMap { _batch, samples, dir -> samples.collect { sample -> [sample, dir] } }

    HOROS_SCORE(
        HOROS_FEATURES.out.features
            .join(coabundance)
            .join(spacers)
            .join(plasmidcc)
            .join(evidence),
        model_dir,
    )

    HOROS_MERGE_SCORES(
        HOROS_SCORE.out.linear.map { _meta, f -> f }.collect(),
        HOROS_SCORE.out.circles.map { _meta, f -> f }.collect(),
        HOROS_SCORE.out.called.map { _meta, f -> f }.flatten().collect(),
    )

    emit:
    features       = HOROS_FEATURES.out.features
    sample_scores  = HOROS_SCORE.out.linear.join(HOROS_SCORE.out.circles)
    linear_scores  = HOROS_MERGE_SCORES.out.linear
    circle_scores  = HOROS_MERGE_SCORES.out.circles
    called         = HOROS_MERGE_SCORES.out.called
    summary        = HOROS_MERGE_SCORES.out.summary
}

// Deal a subject's samples, in timepoint order, into B = max(1, round(n / size))
// windows -- sample k into window k mod B -- so every window spans the subject's
// whole time series and holds about `size` samples. Two co-abundance features
// are counts that grow with the window, so the window size is part of the model.
def coabundanceWindows(subject, entries, size) {
    def ordered = entries.sort { a, b -> (a[0].timepoint as Integer) <=> (b[0].timepoint as Integer) }
    def count = Math.max(1, Math.round(ordered.size() / (size as double)) as int)
    def windows = [:].withDefault { [] }
    ordered.eachWithIndex { entry, k -> windows["${subject}_w${(k % count) + 1}"] << entry }
    return windows.collect { name, members ->
        [
            name,
            members.collect { meta, _dir, _reads -> meta },
            members.collect { _meta, dir, _reads -> dir },
            members.collect { _meta, _dir, pair -> pair }.flatten(),
        ]
    }
}

// Fixed batches of windows, by sorted window name, so a rerun gives the same batches
def spacerBatches(entries, size) {
    def ordered = entries.sort { a, b -> a[0] <=> b[0] }
    def batches = []
    ordered.collate(size as int).eachWithIndex { members, i ->
        batches << [
            String.format('%04d', i + 1),
            members.collect { window, _samples, _dir -> window },
            members.collect { _window, samples, _dir -> samples }.flatten(),
            members.collect { _window, _samples, dir -> dir },
        ]
    }
    return batches
}
