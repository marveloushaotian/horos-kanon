#!/usr/bin/env nextflow

// Entry points of the Horos and Kanon pipeline, its parameters and its input checks

include { ASSEMBLY                  } from './subworkflows/assembly.nf'
include { CLASSIFY                  } from './subworkflows/classify.nf'
include { EVIDENCE                  } from './subworkflows/evidence.nf'
include { HOROS     as HOROS_STAGE  } from './subworkflows/horos.nf'
include { CATALOGUES                } from './subworkflows/catalogues.nf'
include { KANON     as KANON_STAGE  } from './subworkflows/kanon.nf'
include { BENCHMARK as BENCHMARK_STAGE } from './subworkflows/benchmark.nf'

// Reads to catalogues: everything Horos needs and Horos itself
workflow HOROS {

    main:
    checkParams(['genomad_db', 'plasx_db', 'plasme_db', 'platon_db', 'plasmidcc_db', 'spacer_db',
                 'checkv_db', 'pfam_hmm', 'deepmicroclass_model',
                 'imgpr_spacer_db', 'imgpr_orit_db', 'imgpr_plsdb_db']
                + (params.skip_virus_callers ? [] : ['vibrant_db', 'virsorter2_db']))
    samples = readSamplesheet()

    ASSEMBLY(samples, params.host_index ?: '', params.circular_min_length)

    // PlasMAAG normalises across a group of samples: the groups are the subjects
    groups = ASSEMBLY.out.contigs
        .join(ASSEMBLY.out.reads)
        .map { meta, contigs, pair -> [meta.subject, [meta, contigs, pair]] }
        .groupTuple()
        .map { subject, entries ->
            [
                subject,
                entries.collect { meta, _c, _r -> meta },
                entries.collect { _m, contigs, _r -> contigs },
                entries.collect { _m, _c, pair -> pair }.flatten(),
            ]
        }

    CLASSIFY(ASSEMBLY.out.contigs, ASSEMBLY.out.assembly, ASSEMBLY.out.reads, groups)

    // plasmidCC loads a ~55 GB index however many samples share the run, so
    // samples go in fixed batches of the sorted sample set
    batches = ASSEMBLY.out.contigs
        .join(ASSEMBLY.out.circles)
        .collect(flat: false)
        .flatMap { entries -> plasmidccBatches(entries, params.horos_plasmidcc_batch) }

    EVIDENCE(
        ASSEMBLY.out.circles,
        CLASSIFY.out.virus_candidates,
        ASSEMBLY.out.contigs,
        batches,
        params.pfam_hmm,
    )

    HOROS_STAGE(
        ASSEMBLY.out.assembly
            .join(ASSEMBLY.out.reads)
            .join(ASSEMBLY.out.circles)
            .join(CLASSIFY.out.genomad)
            .join(CLASSIFY.out.rfplasmid)
            .join(CLASSIFY.out.deepmicroclass),
        ASSEMBLY.out.reads,
        EVIDENCE.out.plasmidcc,
        EVIDENCE.out.bundle,
        file(params.horos_model_dir, checkIfExists: true),
    )

    CATALOGUES(
        CLASSIFY.out.virus_candidates,
        EVIDENCE.out.checkv,
        HOROS_STAGE.out.linear_scores,
        HOROS_STAGE.out.circle_scores,
        HOROS_STAGE.out.called,
        ASSEMBLY.out.contigs,
        CLASSIFY.out.chromosome_candidates,
        HOROS_STAGE.out.sample_scores,
        file(params.horos_model_dir, checkIfExists: true),
    )

    emit:
    reads         = ASSEMBLY.out.reads
    plasmid_table = CATALOGUES.out.plasmid_table
    plasmid_tier  = CATALOGUES.out.plasmid_tier
    virus_trimmed = CATALOGUES.out.virus_trimmed
    virus_records = CATALOGUES.out.virus_records
    record_flags  = CATALOGUES.out.record_flags
    chromosomes   = CATALOGUES.out.chromosomes
}

// An existing catalogue and the reads: calls and abundance
workflow KANON {

    main:
    checkParams(['plasmid_catalogue', 'virus_catalogue', 'record_flags', 'chromosome_catalogue_dir'])
    samples = readSamplesheet()

    // Reads come from the samplesheet; a run that starts here takes the QC reads
    chromosomes = samples.map { meta, _reads ->
        def path = file("${params.chromosome_catalogue_dir}/${meta.sample}.chromosome.fasta.gz", checkIfExists: true)
        [meta, path]
    }

    // A value channel, not a path: the catalogue is read by every sample's task
    KANON_STAGE(
        channel.value(file(params.plasmid_catalogue, checkIfExists: true)),
        channel.value(file(params.plasmid_catalogue.replace('.fasta.gz', '.tsv.gz'), checkIfExists: true)),
        channel.value(file(params.virus_catalogue, checkIfExists: true)),
        channel.value(file(params.virus_catalogue.replace('.fasta.gz', '_records.tsv.gz'), checkIfExists: true)),
        channel.value(file(params.record_flags, checkIfExists: true)),
        samples,
        chromosomes,
        params.kanon_relations_shards,
    )

    emit:
    abundance = KANON_STAGE.out.abundance
}

// Reads to calls: Horos, then Kanon on what it catalogued
workflow ALL {

    main:
    HOROS()
    KANON_STAGE(
        HOROS.out.plasmid_tier,
        HOROS.out.plasmid_table,
        HOROS.out.virus_trimmed,
        HOROS.out.virus_records,
        HOROS.out.record_flags,
        HOROS.out.reads,
        HOROS.out.chromosomes,
        params.kanon_relations_shards,
    )

    emit:
    abundance = KANON_STAGE.out.abundance
}

// Simulate communities, run every method on them, score them
workflow BENCHMARK {

    main:
    checkParams(['benchmark_design', 'benchmark_reference', 'plasmid_catalogue', 'virus_catalogue',
                 'record_flags', 'chromosome_catalogue_dir'])
    design = channel.fromPath(params.benchmark_design, checkIfExists: true)
        .splitCsv(header: true, strip: true)
        .map { row -> checkDesignRow(row) }

    reference = channel.value(file(params.benchmark_reference, checkIfExists: true))

    // The same key as the simulated reads, or the join in KANON matches nothing
    chromosomes = channel.fromPath("${params.chromosome_catalogue_dir}/*.chromosome.fasta.gz")
        .map { f ->
            def id = f.name.replace('.chromosome.fasta.gz', '')
            [[sample: id, subject: id, timepoint: 0], f]
        }

    BENCHMARK_STAGE(
        design,
        reference,
        channel.value(file(params.plasmid_catalogue.replace('.fasta.gz', '.tsv.gz'), checkIfExists: true)),
        channel.value(file(params.virus_catalogue, checkIfExists: true)),
        channel.value(file("${params.virus_catalogue}".replace('.fasta.gz', '_records.tsv.gz'), checkIfExists: true)),
        channel.value(file(params.record_flags, checkIfExists: true)),
        chromosomes,
    )
}

workflow {
    if (params.help) {
        printHelp()
    }
    else {
        ALL()
    }
}

// `subject` groups a time series: co-abundance is computed over windows of one
// subject's samples, and those samples are not independent units
def readSamplesheet() {
    if (!params.samplesheet) {
        error('--samplesheet is required')
    }
    return channel.fromPath(params.samplesheet, checkIfExists: true)
        .splitCsv(header: true, strip: true)
        .map { row -> readRow(row) }
        .toList()
        .map { rows -> checkSamples(rows) }
        .flatMap()
}

def readRow(row) {
    if (!row.sample) {
        error("Samplesheet row without a sample: ${row}")
    }
    if (!row.reads_1 || !row.reads_2) {
        error("Sample ${row.sample} needs both reads_1 and reads_2")
    }
    def meta = [
        sample   : row.sample,
        subject  : row.subject ?: row.sample,
        timepoint: (row.timepoint ?: '0') as Integer,
    ]
    return [meta, [file(row.reads_1, checkIfExists: true), file(row.reads_2, checkIfExists: true)]]
}

// What only shows across the whole samplesheet
def checkSamples(rows) {
    def repeated = rows.countBy { meta, _reads -> meta.sample }.findAll { _s, n -> n > 1 }.keySet()
    if (repeated) {
        error("Samples listed more than once: ${repeated.join(', ')}")
    }
    def clashing = rows
        .groupBy { meta, _reads -> [meta.subject, meta.timepoint] }
        .findAll { _key, group -> group.size() > 1 }
        .keySet()
    if (clashing) {
        // Co-abundance windows are dealt out in timepoint order, so a subject
        // with two samples at one timepoint has no defined order
        log.warn("Subjects with more than one sample at the same timepoint: ${clashing.take(3)}")
    }
    return rows
}

def checkDesignRow(row) {
    ['id', 'part', 'seed', 'template', 'genomes'].each { name ->
        if (!row[name]) {
            error("Benchmark design row without ${name}: ${row}")
        }
    }
    return row
}

// Stop before the run starts when a step lacks its reference data
def checkParams(required) {
    def missing = required.findAll { name -> !params[name] }
    if (missing) {
        error("Missing required parameters: ${missing.collect { "--${it}" }.join(', ')}")
    }
    if (!(params.catalogue_tier in ['t1', 't2', 't3'])) {
        error("--catalogue_tier must be t1, t2 or t3, not ${params.catalogue_tier}")
    }

    // The search prefilter must stay below the decision, or it removes the
    // alignments the average nucleotide identity exists to weigh
    if (params.containment_blast_identity >= params.containment_min_ani * 100) {
        error('--containment_blast_identity must stay below --containment_min_ani')
    }
}

// Fixed batches of the sorted sample set, so a rerun gives the same batches
def plasmidccBatches(entries, size) {
    def ordered = entries.sort { a, b -> a[0].sample <=> b[0].sample }
    def batches = []
    ordered.collate(size as int).eachWithIndex { members, i ->
        batches << [
            String.format('%04d', i + 1),
            members.collect { meta, _linear, _circles -> meta },
            members.collect { _m, linear, _circles -> linear },
            members.collect { _m, _linear, circles -> circles },
        ]
    }
    return batches
}

def printHelp() {
    log.info """
    horos-kanon ${workflow.manifest.version}

      nextflow run main.nf -profile conda --samplesheet samples.csv --outdir results

    Entry points
      -entry ALL        reads to calls and abundance (the default)
      -entry HOROS      reads to the plasmid, virus and chromosome catalogues
      -entry KANON      an existing catalogue and reads to calls and abundance
      -entry BENCHMARK  simulate communities, run every method, score them

    Parameters, with their defaults:
    """.stripIndent()
    params.sort { it.key }.each { name, value -> log.info("      --${name.padRight(28)} ${value}") }
}
