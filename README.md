# Horos & Kanon

Two methods for plasmids in short-read metagenomes, in one Nextflow pipeline:

- **Horos** decides which assembled sequences are plasmids. It scores every
  circle from the circular assemblers and every linear contig of at least 1 kb
  with a gradient-boosted model over the evidence of published classifiers,
  assembly-graph structure, co-abundance across a subject's timeline and CRISPR
  spacer hits, and admits records at three calibrated precision targets.
- **Kanon** decides whether a catalogue plasmid or virus is present in a sample
  and how abundant it is. Reads are mapped jointly to plasmids, viruses and the
  sample's own chromosomes, an expectation-maximisation model allocates every
  fragment across all three sources, and three presence rules — a breadth
  screen, a seam test at the junctions a record shares with its relatives, and a
  boundary likelihood-ratio test — decide what counts as present.

The pipeline also runs the **read-mapping benchmark**: simulated communities
with per-read-pair ground truth, Kanon, five published read-mapping recipes and
four other tools scored on the same positives and negatives, in detection and
in abundance.

> **Status: pre-submission.** The code here is a Nextflow port of the Snakemake
> workflow the methods were developed in. The trained Horos model files and the
> benchmark datasets are released with the paper; see
> [Reference data](#reference-data).

## Why

A plasmid is not a chromosome and not a free-living genome. It is short, it is
often one module away from another plasmid in the same community, and after
recombination and transposition two plasmids can share tens of kilobases.
Mapping-based abundance methods assign the reads from a shared region to
whichever record wins a per-read tie-break, so a plasmid that is not in the
sample inherits the coverage of one that is. Recipes that then call presence at
a breadth-of-coverage threshold inherit that error: on a pilot of ten simulated
gut metagenomes, published recipes reached about 50% precision at the recall
where Kanon reaches 95%.

Horos is the other half of the same problem: single classifiers that are
accurate on complete isolate plasmids lose precision on metagenome contigs, and
each one is wrong about a different kind of sequence.

## Pipeline

```text
reads ──► qc ──► assembly ─┬─► circular assemblers ──► circular candidates ─┐
                           │   (metaplasmidSPAdes, SCAPP, DomCycle)         │
                           │                                               │
                           ├─► per-contig classifiers ─────────────────────┤
                           │   (4CAC, PlasX, geNomad, Platon, PLASMe,      │
                           │    PlasMAAG, RFPlasmid, DeepMicroClass)       │
                           │                                               │
                           └─► virus callers ──► virus candidates ──► CheckV
                               (VIBRANT, VirSorter2)                       │
                                                                           ▼
   candidate evidence: CheckV, plasmidVerify, viralVerify, IMG/PR score, plasmidCC
                                                                           │
   HOROS   features (per sample) ──► co-abundance (per subject window)      │
           ──► spacers (per batch) ──► score ◄───────────────────────────────┘
                                        │
                                        ▼
           catalogues: virus (CheckV ≥ medium) ► plasmid (t1/t2/t3) ► chromosome
                                        │
   KANON   MobMess clustering ──► reference (objects, aliases, seams, core regions)
           ──► map (Bowtie2 -a, cached ends) ──► quantify (joint EM)
           ──► presence (breadth screen ► seam rule ► boundary LRT) ──► aggregate
```

Each stage is a Nextflow process in `modules/`, wired in `subworkflows/`.
`main.nf` holds the entry points.

## Running it

```bash
nextflow run marveloushaotian/horos-kanon -profile conda --samplesheet samples.csv --outdir results
```

| Entry point | Command | What it does |
| --- | --- | --- |
| whole pipeline | `-entry ALL` (default) | reads → catalogues → abundance and calls |
| Horos only | `-entry HOROS` | reads → plasmid, virus and chromosome catalogues |
| Kanon only | `-entry KANON` | an existing catalogue + reads → calls and abundance |
| benchmark | `-entry BENCHMARK` | simulate communities, run every method, score them |

The samplesheet is one row per sample. `subject` groups a time series: Horos
computes co-abundance over windows of samples from one subject, and samples of
one subject are never treated as independent in the benchmark.

```csv
sample,subject,timepoint,reads_1,reads_2
S001,P01,30,/data/S001_1.fastq.gz,/data/S001_2.fastq.gz
S002,P01,90,/data/S002_1.fastq.gz,/data/S002_2.fastq.gz
S003,P02,30,/data/S003_1.fastq.gz,/data/S003_2.fastq.gz
```

`nextflow run ... --help` prints every parameter with its default.

### Profiles

| Profile | For |
| --- | --- |
| `conda` | each process installs its own pinned environment, except the tools under [Requirements](#requirements) |
| `apptainer` | turns Apptainer on; name the images yourself with `process.container`, as the pipeline ships none |
| `slurm` | submits to Slurm; combine, e.g. `-profile slurm,apptainer` |
| `stub` | small local resources for a `-stub-run`, which uses placeholders instead of tools |
| `test` | the inputs `tests/stub_run.sh` writes for that check |

`tests/stub_run.sh` runs all four entry points with placeholders instead of tools:
every process writes an empty table of the right shape, so what it checks is
that the channels join, that every process gets what it declares and that the
entry points resolve. It takes seconds and needs no reference data. The last run
of it put 132 tasks through the default entry point, 109 through `HOROS`, 23
through `KANON` and 33 through `BENCHMARK`, with nothing failing, on
Nextflow 24.10.5.

### Requirements

Nextflow 24.10 or newer, and Java 17 or newer. With `-profile conda` each process
installs its own pinned environment on first use. These tools have no conda
package, so install them from their source and put them on `PATH`:

| Tool | Source |
| --- | --- |
| 4CAC | [Shamir-Lab/4CAC](https://github.com/Shamir-Lab/4CAC) |
| PlasX | [michaelkyu/PlasX](https://github.com/michaelkyu/PlasX) |
| PLASMe | [HubertTang/PLASMe](https://github.com/HubertTang/PLASMe) |
| PlasMAAG | [RasmussenLab/PlasMAAG](https://github.com/RasmussenLab/PlasMAAG) |
| plasmidVerify | [ablab/plasmidVerify](https://github.com/ablab/plasmidVerify) |
| plasmidCC | [plasmidCC on PyPI](https://pypi.org/project/plasmidCC/) |
| DomCycle | [nshalon/DomCycle](https://github.com/nshalon/DomCycle) |
| CAMISIM | [CAMI-challenge/CAMISIM](https://github.com/CAMI-challenge/CAMISIM) |

## The methods

### Horos

One model for circles and one for linear contigs, XGBoost, 500 trees, depth 6.
The features are in `assets/horos/{linear,circle}_features.txt`: sequence
composition and coding structure, read depth and its variation, assembly-graph
degree and path structure, RNA genes and single-copy markers, the scores of
4CAC, PlasX, geNomad, PLASMe, PlasMAAG, RFPlasmid and plasmidCC, CheckV,
plasmidVerify, viralVerify and IMG/PR evidence for circles, co-abundance across
a subject's samples, and CRISPR spacer counts.

Platon and DeepMicroClass run on every contig, but their columns are not in the
frozen models. Dropping them cost no measurable recall on the development set,
and one derived feature survives: the mean DeepMicroClass plasmid score of a
contig's graph neighbours.

Each record is scored, assigned to a length bin (1–2, 2–5, 5–10, ≥10 kb) and
admitted at the strictest preset whose per-bin threshold it reaches:

| Preset | Precision target | Catalogue tier |
| --- | --- | --- |
| conservative | 90% | t1 |
| default | 80% | t2 (adds to t1) |
| relaxed | 70% | t3 (adds to t2) |

Thresholds per bin and preset are in `assets/horos/{linear,circle}_thresholds.tsv`
and the chromosome cutoffs in `assets/horos/chromosome_cutoffs.tsv`. They are
part of the method, not tunables: changing one changes what the precision target
means.

Phage outranks plasmid. A record CheckV placed at medium quality or better is in
the virus catalogue, and a called record the virus catalogue holds leaves the
plasmid tiers for a conflict table rather than being deleted. A linear contig
that a circle from the same sample explains end to end (≥95% ANI over ≥90% of
its length) leaves the tiers as accounted for. Nothing is dereplicated across
samples: the same plasmid seen in 40 subjects is 40 observations.

### Kanon

**Reference.** MobMess representatives of the plasmid catalogue and the trimmed
viral sequences, deduplicated into objects by exact sequence, circular rotation
considered for circles. A record that is identical to another enters once, with
both labels. Two tables support the presence rules: the candidate seam positions
of every plasmid record (ends of its ≥99% identity alignments to other records)
and the core regions of multi-member clusters (the stretches of a
representative that every member covers). Each sample adds its own chromosome
contigs, which are sample-specific and define no cross-sample catalogue.

**Alignment.** Both read ends are searched independently with Bowtie2 `-a`.
Identical read sequences reuse their placements; best scores are compared
globally across plasmid, virus and chromosome sources with every tie kept, and
paired-end geometry builds fragment compatibility classes. Every fragment keeps
its multiplicity.

**Estimation.** EM allocates fragments jointly over all three source categories,
ambiguous objects included, with monotone SQUAREM acceleration of the same
mixture likelihood. Members below one assigned fragment are removed and the
model is refitted once; objects whose members the data cannot separate keep
their uncertainty and are never removed. An unconverged fit stays explicitly
incomplete; it never becomes a zero.

**Presence.** A plasmid record is called present only if it passes all three:

1. **breadth screen** — ≥95% of the record, or of its core region, is covered,
   with at least one assigned fragment (viruses: 75%);
2. **seam rule** — at every decisive tested position (a circle's origin, and the
   ends of its near-identical alignments to other records) some read pair
   crosses, counting every eligible placement of both ends and allowing at most
   two edits in the 40 bp window around the position. A record no pair crosses
   is a piece of something else that is present, not a molecule of its own;
3. **boundary test** — removing the record from the mixture and refitting its
   neighbours costs enough likelihood (2·Δlog L against the 95% point of the
   ½χ²₀ + ½χ²₁ boundary mixture) that its reads are not explained without it.

A record that passes the screen and fails the seam rule is reported as
`structurally_divergent`, not as absent: something nearly identical to it is in
the sample.

**Abundance.** `fragments_per_kb_per_million_input` is FPKM with the QC input
fragment count as its denominator; `all_reference_tpm` is length-normalised TPM
over all references, computed before the detection screen. A dual-labelled
object is counted once, and within-category fractions normalise within each
exact label set. None of them is an absolute copy number.

### The benchmark

Three parts, all with per-read-pair ground truth:

| Part | Question | Data |
| --- | --- | --- |
| mechanism | does a near-identical relative in the sample make a method call an absent target, or miss a present one? | one target plus its relatives, per hard case |
| metagenome simulation | with realistic community composition, does it still hold? | communities drawn from real metagenome templates, five environments |
| real data | how far do the methods differ on real samples, and does a method delete plasmids known to be present? | public samples with matched long-read assemblies |

Communities are simulated with CAMISIM and ART, each template trained on its own
reads, 1–3 strains per species, plasmid copy numbers from measured
distributions, prophage induction and a sequencing spike-in included.
Comparators are the published recipes as published — each with its own coverage
threshold — plus Salmon, sylph, Mash screen and KMA. Every method is scored on
the same (sample, record) pairs, over a sweep of its own threshold, so a
difference is not a difference of cutoffs.

## Reference data

Everything below is a release of its own project; the pipeline takes a path to
each and checks it before the run starts.

| Parameter | Data |
| --- | --- |
| `--genomad_db` | geNomad database |
| `--checkv_db` | CheckV database |
| `--plasx_db`, `--plasme_db`, `--platon_db`, `--plasmidcc_db`, `--deepmicroclass_model` | the classifiers' own models and indexes |
| `--vibrant_db`, `--virsorter2_db` | the virus callers' databases; not needed with `--skip_virus_callers` |
| `--pfam_hmm` | Pfam-A, pressed, for plasmidVerify and viralVerify |
| `--spacer_db` | a non-redundant CRISPR spacer collection, 25–50 bp |
| `--imgpr_spacer_db`, `--imgpr_orit_db`, `--imgpr_plsdb_db` | spacers, oriT sequences and a plasmid protein set for the IMG/PR score |
| `--horos_model_dir` | the trained Horos models |

`assets/horos/` ships the parts of the model that are its definition — the
feature lists, the per-bin thresholds and the chromosome cutoffs. The two
trained model files (`linear_model.json`, `circle_model.json`, XGBoost
boosters) are not in Git; they are released with the paper, and
`--horos_model_dir` points at the directory holding them together with these
assets. The pipeline refuses to run Horos scoring against a model directory
whose contents do not match the manifest.

## What this code does not claim

- A call is not proof that a sequence is an independent molecule in that
  sample. It is the measurement these rules define.
- Precision and recall hold for the simulated communities they were measured
  on. The real-data part of the benchmark is a separate measurement and is
  reported separately.
- `Complete` from CheckV is a tool quality label, not a count of biologically
  complete viral genomes; circular origin and CheckV quality are reported
  separately.
- Missing, excluded and unconverged samples are never zero abundance. A valid
  reference with no matching reads is a completed zero-match result, which is a
  different statement.

## Repository layout

| Path | Content |
| --- | --- |
| `main.nf` | entry points |
| `subworkflows/` | the stages: assembly, classifiers, candidates, horos, catalogues, kanon, benchmark |
| `modules/` | one process per tool or step |
| `bin/` | the scripts the processes run |
| `assets/horos/` | feature lists, thresholds, chromosome cutoffs |
| `assets/benchmark/` | the comparator recipes and their published thresholds |
| `conf/` | resource requests and executor profiles |
| `docs/METHODS.md` | what each step does and why its parameters are what they are |
| `tests/` | a stub run over the whole graph |

## Licence

MIT, see [LICENSE](LICENSE).
