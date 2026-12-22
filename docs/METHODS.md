# Methods

What each step does and why its parameters are what they are, in the order
`main.nf` runs them. The configuration and the code are authoritative for every
value; a value appears here only where the value *is* the method.

## Reads and assembly

**QC.** Adapter and quality trimming, then host read removal. The mates stay in
the same order, because the alignment stage pairs them by position rather than
by name. The fragment count of the QC output is the denominator of Kanon's
abundance, so it is recorded per sample and not recomputed later.

**metaSPAdes.** Each sample is assembled with read error correction. Three files
are kept, not one: the contigs, the paths and the assembly graph. The graph is a
feature of the plasmid model — a plasmid is often a short cycle in a graph whose
chromosome is a long path — and a pipeline that keeps only the contigs cannot
compute it afterwards.

**The circular assemblers.** metaplasmidSPAdes, SCAPP and DomCycle each recover
closed sequences the contig graph does not report. Each contributes its *widest*
layer, not its own strict one, because every circle is filtered downstream and a
tool's strict layer only removes what that filter removes anyway.

## Candidates

**Circular candidates** are the three assemblers' circles and nothing else, so
rerunning a contig classifier leaves the circles current. Four decisions:

| Step | Why |
| --- | --- |
| strip the terminal repeat | metaplasmidSPAdes emits the circle plus *k* bases, SCAPP and DomCycle the bare circle. Without the strip the same circle from two tools never collapses. |
| canonicalise by rotation and strand | Two assemblers open the same circle at different places; the identity has to be independent of where. |
| a 1 kb floor | Measured after the strip. Both gene-content verifiers classify by gene content, so a record with no gene is uncertain by construction. |
| reopen in the largest gene-free stretch | No downstream tool accepts a circular input, and whichever base comes first loses the gene spanning it. The id stays on the canonical form and the rotation is recorded, so identity is unaffected. |

Ids are `<sample>|<kind>|<body>`: sample first, kind explicit, body last, so
circular and linear records separate without a lookup. Only immutable facts go
into an id — tier, class and verdict change when a rule changes and live in
tables.

**Virus candidates** are the virus calls of 4CAC, geNomad, VIBRANT and
VirSorter2 over the same assembly. Every record takes its sequence from the
assembly, so a call is a contig or an interval of one and never a caller's own
copy. A call is not always a whole contig: an excised provirus is an interval,
one contig can yield several, and overlapping intervals of one contig are
merged with the callers that produced them. The set gates nothing: it is what
CheckV scores.

**Chromosome candidates** are the chromosome calls of 4CAC, geNomad, Platon and
PlasMAAG, each read from that caller's own canonical table rather than from a
FASTA copy of its calls.

## Evidence

**CheckV** scores the virus candidates and the circles in one pass. It is the
virus line's only filter; viralVerify belongs to the plasmid line and is not run
on the virus contigs. Sharding is exact: CheckV scores each record against its
database on its own and normalises nothing across its input.

**plasmidVerify and viralVerify** classify every circle by gene content. Neither
normalises anything across its input either, so both can be sharded freely.

**IMG/PR scoring** runs *per sample*, over that sample's circles alone, because
geNomad's score calibration estimates composition from its whole input: scores
calibrated on one sample's circles are what the model was trained on, and the
same circles inside a cohort-wide run would get different scores. The criteria
are mobility genes, viral hallmarks, CRISPR spacer hits, terminal repeats and
gene sharing with a curated plasmid protein set, each against a fixed release.

**plasmidCC** classifies each record on its own but loads a ~55 GB index
whatever the input, so one run covers a batch of samples and every record gets
the call a per-sample run would have given it. Batches are fixed by the sorted
sample set, so a rerun gives the same batches.

## Horos

Four stages, because the features have three different natural units.

**Features**, per sample: sequence composition and coding structure, read depth
and its variation, assembly-graph degree and path structure, RNA genes and
single-copy markers, and the tables of every classifier. The circles are
measured against the sample's own medians for GC and depth — a plasmid's higher
copy number is only visible relative to the chromosomes beside it. The thread
counts are part of the model's input, not a resource choice: the aligner's batch
size grows with the thread count, so they stay the ones the features were
computed with.

**Co-abundance**, per window of about eight samples of one subject. Two of its
features are counts that grow with the window, so the window stays the size the
model was trained with rather than becoming a whole subject. A subject's samples
are dealt into `max(1, round(n / size))` windows — sample *k* into window
*k* mod *B* — so every window spans the subject's whole time series instead of
one end of it. The window's contigs are dereplicated by containment
(`cd-hit-est -c 0.99 -aS 0.9`), because the same contig assembled at two time
points would otherwise be two series.

**Spacers**, per batch of windows: the collection is streamed through one index
once per batch. `-k 100` caps the alignments kept per spacer; the cap is part of
the feature, and a record at the cap is reported as being at the cap.

**Score.** Two feature tables are assembled and scored with the frozen models.
Missing values are NaN, as they were in training, so a sample that was in no
group-level step is scored with those columns missing rather than with zeros.
Every record gets a score, a length bin, the strictest preset whose per-bin
threshold it reaches, and a chromosome flag.

The presets are precision targets measured on held-out subjects —
`conservative` 90%, `default` 80%, `relaxed` 70% — which is why the thresholds
differ per length bin and why they are not tunables: changing one changes what
the preset means, not how strict it is.

## Catalogues

One rule decides what is viral, and it is the same rule that bars a record from
the plasmid tiers, so the pipeline has one definition of viral.

**Virus catalogue**: the candidates CheckV placed at Complete, High-quality or
Medium-quality. A provirus is published trimmed to its viral region, so its host
flanks reach no annotation and no read mapping.

CheckV's `Complete` is a tool quality label, not a count of biologically
complete viral genomes: the circular candidates had their terminal overlap
removed upstream, which removes their direct-terminal-repeat evidence, while
other routes to `Complete` still apply. Circular origin and CheckV quality are
reported in separate columns.

**Plasmid tiers**: t1 is the conservative preset, t2 adds the default one, t3
adds the relaxed one. The tiers are nested, so a count at t2 includes t1. A
called record the virus catalogue holds goes to a conflict table as a possible
phage-plasmid rather than into a tier — it is listed, not deleted, because a
phage-plasmid is a real thing and the conflict is the evidence for it.

**Containment**: each sample's linear records are searched against that same
sample's circles — the admitted plasmid circles and the virus catalogue's
circles in one pass, each circle doubled so an origin-spanning contig aligns
contiguously.

- *One pass over both kinds of circle*, because searching only the plasmid
  circles would leave a contig that is part of a viral circle in the tiers as a
  plasmid candidate.
- *Within one sample only.* The catalogue's unit is one record per sample, and
  another sample's circle is a different sampling event: removing a record by it
  would destroy an observation rather than a duplicate. In a longitudinal cohort
  part of what a cross-sample rule removes is the same subject at another time
  point, which is persistence, not redundancy. The restriction is applied in the
  search itself, because `-max_target_seqs` truncates by rank *during* the
  search.
- *Two identity numbers, deliberately different.* The BLAST identity is a search
  prefilter that drops weak local alignments; the decision is average nucleotide
  identity over the whole merged alignment (0.95, the species-level standard).
  The prefilter must stay below the decision or it removes the alignments the
  average exists to weigh — the pipeline refuses a configuration where it does
  not.
- *Four outcomes*: `contained`, `partial` (a chimera, a mosaic sharing one
  module, or a plasmid-chromosome junction), `divergent` (end to end but too far
  apart in sequence: a relative, not the same molecule) and `independent`. Only
  `contained` leaves the tiers, and both sides are published.

**Plasmid catalogue**: the two halves joined. It decides nothing of its own.
Nothing is deduplicated — the same plasmid seen in 40 subjects is 40
observations, and collapsing them would turn a prevalence into a one. Records
whose only genes are ribosomal RNA are flagged and go no further.

**Chromosome catalogue**: every contig gets exactly one class, and a chromosome
contig needs both a low Horos score and a chromosome call from at least one
caller. It runs no tool. It is contig level and sample-specific: it exists so
that a sample's own chromosomes compete for the reads a plasmid record would
otherwise collect, and it is not a genome catalogue.

**Record flags**: every special handling in one table, one row per record and
one column per handling — the sequencing spike-in control (at least 95% of
the record's length aligned at 97% identity to phiX174), a terminal repeat
between 20 and 1,000 bp that makes a linear record circular, and the vOTU a
virus record belongs to (95% identity over 85% of the shorter record). The
catalogues stay as built; the reference reads this table.

## Kanon

**MobMess clustering** at the published thresholds: 90% identity over 90% of the
shorter sequence is both the dereplication rule and the containment rule. The
representative is the member with the highest mean identity to all other
members, not the longest: the longest would put sequence in the reference that
most of the cluster does not have, and the breadth rule would then read as
absence.

**Reference.** A reference object is a sequence, not a record. Identical
sequences become one object — in either strand, and in any rotation for circles
— so an exact plasmid-virus duplicate is one object carrying both labels instead
of two records competing for the same reads. Topology comes first, because it
decides what "identical" means. A trimmed provirus keeps its ends and stays
linear: its ends are the host junction, not an origin. `aliases.tsv` has one row
per source record and says how it got there — `sequence`, `votu`, or
`phix_control` with reference id `NA`. An object is named after its first
plasmid member, else after its first vOTU representative, so a plasmid object
keeps its cluster id and a virus-only object keeps its representative's id.

Two tables support the presence rules: the candidate seam positions of every
plasmid record, and the core regions of multi-member clusters.

**Alignment.** Both read ends are searched independently with Bowtie2 `-a`.
Identical read sequences are cached and reuse their placements, and every
fragment keeps its multiplicity. Eligible alignments pass a fixed 80 bp, 90%
identity, 80% read-coverage filter. Best scores are compared **globally** across
plasmid, virus and chromosome sources with every tie kept: this is the step a
per-read tie-break gets wrong, because a read that fits a plasmid and a
chromosome equally well belongs to both until the mixture says otherwise. A best
score is the best alignment the search found; `-a` does not prove exhaustive
enumeration.

**Estimation.** A fragment compatibility class is the set of objects a fragment
aligns to equally well, with a multiplicity per object — the number of
compatible placements — and the mixture gives a class the probability
`sum_n theta_n * m_n / length_n`. Fragments with the same class are counted
together, so the estimate is over classes rather than over reads. Objects that
only ever appear together in the same classes form one component: their
fragments can be moved between them without changing the likelihood, so the
estimate belongs to the component and no member of it is removed for being small.

One EM over all three source categories, with monotone SQUAREM
acceleration of the same mixture likelihood. The first fit removes individually
assessed members below one assigned fragment; objects the data cannot separate
keep their uncertainty and are never removed, because the estimate belongs to
the group rather than to a member. One refit follows. An unconverged fit stays
explicitly incomplete and never becomes a zero.

**Presence.** Three rules, and a plasmid-only record must pass all of them.

1. *Breadth screen.* 95% of the record, or of its core region, covered, with at
   least one assigned fragment. The core region is what makes a sample that
   holds a cluster *member* rather than the representative visible at all.
   Viruses take 75%, because a viral record's ends are less often a complete
   molecule's ends.
2. *Seam rule.* A molecule that is in a sample is one continuous sequence, so at
   sufficient depth some read pair crosses every position of it. A record that
   is only a piece of a present molecule has places no pair crosses, however
   well covered the pieces are. Tested positions are a circle's origin and the
   ends of its near-identical alignments to other records. Every eligible
   placement of both ends counts, not each end's best placement: a read whose
   best placement is on a near-identical variant still crosses the record, and
   counting only best placements removes records that really are present. A
   position is decisive when a crossing pair was expected and could have been
   seen.
3. *Boundary test.* Remove the record from the mixture, refit the records
   sharing a fragment class with it and hold the rest; the statistic is twice
   the log-likelihood loss against the 95% point of the ½χ²₀ + ½χ²₁ boundary
   mixture, because the null sits on the boundary of the parameter space. A
   record with fragments compatible with it alone passes outright.

A record that passes the screen and fails the seam rule is reported as
`structurally_divergent`, not as absent: something nearly identical to it is in
the sample.

**Abundance.** `fragments_per_kb_per_million_input` is FPKM with the QC input
fragment count as its denominator. `all_reference_tpm` is length-normalised TPM
over all references, computed before the detection screen and not renormalised
after it. A dual-labelled object is counted once, and within-category fractions
normalise within each exact label set. None of them is an absolute copy number.

**What a call is not.** A call is the measurement these rules define. It is not
proof that the sequence is an independent molecule in that sample, and
`on_sample_chromosome` is a positive mark only: a 0 is not evidence of a free
phage. Missing, excluded and unconverged samples are never zero abundance; a
valid reference with no matching reads is a completed zero-match result, which
is a different statement.

## The benchmark

Three parts, all with per-read-pair ground truth: a mechanism part (one target
plus its near-identical relatives, to ask whether a relative makes a method call
an absent target or miss a present one), a metagenome simulation part (realistic
community composition, several environments) and a real-data part.

**Communities** are drawn from real metagenome templates rather than from a
parametric distribution, because a benchmark whose communities come from a
distribution answers a question about that distribution. Genomes are complete
assemblies with their own plasmids, so the plasmid truth is known rather than
assumed; species with no complete genome are filled with representative genomes
that compete for reads and are not scored, since dropping them would leave a
community of culturable species only — easier than the real sample in exactly
the way that matters. 1–3 strains per species, because a species represented by
one strain reaches depths where the assembler's error correction stalls.
Plasmid copy numbers come from measured distributions; a host carrying several
scored plasmids divides its abundance between them before the copy numbers
apply.

**Reads** come from CAMISIM with ART, each template's error profile trained on
its own reads and the read-pair count taken from it, so the error spectrum and
the sequencing effort are the sample's rather than a default.

**Scoring.** The unit is one (sample, record) pair, and a record is present in
the truth at a depth of at least 1×. Every method is scored on the same pairs —
a method that reports nothing for a record is calling it absent — and over a
sweep of its own threshold, with the threshold it was published with marked. A
difference at the published thresholds is then separable from a difference
between the methods themselves, and when two recipes trace the same line, the
line says they are the same recipe at different cutoffs. Abundance error is
compared pairwise and only on the records both methods called, as a median
relative error and a separate bias, because a method can be precise and
systematically low at once.

Precision and recall hold for the simulated communities they were measured on.
Real samples are a separate part and are reported separately: there, assembly
support is partial positive evidence, and no assembly support does not make a
call a false positive.

## Where this port is simpler than the implementation it came from

This repository is a Nextflow port of the Snakemake workflow the methods were
developed in. The rules above are the methods; a few implementation details are
simplified here, and this is the list:

- **The seam rule's edit window.** The rule allows at most two edits in the 40 bp
  window around a tested position, from the alignment's CIGAR and MD tags. This
  port counts crossings without the window check, so it is more permissive at a
  junction a read runs past with a short unrelated tail.
- **The alignment ladder.** Production searches the unresolved read ends in
  several progressively relaxed passes that restore their original qualities;
  this port makes one exact pass and one relaxed pass.
- **Object storage.** Production reads and writes every intermediate in object
  storage with per-step completion markers and schema checks; here Nextflow's
  work directory and resume take that role.
- **Per-sample feature detail.** A handful of the model's features are computed
  from tool outputs this port does not rerun; a feature a run does not produce is
  missing rather than wrong, which is the state the model was trained to handle.

The trained model files are released with the paper. Until they are in the model
directory, `horos_score.py` stops instead of scoring, rather than falling back to
an untrained model. It also checks every file the model manifest lists against
the manifest before it scores anything: a model file that is not the one the
thresholds were measured on would give scores the presets do not describe.
