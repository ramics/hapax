# hapax — production system spec

**The goal, in Imo's words (2026-11-23): flag a novel virus that might be pointed at
humans.** This document is what the measurements of the last weeks say a system aimed at
that goal can and cannot be. It is an account of what was measured, not a design sketch:
every number in it is reproducible from a committed script plus a seed, and anything that
has not been measured is in §12 marked as open rather than asserted anywhere else.

The system emits **three output classes on one distance continuum**, and for each class it
states what it reports and what it refuses to claim:

| class | what it is | §|
|---|---|---|
| **A — divergent but related contigs** | assembled, identified, at real distance from anything published | §5 |
| **B — novel strains of known viruses** | the near end of the same continuum; a first-class case, not an edge case | §6 |
| **C — the unplaceable residue** | reads and contigs nothing names, at median depth 1 | §7 |

A and B are one table with a column, not two products, because *"the line between 'new
strain of old thing' and 'new thing' doesn't exist in evolution"* (Imo, 2026-11-22). They
are separated below because they carry different measured constraints and different
refusals, not because the system scores them differently.

**Two things the system never emits.** There is no novelty score and no novel-or-not call:
score ordering tracks database proximity, measured repeatedly, so a search can say *is this
already known* and can never say *is this new*. And there is **no threat score**. Over
41,829 subjects reached by the residue search, host confidence maxes at 0.40 with a median
of 0.17 and nothing is human-associated (`results/full_residue_search/`), so a host label
describes **a database entry, not the water**, and the system prints it that way.

Provenance for the headline numbers: `results/subtract_known/REPORT.md`,
`results/subtract_recut/`, `results/holdout_cascade/REPORT.md`, `results/holdout_run/`,
`results/divergent_contigs/`, `results/reach/`, `results/path_settings/`,
`results/crossplant/`, `results/residue_census/`, `results/recurrence/`. The one-line index
to all of them, including everything killed, is [`results/README.md`](results/README.md).

---

## 1. What a positive output looks like

One row, and it is a sentence with two halves:

> **This contig is 66.5% identical at protein level over 620 aa to *X*, covering 46% of
> itself, at 67× end-to-end mapped depth, assembled from this water on this date — and its three
> genes span 24.3 identity points with the polymerase at 66.5% and the maturation protein at
> 53.5%.**

That is the withheld genome of `results/holdout_cascade/`, a real virus deposited after the
library that contains it, and it is the system's positive control. The depth in it is the
end-to-end figure, not the 452× this row used to quote: that was aligned bases over genome
length on reads selected by mapping, and 95.4% of them were a partial-match halo (§4.3). The distance half says
*how new*; the identity half says *like what*.

**Both halves are required, and that is Imo's correction of 2026-11-23: "what it IS is as
important as whether it's new — 'new AND like X' is the combined signal that says
trouble."** Novelty alone is a curiosity. A distance beside a named nearest relative and a
gene role is the sentence somebody can act on. So every row of every output class carries its
nearest-relative identity beside its distance, and where one half is missing the system says
which half is missing rather than reporting the other half alone. For class C that is the
current state: **distance without identity** (§7, §12.2).

---

## 2. The three settled facts the design rests on

### 2.1 It cannot be done from a single read

Measured, from several directions, and this is why no stage of the system emits a per-read
verdict.

- **No read-level rule gets near one false positive per million.** Peptide absence gives
  160,774 false flags per million at the strictest expressible threshold; read-level
  homology gives 8–10% sensitivity at 93,478 flags per million at bitscore ≥ 40 and 0%
  sensitivity at 1,489 flags at ≥ 80. ORF-likeness, k-mer composition, codon usage and GC
  have no novelty polarity at all, because a wastewater background is coding too
  (`results/readlevel_features/`, `results/peptide_absence_noise/`).
- **Thirteen axes, ~10.5 of them independent, and none discriminating**: the largest
  standardised difference between residue and identified reads is 0.40 once abundance is
  controlled (`results/residue_fields/`). The joint space beats the best single axis by
  **0.013 AUC** and shows no cluster count beating 1 in 5/5 seeds
  (`results/residue_structure/`).
- **At real distance a read recognises its own relative about one time in five.** On the
  holdout at 30.3% nucleotide divergence, **18.91% of reads clear E < 1e-5 at nucleotide
  level and 29.63% at protein**, against 99.75% / 88.28% for a 0.08%-divergent comparator
  from the same mapping pass, with a clean 0.00% shuffled null (`results/pair_search/` §6).
  That corrects `results/holdout_run/`'s 5.25–7.00% and 2.45–2.80%, which were low in one
  direction and high in the other: its candidate arm was **94% a partial-match halo** (median
  alignment span 48 of 150 nt; 95.4% of its reads starting at one conserved 5' element), and
  its nucleotide index was not the viral release it is described as (67–69% of that arm's
  identified reads had non-viral best subjects). A count gate did not catch either; the check
  that does is re-searching the previous run's identified queries and comparing survivors.
- **And a per-read identity readout is biased towards *familiar*.** The same reads report
  82.56–83.33% identity where the truth is 69.72% — flattering by 12.8–13.6 points at 61–64%
  coverage, falling to +7.1 above 90% coverage. Coverage is the control that removes most of
  it and never all. Contig-level identity is essentially unbiased by comparison: 66.5%
  measured against 66.45% genome truth.

**Nucleotide against protein at read level is a crossover, not an ordering**: nucleotide
ahead near (99.75% against 88.28% at 0.08% divergence) and protein ahead far (29.63% against
18.91% at 30.3%), both measured on the same reads in one pass (`results/pair_search/` §6).
The earlier reading — nucleotide ahead at every distance — came from the diluted arm above and
is withdrawn. Neither tier's contig-level ordering may be assumed at read level in either
direction; a read is ~48 residues of blastx and the two tiers swap places inside the range
this project works in.

So reads are used for three things only: subtraction, depth, and the measured boundary of
§7. Characterisation happens on contigs.

### 2.2 Novelty shows up as different genes at different distances

This is the discriminating shape the project found, and it is what class A ranks on.

- **Whole-contig identity is not a property of the contig.** A whole-contig best hit reports
  whichever gene won on bitscore. The median spread between a divergent contig's own genes
  is **17.4 points against a near-reference control arm's 2.35**, and it runs both ways:
  one contig reads 88.6% whole-contig with its polymerase at 39.8%, another 41.8%
  whole-contig with its polymerase at 58.6% (`results/divergent_contigs/`).
- By role, divergent against control: polymerase 66.8% / 97.4%, maturation 63.5% / 97.0%,
  coat 77.9% / 98.2%. **So the ranking is on the conserved gene — the polymerase — with the
  spread shown**, where there is one (103 of 149 contigs).
- **The holdout confirms it at a distance nobody chose**: three scorable genes spanning
  **24.3 points** inside one genome, maturation 53.5%, replicase 66.5%, coat 77.8% — the
  same role ordering, ground truth, in a genome withheld from every index.

- **The ordering is paired, and the pairing is what makes it readable.** On a pile an order
  of magnitude larger, compared role against role on contigs carrying both rather than as
  two medians over two sets, **maturation sits below polymerase on 122 of 131 contigs**,
  median difference −6.9 points, and below capsid on 28 of 31; capsid against polymerase is
  a coin toss. Counted by position instead, maturation is the most diverged role on 118 of
  203 divergent contigs and the least diverged on 7, with polymerase running the other way
  at 32 against 124 (`results/conserved_positions/`).
- **Both artefact objections were tested and neither explains it.** Reference abundance:
  distinct subject proteins matched per ORF is the same for the two roles, polymerase 0.604
  against maturation 0.598. Alignment length: inside matched length bands the gap holds, 7
  to 8 points at 150–300 aa and at 300–600 aa. Two roles carried by one polyprotein ORF are
  excluded, because those pairs are identical by construction.
- **The spread on the larger pile reads 12.8 points against a near-reference 2.45**, and it
  survives matching on the number of scorable genes — 5.6 points at two genes, 16.9 at
  three, 22.2 at four, against a control arm's 1.3, 2.65 and 3.4 (`results/divergent_known/`).
  The unmatched comparison is biased towards the divergent arm, whose contigs are longer and
  carry more genes, so the matched bands are the reading.

### 2.3 Novel strains of existing viruses are first class

Imo's call of 2026-11-22 supersedes every earlier framing: there is no separate strain
product. There is one continuum over everything that got a significant hit, ranked by
distance with coverage beside it, and **the tier a contig ended up in is a column on that
table**. §6 holds the constraints that are specific to the near end — chiefly that below
~3.8% divergence every assembler fuses lineages, so the system reports a fused lineage as
fused.

---

## 3. Why this is not one step

Imo, 2026-11-23: *"why isn't this one step? we just assemble everything, then see what reads
are left that don't match any assembly?"*

It is one **assembly**. It is not one **question**, and the difference is measured four
times over.

**(a) The subtrahend is identification, not assembly.** Subtracting every contig, including
the ones nothing identifies, removes **85.9%** of the library against **77.0%** for the
identified contigs alone, on the same block. The extra 8.9 points are not background: they
are the assembled-but-unnameable pile, which is the candidate material. Subtracting it
swallows class C's contig half whole. The run therefore records `"subtracted": false`
against that set rather than relying on the reader knowing the rule
(`results/holdout_cascade/`, and the defect that found it is in
[`hapax.py`](hapax.py)'s history).

**(b) "Reads that match no assembly" is not a stable quantity.** Ten whole-library
assemblies of the same library under different path settings move the residue by **8.79
points — 33.84% to 42.63%** — against a paired same-setting null of 0.01, while genome
recovery barely moves (20 of 25 genomes at ≥ 90% breadth for the default and four arms;
nothing beats the default). Turning off read rescue alone adds **+7.22 points, 8.24 of them
into tier 3**: reads that lose their contig rather than gaining a name
(`results/path_settings/`). So the leftover pile is substantially a property of the
assembler's path choices, and it ships with the flags that produced it or it is not a
number. *This is also why re-assembly of the residue is dead (§11): residue membership is
decided by identification, so residue-only assembly bakes in the previous run's paths and
cannot see a novel read that laxer settings absorb into a known contig.*

**(c) Assembly is not the bottleneck, and the leftover pile is not where the answer was.**
The withheld genome came out of 4.29 M reads as one 3,990 nt contig covering 96% of itself —
and was then **removed as known** at 66.5% protein identity, bitscore 812 against the tier's
threshold of 50, with 99.82% of identified contigs scoring at or below it. It never reached
the residue at all. **The thing we are looking for assembled perfectly and the pipeline
deleted it.** A design that only inspects leftovers would have missed the one positive
control whose distance nobody chose.

**(d) The most efficient index is the sample's own assembly, and it finds nothing novel.**
1.4 MB of the sample's own ribosomal contigs removes 38.85% — more than all 272 MB of SILVA
— and 15 MB of its identified non-rRNA contigs adds 30.33 marginal points where 16 GB of
Kraken2 adds 0.42. But the per-genome reanalysis of the spike shows it removes **0.0% of a
genuinely novel virus at every rung**, because a virus absent from the sample cannot be in
the sample's assembly (`results/spike_holdout/`). It is an **efficiency** instrument, never
a sensitivity one, and the 20.8% that had been read as the sample's own data catching novel
viruses was entirely an artefact of spiking resident material.

**So the shape is: assemble once, identify, and then run the distance continuum over what
was removed as well as over what was not.** The leftover reads are an output in their own
right (§7), reported as a measured boundary at median depth 1 — never as the candidate pile.

---

## 4. The pipeline

### 4.1 Resolve the per-library parameters, refusing rather than defaulting

Imo, 2026-11-23, on the mate-2 prefix: *"you mean trim primers?"* — close, and the
difference is why this is a stage of its own.

It is **not** adapter or primer trimming. Mate 2 of SRR23973193 carries ~14 nt of
**non-template 5' sequence from the kit itself**: measured by mapping untrimmed reads to
SILVA with the other end of the same read as the control, the R2 5' clip has **mode exactly
14 in 5/5 seeds on both RNA libraries**, 95% of anchored R2 reads clip ≥ 10 while 94.6% of
the *same* reads sit flush at their 3' end, and mate 1's mode is 0
(`results/nontemplate_prefix/`).

Three rules follow, and all three are refusals:

1. **It is a distribution, not a constant** (14 at 51%, 13 at 16%, with a tail), so there
   are **two operating points and a run uses one**: 14 is right for anything that reads
   sequence, because those bases are real template; **16 is the better Kraken2 setting**,
   because Kraken2's confidence is the *fraction* of a read's minimizers in the called clade,
   and two extra variable bases lower every read's confidence. Re-running at 14 moved the
   identified fraction **down** 1.03–1.11 points on this library and 1.60–1.84 on the 2022
   one. The trim ships as a curve (`trim_sensitivity_*.json`), and the run manifest states
   which point it used and what that costs.
2. **It is per library and the system refuses to guess.** `--trim-r2` is required in
   [`hapax.py`](hapax.py); the old default of 14 silently cut 14 real bases off every other
   library's mate 2. A refusing resolver, not a default — which is the general rule of §8.
3. **Mate 1 is never trimmed by a fixed amount.** It has ~2 bases of 5' excess but **no
   mode**, which is exactly what separates priming bias from a non-template prefix.

The same stage resolves the block stride (`--block`), which is not optional in practice: it
is a property of the library, and left at the Berlin default two of five seeds of a smaller
library read nothing while the directory still looked like a five-seed result.

### 4.2 Merge the mates before anything clever runs

A pair is one molecule of ~194 nt median insert, and **35.1% of this library's pairs merge
into a single read**. Measured on the spike ladder against mate 1 *of the same molecule*,
with the shuffled null searched at the merged length (`results/profile_reach/`):

| divergence | merged (~140 nt) | mate 1 (~105 nt) |
|---|---|---|
| 10% | 75.5 (72.0–78.9) | 59.6 (55.7–64.3) |
| 20% | 38.4 (33.2–43.5) | 10.5 (8.9–11.6) |
| 30% | 7.1 (5.1–9.2) | 0.0 (0.0–0.2) |
| real library reads | 16.0 (14.1–17.7) | 8.9 (7.2–10.6) |
| shuffled null, both lengths | 0.0 | 0.0 |

**So part of the 10–20% recognition wall is a read-length wall, not an index wall** — the one
wall this project has found that moves without new sequencing, new indexes or new money.

And it is a **test**, not a longer ruler: observed over length-predicted bitscore runs 0.987
on identical sequence and 0.745 on shuffles, so a merged read gains *less* bitscore than its
length predicts and least on noise. An E-value penalises a longer query, so only a true
alignment clears the penalty — which is why conversion of weak hits to significant runs
34.6% at 20% divergence and **0.0% of 387 shuffled weak hits in 5/5 seeds**
(`results/weak_hits/`). Two limits travel with it: no error-correction credit is claimed for
the overlap, and the ladder is one picornavirus with a single long polyprotein ORF, which
favours a translated search.

Merging runs **before** the cascade. Every read-level number is reported for the merged read
where one exists and per mate where it does not — never pooled, because the mates are not
interchangeable (§8).

**Merging is the only thing the pair buys the search.** For the ~65% of pairs that do not
overlap, the two mates are searched separately and the better one is kept; the pair is not
the unit a search scores. Measured against that baseline on real non-overlapping Berlin
pairs, every joint mode loses: concatenation, spaced concatenation, per-subject Fisher and
both-mates-agree rescue **0–8 pairs per 1,000** of what the single mate misses and lose
**10–261 per 1,000** of what it catches (`results/pair_search/`, §11.17). Concatenating two
mates without a separator is actively harmful — 41,820 alignments cross the join and 2,979
of them win their query, against 7 of ~320,000 with a 10 nt spacer — so nothing real spans
the join and an unseparated concatenation manufactures chimaeric hits.

### 4.3 Assemble the whole library

Default settings, and the flags travel with the residue number (§3b). Nothing beats the
default for recovery, and the levers that sound like levers are not: `--min-count` and `k`
were killed by holding them fixed across ten arms, and zero absorbed genomes, zero
inter-molecule joins and zero false joins appear in any arm against 53 zero-read panel
genomes (`results/path_settings/`).

**Recovery against ground truth travels with the residue number**, which is the `panel`
stage (§13.1): the depositors' own 25 genomes from this water at 0.4×–700× with the same
panel's 53 zero-read genomes as the false-join control. A residue fraction without a recovery
figure from the same pass is unreadable, because a setting that shrinks the residue by fusing
novel sequence into an abundant known contig reads as an improvement on every summary number
here. What the panel cannot test travels with it: not sub-3.8% fusion, since it is 25
separate molecules rather than a lineage mixture, and nothing at the median depth 1.

**Measure chimaeras before claiming contiguity**, and read the chimaera number beside its
own false-positive rate: split-mapping fires on 46.3% of the divergent arm and 39.3% of a
near-reference control, so it describes how the assembler joins genes rather than divergence,
and nothing is dropped on it. **Coverage evenness is the field that does separate.** The
assembler's coverage header understates mapped depth about **fourfold** (37.7× header against
170.7× over 17,462,448 mates mapped back), so depth claims come from mapping reads back,
never from the header.

**And a depth figure on a divergent genome is not evenness.** Depth reported as aligned bases
over genome length, on reads selected by mapping, counts a partial-match halo at full weight:
the holdout's "452×" is that quantity, and 95.4% of the reads behind it start at one
conserved position with a median alignment span of 48 of 150 nt, so its end-to-end depth over
the body of the genome is about **67×** (`results/pair_search/` §6). Every depth claim
therefore ships beside the alignment-span distribution that produced it, and an arm defined
as "reads that map here" needs a span floor before it is read as reads of that organism.

### 4.4 Identify — the cascade

Cheapest index first. Measured on 5 × 100,000 pairs; percentages are of read **pairs**, the
occurrence-weighted unit.

| tier | index GB | alone | marginal | cumulative |
|---|---|---|---|---|
| artefact / low complexity | 0.000 | 0.31 | 0.31 | 0.31 |
| SILVA rRNA (nucleotide) | 0.272 | 38.02 | 37.93 | 38.23 |
| Kraken2 viral | 0.667 | 5.33 | 5.21 | 43.44 |
| Kraken2 Standard-8 | 8.005 | 7.52 | 0.27 | 43.71 |
| Kraken2 PlusPF-8 | 8.005 | 6.78 | 0.00 | 43.71 |
| Kraken2 PlusPF-16 | 16.005 | 21.67 | 0.42 | 44.13 |
| **the sample's own rRNA contigs** | 0.001 | 38.85 | 1.00 | 45.13 |
| **the sample's own identified non-rRNA contigs** | 0.015 | 67.22 | 30.33 | 75.47 |
| DIAMOND RefSeq viral proteins | 0.239 | 1.43 | 1.43 | 76.90 |
| DIAMOND Swiss-Prot | 0.294 | 0.31 | 0.20 | 77.10 |

**Union 77.10% (77.02–77.28 across seeds). Residue 22.90%.**

Four design requirements come out of this table.

**Ordering is a requirement, not an accident.** rRNA is subtracted with a *nucleotide* index
before any protein index is consulted. Against a large protein index, ribosomal reads stop
looking novel faster than anything else, because of automatically annotated public entries
that are really translated rRNA — **63 entries out of 4.12 M** carry most of it, amplified by
a conservation multiplier of 388 per occurrence against 3.49 per distinct k-mer. A protein
index fails on rRNA in the *dangerous* direction: not "no match" but a spurious match, so the
read looks known.

**Thresholds dominate database size.** PlusPF-16 removes 42.82% at confidence 0, 21.67% at
0.1 and 3.52% at 0.2 — a factor of twelve inside one database against a factor of 1.01
between 8 GB and 16 GB. Every reported fraction carries its operating point; a "% unknown"
without a stated threshold is unreadable and the tool will not emit one. The same effect is
length-dependent in the direction nobody assumes: on contigs, confidence 0.1 collapses the
viral calls from 1,021 to 11 and **the survivors are the short ones**
(`results/public_health_view/`).

**Tier order is a property of the library, not of the tool.** On the DNA library from the
same water on the same morning — a virome, 0.01% ribosomal, 99.1% unidentified — 0.24 GB of
viral protein identifies **8.5×** what the 16 GB nucleotide index does, while on the RNA
library the 16 GB index wins sixfold. The order is chosen per sample by the calibration run
(§8).

**Both index kinds are needed because the length reverses the verdict.** On contigs,
protein-only identifies **26.30%** and nucleotide-only **5.73%** (34.78% of contigs, 49.13%
of bases overall); at read level nucleotide wins at every distance (§2.1). One index does not
serve both stages.

### 4.5 Score the distance on everything identified

The cascade already computes identity, alignment length, E-value, bitscore and coverage for
every contig it removes **and used to keep only a yes/no**. That discard is the defect, not
the removal: two sequences thirty identity points apart received the same single word
`identified`. `classify_contigs.py` therefore writes the removal evidence per contig, and
`removal_evidence.tsv` is a first-class output (§13). Nothing about *what* is subtracted
changes; what changes is that the subtraction is no longer silent about how far away the
thing it removed was.

### 4.6 Report the residue

§7, and with the two calibrations of §8 beside every field.

---

## 5. Output class A — divergent but related contigs

The largest and best-characterised of the three, and the one the goal of §0 actually runs
through.

### 5.1 What the system reports

Per contig, as a row on one continuum with no threshold on it:

| field | why it is there |
|---|---|
| best subject, percent identity, alignment length, E-value, bitscore | an identity without its E-value is unreadable, and identity is quantised at short alignment lengths |
| per-subject union coverage on the query | identity alone flatters towards *familiar*; coverage is the control that removes most of it |
| **per-gene identity with the role, and the spread across genes** | whole-contig identity is not a property of the contig: 17.4 points median spread on Berlin, 24.3 on the holdout (§2.2) |
| nucleotide **and** protein identity, both columns | three holdout candidates sit at 10.4–11.7% nucleotide divergence while 97.1–97.7% identical at protein level, so one column alone mis-ranks (`results/holdout_candidates/`) |
| which tier removed it, at which operating point | the same contig moves tier when a threshold moves |
| mapped depth, breadth, evenness, chimaera number | from reads mapped back, with the test's own false-positive rate beside it (§4.3) |
| the index the distance was measured against | a narrow index makes every distance an **upper bound** |

**Ranked by the conserved gene — the polymerase — with the per-gene spread shown.** Ranking
on whole-contig identity ranks on which gene happened to win.

**And the shortlist is ranked by how much of the contig its best hit explains, not by
identity.** This is the one mechanism measured to catch the positive control. Ordering the
removed pile by identity puts the withheld genome at the **93.46th percentile**, with 7,104
contigs ahead of it — identity ordering is not merely uncalibrated, it is *actively wrong*,
and `results/holdout_cascade/` also kills "flag the low-identity removals" directly: removed
contigs with a significant protein hit sit at a median 40% identity, so the holdout at 66.5%
is in the top decile of them. Its best hit covers **0.4624** of it, and identity-plus-coverage
gives a cell of **69 contigs, 0.91% of the removed pile**, with **not one** of the leak arm's
34 known contigs from the same water in it. Against core_nt, 319 GB, about a sixth of a
comparable panel collapses to strain level while the rest holds, so the cell shrinks by
roughly a sixth rather than dissolving.

**The candidate is not the top row of its own cell.** So the defensible output is **a short
ranked list with a count on it** — never a flag, never a score.

**This is the `shortlist` stage** (§13.1), which reads the `removal_evidence.tsv` the cascade
already writes, so a run gets the cell with its count and its control arm without anyone
re-deriving them. The band it ships at is the one measured here and it travels with the
sentence that qualifies it: the band was drawn where the one known positive sits, on a
positive set of size one, so it is an operating point with a provenance rather than a
validated threshold — and §13.3 makes it a control the reader can move, over the same grid,
with the control arm's count recomputing beside it. What orders the list inside the cell
remains open and the output says so rather than implying its top row means anything.

**Band labels are readings, not calls**, printed beside the number they came from and never
substituted for it: *reference or near-reference* ≥ 97%, *divergent strain of the named
taxon* ≥ 90%, *same genus or thereabouts* ≥ 70%, *family-level or looser — the subject is a
nearest neighbour, not an identification* ≥ 40%, and below that *below any band a name
survives*. A reading at 30–45% amino-acid identity is a **new species or genus borrowing a
named relative's name** — a bigger claim than a strain, not a smaller one.

**Every row ships with its control arm, drawn and scored by the same code in the same pass**:
near-reference material from the same library.

### 5.2 What this class refuses to claim

- **No host and no threat.** Host confidence over 41,829 subjects maxes at 0.40; a host
  colour labels a database record. And **what a record IS and what it INFECTS are two axes**
  — a phage record has a bacterial host and is not a bacterium; conflating them turned a
  *Bacillus subtilis* transporter into a bacteriophage in a live view. A cellular record
  reports host as *not applicable — it IS the organism*. The phage bucket is a **name test**,
  so its complement reads *virus, nothing says phage*, never *not a phage*; phage against
  bacterial is irreducible at ~50% identity over ~34 aa, and the reason is biological —
  prophages mean one protein can truthfully be both.
- **No public-health reading from architecture alone.** The seven near-complete divergent
  genomes on the Berlin panel are single-stranded RNA bacteriophage, so the reading is
  indirect and the system says so rather than implying a human target. geNomad calls 98.3%
  of contigs > 3 kb viral, so *"is it viral"* carries almost nothing.
- **No importance.** Six or seven of these are near-finished genomes, 1.8–3.9 kb at 171–467×
  with even coverage end to end, at family-level distance from anything published: the
  material worth real effort. But **importance will not come out of sequence.** Sequence
  gives distance and gene-level shape; occurrence across dates and plants gives the reason to
  care, and that axis is §12.6.

---

## 6. Output class B — novel strains of known viruses

Same table, same ranking, near end of the continuum, tier as a column. What is specific to
this end is a set of measured limits, and all of them are refusals.

- **Below about 3.8% divergence every assembler fuses lineages at any depth**; MEGAHIT
  separates from roughly 5% up (2,205 assemblies, 21 real genome pairs, 5 seeds, 0 false
  mosaics in 630 controls). **So below ~4% the system reports a fused lineage as fused**, and
  a reading at the near end ships with the divergence at which it was made
  (`results/pair_ladder/`).
- **The reads carry enough information; path selection is what is missing.** PenguiN's raw
  output holds clean multi-kb pieces of both lineages at 2% divergence, buried among ~1,000
  mostly mosaic contigs. That is a statement about tooling, not about the library.
- **Coverage pooling across lineages is dead**: it fabricates mosaics.
- **Pair scores cannot separate two hosts' swarms** — two HBV hosts share 709 exact 150-mers.
  Only population structure can.
- **A strain is 90–99% identity**, and the per-read identity bias of §2.1 lands squarely
  here: reads report ~83% where the truth is 69.72%, always towards *familiar*. Strain
  readings therefore come from contigs with coverage beside them, never from per-read
  identity.
- **Both identity columns ship** (§5.1), because a nucleotide band does not transfer to
  protein: 10.4–11.7% nucleotide divergence at 97.1–97.7% protein identity is the measured
  counter-example, and above 5% divergence the protein tier does essentially all the work.
- The lineage labeller's strand bug **voids every mosaic count published before its fix**
  (`results/labeller_audit/`): 0% false mosaics on forward-strand contigs, 65.8% on reverse.
  Any new mosaic number states that it was produced after the fix.

---

## 7. Output class C — the unplaceable residue

**This is a measured boundary, not a discovery pile**, and the system's language says so.
What lands here is mostly a function of read length and database reach: hypervariable
regions of textbook viruses land here too.

### 7.1 What the system reports

| measurement | value | control in the same pass |
|---|---|---|
| residue after the cascade | 22.90% of pairs | union 77.10% (77.02–77.28, 5 seeds) |
| of which tier 2 (assembled, unidentifiable) | ~8.4 points, 46,157 contigs, median depth 6 | 3.87% clear 500 nt and 2× — ~1,784 contigs are the characterisable set |
| of which tier 3 (no contig at all) | ~11.1 points, **median depth 1** | 86.6 for identified reads, ~3,000 for ribosomal |
| a significant named relative in the largest nucleotide database there is | 7.82% of all unplaced pairs | **10.00% of already-placed material** — a 2.2-point gap, not an order of magnitude |
| artefact signatures (hairpins, same-strand mates, poly(A/T), vector, PhiX) | under 1%, and the two fields that point anywhere point at the *identified* pile | shuffles, same pass |
| absent from the plant's own other 40 dates, at matched within-run depth | **21.5%** against **0.9%** for identified reads (± 0.6, 5 seeds) | own library 1.0000, every shuffle 0.0000 in 0 of 115 |
| both mates unwitnessed over exactly one | 2.03 residue, 0.29 identified, 0.00 rRNA, ~1,000 on shuffles | so absence is **missing molecules, not misread ones** |

**Depth decides, and the pile label almost nothing.** A union of 512 other libraries removes
87.5% of a held-out library and has **not saturated**; read down the depth column, not across
the pile row — at depth 100+ it takes everything including our own abundant residue, and at
depth 1 **identified reads survive at 0.7050 against the residue's 0.7900**. That 8.5-point
gap is the whole known-versus-unknown difference at matched depth, so a cross-plant union is
blind to *anything present once*, not to novelty. The two operating points disagree by a
factor of four and neither travels alone (`results/crossplant/`).

**This is the `crossplant` stage** (§13.1), and the rules travel with the panel as checks
rather than as prose: query reads come from outside the library searched, a library inside
its own panel refuses, the per-plant reading is paired rather than pooled because within-plant
rates run 15–96%, contig queries use the read arm's own 90 nt window, and both operating
points ship or the stage fails.

**At contig level the same instrument reverses and gets stronger**: tier 2 contigs cut into
90 nt windows separate from identified contigs in every length band, and **17.6% of tier 2
contigs have no exact 31-mer anywhere in four continents of wastewater against 9.0% of
identified ones**, with every shuffled contig untouched. The residue is **local**: its own
plant's other dates witness it 13.4× more than the median foreign plant.

**And the residue's two halves point in opposite directions, which is itself the finding.**
The 2,832 genuinely new contigs assembled from unplaced pairs carry **11.7% RdRp against
0.70%** for a length-matched control, dominated by Leviviridae replicase — they look viral.
The 200 highest-mass unidentifiable contigs are **less coding** than length-matched ones
(0.604 against 0.818) and lead every pile on Rfam — the deepest unnameable sequence is
non-coding and not a hidden virus. *"Not ribosomal" is scoped to a threshold, not
established*: those 200 read a median 0 matching bases against SILVA where true rRNA contigs
all clear the line, and that instrument cannot see divergent rRNA.

**One row per surviving pair, un-thresholded, each field with a shuffled null and a
known-positive comparison beside it** (`closest_relative`, `frame_evidence`, `gc`/`entropy3`,
`repetitive`, `artefact`, `chimaera` with its 26% false-positive rate on known background,
`motif` at the families' gathering thresholds, `mean_error_prob`, `recurrence`). **Nothing is
combined into a score, and `cannot discriminate here` is a legitimate row** — it is what
honest calibration of a 107 nt read produces about half the time.

The joint space ships as **a density with reference clouds and never as a clustering**
(§2.1). Cross-sample material is **context, never a subtrahend**: subtracting the other
libraries' contigs would make recurrence zero by construction.

**The pile is sorted into resemblance families, which is a different question from the
distance** (`families` stage, §13.1). "Assembled and unidentifiable" is one word over four
findings, and a reader of their own water cannot act on any of them while they look the
same: a gene whose closest published protein is a named virus at real distance, a gene with
no relative at all but a curated domain family on it, a gene with neither that resembles
other contigs out of the same water, and a gene that resembles nothing measured. Two arms,
because they reach different genes and only one of them returns a name: pairwise against the
published protein set reaches about half of these genes and is the only arm that yields a
nearest relative and an identity to it, while a profile scores against a family's own
position-specific variation rather than against one member of it and therefore still reads
something where pairwise is at background — measured in the sibling repository at 444 of the
532 genes pairwise missed, 83.5%. The genes neither arm places are grouped against each
other, which says *these contigs are the same unknown thing* and nothing about what it is.
Every count ships at **both** profile operating points, Pfam's own curated gathering cutoff
and a stated E-value floor, because the choice dominates the answer. Two controls, because a
null is not a bias statement: a dinucleotide shuffle of the contigs, which puts the gene
caller inside the null, and non-viral sequence, which says what the arms read on real
sequence for the wrong reason — the quantity that can be false is the claim about a virus
particle, not the family call, since Pfam is a cellular resource and a bacterial helicase
call is correct.

### 7.2 What this class refuses to claim

- **No per-read verdict, ever**, and no aggregate called novelty.
- **No novelty from the family sort.** Both its arms are searches, so a score from either
  tracks distance to the database (§1.1); a resemblance family says what a gene *resembles*
  and the identity column beside it says how far away that is. Resembling nothing in this
  atlas is not evidence of being new, and the pile was selected for being hard to identify
  by exactly the kind of search both arms run, so every placement share it reports is a
  floor. Half of the genes this repository labels as carrying no Pfam domain have a published
  relative that does carry one: for that half the family exists and the profile cannot reach
  the gene, so the gap is distance and building new families cannot close it.
- **No "matches nothing".** It always meant *matches nothing in an index that fits on this
  disk* — 86.8% of residue reads get *some* alignment, and the median one has E = 0.24 and is
  a chance match. The system says the former with an E-value and never the latter.
- **No depth claim.** A doubling of sequencing buys a second observation, not assembly depth:
  44.0% of fully unwitnessed reads gain a witness at full library and **0.3% reach depth ≥ 5**
  (41.0% and 0.3% measured on the unplaced pile itself). Below ~1 in 100,000 anything needing
  two observations of a molecule has nothing to work with.
- **No identity.** This is the honest gap of §1: for the pile sequence cannot name, we have
  distance and no identity. Structure is the candidate instrument and it is in flight in
  another thread (§12.2).

---

## 8. Calibration, controls and operating points

**Every score is referenced to this sample's own background.** The shuffled nulls, the
subtracted-read comparisons, the chimaera false-positive rate and the error profile are all
recomputed per sample. A threshold imported from another run is a threshold measuring the
other run.

This stopped being a precaution and became a measurement. Two RNA libraries from **the same
plant, the same group, the same naming series, eight months apart**: rRNA **38.0% → 67.1%**,
Kraken2 PlusPF-16 at confidence 0.1 **22.7% → 40.7%**, virus-identifiable **12.0% → 6.5%** as
ribosomal sequence crowds it out. **So every removal percentage in this repo is a statement
about one sample on one day** and is read as "on SRR23973193", not as a property of the
method. Drift is the biggest caveat on every figure.

**A null is not a bias statement, and a number needs both.** A null says what a field reads
on meaningless input; a bias statement says what it reads on *real* input for the wrong
reason, and only the second can be removed by a control. Every field states the **direction**
of its bias and the control that removes it, or the direction alone where no control exists.
Read the control first: three publishable-looking results on one day were wrong until their
bias was named, and the tell in all three was the control moving with the test.

**The bugs to watch are the ones that fake a result**, and the common shape is **a default
where a refusal belongs**:

- **the shuffle fallback** — a dinucleotide shuffle whose Eulerian walk dead-ends returned
  its input, so real sequence entered the null. It can only move the null *towards* the test,
  which makes "null scored zero" conservative and **"test and null are indistinguishable"
  the dangerous shape**: two kills were withdrawn. Dead ends happen in repetitive sequence,
  which is also what throws chance alignments, so 2.85% contamination supplied 100% of one
  null's hits. One shared module now (`shuffle_control.py`), raising rather than falling
  back, with a tripwire test on any new shuffle;
- a chimaera test that never ran and wrote `0.0`;
- a stage that silently skipped a missing index;
- an unexposed block stride that left two of five seeds reading nothing.

So: **controls, search-output parsing and provenance come from shared modules, imported,
never re-typed** (`shuffle_control.py`, `search_hits.py`, `provenance.py`), each raising where
a copy used to fall back. A stage whose reference data is absent writes
`status: "skipped"` with the reason and the run is marked incomplete; it never falls back to
a cheaper index and reports the number as if it were the real one, and it never guesses a
sample's reference.

**Every arm the tool can run, it runs: there is no control that waits to be asked for.**
Two of them were opt-in and were therefore not run. The **divergence ladder** — a real viral
genome walked away from itself and spiked into this library's own background — is a
production stage and not validation, because the distance in it is one this run fixes rather
than one a depositor fixed: it assumes nothing about the water and measures this instrument
against this background, which is what every sensitivity sentence otherwise asserts. Its
genome must be absent from the sample's own assembly, which no reference set can know, so the
stage cuts candidates out of the nucleotide release into windows, maps them against the
contigs this run just produced, and takes the first clean one, recording every candidate it
rejected and why. Where no candidate in the band is clean the stage fails with that reason,
because a ladder run against resident sequence reads as sensitivity the tool does not have.
The spike is written with **this library's measured instrument** — the modal length of each
mate and the per-base error rate its own Q strings imply, the latter an upper bound
conservative by about 2.6× where it has been checked — rather than with the two rates and the
one read length measured on SRR23973193 in 2026, which were defaults inside the stage script
and reached every library through them. The **search fields' shuffled arm** is the second: the
per-read report searched the residue and the subtracted reads against both protein indexes
and never the shuffled copies it was already building for the composition fields, so the
significance-floor figure had no control row and two fields were reported as unable to
discriminate for want of a comparator. That arm is a dinucleotide shuffle, the harder of the
two, and it is labelled as such beside the mononucleotide null the composition fields use:
they are different draws and must not be read across one figure.

**Sign flips, found twice, so every field states its direction measured on known material:**
"the unmatched half returns to the same subject" fires 8× more on *identified* contigs, and
the coverage-shape family has **familiarity polarity** — 0.78 AUC that means *already seen*
(a within-read depth step marks sequence shared between molecules, +0.577 with the number of
distinct contigs a read aligns to, not a junction).

**Five seeds give an honest range and a useless variance.** The min–max is an observed
spread, not an estimate of dispersion, and it reverses sign off a run's own seeds: the
inflation reading 1.44 and 1.61 over the whole library's 87 windows reads 0.65 and 0.44 off
five of them. **Any correction factor comes from the full series, never from the run's own
seeds.** The five cascade blocks are **contiguous blocks of one flow cell**: location is fine
(within 0.14 points of the whole library on every class) and dispersion is not
(**overdispersion 1.57× on identified, 1.43× on rRNA**, adjacent blocks correlated at +0.28),
so those Wilson intervals are that much too narrow and the design effect is applied and shown
beside the interval. The residue classes are nearly clean at 1.13–1.15×.

**The sample's own assembly is versioned.** It is the most powerful thing the tool subtracts
and it is produced at run time, so it gets an identifier, a digest and a manifest entry, and
every removal number names the assembly version that produced it.

**The mates are not interchangeable** and any pair-symmetric field inherits that: 107 against
93 nt is 76 scorable 31-mers against 62, and the mate direction asymmetry in linkage is
**entirely length** — matching the lengths turns 2.311/2.653 into 4.093/4.087 and nearly
doubles recovery. Report per mate, or show the length-matched control.

Plus the repo-wide rules: `--seed`, a run manifest beside every result (seed, git SHA,
**`script_sha256`** taken when the manifest is written, parameters, timings), release builds
for timings, five seeds minimum for a headline, spread reported rather than averaged away,
percentages of read pairs, figures generated from committed files and never hand-written.

---

## 9. Declared blind spots

Measured, not cautious, and the tool states them in its own output
([`blind_spots.json`](blind_spots.json) travels into every run directory).

**Four walls.** Nothing below ~1 in a million. No recognition past ~10–20% divergence, and
the band is stated at **protein** level because a nucleotide band does not transfer. Reads
find kin only to ~1 in 100,000. The unplaceable residue sits at **median depth 1**.

**Detection below about one in a million is not available at all.** At that abundance a virus
contributes ~8.7 read pairs in an 8.7 M-pair run. Detection is abundance-limited;
**characterisation at depth is where the 1–5% divergence band sits**, and that is the honest
headline.

**Dimensionality does not move either wall.** The recognition limit is a property of the
indexes, not of the decision rule, so adding axes cannot shift it; and at one in a million
there is nothing to aggregate.

**Recognition stops between 10% and 20% divergence, partly because of read length.** The
holdout spike — three real genomes simulated into this library's own measured insert
distribution and error rates, walked away from themselves, pushed through every index:

| divergence | spike pairs surviving tier 1 |
|---|---|
| 0% | 0.0% (0.0–0.0) |
| 5% | 0.6% (0.0–2.0) |
| 10% | 12.7% (6.4–19.2) |
| 20% | 82.2% (73.8–89.8) |
| 30% | 99.5% (98.2–100.0) |

Which tier does the recognising, as removal falls away:

| divergence | sample's contigs | Kraken2 viral | PlusPF-16 | viral proteins | Swiss-Prot |
|---|---|---|---|---|---|
| 0% | 65.5 | 100.0 | 64.0 | 97.5 | 97.5 |
| 10% | 21.8 | 28.1 | 0.4 | 82.9 | 83.0 |
| 20% | 0.2 | 0.0 | 0.0 | 17.4 | 17.6 |
| 30% | 0.0 | 0.0 | 0.0 | 0.5 | 0.5 |

**The nucleotide side dies first and the protein index is the last thing standing** — the
argument for keeping a protein tier in a cascade whose cheapest tiers are nucleotide. Read
the rungs as **ordinal**: uniform substitution is a crude model of real divergence. And on the
clean holdout the sample's own assembly removes 0.0% at every rung (§3d), so the per-genome
table is the one to read.

**Removal is a lower bound on "known".** An index cannot distinguish sequence with no
relative anywhere from sequence whose relative sits below the matching threshold.

**Subtraction is not free.** SURPI+ measured pre-processing removing 0.43% of true viral
reads, and at a one-in-a-million target a small false-removal rate matters more than the
headline removal.

**The cost curve has not flattened, so the far end is not quoted.** Each tenfold step of
protein index still buys ~20 points at the largest size reachable here; the nucleotide
reference ladder's last doubling still buys 15–26 points, but that instrument is weak and we
say so — reads concentrate over few taxa (top taxon 49.0% of classified reads, top ten
86.4%), so a step is largely one dominant taxon being in or out. Measured points only.

**Background is a baseline too.** Anything rising well above the panel's own level gets
reported, not removed — and the growth detector as built **points the wrong way**: the 100×
tail is 14× commoner in sequence most of the panel also carries, so it finds a common
organism blooming locally. The pooled contig growth figure is an artefact and must not be
quoted (93.2% of tier 2 contigs have zero panel depth under them).

**Provenance gaps, stated rather than tidied.** No cascade manifest carries `script_sha256`
and `subtract_known/`'s five seeds sit under three SHAs, two `-dirty`; the 77.10% headline is
read from `subtract_recut/`, whose five seeds share one clean SHA. `linkage_census/`
manifests name SILVA though the census never read it.

---

## 10. What is measured — the provenance index

Load-bearing numbers and where each comes from. Nothing else in this document is a claim.

| claim | where |
|---|---|
| Identification removes 77.10% (77.02–77.28, 5 seeds); residue 22.90% | `results/subtract_recut/` for the number — five seeds under one clean commit; `results/subtract_known/` for the report and the earlier mixed-commit run (`results/PROVENANCE.md` §2) |
| The subtrahend is identification, not assembly — 85.9% against 77.0% | `results/holdout_cascade/` |
| The sample's own assembly is the most efficient index (+30.33 marginal) and removes 0.0% of a genuinely novel virus | `results/subtract_known/`, `results/spike_holdout/` |
| Residue size spans 8.79 points on assembler path flags; recovery does not move | `results/path_settings/` |
| The holdout assembles at 96% breadth and is removed as known at 66.5% / bitscore 812 | `results/holdout_cascade/` |
| Identity ordering is actively wrong (93.46th percentile); coverage gives a 69-contig cell | `results/holdout_cascade/` |
| Whole-contig identity is not a property of the contig — 17.4 points median gene spread, 24.3 on the holdout | `results/divergent_contigs/`, `results/holdout_cascade/` |
| The role ordering is paired and holds on 122 of 131 contigs; neither reference abundance nor alignment length explains it | `results/conserved_positions/` |
| "Identified" spans eighty points: 4.27% of 10,172 contigs at 90%+ identity, 90.2% below 70% | `results/divergent_known/` |
| The gene spread is 12.8 against 2.45 and survives matching on gene count | `results/divergent_known/` |
| Existence of a protein alignment is the calibrated readout: 0 of 11,361 dinucleotide shuffles, 89.53% of real contigs | `results/divergent_known/` |
| The coverage-explained gap has no shuffled null; its rate on identified background is median 0.38, p99 46.2 | `results/divergent_known/` |
| Nucleotide against protein at read level is a crossover — nucleotide ahead at 0.08% divergence (99.75 vs 88.28), protein ahead at 30.3% (29.63 vs 18.91); the reverse of the contig ordering is withdrawn | `results/pair_search/` §6, correcting `results/holdout_run/` |
| The pair is not the unit a search scores: 0–8 rescued per 1,000 against 10–261 lost, in every mode and at every level | `results/pair_search/` |
| A mapped-depth figure is not evenness — the holdout's 452× is ~67× end-to-end, 95.4% of its reads at one position | `results/pair_search/` §6 |
| Per-read identity flatters by 12.8–13.6 points; coverage is the control; contig-level identity is unbiased | `results/holdout_run/`, `results/holdout_cascade/` |
| Merging the mates takes 20%-divergence recognition from 10.5% to 38.4%; the null stays at 0.0% | `results/profile_reach/`, `results/weak_hits/` |
| Nothing beats the production search — 11 arms, identical to the decimal; the constraint is the significance statistics | `results/reach/` |
| Structure reads fold, not distance (32.6% against 31.2% on near-reference) | `results/reach/` |
| No single-read axis discriminates (largest standardised difference 0.40); joint space +0.013 AUC; no clusters | `results/residue_fields/`, `results/residue_structure/` |
| Mate-2 prefix mode exactly 14 in 5/5 seeds, two operating points, 1.7 points apart | `results/nontemplate_prefix/` |
| Depth decides, not the pile label: 8.5 points at depth 1 after a 512-library union | `results/crossplant/` |
| 21.5% against 0.9% absent from the plant's other dates at matched depth | `results/recurrence/` |
| Residue is thin, recurring, not artefact: median depth 1, artefact under 1% | `results/residue_census/` |
| Host confidence maxes at 0.40 over 41,829 subjects | `results/full_residue_search/` |
| Below ~3.8% divergence every assembler fuses lineages; MEGAHIT separates from ~5% | `results/pair_ladder/` |
| Blocks are contiguous: overdispersion 1.57×/1.43×, design effect applied | `results/block_position_bias/` |
| 81.74% of the genes on unidentified contigs land in a curated Pfam family at the gathering cutoff; 86.63% at E<1e-3, where the shuffled null goes 0.00% -> 3.32% | `results/family_sort/` |
| The profile rescues 81.49% of what pairwise misses on real contigs, against 83.5% predicted on surrogate relatives | `results/family_sort/` |
| 3 of 2,722 unidentified-contig genes carry a viral structural role; the largest block is 435 ribosomal-protein genes | `results/family_sort/` |
| The cascade removed 5,804 contigs of 45,180 on the evidence of a viral protein hit and reported none of them; median identity 41.1%, median coverage 0.80, 2,902 at family-level distance | `results/viral_calls/` |
| The shipped viral call set re-derives from clean to the integer at every stage — 5,795 bare, 1,133 after the region contest, 742 shipped, 110 -> 32 and 8 -> 4 on the two real-background arms, 0 on the shuffled library, withheld genome kept at 66.5% / 812 bits | `results/tool_adjudication/` |
| 14 of 742 shipped calls were scored by geNomad, Jaeger and VirSorter2 and called by none (123 over the two comparators whose scored sets are established; 383 called by no comparator once refusals are allowed for) | `results/tool_adjudication/` |
| hapax-only calls are shorter, not more divergent: median 430 nt and 46.7% identity against the shared calls' 729 nt and 43.1%, and mobile-element shapes are 3.4x over-represented (8.6% against 2.5%) | `results/tool_adjudication/` |
| 15 of 383 hapax-only calls carry a viral-role Pfam family at the gathering cutoff, against 0 of 383 length-matched real non-viral contigs, 0 of three shuffled nulls and 99 of 359 shared calls | `results/tool_adjudication/` |
| Kraken2 has an opinion on 32 of the 742 shipped calls and places 9 under Viruses, none of them in any hapax-only strict set | `results/tool_adjudication/` |
| On the 11,491 unidentified contigs the comparators call 733 that hapax does not, and hapax calls 0 — by construction, the pile being defined by failing the search the route calls from | `results/tool_adjudication/` |
| 4,850 of those 5,804 have a higher-scoring Swiss-Prot hit, so one evidence row per contig deleted the viral evidence before any class could be read off it | `results/viral_calls/` |
| The viral route's false-call rate on real non-viral sequence from the same water: 0.25% on 10,906 ribosomal contigs, 17.4% on the 7,037 contigs Kraken2 placed outside Viruses | `results/viral_calls/` |
| At the project's own operating point (r20, ~50% aa identity) the protein tier keeps **100%** of a twelve-genome panel and **93.3%** with those genomes held out of its index, against geNomad 50.0%, VirSorter2 45.0% and Jaeger 16.7% at best; every tool's shuffled rung is 0.0% | `results/bench_matched/` |
| **"Held out of its index" is not a holdout for about a third of a panel**, and `results/public_bench/`'s leak census is what shows it: applied to a `self` removal, **30.6%** of the distant-range panel still has a ≥95%-identity relative left in the index. So the held-out columns above and in `results/dna_arm/` are an upper bound on retention by an amount that was never measured, for the reason `results/opensource_bench/` already stated in words - a relative one species away is almost as good as the record itself. Removing an accession is not removing a sequence | measured by the distant-range thread (hapax PR 82); census from `results/public_bench/` |
| **On DNA the margin is real and the comparator is VirSorter2, not geNomad.** On 40 genomes across 33 families, at r20 (realised median 49.8% aa identity), hapax keeps **100%** of the 20 DNA genomes with its own removed from its index against VirSorter2's **89%** and geNomad's **77%** at full markers and its highest documented search sensitivity (`annotate -s 7.5`), both with nothing removed — so ~11 points, not the 26 a geNomad-only comparison gives | `results/dna_arm/`, panel declared in `experiments/dna_panel.json` |
| **The published RNA headline was partly a marker-set artefact and is withdrawn.** geNomad's reduced 42,098-profile set costs **40 points** of r20 RNA retention (44% against 84% on the full 227,897-profile set, 86% at `-s 7.5`); `100 against 36` becomes **96 against 86** | `results/dna_arm/`, correcting `results/bench_matched/` |
| **The FILTER presets trade the null one-for-one; the SEARCH knob does not.** geNomad `--relaxed` 95.5% retention / 60.5% shuffled null; VirSorter2 at `--min-score 0 --min-length 0 --viral-gene-enrich-off` 96.5% / **91.0%**, r00 unmoved, and **100.00% of the real background it could score**; Jaeger's `--rc`/`--pc` move nothing (argmax). The exception is `genomad annotate -s 7.5`, never moved in this repo before: r30 54.0% → **62.5%** and r40 16.5% → **29.5%** for a null of 0.5% → 1.0%, so it is free and it is geNomad's number from here on. The mechanism is structural: geNomad's decision is marker enrichment over genes and an RNA virus is one polyprotein — 1 gene, 0–3 markers, against DNA's 2–382 genes and 0–102 markers | `results/dna_arm/` (§11.22, §11.24) |
| **Where hapax loses: DNA with the neighbourhood gone.** At the `id30` tier — every index protein ≥30% identity to the panel removed, 98,396 of them — VirSorter2 beats hapax on DNA, **89% against 81%** and 77.1% against 45.7% length-matched, with its null still 0.0%. hapax's aggregate at that tier hides it against VirSorter2 (72.5% against 63.5%) because VirSorter2 gives up the RNA panel, while **against geNomad the aggregate goes the other way: 72.5% against 79.0%**, hapax ahead on DNA (81 against 74) and twenty points behind on RNA (64 against 84). At the tiers that match the real question — `self` and `id50` — hapax reads 100% DNA | `results/dna_arm/` §4b |
| A **length confound** runs through any DNA-against-RNA split on this kind of panel: the 20 DNA genomes' median is 41,724 nt against the RNA panel's 7,478 nt, and every tool benefits from length. Under length matching at ≤10 kb geNomad's DNA retention falls 77% → 48.6% at `-s 7.5` (74% → 40% at the default) and hapax's `id30` split **reverses** (81/64 raw → 45.7/57.1), so only the matched column is quotable about type | `results/dna_arm/` |
| ~~**The margin is an RNA margin.** At r20 geNomad keeps 35.6% of the RNA, Jaeger **0.0%**~~ — **WITHDRAWN 2026-12-04.** Both figures were artefacts of uniform random substitution. On 934 RefSeq genomes deposited after every tool's database snapshot, geNomad reads **88.1%** on RNA against 83.7% on DNA — slightly better on RNA, the opposite sign — and Jaeger 13.0–23.0%, low but not zero. The overall margin survives (hapax 97.5% against geNomad 86.4%); the "far better on distant RNA" framing does not | **`results/public_bench/`** and **`results/dna_arm/`** supersede `results/bench_matched/` here, from two directions measured the same day; the panel declaration in `experiments/panel_genomes.json` stands for the ladder's other columns |
| On real post-snapshot divergence hapax calls **97.5%** of 934 genomes (RNA 93.8, DNA 100.0) with its index truncated to the same date, and **93.0%** (RNA 85.6) with all 76 of the query set's ICTV families removed, shuffled flat at 0.0% at every index date. A time split is **not** a divergence split: 26.3% of that query set still has a ≥95% identity hit at the leak-free date, and only the family holdout reaches this project's 47.8% operating point (median 44.8) | `results/public_bench/` |
| geNomad's **shuffled null is not zero** — 3.2% of 934 shuffled genomes, 6.6% at the 3 kb band — where hapax's is 0.0% on every arm at every index date. Any geNomad sensitivity number is read beside it | `results/public_bench/` |
| The region contest reproduces on a negative set `results/region_contest/` never used: **189 of 377** plasmid false calls removed at **0 of 911** whole-genome sensitivity cost, 38.1% → **18.9%**. geNomad's **0.6%** on the same arm still beats it ~30x | `results/public_bench/` |
| That 18.9% is the contest alone. **The shipped route — contest plus subject witness — reads 13.77%** on the same 995 fragments, so the gap to geNomad is **23x**, and the witness's first measured sensitivity cost is 7 of 245 external dsDNA phage fragments | `results/plasmid_calls/`, completing claim 7 of `results/public_bench/` |
| The surviving plasmid calls are the mobile gene pool: 45 of 188 name a transposase, 8 a ParA-like partition protein, 6 an integrase, 6 an invertase; **77 of 188 have no cellular hit at all**, and 15 name virion genes and are phage-plasmid content | `results/plasmid_calls/` |
| **A quarter of that negative set is not a plasmid-only label**: 264 of 995 fragments come from records carrying viral evidence AWAY from the scored fragment, 61 of them from records a published catalogue calls phage-plasmids, and geNomad's own classifier calls 53 of the 1,000 whole records viral while calling 0.6% of their fragments viral | `results/plasmid_ambiguity/` |
| **The shipped route reads 10.94% (80 of 731) on the adjudicable stratum against 13.77% on the population as labelled** — so label ambiguity is **21% of the 13.2-point gap** to geNomad and no more; the residue there is still the mobile gene pool (33 of 80 named mobile-element genes, 2 virion genes) and no arm's exchange rate against real phage detections improves on it | `results/plasmid_ambiguity/` |
| The tiering instrument is calibrated both ways: **94.25%** of 400 real phage records carry a virion hallmark, **0** of a dinucleotide-shuffled twin, and the catalogue's own `P-P` and `Plasmid` classes separate **96.72% against 18.01%** | `results/plasmid_ambiguity/` |
| **A mobile-gene FAMILY gate is the first rule on this arm whose exchange rate beats what ships**: refusing a call whose winning subject carries a mobile-element Pfam family at the curators' gathering cutoff, where no other surviving row names a virion-carrying subject, removes **30 of 137** shipped calls (13.77% → 10.75%) and **25 of 80** on the adjudicable stratum (10.94% → 7.52%) for **2 of 238** real dsDNA phage fragment calls — **3.57 points per % phage lost on the 188 contest survivors against 1.79** for the subject witness and 2.87 for the name test. Free on every other positive arm measured: 1 of 910 whole genomes, 0 of 874 and 861 fragment calls at two index dates, 0 of 365 RNA calls, 0 on five shuffled arms | `results/mobile_gene_gate/` |
| **A profile does NOT travel further than a description here, and that was the premise**: on the same 137 calls the Pfam instrument reaches **1** call the RefSeq description misses and misses **11** it catches (8 of them `ParA-like partition protein`, whose two Pfam families are curated as superfamilies and were dropped by the word audit). The gate wins on specificity, not reach; the prediction that said otherwise is recorded as wrong | `results/mobile_gene_gate/` |
| The gate is **additive, not a second copy of the witness**: 28 of its 58 removals on the 188 contest survivors are also the witness's, 30 are not. A size-matched random gate removing the same 32 of the pooled 375 calls costs **14–26** phage calls over 200 draws; this one costs 2 | `results/mobile_gene_gate/` |
| The two withdrawals agree on the conclusion and disagree about the cause, which bounds both. `results/dna_arm/` attributes 40 of the missing points to geNomad's reduced marker set (44% → 84% on the full one at r20). `results/public_bench/` ran the **reduced** set and still read **88.1%** on real post-snapshot RNA deposits — so on real divergence the marker set cannot be most of it, and the substitution ladder was the larger artefact of the two | `results/public_bench/`, `results/dna_arm/` |
| **hapax loses on specificity, worst to geNomad: 17.53% against 0.16%** on the 7,046 Kraken2-named contigs, and no point on a declared 6x10 grid reaches any competitor's rate on that arm, so six of eight matched comparisons are refused | `results/bench_matched/` |
| Jaeger at its defaults scores **126 of 7,046** contigs on that arm, shortest 2,000 nt, so it answers for 0 of the 6,777 under 1,500 nt and its published 3.48% describes 1.8% of the arm; relaxed it reaches 2,797 and still declines everything under 500 nt. geNomad scores all 7,046 down to 200 nt | `results/bench_matched/` |
| The arm is what the library looks like: **median contig 450 nt, 96.2% under 1,500 nt**. hapax makes 178 viral calls on the 1,500 shortest contigs of the production assembly, at higher median identity (43.2% vs 34.4%) and coverage (0.82 vs 0.42) than the long arm | `results/viral_calls/` |
| **Asking which index explains a REGION cuts the viral route's false-call rate 11-fold at no measured sensitivity cost**: 17.53% to 1.56% on the 7,046 Kraken2-named contigs, 0.25% to 0.07% on the 10,906 ribosomal ones, 5,795 to 1,133 calls on the production assembly, with every ladder rung identical before and after on both the in-index and held-out arms, RNA and DNA alike, and the withheld genome of `results/holdout_cascade/` kept with its published numbers | `results/region_contest/` |
| 92.5% of those false calls were regions a **cellular** protein explained better, at a median bitscore margin of 109 - so it was never a threshold being too low, and the calls' identity quartiles (32.9 / 40.2 / 50.0) are why no global floor reaches a competitor's rate | `results/region_contest/`, `results/bench_matched/` |
| **Most of what survives the region contest, on contigs long enough to show it, is prophage-shaped**: 57.7% of the 26 survivors >= 1,500 nt carry cellular protein outside the called region against 14.3% of the 84 below it, so the residual 1.56-1.80% is not well described as the rule's error rate. The uncontrolled figure reads 24.5% and is a confound - the survivors' median contig is 634 nt, where there is no room for a host gene AND a viral island | `results/region_contest/` |
| The rule only works against the **de-contaminated** comparator: with Swiss-Prot as shipped it costs 58 points of r20 RNA retention for 0.11 points of specificity, which is the arm that proves the contest can reject a genuine virus | `results/region_contest/` |
| Swiss-Prot is **3.14% viral by entry** (18,111 of 576,073) and on the ladder **5,982 of 5,982** of its significant rows hit one of them, so a viral-share ratio using it as the cellular side reads ~0.50 on a genuine virus by construction. With those entries removed the same genomes read **1.000 at every quartile**, all 323 of 323 above 0.9, against 0.000 on both background arms | `results/bench_matched/`, control declared in `experiments/reference_classes.json` |
| Which committed claims rest on a null that did not shuffle, and which way it points | `results/fail_loudly_audit/SHUFFLES.md` |
| Half the pile was identifiable by a declared index the run never opened: 24,442 -> 11,491 contigs, 52.99% at median 56.1% identity over 87.9% of the contig | `results/redefine_pile/` |
| A declared protein index absent from disk was skipped and the stage exited 0; `protein_dbs` recorded what existed, not what was asked | `results/redefine_pile/`, fixed in `tests/test_contig_indexes.py` |
| Family placement on the pile is 35.79% at the gathering cutoff once it is defined against both declared indexes, not 81.74%; the 435 ribosomal genes go to 0 and all 3 viral structural calls survive | `results/redefine_pile/`, over `results/family_sort/`'s committed table |
| The contig protein tier's bitscore 50 sits clear of chance and 30 does not: 0 of 24,442 dinucleotide shuffles at 50, 7 at 40, 2,740 at 30 | `results/redefine_pile/` |
| Named sequence from the same assembly places at **92.02%** at Pfam's gathering cutoff, so the pile's 81.74% was 10.3 points **below** sequence the cascade could already name and was never evidence about the pile | `results/known_positive/` |
| The redefined residue places at 35.79%, **56.2 points below the known positive**, confirmed by an independent HMM pass rather than a subset of a committed table | `results/known_positive/` |
| 81.74% reproduces exactly (2,722 genes, 2,225 placed, 0.8174) on a Pfam atlas assembled per family from the InterPro API, `sha256_16 8918fdb274e52f5d` against the bulk release's `4f86f23f7d673cf6` | `results/known_positive/`, re-run of `results/family_sort/` |
| The gathering cutoff reads 0.00% on three independent dinucleotide-shuffled arms while E < 1e-3 reads 3.32%, 6.39% and **14.39%**, the worst on the smallest arm, so the residue's 59.96% at E < 1e-3 is unreadable and 35.79% at gathering is not | `results/known_positive/` |
| The profile rescues 89.79% of pairwise misses on named sequence and **33.47%** on the residue: "a profile reaches what pairwise cannot" is a third true in the regime the tool is for | `results/known_positive/` |
| The viral-role channel fires 98 times on named sequence (`Phage_mat-A` 29, `Levi_coat` 14, `Rhv` 5, plant and phage capsids) against 3 on either pile, so it detects real viral structure and the pile has almost none | `results/known_positive/` |
| Family placement ordered against measured divergence is a calibration of **database proximity**: full atlas 0.957 / 0.830 / 0.709 / 0.437 / 0.206 at 100 / 88.8 / 78.3 / 59.6 / 44.2% realised protein identity, adjacent rungs non-overlapping | `results/divergence_calibration/` |
| With the query's own 182 families held out at scoring time, placement collapses to 0.181 / 0.169 / 0.084 / 0.038 and **5% does not separate from 10%**; `family_bits_per_pos` is flat within spread from 10% on and **rises** above the full-atlas figure at 20-30% by survivorship | `results/divergence_calibration/` |
| Mutation fragments ORFs, so the placement-share denominator rises to **1.94x and 1.97x** the reference ORF count at 5% and 10% before falling to 1.14x: a share quoted against a divergence needs its arm's ORF-survival ratio | `results/divergence_calibration/` |
| The published virus identifiers do not explain the residue away: on the 11,491 redefined unidentified contigs geNomad's full marker set calls **66 (0.57%)** against **0** on the same contigs shuffled, Jaeger calls 682 (5.94%) against 63 (0.55% of asked, 2.08% of scored), and the cascade's protein tier calls 0 | `results/opensource_bench/` |
| Operating points dominate tool choice by an order of magnitude more than tool identity: one Jaeger flag moves its coverage 27-fold (658 to 17,884 of 45,180 contigs scored, and `--min-len` alone is silently overridden back to `--fsize`), and geNomad's marker set moves 30%-divergence retention from 21.7% to 53.3% on identical database builds | `results/opensource_bench/` |
| A homology-free CNN and a marker classifier agree on the residue **4.6x** above what independence gives at their measured rates, and still share only 18 of 66 and 682 calls (Jaccard 0.025): real agreement, not a consensus | `results/opensource_bench/` |
| The protein tier's divergence curve is homology to surviving relatives, not memorisation: holding out the ladder genomes' own proteins (147 of 157 dropped, 722,676 kept) moves it from 100/100/100/100/100/91.7 to 100/93.3/96.7/93.3/91.7/76.7 across 0-40% substitution | `results/opensource_bench/` |
| The contig-length floor is redundant with the 60 aa one — 176 of the 327 pile contigs under 300 nt carry a gene above it — so the family sort runs with **no contig floor** and scores all 11,491 contigs of the redefined pile | `results/family_floor/` |
| Placement at a fixed cutoff runs from **31.9% at ≤100 aa to 47.4% at 251–400**, so one pile-wide null is calibrated by the long genes and a short-gene share read against it is not a measurement. Every placement share is therefore read against a shuffled null **in its own gene-length band** | `results/family_floor/` |
| Of the 11,015 contigs the 1,000 nt floor hid, **3,235 (29.4%) carry a call that beats its own band's null**; 7,780 stay unknown | `results/family_floor/` |
| At the gathering cutoff the per-band control reads **1 false placement in 8,299 shuffled genes**, in one band, against 0.49–0.71% at E < 1e-3 — so the floor can come down at the first operating point and not the second | `results/family_floor/` |
| **22 genes carry a viral structural role raw, 12 survive their band's control, and 10 of those 12 sit on contigs under 1,000 nt** (ssRNA phage maturation and coat proteins, 339–809 nt), so the published census missed them for want of asking rather than for want of signal | `results/family_floor/` |
| **A band-wide maximum over `family_bits_per_pos` is not a control.** It is a ratio, so the maximum is set by the shortest model the null hit: one 13-position repeat (`CXCXC`, PF03128) at 1.2737 withdrew 1,557 of 1,758 real calls against models of median length 127. The channel judges a call only against null placements on models within 2× its own and declines where there are none; both readings are reported (3,437 matched, 1,947 band-wide) | `results/family_floor/` |
| **The only exact partition of the production assembly**, mutually exclusive and asserted to sum in contigs AND in bases: 742 reported viral calls / 5,062 viral hits the gates refuse / 14,934 named background / 12,951 named by the index the run never opened / 3,361 residue contigs with a family / 58 structural only / 173 whose own control could not keep the call / 7,899 nothing reached = 45,180 | `results/contig_fates/` |
| The 12,951-contig Swiss-Prot slice is **counted, not subtracted**: the generator refuses unless that set is disjoint from the 20,738 the cascade named and the 11,491 that survive, and unless the three tile the committed 24,442 exactly | `results/contig_fates/`, over `results/redefine_pile/` |
| **Nothing in the residue is too short for the instrument.** A 60 aa gene needs 183 nt and the assembler's floor is 200, so all 2,802 residue contigs with no gene called are ones the gene caller looked at and declined; length explains the placement RATE (20.18% at ≤299 nt to 37.78% at 750–999) and not whether anything could be asked | `results/contig_fates/`, `results/family_floor/` |
| **Low complexity is not what the residue is.** Over the 8,130 unplaced contigs the tandem-repeat channel's MAXIMUM (0.6393) sits below its bar (0.80) and the 16-mer duplicate channel clears 0.50 on 78 of 7,869; the reference-free join flag, 95% sensitive on planted joins, fires on 1 | `results/contig_fates/`, `results/unknown_census/` |
| A mobile-element shape is **undeterminable where nothing placed** — 64 genes on 64 contigs by family description, and no description to read on the other 8,130 — so it is reported for the placed residue and is not a category of any partition | `results/contig_fates/` |
| A calibrated 3Di structure-token profile reads **0.374** of held-out superfamily members below 10% identity at a matched 1e-3 false-positive rate, against **0.082** for a properly served amino-acid profile and 0.293 for the same tokens through HMMER's amino-acid calibration — and **loses above 20% identity** (0.404 against 0.665) | `ramics/cognate` PR 12, `notes/deep_families.md` §9-§10; 1,803 SCOPe ASTRAL-40 superfamily-holdout splits |
| The calibration is the prior, not the aligner: of the 0.409 gained below 15%, the mat3di emission prior is 0.211, the 3Di-aware training alignment 0.007 and not significant, and a 3Di null with an amino-acid prior is **worse** than the fully amino-acid arm | `ramics/cognate` PR 12, `notes/deep_families.md` §10c |
| Foldseek's own aligner beats every profile in every identity band (0.645 below 10%) and needs coordinates a contig does not have, which is the only reason the token route exists | `ramics/cognate` PR 12, `notes/deep_families.md` §9 |
| **65 of the 322 residue genes, 20.19%, place in a SCOPe superfamily** across 32 superfamilies and all six classes, with **0 of 176** length- and composition-matched null ORFs at the same imported threshold (loudest 64.39 bits against 94.85, a 1.47x margin, a third of the headroom a token-space null implied) | `results/structure_sort/` |
| An imported operating point is an assumption about a population and one of these failed it: at the threshold cognate fitted for the *amino-acid* arm, 28.1% of shuffled ORFs placed, so that arm's 180 placements were not placements | `ramics/cognate` PR 12, `runs/deep_families/hapax_structure_nofilt_s1/` |
| A fixed bit threshold is a length filter — 1.4% placed at <=150 aa against 40.0% above 400 — and the per-contig matched null is what says that is sensitivity and not false positives | `results/structure_sort/` |
| ProstT5 writes the query tokens from sequence and agrees with observed 3Di at **0.47** per residue on viral chains against 0.64 on bacterial ones, release date measured to be worth nothing; so the caveat on every structural call here is "viral", not "memorised" | `ramics/cognate` PR 12, `runs/deep_families/prostt5_holdout_s1/` |
| Of 45,180 contigs, 33,689 are identified and 11,491 are not; of those, **11,015 are under the family sort's 1,000 nt floor and were never asked**, 187 of the 400 asked already had a gene placed, 213 had nothing, the structural profile clears **58** of those, and **155 contigs were asked and nothing resembles them** | `results/structure_sort/`, over `results/redefine_pile/` and `results/family_sort/` |

| The pile of contigs with no family call is **not redundant**: 8,130 contigs are **7,767 components** at 0.50 21-mer containment, against length-matched named contigs of the same assembly at 1,976 of 1,997 and **0 edges** on a dinucleotide shuffle — so a contig count is very nearly a distinct-piece count | `results/unknown_census/` |
| The pile is **not the assembler's joins**: a reference-free two-parent test that catches **477 of 500 planted joins** and fires on 2 of 1,933 intact named contigs fires on **1 of 7,869** pile contigs. It only sees a join whose **both parents also assembled separately**, so the rate is a floor | `results/unknown_census/` |
| **3,967 of the pile's 5,518 genes beat the loudest dinucleotide-shuffled gene score in their own length band** — 36.7% at ≤100 aa, 80.3% at 101–150, ~99% above 250 — so 'too short to say' is a statement about the shortest band and not about the pile | `results/unknown_census/` |
| The pile holds **415 recurring protein groups** above the null arm's loudest all-against-all link, the largest **176 genes on 175 separate contigs** with essentially no member carrying even a raw sub-threshold hit, and 4,014 distinct protein-level unknowns | `results/unknown_census/` |

| The structural profile placed **95 of 332** selected pile genes (28.6%) with **0 of 196** matched null ORFs, loudest null 64.96 against the imported 94.85 threshold — a 1.46x margin that **reproduces `results/structure_sort/`'s 1.47x on a different population of the same library** | `results/structure_unknown/` |
| The recognisable structural content of the unnamed pile is **bacterial outer-membrane and transport machinery** — porins 20, periplasmic binding protein-like II 14, carbohydrate-binding domains 10 — and the pile's largest recurring group, 176 genes on 175 contigs, is an outer-membrane channel fold | `results/structure_unknown/` |
| **Seven genes carry a DNA/RNA polymerase fold with no Pfam family and no named relative at any threshold**, on contigs of 848–5,337 nt at 3–11x coverage. A fold is not a taxon: this is the 'like X' half of §1's combined signal and says nothing about distance (§11.18) | `results/structure_unknown/` |
| The false viral-call rate on real protein-coding background is **0.454%** at the shipped operating point — 110 calls to 32 on 7,046 contigs, **38.6x** below the 17.53% the protein tier shipped before `results/region_contest/` — reached by refusing a call whose *viral subject* has a better cellular explanation over the subject's own matched span, at **zero** measured cost: every ladder rung identical to the contest, all / RNA / DNA, in-index and held-out, withheld genome kept, shuffled null 0 | `results/false_call_cut/` |
| All 110 of the contest's survivors carry **exactly one** viral region at a median 637 nt, and 24 of them are mobile-element proteins; the class the cut reaches is **host genes deposited in viral records** — ubiquitin, elongation factor 2, a ribosomal protein L19p in an *E. coli* phage | `results/false_call_cut/` |
| The RNA margin is **not an RNA margin**: on the 160-genome panel at 20-35% realised identity it is **+6 of 36** against geNomad and **+9 of 36** against VirSorter2 among genomes with at most one protein having a surviving relative, and **0 of 57** among genomes with five or more. geNomad's type effect over all 152 band genomes reads Fisher p=0.27; its breadth effect reads p=0.0008. VirSorter2's type effect is significant raw (p=0.012) and vanishes inside every breadth stratum | `results/rna_margin/` |
| It is the **rule, not the index**. Giving hapax a two-region requirement against the same stripped index costs **36.5 points of RNA retention and 6.5 of DNA**, and 89 points on single-gene genomes (2 of 28 survive) — regions counted with `false_call_cut._non_overlapping`, imported, where a local greedy-by-interval-end rule read 27 and 5 points and was a floor; widening geNomad's own marker set 5.4x (42,098 to 227,897 profiles) with its rule untouched recovers **2 of 36** in the same cell. Independently, with type not varying at all, fragmentation to 500 nt costs geNomad 70 points and hapax 13 (`results/public_bench/`) | `results/rna_margin/` |
| **Counting distinct index proteins is not counting observations**: one viral gene reaches a median of 66 index proteins on the RNA side and 225 on the DNA side, so a two-subject rule costs 4.1 points of RNA where a two-region rule costs 27. The pre-declared prediction that the two-subject rule would cost >=10 points failed for that reason | `results/rna_margin/` |
| **4 of `experiments/distant_panel.json`'s 160 DNA/RNA labels are wrong.** The field is the GenBank LOCUS molecule word, which names the molecule that was sequenced, so a cDNA deposit of an RNA virus reads DNA: Kolmioviridae, Potyviridae, Botourmiaviridae, Fiersviridae. Correcting them takes hapax's RNA cell at 20-35% **off 100.0% to 98.7%** and leaves every ordering standing. All 28 single-gene records in the band are RNA viruses by lineage, so the panel holds **no single-gene record from a genuine DNA virus** | `results/rna_margin/` |
| What is left is **not all error**: 9 of the 32 survivors are at ≥97% identity to a named virus, and excluding that stratum the rate is **23/7,046 = 0.33%**, mostly transposases at 25–50% identity | `results/false_call_cut/` |
| A **60x wider** cellular comparator (UniRef50, 41,045,899 entries, viral clusters removed by taxonomy lineage) reaches **0.596%** — still worse than the 0.454% above — and costs recognition at **every** rung, including 1 of 3 DNA genomes at zero divergence: roughly **10 points of in-index and 21 points of held-out r20 retention per point of false-call rate** (§11.25) | `results/false_call_cut/` |
| **hapax's DNA deficit in the distant range is its own false-call rule, not its search.** At a measured 20–30% amino-acid identity the bare protein tier calls **90.6% (29/32)** of DNA genomes — above geNomad's 87.9%, VirSorter2's 84.8% and Jaeger's 84.8% — and the two gates take it to **78.1%**: the region contest costs 6.2 points and the subject witness 6.3. On RNA in the same band the two gates cost **0.0 points** (100% at all three stages). Both gates ask whether a *cellular* protein explains the sequence better, and a phage, a polinton or a giant virus shares genes with cellular life where an RNA virus hands the search one polyprotein — so the whole bill for a 34-fold specificity gain (16.95% → 0.50% of real non-viral background) is charged to DNA | `results/dna_gap/` |
| **The subject witness was only ever asked about one region per contig, and asking it about each surviving row is free.** The contest computes and returns every region that passed it; the witness saw the argmax, so a contig whose best row named a subject with a better cellular explanation was dropped whole. Refusing a *row* instead recovers 2 of 160 panel genomes at the band tier and 3 at `id25`, **loses nothing at any of four tiers**, holds the shuffled null at 0 on five seeds, and costs **one contig in two thousand** of real background (0.50% → 0.55%). Shipped as the default in `viral_calls.calls_from_rows`; `--no-witness-fallback` reproduces the older reports | `results/dna_gap/` |
| The fallback has **two** mechanisms and the declaration named one: a survivor list is per **HSP**, not per non-overlapping region, so it reaches another region of the contig *or* another index protein over the same region. The one RNA genome it recovered came by the second — which is why the prediction that it could not touch RNA was wrong | `results/dna_gap/mechanism.json` |
| Of the six DNA genomes still unreported in that cell, **three are an acquisition problem** (two Asgard-archaeal viruses and an algal virus with no relative the search reaches at bitscore 50), two lose the contest on **every** region, and one — a polinton — has every surviving row refused by the witness. The reachable part of the cell was one genome | `results/dna_gap/` |
| **A retention percentage from the removal instrument carries a ±1-genome binning jitter.** Re-staged from a byte-identical RefSeq release, the cascade's call set is identical genome by genome at `none`, `self`, `id50`, `id35` and `id15` and on every background and null arm, yet the published 78.8% (26/33) reads as 78.1% (25/32): DIAMOND returns 227,900 HSPs against 227,902, which moves realised identities by 0.02–0.5 points and reclassifies a genome across the 30% and 35% boundaries. **The call set is the measurement; the band is a label on it** | `results/dna_gap/` |
| **36 of the 82 ICTV archaeal-host virus families have ZERO proteins in hapax's index**, which is `viral.1.protein.faa.gz` and nothing else; 16 of the 160 distant-range panel genomes are archaeal, 10% of the panel and 4 of its 18 misses at `id35`, and archaeal retention runs **15 points behind** the rest of the panel there (75.0% against 90.3%) and 18 behind at `id25` | `results/archaeal_gap/` |
| Adding the INSDC proteins of those families is **9,963 proteins, not the ~20,700 a GenBank-minus-RefSeq count suggests**: of 33,785 fetched, 23,822 were already in the index (8,913 by accession, **14,909 by byte-identical sequence**, because a RefSeq entry is derived from an INSDC record). Index 722,823 → **732,786 (+1.38%)**, 2.4 MB | `results/archaeal_gap/` |
| That addition is worth **+1 genome of 160 shipped** at `self`, `id50` and `id35`, **+3 on the ICTV family holdout**, and **0 at `id25`**; every gain is archaeal and every gain is DNA, with the non-archaeal and RNA columns moving by zero at every tier. At the bare protein tier archaeal misses fall 3 → 1 at `id35` — **both Lokiarchaeia viruses recovered**, which is the acquisition arm `results/dna_gap/` named | `results/archaeal_gap/` |
| It is **free on specificity**: the real non-viral background rate is unchanged to the resolution of BOTH denominators at every tier (10/2,000 = 0.50% and 6/269 = 2.2305% at `id35`, identical in both arms) and the shuffled null reads **0 on 5 seeds in both arms**. The one measured cost is the ICTV family holdout getting leakier, **5.0% → 6.25%** | `results/archaeal_gap/` |
| **The gates, not the index, cap what acquisition buys.** At `id35` the bare search recovers two archaeal genomes and the shipped cascade keeps one — SkuldV3 is dropped by the **region contest**, not the witness — and at `id25` the bare tier recovers one and the cascade keeps none. Of four bare-tier archaeal recoveries across tiers the gates pass two, which is `results/dna_gap/`'s finding reached from the other side | `results/archaeal_gap/` |
| **A gate is a barrier given the SUBJECT the index offered, not an absolute one.** *Methanocaldococcus fervens* tailed virus 1 was predicted unreachable by any index content because the bare search already called it and the gates killed it; the addition recovers it at `self`, `id50` and the family holdout by giving the contest a **different viral subject for the same region**. That declared prediction (P3) failed and the failure is the finding | `results/archaeal_gap/` |
| **The mobile-gene gate does not charge divergence.** Its cost on real phage fragment calls is 0.939% / 0.927% / 0.889% / **0.795%** / **0.683%** at `none`/`self`/`id50`/`id35`/`id25`, flat to falling, and 0 phage genomes of 35 lose every call they had at any tier. The exchange rate RISES with distance, to 4.42 points per % lost at `id25` against the shipped witness's 1.79. Prediction P1 said the opposite and is the finding | `results/mobile_gate_distant/` |
| **A conserved gene is not a gene with a close relative.** The calls whose winning subject carries a mobile family at all fall 43 / 39 / 32 / 24 / 7 across the tiers, faster than the call count, so the shared mobile gene is not what survives a removal - which is why the gate gets cheaper rather than dearer as relatives go | `results/mobile_gate_distant/` |
| **The gate's one detection loss at distance is archaeal.** `NC_028256.1` *Betaguttavirus kodakarajimaense* is its only whole-genome refusal at `id35`/`id25`, refused on `Phage_integr_3` carried by a subject at 23.4% identity | `results/mobile_gate_distant/` |
| **A committed panel can be an instrument twice.** `results/distant_range/`'s 160 genomes rebuild byte-identically from RefSeq 238 (gbff sha256 `c2a2f2cb…`, all 160 lengths and the 7,446-protein CDS count matching the committed fields), so its cost arms are re-runnable in a fresh container even though its background arms are not. The cascade reproduces exactly at `none`/`self`/`id50`/`id35` and 2 genomes deeper at `id25` | `results/mobile_gate_distant/` |

---

## 11. What is dead — do not re-propose

Each of these was measured and failed, and the record is in
[`results/README.md`](results/README.md). Re-proposing one is the specific failure mode this
section exists to prevent.

1. **Any novelty score, any novel-or-not threshold, any flag** — score ordering tracks
   database proximity. And **any threat score**: host confidence cannot carry one.
2. **The weak-hit headroom.** "92.3% of shuffled reads hit" was taken without an E-value
   floor; with one it is 0.00%. Bigger databases buy hits, not identifications.
3. **Composition in any form** — k-mer composition, codon usage, GC, ORF-likeness: no novelty
   polarity, because a wastewater background is coding too.
4. **Peptide k-mer absence** as a detection rule: 160,774 false flags per million.
5. **Read-level Pfam / profile reach.** Pfam-A is weaker than translated search at every rung,
   and the "DIAMOND reads zero past 20%" belief was a cascade removal figure misread as a
   search's reach.
6. **Coverage-shape fields as novelty axes** — 0.78 AUC with *familiarity* polarity.
7. **Read-level chimaera and partial-match tests.** Once a 107 nt read matches ~74% of
   itself the leftover is ~10 aa, under any search's floor; the chance band is identical
   between residue and identified reads. This question belongs after assembly.
8. **Clustering the joint space** — no cluster count beats 1 in 5/5 seeds.
9. **Read-level nucleotide BLAST hit rates without an E-value**, and identity quoted without
   one at any level.
10. **Coverage pooling across lineages** — fabricates mosaics. And **`k` / `--min-count` as
    the assembly levers that matter.**
11. **"Absence in wastewater means absence"**, and *"93% unclassified"* as a statement about
    the water: it is one index's reach. Most of what we remove as known, we remove by matching
    sequence nobody has named — one index names 6.88%, all name-returning tiers 7.49%, and the
    69.54% between is recognised-but-unnameable (`results/public_health_view/`, of which
    37.90% is a SILVA match and most of the rest a contig from this sample).
12. **Flagging the low-identity removals**, and **ranking the removed pile by identity** — the
    holdout sits in the top decile of significant-hit removals and at the 93.46th percentile
    overall.
13. **Re-assembling only the residue** — residue membership is decided by identification, so
    it bakes in the previous run's path choices (Imo's correction; vary settings on the whole
    library).
14. **"Most distant relative recovered" as a statistic** — it reads 20.7–22.2% on every pile
    including a companion at 99.8% identity, because at a fixed E-value the furthest surviving
    alignment is set by database size and query length.
15. **The "all subjects explain more than the best single one" gap as a second axis** — it is
    protein-only and is coverage read twice (−0.8 at nucleotide). The field itself is untested
    rather than killed (§12.7) and nothing rests on it.
16. **Seeding as the binding constraint.** DIAMOND at three sensitivities, BLASTP and full
    Smith-Waterman over 1,210,551 subjects return the same nearest relative on all 16 contigs.
    **The constraint is the significance statistics.** Codon awareness saturates above ~30%
    protein divergence: right tool, wrong distance (11 of 22 divergent genes have no
    measurable synonymous divergence left).
17. **The pair as the unit a search scores.** The better single mate beats concatenation,
    spaced concatenation, per-subject Fisher and both-mates-agree in every cell and at every
    index level: **0–8 pairs rescued per 1,000 against 10–261 lost**. Unseparated
    concatenation manufactures hits — 41,820 alignments cross the join and 2,979 win their
    query, against 7 of ~320,000 with a spacer — and `both agree` cannot add sensitivity by
    construction, its statistic being the worse mate's E-value. As an *addition* rather than a
    replacement the Fisher rule costs nothing in the null (0 of 10,000 shuffled pairs) and
    buys at most 8 pairs per 1,000 on the residue at protein level, and exactly 0 on a
    known-distance blind (`results/pair_search/`). §4.2's merge is a different thing and
    stands.
18. **Family placement, or the bits-per-position beside it, as a distance.** Measured down a
    five-rung divergence ladder on thirteen pinned genomes: the curve is clean and monotone
    only while the query's own family is in the atlas, which is database proximity (item 1).
    Held out it tops out at 18%, cannot separate 5% from 10% substitutions per site, and
    bits-per-position **rises** with divergence by survivorship. The placement share's
    denominator also doubles with mutation, non-monotonically, so it cannot be corrected.
    Read `family_bits_per_pos` as *how well this ORF matches the family it matched*
    (`results/divergence_calibration/`).
19. **A viral call read as a novelty call, or as a claim about what the thing infects.** Not
    a dead idea but a dead *reading*, and it is here because item 1 above makes it easy to
    make in reverse: `viralcalls` (§13.1) reports that a removal's evidence came from a
    viral index, which is the "like X" half of the combined signal and an identification
    statement. It is not a novelty score, it carries no threshold on distance, and the
    subject is a nearest **named** relative in a name test. The complement of a viral call
    is *nothing named this as viral*, never *this is not viral* — and what a record IS stays
    a different axis from what it INFECTS (§5.2). geNomad calls 98.3% of contigs over 3 kb
    viral; *is it viral* on its own carries almost nothing, and the distance beside it is
    what carries.
20. **Tetranucleotide composition across a contig's halves as a chimaera flag.** With its bar
    fitted at the 95th percentile of intact named contigs — a 5.0% false-flag rate by
    construction — it reads **9.0% on constructed joins**. It cannot separate a join from
    intact sequence, because a real genome's internal composition variation reads the same way
    and no control here removes it (`results/unknown_census/`).
21. **"The two halves hit different families or taxa" as a chimaera flag on this pile.** Not a
    weak result, an unanswerable test: 162 of the 8,130 unnamed contigs carry two or more
    genes and **0 carry two genes that point anywhere at all**. On the pile's *called* contigs
    it is answerable for 2.4% and fires on 89% of those — two Pfam families on one contig is
    what a genome looks like, which is what `results/divergent_contigs/` found by another route
    (46.3% against a 39.3% control) (`results/unknown_census/`).
22. **geNomad's post-classification FILTERS, and `--relaxed`, as the answer to its RNA
    sensitivity.** Its *search* sensitivity is not dead and is the opposite: `annotate
    -s 7.5` buys r30 54.0% → 62.5% and r40 16.5% → 29.5% for a shuffled null of 0.5% →
    1.0%, so it is free, and every geNomad number this repo reports should be taken there.
    What is dead is the preset.

    Imo's question — "100% vs 36% feels like a huge difference... not settings?" — was half
    right and the half that is right is item 2 of §10, not this. What the marker set is worth
    is real and large (the reduced 42,098-profile set costs **40 points** of r20 RNA
    retention, 44% against 84%, 86% at `-s 7.5`, and the published comparison ran the
    reduced one). What the
    *filters* are worth is not: `--relaxed` lifts r20 retention to 95.5% and calls **60.5% of
    dinucleotide-shuffled sequence** and **47.2% of real background** viral in the same run,
    and its r40 reads above its r20, which no sensitivity curve does. The declaration said
    in advance that a setting lifting retention and its null together bought nothing. The
    mechanism is structural, not a threshold: geNomad's decision is a statistic over genes —
    marker enrichment, minimum gene count, hallmark counts — and an RNA virus hands it one
    polyprotein (`results/dna_arm/`).
    And **VirSorter2's own sensitive flags are the same kind of dead**: `--min-score 0
    --min-length 0 --viral-gene-enrich-off` reads 96.5% at r20 with a **91.0%** shuffled
    null, an unmoved r00, and **100.00% of the real background it could score** called
    viral (`results/dna_arm/`).
23. **Genome-level agreement as an addition to the best hit.** Requiring two distinct
    subjects, or 5% of the sequence covered by the union of HSP intervals, in place of or
    beside the best bitscore: measured at four floors on the grown panel, agreement between
    two weak hits is dominated by one strong hit at every matched null. This is the
    gene-order / genome-structure cue the published tools use, asked of this cascade and
    answered no (`results/dna_arm/`).
24. **Jaeger's `--rc` and `--pc` as sensitivity knobs.** Moving them to 0 and 0.01 changes
    nothing, because the prediction is an argmax over classes and `--pc` only gates a call
    that has already won. Its published settings move the window and nothing else, so
    Jaeger's RNA reading is a property of its training classes, not of how it was run
    (`results/dna_arm/`, `TOOLS.md`).
25. **A wider cellular comparator for the region contest.** The obvious lever, measured:
    UniRef50 with the viral clusters removed by taxonomy lineage is 60x Swiss-Prot's
    non-viral half and reaches 0.596% on the Kraken2 arm against the shipped rule's 1.561%
    — and it is **dominated** by the subject-witness rule, which reaches 0.454% while
    changing no rung. It costs recognition at every rung, including **1 of the 3 DNA
    genomes at r00**, because UniRef50 holds the cellular homologues of viral polymerases,
    helicases, proteases and structural folds and a conserved fold is enough. The exchange
    rate is ~10 points of in-index and ~21 points of held-out r20 retention per point of
    false-call rate. Widening the comparator further buys the same trade harder
    (`results/false_call_cut/`).
26. **Requiring a second viral gene on the same contig** — corroboration, in any form
    gated on contig length. It cuts the rate to 0.95–1.19% and deletes **99.8% matches to
    named plant viruses**: 5 of the 9 Kraken2-confirmed viral contigs at a 900 nt floor,
    and the `holdout_cascade/` leak contig at both floors. It also costs **30 to 56 points
    of RNA ladder retention**, which the pre-declaration predicted it would not — the RNA
    genomes in the panel are small, so "a genome carries many genes" is false of exactly
    the arm the whole margin lives in. A length filter wearing a corroboration argument
    (`results/false_call_cut/`).
27. **"hapax is better on RNA viruses" as a mechanism.** True as a description of the
    panel and wrong as an explanation, so it must not be used to predict where the
    advantage will appear. The margin is confined to queries offering ONE piece of
    alignable protein and is **zero** at five or more independent homologies; RNA records
    are over-represented there (27 of 74 offer one region against 5 of 78 DNA records) and
    that is the whole of the type effect that survives conditioning. Stated as a property
    of the virus it also fails to cover the fragment axis, where type does not vary and the
    same ordering appears. §11.26 reached the same mechanism from the false-call side on a
    substitution ladder; `results/rna_margin/` reaches it from the sensitivity side on 160
    unmutated genomes.
28. **Scaling the region contest's bitscores to the contested region.** The contest admits
    as a rival every cellular HSP covering ≥50% of the *viral* HSP's span and then compares
    **raw** bitscores, so a cellular alignment ten times longer carries bits it earned
    outside the region into the comparison. That is a real defect of the quantity, and
    fixing it is **dominated**: scaling both sides by the fraction of their own span inside
    the overlap recovers **nothing** at any of four tiers, **loses** a DNA genome at `id25`,
    and raises the false-call rate on the ≥1,500 nt background arm from 2.2305% to 2.6022%.
    Not a trade — there is no operating point at which it is worth having. The control that
    makes this readable is that with the scaling off the path is asserted to **be**
    `region_contest.contest`, survivor set and chosen call, contig by contig, on all 160
    panel genomes and all 2,000 background contigs (`results/dna_gap/`).

29. **Archaeal cellular proteomes in the cellular comparator.** Declared dead before it
    was proposed, on three measurements: Swiss-Prot already holds **19,926 archaeal proteins**
    (3.46% of 576,073 reviewed), so the comparator is not archaea-blind; the one archaeal
    genome the gates kill outright is killed *by* a cellular explanation, and archaeal viruses
    share machinery with their hosts, so widening that side moves more of them into the same
    failure; and §11.25 already priced comparator width at ~10 points of retention per point
    of false-call rate, with UniRef50 at 41M entries measuring worse on both axes. The
    archaeal gap is a VIRAL-index gap and `results/archaeal_gap/` closes the reachable part
    of it for 2.4 MB.

30. **A structural placement as viral evidence, in any form** — "an unplaceable contig whose
    gene places in a SCOPe superfamily is more likely to be viral". Measured on 160 real
    published genomes with every findable atlas relative removed, against the whole
    >=1,500 nt non-viral stratum of `background_taxonomic` under the identical removal and
    at one threshold: length-matched, the >400 aa band reads **panel 27.7% against background
    23.7%**, and the two middle bands favour the **background**. The route reaches far below
    the pairwise floor (98 of 160 genomes where sequence reaches 0, §12.12) and what it
    reaches there is a FOLD. Also dead with it: reading a raw 3Di bit score as evidence of
    the superfamily label, because at equal stringency a permuted atlas - random families of
    the same sizes - places 93 genes against the real atlas's 150, and only a matched
    false-positive rate separates them (11 against 150). `results/structure_range/`.
31. **A plasmid-protein index as a rival in the region contest, in either of its two
    places.** The plasmid false calls ARE a content gap - 45 of 188 survivors name a
    transposase, 8 a ParA-like partition protein, 6 an integrase, 6 an invertase, and 77 of
    188 have no cellular hit at all - and filling it is measured, priced and refused. Giving
    the contest the RefSeq plasmid release's 3,828,295 distinct proteins as a rival takes
    the rate on 995 real plasmid fragments from 18.89% to **5.93%** and removes **96 of 245
    real dsDNA phage detections, 39%**. Asking the same question of the viral SUBJECT
    instead removes **130 of 245, 53%**, because 11,235 of 17,853 implicated viral subjects
    have some plasmid homologue - phages and plasmids are one mobile gene pool, so "has a
    better plasmid explanation" is not a selective property of an index entry. The
    near-exact form - the viral record and a plasmid record hold the **same gene**, >= 95%
    identity over >= 50 aa - is the best of the three and still costs 8 of 245. Across a
    five-point margin grid the exchange rate never exceeds **1.97 points of false-call rate
    per percent of phage retention**, against **1.79** for the subject witness that already
    ships: the same trade bought again, with no knee in the curve
    (`results/plasmid_calls/`). This is not §11.25 - that killed WIDTH on the cellular side,
    and this content is correct and shared.
32. **Drawing the cellular comparator's viral boundary by taxonomy instead of by the four
    description words.** The name filter is wrong in both directions and now measured: 588
    Swiss-Prot entries are excluded from the cellular comparator although they are cellular
    by NCBI lineage (abortive phage resistance, anti-bacteriophage proteins, SPbeta
    prophage-derived *Bacillus* proteins) and 18 viral entries are kept in it. Fixing both
    removes **0 of 188** plasmid calls and costs **0** positives, while its can-fail
    control - Swiss-Prot as shipped - costs 45 of 874, so the axis fires and the zero is
    real. 606 entries of 576,073 is not where a 23-fold gap lives. Dead as a lever; the
    measurement stands as the correctness note `results/false_call_cut/` had only in prose
    (`results/plasmid_calls/`).
33. **Dominance - the viral share of a contig's protein-explained span - at any f.**
    `results/false_call_cut/` left f = 0.75 unshipped for want of a declared threshold, with
    "no ladder cost and no positive-set loss" beside it. Declared in advance and run on
    whole genomes it removes **227 of 911**, a quarter of the headline positive set, 186 of
    them DNA. On 1,500 nt fragments it costs 4 of 245, for the reason it looked free before:
    a fragment carrying one gene has a viral share of 1 by construction. An arm measured
    only on fragments cannot see what this one does (`results/plasmid_calls/`).
34. **"The residue is short junk the gene caller cannot read."** The intuitive account of the
    unidentified pile, and it is arithmetically false: a 60-residue gene needs 183 nt, the
    assembler's own floor is 200 nt, so **not one** of the 11,491 residue contigs is too
    short to carry the gene the family sort asks for, and the 2,802 with no gene called are
    ones pyrodigal looked at and declined. Low complexity does not rescue the reading either
    — the tandem-repeat channel's maximum over the pile sits *below* its bar. What length
    does explain is the placement rate, which is a sensitivity ceiling and a different
    claim. Any proposal that begins by discarding the short end of the residue is
    discarding the part where 10 of the 12 surviving viral-role calls were found
    (`results/family_floor/`). Measured: `results/contig_fates/`.
35. **A better per-gene plasmid annotation as the route below 1%.** The idea is that the
    plasmid false calls survive because the comparator cannot recognise a relaxase or a
    partition ATPase, so a plasmid-specific marker set would remove them. Priced with
    geNomad's **own** curated per-marker specificity (SPM_C/SPM_P/SPM_V over 227,897
    markers) standing in for that annotation, which is an upper bound on any per-gene
    plasmid-evidence rule and better than anything this repo would build: the best of eight
    declared aggregation rules takes the plasmid arm from **10.75% to 7.14%** (clean tier
    7.52% to 4.10%), the same exchange rate every rule on this arm has bought at for three
    runs, and nowhere near 1%. The reason is in the oracle's own census: on the 107
    surviving plasmid calls the commonest resolved marker class is **shared virus-plasmid
    (83 of 166 resolved genes)** against 23 genuinely plasmid-specific, and the shared class
    appears 152 times on the real phage calls. The discriminating class exists and is small;
    the shared class is the stratum. This also **forecloses the Pfam-name channel** by the
    conditional declared before the run, and `results/mobile_gene_gate/` had already
    measured that a profile reaches 1 call a RefSeq description misses and misses 11 it
    catches. One of the eight rules also costs **20 of 910 whole genomes** for 3 of 236
    fragment calls - the dominance defect of item 33 in miniature
    (`results/plasmid_below_one/`).
36. **A score floor on the shipped cascade as the way to below 1%, taken without its
    retention number.** It *works*: a 341-bit floor on the region contest's own margin reads
    0.90% on the plasmid arm. It costs **50 points of dsDNA phage fragment recall** (59.00%
    to 9.00%) and, read against the 152-genome divergent panel through
    `results/rna_margin/`'s committed grid, leaves **40.2% retention where the shipped
    cascade retains 88.8%** - an upper bound on the damage, because the cascade is strictly
    stricter than the bare rule the grid priced. Not dead as an *option* - it is one of the
    three routes §12.19 lays out - but dead as a free one, and dead as a thing to report
    without the panel number beside it. The arm that made this a trap: on the near-exact
    `nonrefseq_RNA` set the same floor leaves RNA at 98-100%, which reads as "RNA is
    untouched", and on the divergent panel it costs **42 points of RNA retention**
    (`results/plasmid_below_one/`).
37. **A word test on the subject's product description as a way to restrict scope to RNA
    viruses.** Declared as arm R of `experiments/rna_only_scope.json` and dead twice over.
    It is fragile: the declared list said `rna-dependent rna polymerase`, RefSeq writes
    **`RNA-directed RNA polymerase`**, and that one word took the arm from most of the RNA
    set to **0 of 365** - on a set where 217 of the 365 winning subjects are called exactly
    that. And corrected it is still strictly worse than the thing it was standing in for:
    the amended list costs **24.7 points** of RNA recall at 1,500 nt (275 of 365) where a
    taxonomy lineage lookup on the same subject costs **nothing**, because a third of those
    fragments carry the maturation or coat protein rather than the polymerase. The wide
    variant is not an RNA test at all - it keeps 397 of 934 mixed whole genomes against the
    lineage rule's 340, i.e. it selects DNA-virus proteins. Note the direction, which runs
    against this project's usual finding: here the curated route wins and the name loses,
    the reverse of the plasmid gate, where a Pfam profile reached one call a RefSeq
    description missed and missed eleven it caught (`results/mobile_gene_gate/`). Do not re-propose a product-name channel for a taxonomic
    question (`results/rna_only_scope/`).
38. **A bitscore sweep as the way to loosen this cascade.** The operating bitscore below
    about 40 is not an axis at all: `region_contest.read_hsps` drops every HSP above
    **E = 1e-5 before any bitscore applies**, so the protein tier reads 5,442 rows at 50
    bits and 5,758 at 40, 35, 30 and 25 alike, and a dinucleotide-shuffled library reads
    **exactly 0** at every one of them although its hit table holds 1.48 MB of rows
    (`results/rna_all/`, amendment 2). The lever is the E-value. **The wider consequence is
    a reporting defect, not a design one: every "operating bitscore 50" this project has
    published is conditional on a significance filter that no table, report or manifest
    carries**, which is this repo's own rule about operating points broken in the one place
    nobody was looking. `read_hsps` now takes `significance=` as a keyword, defaulting to
    the module constant so no published number moves. Do not propose a bitscore floor or
    ceiling as a way to move this cascade's sensitivity without stating the E-value beside
    it.
39. **Building a subject label table from search output read at the operating point.** The
    table that says which subjects are in scope has to be built from **every** subject in
    **every** hit file at **any** E-value. Built at the shipped significance instead, a
    subject reachable only at a looser point is absent, labels `unresolved`, and the scope
    rule reads that as not-RNA - so the looser points silently refuse exactly the calls they
    exist to admit, and by how much depends on which other arms happened to be in the same
    invocation: 343 in scope at E = 1e-3 with four arms and 351 with eight, from identical
    tables, against 353 once the table is complete (`results/rna_all/`, amendment 3). It was found by a control that was not aimed
    at it. A lookup table shares the operating point of whatever produced its keys, and the
    general rule is the one `library_facts` already states: the fallback is the bug. The
    scope lookup now raises on a subject reachable at the point being read but absent from
    the table, and `absent` is kept distinct from the declared `unresolved` class.



---

## 12. What is open — with the experiment that would settle it

### 12.1 Paired search mode — answered, except one ablation

Closed by `results/pair_search/`: the non-overlapping pair is not the unit a search scores
(§11.17), and §4.2's merge stands. What that experiment did **not** touch is the paired mode
the cascade already ships — Kraken2's `-P` in `experiments/subtract_known.py` pools a pair's
minimizers, and that has never been ablated against per-mate classification, so what it is
worth is unknown. A k-mer count rule is not a significance statistic, so §11.17 does not
cover it.

### 12.2 Identity for the pile sequence cannot name

Class C currently reports distance with no identity (§1, §7.2). Structure is the candidate:
against all 178,660 chains of every solved virus structure, the divergent placements are the
right proteins and the holdout's polymerase lands at E = 1.1e-22 with a shuffled null of 0 of
80 — but **the field reads fold and not distance** (32.6% median 3Di identity on the divergent
pile against 31.2% on near-reference contigs 95–99% identical to published sequence), and on
the reach panel it placed 8 of 24 divergent genes against sequence's 22, the 8 a subset. That
is an identity instrument with no distance half, which under §1 is a **row in the report, not
a failed experiment** — and the place to point it is exactly where sequence gives no identity
at all. A databank-wide structure library is being measured in a separate thread; until it
lands, class C says *no identity*.

### 12.3 The full protein index — this is disk, not science

**The cheap half of this is now done, and it was not science either: it was a bug.**
`results/redefine_pile/` searched the pile against Swiss-Prot — 0.294 GB, declared in the
run's own config and never opened — and removed **52.99% of it** at the run's own operating
point, at median 56.1% identity. So before any 160 GB machine is bought, the question this
section asks has already moved: the pile is now defined against both declared indexes, and
what remains unmeasured is the step from Swiss-Prot to UniRef50/nr, not the step from
viral-only to a cellular reference. Any extrapolation of what a full index would remove has
to start from 11,491 contigs, not 24,442.

Requirement (iii) (evidence that no-match sequence really sits below ~80% identity) needs a
translated search against full UniRef50 or nr: **~160 GB**, against ~15 GB of writable disk
after the nucleotide indexes. The streaming recipe already does the hard part (41,243,524
records, verified against UniProt's own count). One machine closes the requirement and puts
the measured far end on the cost curve instead of an extrapolation. **Still the single
highest-value piece of infrastructure in this spec.**

### 12.4 The Berlin arm of the path-settings sweep

`results/path_settings/` ran on SRR23421544 because the Berlin arm is ~8 h (Imo's call). So
how much *the discriminating dataset's* residue moves under path settings is unmeasured,
and the 8.79-point swing is quoted as a property of that library.

### 12.5 One half of the gene-spread result is untestable

`results/divergent_known/` and `results/conserved_positions/` are on `main` and §2.2 cites
them. What is open is not the merge but the claim: **the within-genome spread as a novelty
signal appears unclaimed in the literature** (the closest precedent, Friedman et al. 2009, has maturation most divergent
*between* lineages with replicase closest — our ordering; capsid-first is *within* a
lineage), so it is the most interesting unclaimed thing here.

Conservation **inside** a protein is **cannot tell, not killed**: there are no shuffled
alignments to compare against, because all 148 shuffled ORFs give depth-1 alignments and
`hhmake` refuses them. That applies to any profile-based novelty claim, not just this panel.
Domain *presence* does have a clean null on `main` — **0 of 932 shuffled ORFs** and 0 of
11,361 shuffled contigs produce a significant protein alignment under the fixed walk
(`results/fail_loudly_audit/SHUFFLES.md`) — so what is missing is the comparison *conditional
on* an alignment, not the existence test.

### 12.6 Occurrence as the importance axis

**Importance will not come out of sequence.** Sequence gives distance and gene-level shape;
occurrence across dates and plants gives the reason to care. What is measured: 21.5% of
once-seen residue reads appear on none of the plant's other 40 dates against 0.9% of
identified reads at the same depth, and transience is ruled out for whatever recurs at all.
What is **not** measured: **"appears, then climbs across dates"** — the shape that would
actually matter — and the growth detector as built points the wrong way (§9). Report
occupancy over runs, waters **and** dates, because PRJNA948850's 215 RNA runs are **85
distinct waters over 41 dates** (116 paired `RNA_WW_*` plus 99 single-end `xh_*` runs are the
same libraries through a hybrid-capture panel).

### 12.7 The coverage-explained gap as a field

The any-subject-union against per-subject coverage gap (+36.6 points on the holdout) fires at
the 94.2nd percentile of real identified background — a few hundred contigs per library — and
correct nulls on two libraries read 0 of 22,110 and 0 of 11,361, which **bounds chance at ~1
in 11,000–22,000 rather than establishing zero**. **Untested, not killed, and nothing rests on
it.** As a *second axis* it is dead (§11.15).

### 12.8 A null for the long-gene band

The per-band calibration of the family sort has one hole and it is the band the published
numbers live in. A dinucleotide shuffle essentially cannot leave a long open reading frame —
all three stop codons are AT-rich — so the **401+ aa band drew 1 null gene in 8,299** even
over three replicates of the whole pile, is recorded UNCALIBRATED, and its 152 genes are
counted nowhere. The visible consequence is that the two contig bands above 1,000 nt read
*lower* than the four below them (29.0% and 7.3% against 27–38%) for a reason that is about
the control: 60 of the 61 long contigs with a raw call and no calibrated one are there
because their genes are in that band, not because they failed anything.

**The experiment that would settle it.** Extra shuffle replicates whose called genes are
filtered to the thin bands *before* the search, so the cost is ORF calling rather than
pyhmmer: reaching 30 null genes at 401+ needs roughly 90 replicates, which is about 30
minutes of pyrodigal over 11,491 contigs and a search over the few dozen genes that survive
the filter. The bias to state is the one the replicates already carry — the bar is a
maximum, so a deeper null is a stricter bar and the band's calibrated share is biased DOWN,
which is the safe direction. Until it is run, no number from `results/family_floor/` may be
compared across the 400 aa boundary, and the ≥1,000 nt contigs' 81.74% and 35.79% keep
`results/family_sort/` and `results/known_positive/` as their source.
### 12.9 The structural stage has no panel on the web view

`structure_sort` declares its outputs with no `section`, so `REPORT_INPUTS` carries no entry
for it and the page does not show it. Wiring one is not rendering: every plain-English claim
on that page goes through `experiments/virus_vocabulary.json` with its basis, and a
superfamily placement needs vocabulary entries of its own — including what a SCOPe
superfamily name is allowed to be said to mean, which is less than it reads like. Until then
the stage's result is `results/structure_sort/REPORT.md` and its run manifest.

### 12.10 The pile's middle block, and the groups scored by one member

Two gaps this thread opened by closing the floor.

**The middle block.** Of the 8,130 contigs with no family call, 2,802 carry no gene over 60
residues and 322 were asked by `results/structure_unknown/`. The **5,006 in between — a real
gene, no name, too short or too unrecurrent to have been selected — are now the largest
unexamined block in this tool**, where before this thread it was the 11,015 under a length
floor. 4,132 of the pile's 5,518 genes are at or under 150 residues, where the structural
profile placed 0 of 14 and the amino-acid arms place least, so this is not a block that
running the existing stages over it would clear. **The experiment** is the one the length
gradient implies rather than another pass: a profile scored at a per-length-band matched
false-positive rate instead of one bit threshold, fitted on the SCOPe benchmark's short
positives, which is cognate's to run and is what would say whether a 120-residue gene is
unreachable or merely under-served.

**The groups scored by one member.** 13 of 68 recurring-group representatives placed, and the
groups behind them hold 476 genes on 475 contigs. That is an inference from a single-linkage
phmmer grouping, not 476 measurements, and single linkage chains. **The experiment**: score
every member of the thirteen groups — 5,042 genes, about 14 hours of ProstT5 at the measured
12.76 ms per residue, or an hour on one GPU — and report the share of each group that lands
in its representative's superfamily. A group that scatters was a chain, and the number of
distinct unknowns in `results/unknown_census/` moves with it.

### 12.11 Two instruments disagree about which hits the cascade may use

`classify_contigs.py`'s rule has **no significance gate**: a contig is called where its best
viral bitscore reaches `--operating-bitscore`, with `--evalue 10`. `region_contest.read_hsps`
drops every HSP above E = 1e-5 before the contest runs. On the grown panel at the id50 tier
that is 881 cascade calls against 861 contest-visible ones, and 41.0% against 32.0% at r40.
The 20 cascade-only calls are **all** long DNA genomes — 34 kb to 330 kb — at bitscore 51–57
and E = 1.06e-5 to 4.79e-4, i.e. exactly the alignments a length-dependent E-value penalises
and a bitscore floor does not, and there is **zero** discrepancy against the full index. Two
instruments disagreeing about a control is this repo's own stop condition, so it is recorded
with both counts rather than reconciled by picking one. **The experiment**: decide whether
`viral_calls.py` reports the gated or the ungated rule, and state it in §13.1 — the choice
changes a published fraction on long contigs only, which is also why neither number is wrong
so far (`results/dna_arm/` §7). **Measured again on real divergence** in
`results/distant_range/`, where both gates were run on every removal tier rather than one
being inherited: in the 20-35% band the gate is worth **at most 1.6 points** of retention
(96.9% against 95.3% at 20-30%, identical at 30-35%), so it changes nothing qualitative
there and the choice is still open.

### 12.12 Below 20% identity there is nothing for the protein route to find, and a structural route finds folds there

Not an open question any more on the sensitivity side, and a sharper open one on the other.
`results/distant_range/` populates 20-35% with 160 real unmutated published genomes by
removing relatives from the index rather than mutating the query, and the band fills: 369
genome/tier cells. **The band below it does not and cannot.** With every relative above 15%
identity removed, 160 of 160 genomes have no findable relative, and the lowest realised
identity any removal produces is **19.6%** - the floor of a translated pairwise search, not
of the panel, because below about 20% there is no significant HSP for a removal either to
take out or to find.

So §12.11 of `results/public_bench/`'s reading is sharpened rather than answered: a positive
set restricted to members with no relative above 30% identity would, for its sub-20% part,
measure whether this cascade can fail to fire, which it must by construction. **The far
regime is not a threshold problem for the protein route; it is out of its range.**

**That experiment has now been run, and it answers in two halves** (`results/structure_range/`,
hapax PR for this thread). It could not be run on the `id15` tier, because that tier is the
pairwise floor itself; it was run instead by applying the same removal to the index the
structural route actually consults - SCOPe ASTRAL-40, every superfamily a translated search
of the atlas reaches taken away, which is the tier `found_e3`, where the pairwise arm reads
**0 of 160 by construction**.

1. **The route does reach below the floor.** At a matched false-positive rate of one null
   query in 1,019 (**172.74 bits**, fitted on this run's own two nulls, per query), the
   calibrated 3Di profile places a gene for **98 of 160 genomes** and **118 of 571 genes**
   over 31 superfamilies, against **19 of 160** for a served amino-acid profile at its own
   matched threshold (17.68 bits). It reaches 49 of the 81 genomes whose relative was
   removed and 49 of the 79 that never had one, while the amino-acid arm reaches 16 of 81
   against 3 of 79 - so the baseline's placements below the floor are concentrated on
   genomes that had a close relative, and the structural arm's are not. **So the 20% floor
   is a property of the alphabet, not of the panel.**
2. **A placement there is not a viral call, and that is measured rather than hedged.**
   Against the whole >=1,500 nt non-viral stratum of `background_taxonomic` under the
   identical removal, length-matched, the >400 aa band reads **panel 27.7% against
   background 23.7%** - indistinguishable - and the two middle bands favour the background.
   Any rule of the form "an unplaceable contig that places structurally is viral evidence"
   is dead (§11.23).

The reach is also an **RNA** reach: 57 of 80 RNA genomes against 41 of 80 DNA at
`found_e3`, and 45.9% against 19.2% of long genes, where the amino-acid arm is flat in the
same band. The declared prediction that the split would be gene length is refused in both
halves.

### 12.13 The competitors' own decision rules cannot be ablated from outside — except geNomad's, which can

`results/rna_margin/` establishes by ablation that hapax's advantage is its single-hit rule
and not its index: the rule is moved on hapax's own calls against a fixed index, and
geNomad's index is moved 5.4x against a fixed rule. What it does **not** do is move
geNomad's or VirSorter2's rule, because neither exposes one - geNomad's flags move its
marker set, its filter preset and its search sensitivity, and `--relaxed` moves its
shuffled null to 60.5% (§11.22) rather than its aggregation. So the claim that the
gene-aggregated statistic is *their* binding constraint is **inferred** from the
stratification plus hapax's own ablation, and it is labelled that way in that report.

Two experiments would settle it, both cheap and neither run:
1. **geNomad's gene table on the genomes it misses.** Its `*_genes.tsv` names the markers
   it found per gene. Reading it on the 9 narrow-breadth genomes it misses in the band says
   whether its markers held a relative that its aggregation then discarded, or whether its
   index never had one. A public protein index has one for 7 of those 9, so the two
   readings are both live. This needs geNomad re-run at full markers on 160 genomes - the
   expensive pass, ~7 minutes of mmseqs at `--splits 48` plus the modules, so cost is not
   the obstacle; nobody has read the table.
2. **geNomad's own aggregation, re-driven from that table.** Its score is computed from the
   gene table by `aggregated-classification`, so a reader with the table can ask what its
   call would have been under a one-marker rule. That is the matching ablation to hapax's,
   on the other tool, and it is the only way to turn the inference above into a
   measurement.

**Amendment, `results/plasmid_below_one/`: for geNomad this is false, and the ablation has
been done.** `marker-classification` and `nn-classification` each write their own scored
table, so the gene-level marker aggregation and the nucleotide neural network have separate
ROC curves and the shipped score is a blend of two things that can be read apart. On the
995-fragment plasmid arm against the 400-fragment dsDNA phage arm: marker aggregation alone
**0.9115**, the network alone **0.8456**, both as shipped **0.9398**, against hapax's best
score at **0.7488**. Marker aggregation carries most of it and **both halves individually
beat this cascade**, which is the part that matters for what to do next - the advantage is
not one mechanism to copy, and the half that is a composition model is the one §11.3 has
ruled out for this project five times. The section stands for VirSorter2 and Jaeger, where
the score table *is* the call table (§12.18).

### 12.14 Two DNA genomes lose the region contest on every region, and nothing here reaches them

`results/dna_gap/` closed the reachable part of the DNA cell and named what is left. Three of
the six remaining misses at 20–30% identity are acquisition, and one is a polinton whose every
surviving row the witness refuses — §11.25 already measured that widening the comparator makes
that case worse, not better. **The two that are neither are Plasmavirus L2 (a mycoplasma phage)
and Methanocaldococcus fervens tailed virus 1 (an archaeal phage), where a cellular protein in
Swiss-Prot's non-viral half explains *every* region better than the viral hit does.** No
fallback reaches them, because there is no surviving region to fall back to.

**The experiment that would settle it, and why it has not been run.** The comparator is a NAME
test: it drops the 18,111 of 576,073 Swiss-Prot entries whose description names a virus, phage,
viridae or viroid, and keeps every genuinely-cellular host homologue of a phage gene. The arm is
to make the comparator a **provenance** test instead — drop entries whose source record is a
prophage region, from an annotation of prophage coordinates rather than from the description
string — and re-measure both genomes and the 0.50% background rate. What makes it expensive is
that no such annotation exists for Swiss-Prot as a file; it would have to be produced, and
§11.25 is the standing warning that every comparator change measured so far has traded
recognition for rate at about 10 points per point. **Until it runs, these two are recorded as a
known, named, structural loss of the cellular-comparator design rather than as a gap to be
re-proposed.**
### 12.15 What is left of the archaeal gap is two refusals and a metagenomic question

`results/archaeal_gap/` closed the reachable part: 9,963 INSDC proteins, +1 genome shipped
at `id35`, +3 on the family holdout, zero false-call cost. What it did not reach is named
rather than left open-ended.

**Two genomes are refusals, not gaps.** *Clavavirus yamagawaense* is missed at every tier
including `self`, in both arms, and by geNomad, VirSorter2 and Jaeger alike — there is
nothing deposited for it, and no acquisition reaches it. SkuldV3 is found by the search and
dropped by the **region contest**, so it belongs to §11.25's exchange rate and not to this
section.

**The open question is whether a metagenomic source can be held out at all.** IMG/VR v5 /
MetaVR (~24M uncultivated genomes) answers this container with 403 and needs a JGI account,
and the Asgard virome deposit for the Lokiarchaeia neighbourhood is a figshare share link
with no stated data licence under a CC BY-NC-ND article. Both were deferred by name. The
obstacle is not access: a metagenomic index overlaps both this project's own wastewater
queries and geNomad's markers, so **neither the holdout nor the competitor comparison is
clean against it**, and the identity-tier instrument cannot fix that because it removes by
alignment and a shared assembly is not a relative. **The experiment that would settle it**
is a removal keyed on the SOURCE library rather than on identity — drop every UViG from any
run sharing a sample with the query — and whether that is even expressible against IMG/VR's
metadata is the first thing to check, before any download is requested.

### 12.16 The plasmid gap: the negative set is now adjudicable, and four fifths of the gap survives it

`results/plasmid_calls/` closed the question of whether an index closes it: no. Every arm
answers *is there a better explanation* by searching, and none can tell a plasmid's
transposase from a phage's, because it is the same gene. What it asked for instead was **a
negative set whose phage-plasmid and prophage regions are annotated**, so that a removed
call could be adjudicated rather than counted.

**That set now exists and the answer is a fifth.** `results/plasmid_ambiguity/` tiers all
995 fragments on five channels of outside evidence - a published phage-plasmid catalogue
(Pfeifer & Rocha 2024, 1,416 P-Ps), Pfam virion-hallmark profiles at the curators' cutoffs,
geNomad's markers and prophage boundaries over the WHOLE records, the records' own NCBI
annotation, and cross-listing in RefSeq viral - using only evidence lying OUTSIDE the scored
1,500 nt, because an instrument that reads the fragment itself is detecting viral protein
homology by a second route and would be close to the complement of what hapax called.
**264 of 995 fragments are not clean, 61 come from published phage-plasmids, and 35 of the
shipped route's 137 calls are on those.** On the 731 clean fragments the shipped route reads
**10.94%** against 13.77% on the population as labelled: **2.8 points of the 13.2-point gap
to geNomad's 0.6%, 21%.** The other 10.3 points are not a labelling artefact, and the
residue is the same mobile gene pool the earlier run diagnosed - 33 of the 80 clean-tier
survivors name a mobile-element gene and 2 name a virion gene.

**Those 80 fragments are now addressed, and the remaining question is one run.** It is not
addressed by telling a plasmid's transposase from a phage's - `results/mobile_gene_gate/`
still cannot, and a family-level test is strictly less discriminating than the sequence-level
arms §11.31 killed. It is addressed by **refusing to make a viral claim when the only
evidence is a gene the mobile pool shares**: 25 of the 80 go, and 30 of the 137 as labelled,
for 2 of 238 real phage fragment calls - an exchange rate of 3.57 points per % phage lost
against the shipped witness's 1.79, the first on this arm above it. The instrument is Pfam-A
at the curators' own gathering cutoffs, so it has no threshold to tune, and the two
vocabularies are disjoint over Pfam, so §11.31's circularity is not live in it.

**WHAT STANDS BETWEEN IT AND PRODUCTION IS ONE MEASUREMENT: `results/distant_range/` at
`id35` and `id25`.** Those tiers are the population this project exists for and the only one
where a shared-gene abstention rule could plausibly be expensive - a divergent virus whose
only surviving relative is a shared mobile gene is exactly what the rule refuses. The ladder
could not be re-staged in that run's container (its background arms are Berlin assembly
contigs and `data/` is gitignored), so distance was read two weaker ways instead: a second
index date, release 97's 371,454 proteins, where the gate costs 0 of 909 whole genomes and 0
of 861 fragment calls; and the identity of the winning HSP inside every arm, where the
removal rate is flat. Neither removes relatives, which is what the ladder does. Until the
ladder is run the gate is measured and not shipped.

The 80 are a committed list (`results/plasmid_ambiguity/tiers.tsv`) if anyone wants to
adjudicate them directly instead. The cheap half is a reporting change and
costs nothing: this arm's honest headline is two numbers with their denominators, 10.94% on
the adjudicable stratum and 13.77% as labelled, in the same way `results/false_call_cut/`
reports its >=97%-identity stratum apart.

Also open from the same run, and smaller: the shipped subject witness costs **7 of 245**
dsDNA phage fragments at 1,500 nt - the first measured sensitivity cost for that rule, on a
population `results/false_call_cut/` did not have. Whether those 7 are error is the same
adjudication question.

**THAT MEASUREMENT HAS NOW BEEN RUN AND THE GATE IS CLEAR ON THE DISTANCE AXIS**
(`results/mobile_gate_distant/`). The ladder's background arms still cannot be re-staged -
SRA is unreachable and `data/` is gitignored - but that blocks the SPECIFICITY arm only, and
the question this section asks is about the gate's COST on real divergent viruses, whose
whole population is the committed 160-genome panel of `results/distant_range/`. That panel
rebuilds byte-identically from RefSeq release 238, so the cost side is answerable at $0 and
has been. On the 1,500 nt fragment unit the gate refuses **0.795% of real phage calls at
`id35` and 0.683% at `id25`**, against the 1.69% that would have put it below the shipped
witness's exchange rate - **3.80 and 4.42 points per % lost against the witness's 1.79** -
and **no phage genome at any tier loses every call it had** (0 of 35, 0 of 35, 0 of 35, 0 of
35, 0 of 32). The prediction that it would charge divergence is **wrong, and that is the
finding**: the cost runs 0.939% / 0.927% / 0.889% / 0.795% / 0.683% across the five tiers,
flat to falling, because the calls whose winning subject carries a mobile family at all fall
43 / 39 / 32 / 24 / 7 - faster than the call count. A conserved gene is not a gene with a
close relative, and at these tiers the mobile-gene relatives are removed with everything
else.

**One genome is lost and it is archaeal.** `NC_028256.1`, *Betaguttavirus
kodakarajimaense*, is the gate's only whole-genome refusal at `id35` and `id25` and the one
genome of 115 whose every fragment call goes at `id25`; its winning HSP there is
`YP_002221478.1` at 23.4% identity carrying `Phage_integr_3`. It is outside the phage-named
arm and inside the group `results/archaeal_gap/` exists to widen, so the gate's only
detection loss at distance falls on the host group this project has already spent a run
trying to reach. **What stands between the gate and production is now a decision, not a
measurement.**

Open from that run, and it is a judgement rather than a gap: **families whose own Pfam name
begins with `Phage_` do a large share of the refusing** (`Phage_integrase` 10 of 43 at
`none`, plus `Phage_int_SAM_4/5`, `Phage_int_M`, `Phage_integr_3`, and `YqaJ`, curated as a
viral recombinase domain). The declared split rule sends a family matching BOTH word lists
to the virion side, and the virion vocabulary is capsid/tail/portal/terminase with no
`phage` in it, so a phage integrase matched `integrase` alone. Moving them would lower the
cost here and lower the plasmid benefit by an unknown amount; settling it means re-staging
the plasmid arm and is not done.

**THE DECISION HAS BEEN TAKEN AND THE GATE IS WIRED.** It is now the fourth stage of the
contig cascade, after the protein tier, the region contest and the subject witness:
`viral_calls.calls_from_rows` applies the rule, `classify_contigs.py --mobile-gate-dir`
scans the subjects a call names against the two libraries, and `hapax fetch-db --only
mobile_gate` builds those libraries and their `sets.json` from a Pfam-A release, refusing
below 200 mobile and 300 virion families because a library that selects almost nothing
scans cleanly and refuses almost nothing. The run config key is `mobile_gate`, separate
from `pfam` for the reason the two sets are separate: the gate's libraries are the AUDITED
subsets and not the release the family sort searches.

Three things about that wiring are worth reading rather than assuming. **The gate's absence
is recorded, not refused** - no libraries means no flag, and `viral_calls` writes "not
applied on this run" into its census, so a run that never had them and a run where the gate
removed nothing are distinguishable. That is the defect the witness's own wiring shipped
with, where one missing config key reported the pre-witness false-call rate under the
post-witness label; `experiments/prod_run.sh` therefore REQUIRES the directory, because an
unattended paid run has nobody to read a reason. **The gate without the witness is
refused**, in the config and again at the stage's preflight: on the witness's survivors the
gate removes 30 of 137, on the pre-witness survivors 58 of 188, and that larger arm's cost
in real phage calls has never been measured. And **the winning row cannot spare its own
call** - the witness returns a copy of it, so an identity test would have made the rule
unable to refuse anything whose subject looks like a phage protein, which is most of what
it is aimed at; the test for that class is in `tests/test_viral_calls.py`.

---

**ANSWERED, in part, by `results/plasmid_below_one/`, and the part that is answered is the
part that was being assumed.** Below 1% is reachable and it is reachable three ways, none
free; a better per-gene plasmid annotation is **not** one of them (§11.35) and a bare score
floor costs the divergent panel (§11.36). Two things this section had left implicit are now
measured. First, the comparison to geNomad was never at a matched recall: neither geNomad
nor VirSorter2 had been run on the 400 dsDNA phage fragments, so "23x worse specificity"
had no recall column. Both reproduce (0.60% and 11.56% on the plasmid arm), and on the
phage fragments geNomad reads **17.25%** against this cascade's 59.00%, so the trade is far
less lopsided than the specificity ratio alone reads - but geNomad's curve is **above** this
one at every false-call rate (AUROC 0.9398 against 0.7488, and 79-85% recall at this
cascade's own 10.75% plasmid rate), so the gap is a discrimination gap and not an operating
point. Second, **this cascade's ceiling on that unit is 65.00%**: the protein tier finds any
viral HSP at the operating bitscore on 260 of 400 fragments and the cascade only removes,
while geNomad reaches 99.75% because it can call a fragment carrying no recognisable gene.
That is `results/rna_margin/`'s mechanism arriving from the specificity side, and the
production unit is in the same regime - 96.2% of the discriminating library's named
background is under 1,500 nt.

### 12.17 The 733 pile contigs the other tools call and this one cannot

`results/tool_adjudication/` measures it: on the 11,491 redefined unidentified contigs
geNomad calls 66 and Jaeger 682, hapax calls 0, and hapax scored every one of them, so
none of that is a refusal. It is the measured consequence of asking a protein-alignment
route about sequence selected for having no protein alignment. The two tools agree with
each other on 18 of those contigs and disagree on the rest, so what the 733 ARE is open.

**The experiment.** Run the C2 family channel of `results/tool_adjudication/` over those
733 with the same gathering cutoff, the same shuffled null and a length-matched arm of
pile contigs no tool called. The channel is already measured to fire on 99 of 359 shared
calls and 0 of 383 matched non-viral contigs, so it can both confirm and refuse. What it
cannot do is make a novelty claim (§11.18), and a fire there would say "this pile contig
carries a known viral family", which is the first independent evidence either way about
material this cascade's own route cannot reach.

### 12.18 VirSorter2's scored set is not recoverable from its committed output

Its census says it scored 695 of the 1,416 contigs it was given and not which, so for any
contig it did not call, membership of its scored set is unestablished. Every three-tool
"hapax-only" figure is therefore an upper bound with a lower bound of zero, and
`results/tool_adjudication/` quotes the two-comparator figure for that reason.

**The experiment.** Re-run VirSorter2 on the `ge1500` arm keeping
`iter-0/all.pdg.gff` and the per-group score tables, which name the contigs that reached
its classifier. It is 1,147 s for 1,416 contigs, so this is cheap; it was not done here
because nothing else in this run needed the tool re-run, and an inferred scored set would
have been a second unestablished denominator rather than a fix for the first.

### 12.19 The one route to below 1% that is not dead has no distance number

`results/plasmid_below_one/` arm S: a logistic regression over the evidence the cascade
already holds for each call - the four candidate scores, aligned length, log E-value,
surviving regions and distinct subjects, whether a cellular rival exists at all, the subject
span - trained plasmid-against-phage with whole source records held out by `GroupKFold`. It
reaches **1% plasmid at 17.00% dsDNA phage fragment recall** against the reference curve's
9.00%, with name-derived features dropped, and it is not the degenerate near-constant model
(per-fold predicted probabilities span 0.55 to 0.76). Its AUROC moves +0.007, inside its own
bootstrap range, so the honest statement is **not** "it discriminates better" but "it is
roughly twice as good in the 1% corner, which is a sliver of the plane AUROC averages over".

**The experiment, and it is the same one §12.16 held the mobile-gene gate behind:** price it
on `results/distant_range/` at `id35` and `id25`. Nothing here measures what it costs a
divergent genome, and a rule trained on near-reference plasmid-against-phage separation is
exactly the shape that could charge divergence - the gate was expected to and did not
(§12.16), which is a reason to measure rather than to assume either way. Its cost arms are
re-stageable for $0 from `experiments/distant_panel.json`; its background arms are not.

Two secondary things hold it back even if that run is clean. Its 0.6% column is unstable -
6.00% with the name features and 14.75% without, two thresholds landing either side of a
cluster of nine negatives - and it is a **trained model** in a tool whose whole design is
rules with stated operating points, which is a question about what this tool is rather than
about what the numbers say.

### 12.20 An RNA-only scope costs nothing in RNA and 65% of the calls, and its own false-call rate is unmeasured

`results/rna_only_scope/` prices Imo's proposal to shrink the tool to RNA viruses. Inside
that scope there is no specificity/recall trade left: one lineage lookup on the subject the
call already rests on takes the plasmid false-call rate from **10.75% to 0.00%** (0 of 995,
0 of the 731 adjudicable) while RNA recall stays at **100%**, on the full-length unit and on
the 1,500 nt unit alike. AUROC on RNA positives against the plasmid negatives is **0.9964**
at the fragment unit against this cascade's 0.7488 on dsDNA phage. All 107 surviving plasmid
false calls rest on a DNA-virus subject, which is why the rate is zero rather than small:
the stratum §11.35 could not separate is a *phage* stratum.

**The number that did not exist before that run is the one the decision turns on.** Every
RNA figure this project had quoted was on 365 full-length genomes; the 1,500 nt RNA arm was
staged and never searched. It reads **365 of 365**, against 260 of 400 for dsDNA phage at the
same length, because an RNA virus genome is almost entirely coding. That is
`results/rna_margin/`'s mechanism and §12.16's ceiling meeting in one place, and it says the
RNA lead survives being put on the production regime's own unit, which it had never been.

**What is open is not the rule, it is the negative set.** The 0.00% is against a DNA negative
set, and for an RNA-only tool the false calls that matter are host transcripts, rRNA and
cellular mRNA. The experiment is the scope rule on this library's own 2,000 taxonomically
named background contigs, where `results/rna_margin/` measured the bare best-hit rule at
16.95%; it is a re-staging problem (Berlin contigs, `data/` gitignored, SRA unreachable) and
not a method problem, the same shape as §12.19's gap. The only thing provable from here is a
bound: the scope rule only removes, so its background rate is at most the shipped cascade's.
**No reading of that run supports "an RNA-only tool would have no false calls."**

Three secondary facts belong with the decision. The scope keeps **340 of 934** post-snapshot
viruses and **34.64% of the 742 calls the shipped production run reports**, so it gives up
about two thirds of the tool's current output - while the existing false-call gates are
already an RNA filter nobody designed as one, keeping 93% of RNA-subject rows against 7% of
DNA-subject rows. The rule does not charge divergence at `id35` and charges **5.3% at
`id25`** on the fragment unit (3 of 57 RNA genomes whose only surviving relative is out of
kingdom), while the whole-genome unit reads 100% at every tier - a fragment-level loss a
genome-level reading cannot see, the inverse of §11.33. And the boundary is **Orthornavirae,
not Riboviria**: 4 of the panel's 160 records are molecule-word RNA and
lineage reverse-transcribing, so the realm would quietly include DNA-genome viruses.

### 12.21 A looser floor inside the RNA scope buys real RNA — the output is wired, the looser point is not

`results/rna_all/` answers §12.20's closing question: an RNA-scoped output **can** afford a
looser floor than the shipped one. On the real library the clean point is **E ≤ 1e-3 at 35
bits**, which puts **353 contigs in scope against the shipped point's 321 — 32 more RNA
calls** at **0 of 45,180 shuffled contigs, 0 of 14,934 named-cellular contigs, 0 of 995
plasmid fragments and 0 of 400 dsDNA phage fragments** in scope, and with *more* divergent
panel retention rather than less (fragments 216 → 226 at `id35` and 53 → 59 at `id25`,
genomes 57 → 59 at `id25`). The committed invocation was run twice from clean and every
point of every arm is identical. So the kill condition does not fire: the gain has ground truth
behind it and is not an artefact of one library.

**What makes it affordable is the scope gate, not the floor.** At E = 1 and 25 bits the
library's raw calls go 752 → 2,350 and the shuffled twin's 0 → 1,554 — indefensible on the
primary output — and the Orthornavirae boundary then removes **86.2% of the shuffled arm's
calls and 99.1% of the plasmid arm's** against 76.6% of the real library's. Noise and mobile
elements arrive carrying DNA-virus subjects. That asymmetry is the finding, and it is why a
looser point is readable inside the scope and nowhere else.

**Two numbers that must travel with it.** The plasmid **0.00% is an operating-point property
and not a property of the scope** — 1 of 995 at E = 0.1, 2 of 995 at E = 1 — and the
**named-cellular 0 of 14,934 is a partition rate, not a false-positive rate**: that partition
is a second instrument whose bias runs in both directions (§12.20), and the one real
measurement of this quantity is `results/rna_margin/`'s 16.95% for a different rule at a
different point.

**What is wired is the output, at the shipped operating point.** `[databases] rna_scope`
writes `viral_calls_rna.tsv` beside `viral_calls.tsv` — the calls whose winning subject is
Orthornavirae by lineage — and changes nothing in the primary call set, which
`tests/test_rna_scope_output.py` asserts byte for byte rather than assuming. **The looser
point is measured and not wired**: turning it on is a decision about what an output is for,
and what it would still be taking on trust is the unmeasured RNA-only background rate above.
The experiment that would settle *that* is unchanged from §12.20 and is a re-staging problem.

---

## 13. Interface

### 13.1 The command line is the contract

```
hapax run SAMPLE.R1.fq.gz SAMPLE.R2.fq.gz --seed N --trim-r2 K --library ACC --out RUNDIR
```

`--library` is required for the same reason `--trim-r2` is: the panels a run is checked
against — the depositor truth panel and the cross-plant background — are properties of the
library, and a default would score this sample against another one's ground truth. It
resolves through `experiments/stage_refs.py`, which keeps three answers apart: a resolved
panel runs, a library whose entry names **no** panel is skipped with the committed reason
(Berlin's case: its positive control is the spiked ladder, not a panel), and a library with
no entry refuses the run. Those three were one condition before, and collapsing them is how
a run comes to report ground truth as checked when none exists for that water.

`RUNDIR` holds the manifest, the tier table, the per-read rows as JSONL, the per-contig rows,
**`removal_evidence.tsv`** — one row per route per removed contig, carrying the identity,
alignment length, E-value, bitscore and query coverage that justified the removal (§4.5,
§5.1) — the calibration block, the assembly version and `blind_spots.json`. Everything
downstream, including the web view, reads those committed files and nothing else.

`removal_evidence.tsv` is emitted in input order with no score and no ranking on it, and
`route` is a column because a protein row carries an identity and a coverage, a Kraken2 row a
taxid and a confidence, and a ribosomal row matching bases: three kinds of number that must
not be pooled.

**Implemented in [`hapax.py`](hapax.py)**, deliberately as an orchestrator: every number in
the run directory comes from the `experiments/` script that already measures it, with that
script's own seed and manifest, because a parallel implementation would be a second
instrument and this project does not compare two. Stages: `cascade`, `contigs`, `reads`,
`linkage`, `census`, `calibration`, `intervals`, `layers`, `strains`, `divergent`,
`shortlist`, `viralcalls`, `panel`, `crossplant` — where `divergent` reads the continuum of
§5 over the removed pile.

**The last three are measurements that used to exist only as reports over one directory**,
and a new sample now gets them without anyone re-deriving them. Nothing about what they
measure changed in the promotion: `tests/test_removal_shortlist.py` reproduces the published
cell from the committed rows, and `tests/test_truth_panel.py` and
`tests/test_crossplant_stage.py` reproduce the published panel composition and subject count.

- **`shortlist`** ranks the pile tier 1 removed by how much of each contig its best hit
  explains, and emits `removal_shortlist.json` and `removal_shortlist.tsv`: the whole joint
  coverage × identity table, the shipped band's cell with a count on it, and the
  near-reference control arm's count in the same cell, drawn by the same code in the same
  pass (§5.1). The band is the one `results/holdout_cascade/` measured, and the output
  carries the sentence that qualifies it — it was drawn where the one known positive sits, on
  a positive set of size one — rather than quoting a tuned cut as a property of the method.
  The null is supplied or dropped **by name**; absent and unstated is a refusal.
- **`viralcalls`** reports what tier 1 removed on the evidence of an index that is *viral*,
  with the distance that removed it, and emits `viral_calls.json` and `viral_calls.tsv`.
  **This is the half of §4.5 that was missing, and `results/holdout_cascade/` is the
  measurement of its absence**: the withheld genome was removed at 66.5% identity over 620
  aa against a RefSeq viral RdRp at bitscore 812, and appeared in no output, because
  `identified` was a union over every index and nothing downstream carried which index had
  fired. §4.5 made the removal state its distance; it did not make the removal state its
  *kind*, and without the kind a reader cannot tell a bacterial protein hit from a viral
  one. The three published tools benchmarked in `results/opensource_bench/` all emit a call
  list and all three report that genome; the only thing they had that this pipeline did not
  is this file.

  What a call is: a protein-route row, at the run's own `--operating-bitscore`, against an
  index `experiments/reference_classes.json` declares of class `viral`. **Nothing is
  searched, no threshold is added, and nothing extra is subtracted** — the contig is still
  removed, because the reads really are explained by it. What changes is that the removal
  stops being silent about kind as well as distance. An index that file does not declare
  **raises**, for the reason `library_facts.py` raises for an unknown library: defaulting an
  undeclared index to background is exactly the behaviour that lost the holdout virus. The
  nucleotide taxonomic route is declared `taxonomic_mixed` and is deliberately **not** a
  call, because its row carries a taxid and a confidence rather than an identity and a
  coverage and so cannot populate a distance — which understates sensitivity rather than
  overstating it. Band labels are §5.1's, as data rather than as prose, printed beside the
  identity they came from. **The call's own false-call rate on real non-viral sequence from
  the same water ships with it** (§8, `results/viral_calls/`); a shuffled null alone is not
  a bias statement.
- **`panel`** scores the run's assembly against the depositors' own genomes from the same
  water, with the 53 zero-read genomes of the same committed panel as the false-join control,
  and carries what that panel cannot test into its own output: not sub-3.8% fusion, because
  the panel is not a lineage mixture, and nothing at the median depth 1 where most of the
  residue sits (§6, §7). Recovery and residue size ship as a pair (§4.3).
- **`crossplant`** subtracts a panel of other plants' libraries with that panel's rules as
  checks rather than as prose: a query library inside its own panel is a refusal, the contig
  arm uses the read arm's own 90 nt window or refuses, and a report missing the paired
  per-plant strata or either operating point fails the stage rather than being passed on
  (§7.1). The panel resolves from the committed registry with its digest, and what is staged
  for reuse and what each pass still re-downloads are both recorded, so a fresh download
  cannot read as reuse.

**The driver refuses rather than defaults**, which is §8's rule as code: `--trim-r2` is
required, `--block` arithmetic is checked against the library's counted reads before the run
starts, a per-read field whose reference or tool is absent stops the run unless it is dropped
*on purpose* with `--report-without`, and a stage whose inputs are missing writes
`status: "skipped"` with a reason and marks the run incomplete. It separates *searched, zero
hits* from *not searched*, and it never guesses a sample's reference.

### 13.2 Figures and the web view are generators, not pages

`experiments/make_infographic.py` and `experiments/make_web.py` read a `RUNDIR` and write
their output; a number typed into a figure is a number without provenance, and this project
has withdrawn claims whose prose drifted from its outputs. Missing runs are left out rather
than filled in.

Panels: the breakdown as one stacked bar with intervals and operating points; the cascade
table with the threshold sweep live on a slider, so the reader sees the factor of twelve
inside one database; the cost curve with measured points only and the unflattened far end
shown as **absent** rather than extrapolated; the divergence ladder labelled ordinal; **the
class A continuum, ranked by polymerase identity with the per-gene spread drawn and the
coverage-explained shortlist shown as a cell with a count**; the residue table with every
field's null and known-positive beside it; the joint space as a density with its two
reference clouds; blind spots as a fixed panel, not a footnote.

**Three rules, enforced in the generator and not in review**: no figure without its operating
point, no pile without its interval, no score without the calibration run behind it. A panel
whose operating point is missing renders the words `operating point absent`; a fraction with
no interval is drawn as a bare tick; `cannot discriminate here` renders as a value.

Imo's reading preferences are part of the contract: summary first then detail, pictures over
words, rank and hide the tail, names not accessions, and **phage, virus and bacteria shown
separately on the two axes of §5.2**. Every figure ships its control row, drawn by the same
code.

### 13.3 Every sensitivity control the reader can honestly move, moves

Imo, 2026-11-23: *"all sensitivity controls within reason adjustable at output time. we want
this page to feel like a playground, but uncluttered and with sensible defaults."*

This is cheap because of a decision already taken: **the report is un-thresholded by
construction**. Every per-read and per-contig row already carries the continuous numbers —
identity, alignment length, E-value, bitscore, coverage, depth, occupancy — and the cascade
already writes the per-tier per-read outcome. So moving a control is **re-filtering and
re-sorting what was computed**, not recomputing it, and the page is a reader over committed
files either way (§13.1).

**Four rules, enforced in the generator.** They are what stops a playground from
manufacturing the numbers this project has had to withdraw.

1. **A control moves its null, its known-positive control arm and its census with it.** A
   threshold quoted without its own null is the exact shape behind the withdrawn readings of
   §8, and the withdrawn "92.3% of shuffled reads hit" was a figure taken with no E-value
   floor at all. So the shuffled rows and the identified-material rows are filtered by the
   same predicate in the same pass, and the panel redraws all three or none. The sliders
   are **bounded to the range where the null and the control exist**; past that edge the
   panel renders `null not measured at this setting` rather than a clean-looking number.
2. **Discrete where the measurement is discrete.** Kraken2 confidence was *run* at
   0 / 0.1 / 0.2, so that control **snaps to the measured points and never interpolates** —
   a factor of twelve lives between them and a smooth slider would invent the middle. Same
   for the index-size axis: measured points only, and the unflattened far end stays absent
   (§9).
3. **Every reading carries its setting, and the shipped default is marked.** Defaults are
   the operating points this spec measured; a moved control is shown as moved, every export
   and copied figure carries the setting string, and the page state is in the URL so a
   reading is citable. One click returns to the shipped defaults.
4. **A control may change what is shown, never what was computed**, and where moving it
   re-labels material the label re-renders with it. Thresholds move contigs between tiers, so
   a contig reads *tier 1 at your setting, tier 2 as shipped* rather than silently changing
   pile (§4.4).

**Adjustable, because the numbers already exist at every setting:** the significance floor
(an E-value, in decades: the bitscore slider was cut because a merged read gains less
bitscore than its length predicts, so the E-value is the test and a second floor over the
same hits was a second way to read one number) on any search panel; identity and coverage bands, including the two
axes that define class A's shortlist cell, with its count and its control count recomputing
together; the minimum contig length and depth for the characterisable set (shipped at 500 nt
and 2×); ranking by the conserved gene against whole-contig best hit, with the spread always
drawn; which cascade tiers are in the union, with the **marginals recomputed rather than
reused**, because marginal contribution depends on order; merged-read against per-mate view;
the recurrence depth stratum and occupancy cut; and the residue table's filters, with
`cannot discriminate here` always a visible value and never filtered away by default.

**Not adjustable, and the page says why rather than leaving it off silently:**

| control | why it cannot move at output time |
|---|---|
| database size or choice beyond what was run | a measurement at a size we did not run cannot be synthesised; the cost curve shows measured points and marks the far end absent |
| the mate-2 trim | it changes the reads, so it changes every number downstream. It ships as **two measured runs** (14 and 16, 1.7 points apart) with the curve, not a slider |
| assembly path settings | they move the residue by 8.79 points and need re-assembly and re-identification; they ship as arms with their flags (§3b, §4.3) |
| search sensitivity and seeding | DIAMOND at three sensitivities, BLASTP and full Smith-Waterman return the same nearest relative to the decimal, so there is nothing to tune; the constraint is the significance statistics (§11.16) |
| the interval and the design effect | not a control. The Wilson interval is widened by the measured overdispersion (1.57× / 1.43×) and cannot be switched off (§8) |
| the two cross-plant operating points | they disagree by a factor of four and **neither travels alone**, so both are shown rather than one being selectable (§7.1) |
| anything that would produce a novelty call | there is no threshold to expose, because there is no score (§0, §11.1) |

**Uncluttered means a handful visible and the rest behind one disclosure**, in the same
summary-then-detail shape as the panels: the controls that change a headline sit with that
headline, and the rest live in a Detail list. A control the reader never moves should be
invisible, and a control that cannot move honestly should be visible as a stated constraint.

### 13.4 One format, every sample

Imo, 2026-11-23: *"we're building a **generic** tool. **generic**. that runs on **any
sample** and reports results in a **consistent format**. everything we've been doing before
this is a **guide experiment**... even if that tool hides the holdout among 400 other
perfectly assembled diverse genomes."*

**The report is a fixed list of sections in a fixed order, identical on every library.** The
generator holds one list. A section is never added because a sample has something extra and
never dropped because a sample has nothing: where a library does not carry a measurement, the
section stays where it is and says, in one line, that this run did not measure it — the same
sentence in the same place for every such library. Two consequences this spec is explicit
about, because the first cut of the page broke both:

- **A page that reshapes itself per sample cannot be compared with another page.** A reader
  who learns where a figure lives on one library must find it in the same place on the next.
  The earlier rule that demoted an empty summary panel into Detail kept any one page tidy at
  the cost of every page having a different shape, and it is gone.
- **A missing section and a measured absence must not look the same.** An absence is a census
  entry with the run's own reason in it (§13.1's refusal discipline, one layer out): a stage
  that was not run says so, with what it would take, in the place its result would have
  occupied.

**The report has no ground-truth section, on any sample.** Imo, 2026-11-23: *"WHY WOULD WE,
WITH UNKNOWN WASTEWATER, HAVE A GENOME WITH A DISTANCE FIXED BEFORE THE RUN? BY DEFAULT WE
KNOW NOTHING. WE ALWAYS KNOW NOTHING."* A genome whose true distance was settled before the
run — the withheld genome of §6, the deposited panel of §6d — is a **fixture that validates
this tool**, not something the tool found in anybody's water. It therefore belongs to the
validation suite, `tests/` and `results/holdout_run/`, and **nothing in the report is built
from it**: no panel, no row, no marker on the distance axis, and no input a descriptor could
only fill on the fixture library. The **spiked divergence ladder of §8 is not one of these**,
and the difference is who fixed the distance: its genome is not from this water, the rates
are the run's own, and it is spiked in rather than looked for, so it describes the instrument
and never the sample. It is a production stage, it fills no section of the report, and the
page reads its calibration block where there is one. The report contains what was measured on this water and
nothing about what we happened to know in advance.

This went wrong twice, in opposite directions, and both are worth recording because both
looked like progress. First the withheld genome was the hero panel of the one library that
had one, which is a page shaped like a fixture. Then it became a section on *every* page that
every other sample rendered empty, which is worse: it tells a reader of their own water that
something is missing from it. The third answer is that the section does not exist. Three
descriptor inputs went with it, and the Berlin page was drawing the withheld genome's point
on its distance axis from the holdout's gene map — a fixture's known distance printed on a
page about a different sample. A test asserts the generator carries no input and no panel
that only a fixture could fill.

**Nothing on a page is written for one sample.** Every plain-English claim is assembled from
committed data — `experiments/virus_vocabulary.json` for the biology, `libraries.json` for
the sample facts, the run directory for everything measured — and the renderer supplies
grammar only (§13.2). The page's own title and the one line saying what the water is were the
last hand-written English on it; they are now derived by `experiments/page_descriptor.py`
from the library's `sample` block, which carries the matrix, the place, the collection date
and the molecule, each with how it was established. **A fact the library does not carry is
left out of the sentence, never guessed**, and a library with no sample block gets a page
that says that rather than a confident sentence nobody can attribute. A descriptor may state
a title or a lede itself; that is an override, honoured and recorded as one beside what would
have been said.

The test of this rule is operational: **a library nobody has touched produces its page with
nobody writing a sentence for it.** A descriptor is then a run directory, the files outside
it the panels may read, and nothing else.

---

## 14. What this is not

It is not a novel-virus detector and it emits no novel-or-not call. It is an instrument that
says, for one sample: how much is known and by what, how much assembles, what sits at real
distance from anything published and **what that distant thing is most like**, how much
cannot be characterised at all, and what each answer cost. The deliverable is the three
output classes on one distance continuum, the cost-versus-completeness curve, and a
multidimensional measurement of signal against noise in which every axis carries its own null
and its own per-sample calibration.

The residue is reported as residue. The known is reported with the distance that justified
removing it. And nothing in the output says *threat*.

---

## Appendix — where the old section numbers went

This revision renumbers the spec around the three output classes. Committed scripts and
reports cite the previous numbering, and **they are deliberately not edited**: a comment-only
change would put their committed `script_sha256` out of step with the manifests they shipped,
which is the exact condition that hash exists to rule out. They get corrected the next time
those scripts run. Until then, read citations through this table.

| cited as | now |
|---|---|
| §1, §1.1 (architecture; why a measurement, not a call) | §2, §3 |
| §2 (tier 1, the cascade table) | §4.4 |
| §2.1(i) (divergence of anything not a close homolog) | §4.5, §5.1 |
| §2.1(ii) (part aligns, rest does not) | §11.7 — withdrawn at read level, lives after assembly |
| §2.1(iii) (evidence that no-match sits below ~80%) | §12.3 |
| §3 (tier 2, assembled but unidentifiable) | §7 |
| §4, §4.1 (tier 3; the per-read evidence report) | §7, §7.1 |
| §4.2 (the axes of the measurement; item 5 withdrawn) | §7.1, §2.1, §11.5 |
| §4.3 (merge the mates first) | §4.2 |
| §5, §5.1 (the distance continuum; the four residues) | §5, §6, §7 |
| §6 (calibration and versioning) | §8 |
| §7 (declared blind spots) | §9 |
| §8.1 / §8.2 / §8.3 (CLI, figures, web view) | §13.1 / §13.2 / §13.2 |
| §9 (what this is not) | §14 |

### 12.11 The far regime has no positive set, and this is now the binding gap

`results/public_bench/` built the closest thing to a public benchmark that exists and the
honest conclusion is that **it does not reach the regime this tool is pointed at**. Of 934
RefSeq genomes deposited after every tool's database snapshot, **2 sit below 25% identity to
the leak-free index and 35 in 25–35%** — against a real operating point of 47.8% median
identity to anything published. The time split is not a divergence split either: 26.3% of
that query set still has a ≥95% identity hit at the leak-free date. The family holdout gets
to a 44.8% median and is the only arm in that directory at the operating point, but it is
**one index rather than 76 leave-one-outs**, so its 93.0% is a lower bound and no margin from
it is attributable to a family.

So every comparison this project has made against the published tools — the substitution
ladder in `results/bench_matched/`, whose RNA headline is now withdrawn (§10), and the
time split and family holdout in `results/public_bench/` — is measured **above** the band
that matters. The ladder's rungs were unlabelled on the identity axis until
`results/bench_matched/` relabelled them; the new arms are labelled and still land in the
wrong place, for the opposite reason: real deposition does not produce deep novelty on
demand.

**The experiment.** Not another split of RefSeq, which has no more far-regime members to
give. Two candidates, in order of what they would settle:

1. **Per-family leave-one-out over the 35 families whose queries sit below 35% identity**,
   which converts the one lower bound into 35 attributable numbers and costs 35 DIAMOND
   databases — the trade `experiments/public_bench_family.py` records taking the other way,
   and cheap enough to reverse now that the arms exist.
2. ~~**A positive set from IMG/VR or the Serratus RdRp catalogue restricted to members with
   no RefSeq relative above 30% identity**~~ — **corrected 2026-12-05 before it ran**, by the
   distant-range thread's own measurement: **below about 20% identity a pairwise search finds
   nothing at all.** Stripping every relative above 15% identity leaves 160 of 160 genomes
   with no findable relative, and the lowest realised identity any removal produces is 19.6%.
   So a set selected for having no relative above 30% spans a band that is mostly unfindable,
   and it would test whether hapax correctly **fails to fire** — a refusal census, which is
   worth having and is not sensitivity. The populated far bin comes instead from **removing
   relatives from the index at graded identity tiers**, which that thread has run and which
   yields **369 real, unmutated genome/tier cells in 20–35%**. It does not duplicate
   candidate 1, which asks a different question (one family absent against one identity band
   thinned), so both still stand.

   Whichever route populates that band, one thing has to be declared before any external
   catalogue is used: whether its own membership was decided by a search against the
   databases hapax indexes. A positive set selected for recognisability is a leak that no
   index date can remove.

3. **Below 20% identity the protein route is not the instrument** — the floor, the `id15`
   tier and what would have to be run there are §12.12's (added by hapax PR 82; if that has
   not merged yet, this is the forward reference and not a missing section), not this
   section's. The one claim that belongs here: a sub-20% arm measures the protein tier's
   **refusal**, so a retention number read off it is a category error.

Until one of those runs, **no claim about this tool below 35% identity is supported by a
positive set**, and the directory says so in its own words rather than leaving the reader to
notice the bins are empty.
