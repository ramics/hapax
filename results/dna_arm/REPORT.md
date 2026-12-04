# DNA viruses, and whether the RNA margin was settings

**Run:** [`experiments/dna_arm_run.sh`](../../experiments/dna_arm_run.sh), then
[`experiments/dna_arm_report.sh`](../../experiments/dna_arm_report.sh). Every table is
generated into [`TABLES.md`](TABLES.md) by
[`experiments/dna_arm_tables.py`](../../experiments/dna_arm_tables.py); nothing here is
typed except the prose. The declaration is
[`experiments/dna_arm.json`](../../experiments/dna_arm.json), committed before any arm ran,
with its three amendments and the five predictions it can be wrong about. The panel is
[`experiments/dna_panel.json`](../../experiments/dna_panel.json). Both files' sha256 are in
the manifest.

## What was asked

Imo, 2026-12-04, two messages: *"can we maybe look at DNA viruses?"* and, about
`results/bench_matched/`'s headline, *"100% vs 36% feels like a huge difference... not
settings?"*

They are one measurement read twice, so they are one arm. And the second question deserved
a better answer than the first version of this report would have given, because **the
published comparison ran every competitor below its own ceiling**, and the DNA side of its
split was three genomes.

## The short answer

**On DNA, hapax is ahead, and the published claim that it is not was an artefact of a
three-genome arm.** `results/bench_matched/` reported geNomad keeping 93.3% of the DNA
genomes at r20 against hapax's 100%, from phiX174, one mastadenovirus and one crAss-like
phage — 14 of 15 rung sequences, where one genome moves the figure 6.7 points. On 20 DNA
genomes across 17 families, at r20, hapax reads **100%** with its own genomes removed from
its index, against **89% for VirSorter2** and **77% for geNomad at its best honest
configuration** (full markers, `annotate -s 7.5`), both with nothing removed. VirSorter2,
not geNomad, is the DNA comparator — it is 12 points the better of the two there, and the
first version of this report quoted the weaker one. So hapax's DNA lead over the best
published DNA tool is **about 11 points**, not 26. Under the length-matched control, which
§4 explains why this panel needs, the same comparison is 100% against 77.1% and 48.6%.

**And one place hapax loses, which belongs up here.** At the `id30` tier — every index
protein above 30% identity to the panel removed — **VirSorter2 beats hapax on DNA**, 89%
against 81%, and 77.1% against 45.7% on the genomes under 10 kb, with its null still at
zero. hapax's aggregate at that tier is still higher because VirSorter2 gives up the RNA
panel, so the aggregate hides it. §4b.

**On RNA, Imo was right that settings were doing work, and the headline is withdrawn.**
geNomad's published RNA number came from its *reduced* 42,098-profile marker set. On its
full 227,897-profile set the same search, same database build and same filters read **84%**
at r20, not 44%, and at `annotate -s 7.5` — its highest documented search sensitivity, with
its filters still on — **86%**. hapax's comparable figure is 96%. So the right statement is
**96 against 86**, and "100 against 36" is withdrawn rather than reconciled.

**One setting buys real sensitivity and does not pay for it, and it is not the one I
expected.** `annotate -s 7.5`, geNomad's search sensitivity, lifts r20 from 79.0% to 81.5%,
**r30 from 54.0% to 62.5% and r40 from 16.5% to 29.5%** — nearly doubling the deepest rung —
while its shuffled null goes 0.5% → 1.0% and its background rate 0.10% → 0.15%. That is a
knob that works, it is in geNomad's own documentation, no run in this repo had ever moved it,
and **it is reported here as geNomad's number from now on**.

**What does not work is the filter preset.** `--relaxed` lifts r20 to 95.5% and
simultaneously calls **60.5% of dinucleotide-shuffled sequence** and **47.2% of real
background** viral — and reads the same at `-s 7.5` as at the default, so the filters
dominate it entirely. The declaration said before the run that a setting lifting retention
and its null together bought nothing. So the distinction the arm actually found is between a
**search** knob, which is free and which I had not measured, and a **filter** preset, which
is not: not "every setting is a wash", which is what an earlier draft of this paragraph
said. And geNomad's own gene table says why no filter threshold could have closed the RNA
gap: its decision is a statistic over genes, and an RNA virus hands it one.

## 1. The panel, and the confound it exposed

40 genomes, 20 DNA and 20 RNA, read from GenBank's `LOCUS` and `ORGANISM` blocks with that
as the declared basis, a superset of the published 12 with the carried-over ones flagged.
The DNA side spans 17 declared families from a 1,768 nt circovirus to a 330,611 nt
chlorovirus, ssDNA and dsDNA, seven tailed phages and thirteen eukaryotic or ssDNA viruses —
because geNomad's markers and VirSorter2's groups are strongest on dsDNA phage, and a panel
of only phage would ask them the question they are built for while a panel of none would ask
the one they are not.

**r20 is still the operating point.** Searched against the panel's own CDS translations, the
grown ladder's rungs read a median **49.8%** amino-acid identity at r20 (the 12-genome panel
read 50.4%), against hapax's measured 47.8% operating point on real wastewater contigs.

**And the grown panel exposed a confound the 12-genome one could not.** The DNA panel's
median genome is **41,724 nt** and the RNA panel's **7,478 nt**, because that is what these
viruses are. Every tool here benefits from length: hapax calls a sequence viral on *one*
protein hit, so a 330 kb chlorovirus offers it hundreds of chances and a 1,768 nt circovirus
offers it two; geNomad's marker enrichment and gene-count floors lean the same way. So a
bare DNA-against-RNA split confounds nucleic-acid type with genome size, **in the direction
that flatters DNA retention for every tool**. The length-matched column restricts both sides
to genomes at or under 10,000 nt — 7 DNA and 14 RNA — and it is the only column quotable
about type where the two disagree. They disagree in one place, named in §4.

## 2. Where the competitors were run below their ceiling

Stated first, because five of the six are defects in the benchmark rather than in the tools.

| what was left on the table | what it was worth |
|---|---|
| `genomad summary` ran at defaults: `--min-score 0.7`, `--max-fdr 0.1` and seven marker and hallmark floors. `--relaxed` turns all of them off and was never passed. | r20 54.0% → 89.5% on the reduced set, and the shuffled null 1.0% → 60.5%. The gain is not usable; measuring it is how we know. |
| geNomad ran on `--use-minimal-db`, 42,098 of 227,897 profiles, because the full index was recorded as not fitting in 15 GB. Its per-type split had **never** been measured on the full set. | **r20 RNA 44% → 84%.** The single biggest correction in this report. |
| `genomad annotate -s` sat at its default 4.2 and 7.5 is documented. **No run in this repo had ever moved it.** | **The largest free gain of the six.** On the full marker set: r20 79.0% → 81.5%, r30 54.0% → **62.5%**, r40 16.5% → **29.5%**, with the shuffled null 0.5% → 1.0% and the background rate 0.10% → 0.15%. A sensitivity knob that does not pay for itself in false calls, which is the one thing the other two tools do not have. |
| Jaeger's published settings move only its window. `--rc` (default 0.1) and `--pc` (default 0.5) are its actual decision thresholds and no run here had touched them. | Nothing. §5. |
| VirSorter2 ran at its default `--min-score 0.5` when 0 is available. | §5. |
| hapax's held-out index removes the panel genomes and leaves their relatives in — which `self_removed_fasta`'s own docstring says. | §3, and it is the arm that could have refused the whole result. |

The first five flatter hapax and the sixth flatters it further. Fixing all six is what this
run is.

## 3. hapax with the neighbourhood removed, not just the genomes

The index tiers compose: each removes everything the tier above it removed, plus every
RefSeq viral protein that any panel protein reaches at the stated identity. `self` is the
published operation, re-run on the wider panel so the columns are comparable.

| removed from the index | proteins dropped | r20 | r30 | r40 | shuffled |
|---|---:|---|---|---|---:|
| nothing | 0 | 100 / 100 / 100 | 100 / 100 / 100 | 96.5 / 98 / 95 | 0 |
| the genomes' own proteins (`self`) | 5,655 | 98.0 / 100 / 96 | 97.0 / 99 / 95 | 90.0 / 94 / 86 | 0 |
| plus ≥90% identity | 25,697 | 97.5 / 100 / 95 | 95.5 / 98 / 93 | 84.5 / 86 / 83 | 0 |
| plus ≥70% | 37,095 | 96.0 / 100 / 92 | 93.0 / 96 / 90 | 72.5 / 77 / 68 | 0 |
| plus ≥50% | 57,009 | 96.0 / 100 / 92 | 87.0 / 91 / 83 | 41.0 / 50 / 32 | 0 |
| plus ≥30% | 98,396 | 72.5 / 81 / 64 | 37.5 / 54 / 21 | 8.5 / 15 / 2 | 0 |

All / DNA / RNA. The shuffled null is 0.0% on every row.

**Strip every relative down to 50% identity — past hapax's own operating point — and r20
retention is still 96%, against geNomad's 79% with its entire training intact.** So the
margin at the operating point is not the index holding the answer.

**At 30% it stops being above geNomad, and an earlier draft of this paragraph said it
was.** Removing the whole recognisable neighbourhood — 98,396 proteins, 13.6% of the index —
takes r20 to **72.5% against geNomad's 79.0%**: below, on the aggregate. The split is 81%
DNA against geNomad's 74% and 64% RNA against its 84%, so hapax is still ahead on the DNA
side at that tier and behind on RNA by twenty points, and the aggregate follows the RNA.
That is the correct reading and the one in SPEC §10. r40 is where the tiers bite, and that is the honest place to look for the limit: it
falls 96.5 → 41.0 → 8.5 as the neighbourhood goes, which is a homology search behaving
exactly as a homology search must.

**This arm is one-sided and the comparison must be labelled as such.** geNomad's markers,
VirSorter2's classifiers and Jaeger's weights were all trained on public viral sequence that
includes these genomes, and no equivalent removal is possible for any of them. A row
comparing hapax-at-id50 to geNomad-with-everything stresses hapax and nothing else. It is
run because it is the direction that could refuse the result, and it did not.

**The removal's own bias, and its direction.** The tiers are built from a DIAMOND hit table,
so a relative DIAMOND cannot find is not removed. Every tier therefore removes slightly
*less* than it claims and every retention figure above is an upper bound — and the deeper
the tier, the more it flatters hapax.

## 4. The split, and the one place the controls bit back

At r20, read with the length-matched control beside the raw split:

| run | r20 all | DNA | RNA | r20 ≤10 kb: DNA | RNA |
|---|---:|---:|---:|---:|---:|
| hapax, `self` | 98.0 | 100 | 96 | 100 | 94.3 |
| hapax, `id50` | 96.0 | 100 | 92 | 100 | 88.6 |
| hapax, `id30` | 72.5 | 81 | 64 | **45.7** | **57.1** |
| VirSorter2, default | 63.5 | 89 | 38 | 77.1 | 31.4 |
| geNomad, full markers, `-s 7.5` | 81.5 | 77 | 86 | 48.6 | 80.0 |
| geNomad, full markers, default `-s` | 79.0 | 74 | 84 | 40.0 | 77.1 |

Down to id50 the length-matched column agrees with the raw one: hapax's DNA retention is
100% either way, so its DNA result is about the virus and not about its size. **At id30 the
sign flips** — 45.7% DNA against 57.1% RNA on genomes under 10 kb, where the unrestricted
reading says 81% DNA against 64% RNA. So part of DNA's apparent advantage at the deepest
tier is genome length, and **only the length-matched column is quotable about type down
there**. geNomad's full-marker rows show the same shape from the other side: its
DNA retention falls from 77% to 48.6% at `-s 7.5` and from 74% to 40% at the default `-s`
under length matching, so its DNA strength is substantially a length effect too.

### 4b. Where hapax loses: DNA, at the deepest removal tier

Stated on its own because it is the one cell in this arm where a published tool beats
hapax, and an arm that only reported its wins would not be worth running.

| at r20, DNA | raw | ≤10 kb |
|---|---:|---:|
| hapax, `id30` (every relative at ≥30% removed) | 81% | **45.7%** |
| VirSorter2, default | 89% | **77.1%** |

At the `id30` tier — 98,396 index proteins gone, the whole recognisable neighbourhood —
**VirSorter2 is ahead of hapax on DNA**, by 8 points raw and by 31 points on the genomes
under 10 kb. Its null stays at 0.0% there, so this is not a setting artefact; it is what a
tool that does not consult a sequence database for its decision looks like when the database
is taken away. hapax's aggregate still reads higher than VirSorter2's at id30 (72.5%
against 63.5%) because VirSorter2 gives up most of the RNA panel, so **the aggregate hides
the loss and the split is where it shows** — which is the same lesson
`results/bench_matched/` recorded about its own aggregate, arriving this time against us.
And against geNomad at that tier the aggregate runs the other way
(72.5% against 79.0% at the default `-s`, 81.5% at `-s 7.5`, §3), so at id30 hapax is behind
one tool overall and behind the other on DNA.

**The comparison is asymmetric, and the asymmetry runs against hapax.** hapax's `id30`
column has 98,396 index proteins removed; VirSorter2's column has nothing removed, and its
classifiers were trained on public viral sequence that includes these genomes' relatives —
there is no equivalent removal for a trained model and none is attempted here (§10). So this
is not "VirSorter2 is better at divergent DNA viruses". It is the narrower and more useful
statement: **take hapax's database away and VirSorter2 is ahead of it on DNA**, which is
exactly the question a reader should ask of a tool whose whole method is a database search.
Reporting it the other way round — as a fair head-to-head — would overstate it, and leaving
it out would be worse.

Two further things it does not mean. It is not a statement about hapax at its operating
point: at `self` and `id50`, the tiers that correspond to "this genome is not published" and
"nothing above 50% identity to it is", hapax reads 100% DNA. And `id30` is an upper bound on the
removal, because DIAMOND cannot find every relative to remove, so the real `id30` is
somewhere above this row. But the direction is not in doubt, and it is the honest answer to
"what would hapax do on a DNA virus with no measurable relative": less well than VirSorter2.

## 5. What limits each tool, from its own gene table

A retention curve cannot tell three failures apart — the tool called no genes, it called
genes with no markers, or it had markers and its filters discarded the sequence — and
geNomad's gene table records all three. Read at r00, where a failure is a property of the
tool and not of the ladder (the full per-genome tables, one per marker set, are
[`TABLES.md`](TABLES.md) §7):

Both marker sets, because they differ enormously and a census with no label is a number
without its operating point:

| | genes | carrying a marker, reduced set | carrying a marker, full set |
|---|---:|---:|---:|
| RNA genomes, range | **1 – 8** | **0 – 3** | 0 – 8 |
| DNA genomes, range | 2 – 382 | 0 – 102 | 2 – 248 |
| *Influenza A segment 7* | **1** | **0** | **0** |
| *Rotavirus A segment 5* | **1** | 0 | 1 |
| *Enterovirus A, Hepatovirus A, dengue 1, rhinovirus A* | **1** | 1 | 1 |
| *Escherichia phage T4* | 265 | 102 | 248 |
| *Paramecium bursaria Chlorella virus 1* | 382 | 96 | 142 |

The column that carries the argument is the first one, and it is the same in both sets: an
RNA virus hands geNomad **one gene**. Whether that gene has a marker is what the marker set
decides — and on the full set most of them do, which is exactly why the full set is worth 40
points of RNA retention. What no marker set changes is that there is one observation to
compute an enrichment over.

**This is the mechanism of the RNA deficit, and it is structural rather than a threshold.**
geNomad's decision is marker *enrichment* over genes, with a minimum gene count and hallmark
counts beside it. An RNA virus is frequently a single polyprotein: one gene, one marker,
nothing to compute an enrichment over. That is why the only flag that closes the gap closes
it by falling back on the neural network's read of composition — and takes a 60.5% shuffled
null with it. No setting fixes a statistic that has one observation. hapax needs one protein
hit, so gene count cannot limit it; its protein tier calls no genes at all, DIAMOND blastx
translating six frames instead, so the first of the three failures cannot reach it either.

**One genuine marker-coverage hole, separate from the gene-count story.** *Inovirus M13*
has 8 genes and **not one marker** in the reduced set, and it is the one DNA genome geNomad
misses unmutated there. On the full set the same 8 genes carry **6** markers and it is found
at r00, so that hole is the reduced set's and not the tool's. And the one genome with no
marker on *either* set is *Influenza A segment 7* — 1 gene, 0 markers, 0 hallmarks
everywhere, which is the gene-count story and the coverage story in the same row.

**VirSorter2 at its most sensitive settings: the same trade as geNomad's, to the point.**
`--min-score 0 --min-length 0 --viral-gene-enrich-off` lifts r20 from 63.5% to **96.5%** and
its shuffled null from **0.0% to 91.0%** in the same move — on dinucleotide-shuffled sequence
with no information in it, scored by the same five groups. Its r00 does not move at all
(95.0% either way), so the setting adds nothing a correct call needed; everything it adds is
on the rungs where the sequence is hard, which is where a null is indistinguishable from a
find. On the real background it calls **141 of the 141 contigs it was able to score — 100.00%**,
which is the same statement as the 91% null, measured on real sequence.

**Which makes the pattern three of four, not three of three, and the exception matters
more than the rule.** The *filter* presets trade one for one — geNomad's `--relaxed` (95.5%
retention, 60.5% null) and VirSorter2's three flags (96.5%, 91.0%) — and Jaeger's
`--rc`/`--pc` move nothing at all because the prediction is an argmax. But geNomad's
*search* sensitivity, `annotate -s 7.5`, buys r30 54.0% → 62.5% and r40 16.5% → 29.5% while
its null moves 0.5% → 1.0%. So "every setting is a wash" is not what this arm found; what it
found is that the knob which searches harder is free and the knob which stops filtering is
not. The declaration's rule disqualifies the second kind, and it was written before any of
them was run. **So VirSorter2's quotable reading is its default**, where its null is clean:
63.5% all, 89% DNA, 38% RNA.

**Jaeger: its RNA zero is scope, not threshold.** Prediction P3, confirmed. At r20 Jaeger
reads 0.0% on RNA at its defaults, at the relaxed window, and at `--rc 0 --pc 0.01`, where
its two decision thresholds are as low as they go. The panel calls at the relaxed window and
at the relaxed thresholds are **identical**, which is the useful detail: Jaeger's prediction
is an argmax over its classes, and `--pc` only gates a call that has already won the argmax,
so lowering it cannot add a call where another class won. Its r00 RNA is 15% — it misses 17
of 20 unmutated published RNA genomes — so its RNA rungs below r00 are not readable at all.
This is a classifier trained to separate phage from host, asked about a question it does not
have a class for, and no flag changes that.

## 6. The refusals

**`genomad annotate -s 7.5` on the full marker set: NOT refused, and the first reading of
this was wrong.** mmseqs was OOM-killed at **13.6 GB resident** at `--splits 8`, and on the
reduced set at `--split 0` it asked for 26.8 GB, and I wrote that down as the target index
not fitting and `--splits` being unable to help. That was a conclusion from two failures
with the splitting at its default-ish end rather than from the knob itself. **At `--splits
48` it completes in 15 GB**, and `-s 7.5` on the reduced set at `--splits 8` likewise. A
`-s 7.5` widens the candidate set and the cost is per search pass, so splitting the search
is exactly the right lever; I had it backwards. One caveat on the correction itself:
geNomad's help says only *"split the data for the MMseqs2 search"* and does not say which
side it splits, and the first version of this report asserted the query. That was inferred
from the flag's effect, not read anywhere, so it is not claimed here either — what is
measured is the memory and the number of passes. The correction is here rather than in a quiet edit
because the wrong version was reported to Imo first.

**And the failure produced a complete-looking number first, which is the part worth
recording.** The run did not stop: `find-proviruses` and `marker-classification` each logged
*"genes.tsv was not found … please execute the annotate module"* and exited, the four modules
after them ran, and `genomad summary` printed **"Using scores from nn-classification.
Gene-based filters will not be applied"** and reported 1,098 viruses. A summary table from
the neural network alone, with every marker-based filter silently absent, indistinguishable
from a real run unless the module logs are read. What caught it was the shared parser
refusing for want of an aggregated classification table. That is this repo's rule — a table
that cannot exist and a table that is empty must not look the same — catching a defect in
somebody else's tool, and it is the argument for a parser that raises rather than returning
an empty frame.

`-s 7.5` is therefore reported against **both** marker sets, so the sensitivity knob and the
marker set are separated rather than confounded.

**VirSorter2 has no r05, r10, r30 or r40 column on this panel.** Amendment 1 of the
declaration: its cost scales with sequence at ~273 s per Mbp and the grown ladder is 49 MB,
so six rungs at two settings is about 7.5 h on four shared vCPUs. It gets r00, r20 and the
shuffled null; its deeper rungs stay as `results/bench_matched/` measured them on the
12-genome panel and are not re-measured here.

**No specificity engineering.** A sibling thread owns the cascade's false-call rate. This arm
measures sensitivity, and reports a false-call rate only so that a sensitivity number can be
read at all.

## 7. hapax's own false-call rate, before and after the stage that ships

Every hapax retention figure above is the protein tier's raw rule, which reads **18.10%** on
the 2,000-contig background sample — reproducing the 17.5% `results/bench_matched/` measured
on the full arm. geNomad at its default reads **0.10%**. Setting those side by side compares
a pre-filter stage to a post-filter one, so the region contest that landed on `main` this
morning (`results/region_contest/`) is applied here too, at the production point its own
declaration carries:

| | background | r20 | r30 | r40 |
|---|---:|---|---|---|
| hapax `self`, before the contest | 18.10% | 98.0 / 100 / 96 | 96.5 / 99 / 94 | 89.0 / 92 / 86 |
| hapax `self`, after the contest | **2.05%** | 98.0 / 100 / 96 | 96.5 / 99 / 94 | 89.0 / 92 / 86 |
| hapax `id50`, before the contest | 18.05% | 96.0 / 100 / 92 | 86.0 / 89 / 83 | 32.0 / 36 / 28 |
| hapax `id50`, after the contest | **2.05%** | 95.0 / 98 / 92 | 85.5 / 88 / 83 | 32.0 / 36 / 28 |

For the competitors on the same 2,000 contigs, with both denominators, because a tool that
declines a contig and a tool that passes it are not comparable on one rate:

| | called | of what it was asked (2,000) | of what it scored |
|---|---:|---:|---:|
| geNomad, full markers, `-s 7.5` | 3 | **0.15%** | 0.15% *(scored 2,000)* |
| geNomad, full markers, default `-s` | 2 | **0.10%** | 0.10% *(scored 2,000)* |
| VirSorter2, default | 6 | **0.30%** | **4.32%** *(scored 139)* |
| VirSorter2, `--min-score 0` | 141 | 7.05% | **100.00%** *(scored 141)* |
| Jaeger, defaults | 3 | 0.15% | 9.38% *(scored 32)* |
| hapax `self`, after the contest | 41 | **2.05%** | 2.05% *(scored 2,000)* |

**VirSorter2's 0.30% and its 4.32% are the same six contigs.** It answered 139 of the 2,000
and declined 1,861, so its as-asked rate is mostly a refusal rate — and
`results/bench_matched/` reports 4.46% for it on the full arm, which is the scored
denominator and reproduces here to within a seventh of a point. Read on what each tool
actually answered, the contest puts hapax below VirSorter2 and Jaeger and still about
fourteen-fold above geNomad; read on what each was asked, hapax is last. Both are true and
neither is the number on its own. geNomad's lead on specificity, which
`results/region_contest/` recorded, stands.

**And its sensitive setting calls 100.00% of what it scored.** Every one of the 141
background contigs VirSorter2 was able to score, it called viral. That is the same thing its
91.0% shuffled null says, measured on real sequence instead of shuffled, and it is the whole
argument against the setting in one cell.

### The denominator had a defect of its own, found because a rate exceeded 100%

The shared parser took `iter-0/all.pdg.gff.ftr`, VirSorter2's feature table, as the set it
was willing to score. **The feature table is not a superset of the calls.** VirSorter2
admits a sequence with fewer than two genes if it carries a hallmark
(`iter-0/viral-lt2gene-w-hallmark.fa`), and that channel does not pass through
featurisation, so `final-viral-score.tsv` holds sequences the feature table does not — 2 of
the 6 calls at the default and 4 of the 141 at `--min-score 0`. The sensitive arm therefore
read **141 calls out of 137 scored**, and a rate over 100% is the only reason this was
found: the default arm's version of the same error reads 4.38% instead of 4.32% and would
never have looked wrong. `results/bench_matched/`'s 4.46% carries the same small inflation,
in the direction that flatters hapax. The denominator is now the union, the sequences that
reached a call without being featurised are a census of their own, and
`tests/test_dna_arm.py` asserts that a tool's calls are contained in its scored set —
because a rate that can exceed 100% is a denominator that is not the denominator.

The ladder cells here are the contest's **own** population and they differ from §3's: 96.5
against 97.0 at r30 and 89.0 against 90.0 at r40 on `self`, and **32.0 against 41.0** at r40
on `id50`. Nine points is not rounding, and chasing it came before believing either number.
The next subsection is what it turned out to be.

**The contest reproduces independently, on an arm it was not built from**: 362 calls to 41,
18.10% to 2.05%, at zero cost on the `self` ladder and one point at r20 on `id50`. That is a
reproduction in the sense CLAUDE.md asks for and almost nothing in this repo can claim — a
different arm, a different panel, a different container, the same rule, the same direction
and the same order of magnitude.

### And two instruments disagreed about it, which came before any result

`region_contest.read_hsps` drops every HSP above an e-value of 1e-5.
`classify_contigs.py`'s identification rule is the maximum bitscore against
`--operating-bitscore` under DIAMOND's own `--evalue 10`, with no significance gate at all.
So the contest's "before" population is a **subset** of the cascade's calls, and the two
instruments read the same tier differently: 881 calls by the cascade's rule against 861
visible to the contest at `id50`, and 41.0% against 32.0% at r40.

The gap is not uniform. It is **zero** on the full index and **20 of 881** at `id50`, and
every one of those 20 is a long DNA genome — 34 kb to 330 kb — carrying a bitscore of 51 to
57 at an e-value between 1.1e-5 and 4.8e-4. That is arithmetic rather than coincidence:
e-value scales with search space, so on a long query a bitscore that clears the floor need
not clear 1e-5. **The gate therefore excludes exactly the regime this project is pointed at
— long sequence, weak remote hit — and those calls ship uncontested.** Recorded with both
counts rather than reconciled, and named as open for the thread that owns `viral_calls.py`:
whether the contest should inherit the cascade's gate or the cascade should inherit the
contest's is a decision about the production rule, not about this arm.

## 8. The predictions, and the two that were wrong

Written into the declaration before the run so they could be refused. Both failures are in
the same direction, which is worth saying out loud: **I predicted hapax would look worse
than it does.**

| | prediction | outcome |
|---|---|---|
| **P1** | On 20 DNA genomes at r20, hapax and geNomad land within 10 points and hapax is not ahead by more than that. | **REFUTED, but by a margin the prediction nearly caught.** As written, about geNomad: 100% against **77%** at its best honest configuration (74% at the default `-s`). Against the best published DNA tool, which is VirSorter2 at 89% and not geNomad, it is **11 points** — one point outside the band the prediction named. The three-genome arm was the whole basis of "not ahead on DNA", so the refutation stands, and quoting 26 points rather than 11 would be picking the weaker competitor. |
| **P2** | geNomad at full markers and `--relaxed` rises above 35.6% RNA and stays below hapax's self-removed figure. | **Confirmed** as to the first half and **refuted as to the second, by `--relaxed` specifically**: at full markers with filters on it reads 84% RNA (86% at `-s 7.5`) against hapax's 96%, but `--relaxed` reaches **100%** RNA — above hapax — at a 76% RNA shuffled null. The prediction should have said "at a usable null" and did not. |
| **P3** | Jaeger stays at or near 0% on RNA with `--rc 0 --pc 0.01`; its zero is scope. | **Confirmed**, and the mechanism found: `--pc` gates a call that has already won an argmax. |
| **P4** | hapax falls below geNomad's best setting between the id70 and id50 tiers. | **REFUTED as written and CONFIRMED against the right competitor.** Against geNomad it does not cross even at id30, where 98,396 proteins are gone. Against VirSorter2 **it does cross, on DNA, at id30**: 81% against 89%, and 45.7% against 77.1% length-matched. See §4b. The prediction named the wrong tool, not the wrong effect. |
| **P5** | The DNA genomes hapax loses first have the fewest proteins in the index and the shortest genomes — index coverage, not thresholds. | **Confirmed.** At r40 on the full index the only DNA genomes below 100% are porcine circovirus 2 (1,768 nt, 2 genes) and torque teno virus 1 (3,852 nt, 4 genes), both at 80%. |

## 9. A genome-level cue, asked and closed

geNomad and VirSorter2 both decide with a statistic over genes while hapax's protein tier
decides on one number, the best bitscore on the sequence. Whether a cue of that shape would
add anything here was asked and can be answered for free from the hit tables already
written, because every HSP is in them and the production rule discards all but the maximum.

Three rules at four per-HSP floors, each with the shuffled null of the *same* rule beside it
([`TABLES.md`](TABLES.md) §8). At r40 on the full index:

| rule | floor | r40 | DNA | RNA | shuffled |
|---|---:|---:|---:|---:|---:|
| best bitscore (production) | 40 | 98.0 | 99 | 97 | 1.0 |
| ≥2 distinct index proteins | 20 | 95.0 | 98 | 92 | 1.5 |
| best bitscore (production) | 50 | 96.5 | 98 | 95 | **0.0** |
| ≥2 distinct index proteins | 40 | 93.5 | 97 | 90 | **0.0** |
| ≥5% of the sequence covered | 40 | 90.0 | 83 | 97 | 0.0 |

**At every matched null the single best hit wins.** At a null of zero it is 96.5% against
93.5%; at a null near 1% it is 98.0% against 95.0%. Agreement between two weak hits is
dominated by one strong hit, so there is nothing here for a genome-level cue to buy, and the
route is closed rather than left open.

**Its bound, stated.** These are genome-length sequences. A rule needing two proteins is easy
on 330 kb and impossible on the 450 nt contigs this library is actually made of, so the
figures above are an upper bound on what the cue could buy in production — and it is already
losing at the upper bound.

## 10. What this does not settle

- **The ladder is substitution, not evolution.** No indels, no selection, uniform
  substitution, so every rung is an upper bound on what any tool retains at that distance.
  Unchanged from `results/bench_matched/`, and the realised-identity axis makes a rung
  readable without making the mutation process realistic.
- **40 genomes are not 40 independent draws.** Norovirus GI and GII are one declared species
  and Enterovirus A and Rhinovirus A one genus. They are in on purpose — a tool keeping one
  of a pair and losing the other at the same rung is reading something other than the family
  — and they mean any binomial interval quoted here is optimistic.
- **Nothing over 350 kb.** Mimivirus and human cytomegalovirus were both candidates and are
  out for VirSorter2's cost. This panel says nothing about giant viruses.
- **The background arm is 2,000 of 7,046 contigs, and an upper bound by name.** A contig
  Kraken2 placed outside Viruses is not established as non-viral, and a bacterial contig
  carrying a prophage genuinely contains viral protein.
- **The removal tiers exist for hapax and for nobody else.** Stated in §3 and worth
  restating: this is a one-sided stress test, not a symmetric comparison.
- **Whether gene order or genome-level synteny would add anything is not answered**, only the
  two-hit agreement cue of §9. Gene order needs a gene-order model and there is none here.
- **No cloud spend.** Everything ran in one 4-vCPU, 15 GB container, including the full
  marker set, which `TOOLS.md` recorded as impossible there. That correction is §6's
  companion and is made in `TOOLS.md` by this change.
