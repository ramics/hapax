# hapax against the published pipelines, at matched specificity

**Run:** [`experiments/viral_calls_run.sh`](../../experiments/viral_calls_run.sh). Every
table in this file is generated into [`TABLES.md`](TABLES.md) by
[`experiments/bench_matched_tables.py`](../../experiments/bench_matched_tables.py); nothing
here is typed except the prose. The architecture change this report measures the effect of
is [`results/viral_calls/`](../viral_calls/REPORT.md).

## What was asked, and what was wrong with the answer already on the record

Imo, 2026-12-04: *"yup that seems like a problem, let's make sure we clearly beat everything
else"* — after `results/opensource_bench/` reported that the cascade's protein tier hits the
withheld genome of `results/holdout_cascade/` and the pipeline reports it nowhere, while
geNomad, VirSorter2 and Jaeger all report it.

Fixing that is `results/viral_calls/`. This report is the re-run, and it starts by saying
what was wrong with the comparison rather than with the pipeline, because two of the three
defects are in the benchmark:

1. **hapax's column was scoring a capability the pipeline did not deliver.** `protein_tier`
   measured whether DIAMOND *hits* a sequence. The pipeline emitted no call list, so what a
   reader of a run would have seen was **nothing, on every arm**. The before column in every
   table here is zero, by construction, and is written out rather than left as an empty
   column.
2. **Every tool was controlled with a dinucleotide shuffle and with nothing else.** A null
   says what a tool reads on sequence carrying no information. It is not a bias statement,
   and only a known negative made of **real** sequence says what a tool reads on real input
   for the wrong reason. Two real-background arms are added here, and the first version of
   both could not fail — recorded in `results/viral_calls/` rather than tidied away.
3. **Comparing call rates at each tool's default compares operating points.** That report's
   own headline finding is that the operating point dominates the tool — one Jaeger flag
   moves its coverage 27-fold — so a table of defaults cannot rank them, and "better on the
   ladder while calling 16× more of the library" is not a comparison. So hapax's own
   operating point is swept over a grid declared before any result was read, and its ladder
   is read at the point where its false-call rate **matches** each competitor's.

## Three of its numbers reproduced exactly, on a different machine

Before anything new: the arms were rebuilt and three of `results/opensource_bench/`'s columns
re-derived from a fresh container, a freshly fetched RefSeq viral release and a freshly
fetched panel.

| | published | here |
|---|---|---|
| arm census — library / identified / pile / redefined pile / ≥1,500 nt | 45,180 / 20,738 / 24,442 / 11,491 / 1,416 | identical |
| ladder panel | 12 genomes, 157 CDS translations | identical |
| held-out index | 147 of 157 panel proteins dropped, 722,676 kept | identical |
| **protein tier, held-out index, r00–r40** | 100 / 93.3 / 96.7 / 93.3 / 91.7 / 76.7 | **identical to the decimal** |
| **geNomad, reduced marker set, r00–r40** | 83.3 / 80.0 / 80.0 / 50.0 / 21.7 / 10.0 | **identical to the decimal** |

So what follows is additions to a column set that reproduces, not a second measurement of it.

## 1. The ladder, labelled by the distance it actually reached

`results/opensource_bench/` stated its own ceiling honestly and could not do anything about
it: *"40% substitution is still the near regime by this project's own operating point … a
ladder that tops out where the real problem starts cannot rank these tools at the distance
that matters."* Two things were missing — rungs past 40%, and a way to read a substitution
rate as a distance.

**The second matters far more than the first.** Uniform random substitution ignores the
genetic code, so it costs amino-acid identity faster than real divergence does at the same
nucleotide distance, and the conversion is not a constant — it differs per gene. Each rung is
therefore searched against the **panel genomes' own CDS translations** and labelled by the
amino-acid identity it achieved, length-weighted over a genome's genes because a bare maximum
reads the most conserved gene and calls it the genome's distance (SPEC §2.2's 17.4-point
median spread).

| rung | median amino-acid identity achieved | rung sequences with any hit to their own proteins |
|---|---:|---:|
| r00 | 100.0% | 12 of 12 |
| r05 | 86.9% | 60 |
| r10 | 72.3% | 60 |
| **r20** | **50.4%** | 60 |
| r30 | 35.0% | 60 |
| r40 | 27.3% | 57 |
| r50 | 27.6% | **23** |
| r60 | — | **0** |
| r70 | — | **0** |

**So the 20% rung is hapax's real operating point.** `cognate`'s measurement of these queries
puts hapax's contigs at a median **47.8%** amino-acid identity to anything published, and r20
lands at 50.4%. The ladder was not topping out beyond the problem; its rungs were simply not
labelled on the axis the problem is stated in.

**And the extension answers its own question in the negative, which is the useful part.** At
r50 only 23 of 60 sequences still align to their own proteins at all, and the median identity
among the survivors reads *higher* than r40's — the survivorship bias this repo has already
recorded once, where `family_bits_per_pos` **rises** with divergence because only the
best-matching ORFs still match (SPEC §11 item 18). At r60 and r70 **no rung sequence aligns
to its own genome's proteins**, which is a census and not a zero: there is no distance left to
measure, so a tool's call there is a call on sequence with no measurable relationship to what
it was made from. **Rungs past 50% substitution are not a divergence axis and should not be
read as one.** They are reported because they were asked for and because their emptiness is
the answer.

### What each tool keeps, nine rungs

Full table in [`TABLES.md`](TABLES.md) §5. Read at **r20, the operating point**:

| run | r20 (≈50.4% aa identity) | of which RNA | of which DNA | r30 (≈35.0%) | r40 (≈27.3%) |
|---|---:|---:|---:|---:|---:|
| **hapax, reported viral calls** | **100%** | **100%** | **100%** | **100%** | **91.7%** |
| the same, ladder genomes held out of the index | 93.3% | 91.1% | 100% | 91.7% | 76.7% |
| geNomad 1.9, reduced markers | 50.0% | 35.6% | 93.3% | 21.7% | 10.0% |
| geNomad 1.9, full markers (published) | 78.3% | *not split* | *not split* | 53.3% | 16.7% |
| VirSorter2 2.2.2, all five groups | 45.0% | 31.1% | 86.7% | 25.0% | 6.7% |
| Jaeger 1.26.5, defaults | 16.7% | **0%** | 66.7% | 11.7% | 0% |
| Jaeger 1.26.5, relaxed window | 8.3% | **0%** | 33.3% | 0% | 0% |

Every shuffled rung is 0% for every tool.

**The split is where the margin actually is.** At r20 hapax keeps all 45 RNA sequences and
all 15 DNA ones. geNomad and VirSorter2 both keep about 90% of the DNA genomes and lose
roughly two thirds of the RNA ones — 93.3% against 35.6%, and 86.7% against 31.1%. Jaeger
recognises **zero** RNA viruses at r20 at either setting while keeping a third to two thirds
of the DNA ones. The aggregate column understates how one-sided this is, because the panel is
RNA-dominated and so is the sample: the discriminating library is wastewater, and the thing
the project is pointed at is a novel virus that might infect humans, which is overwhelmingly
an RNA question. Even with its own ladder genomes removed from its index, hapax keeps 91.1%
of the RNA sequences at r20 — more than twice geNomad's best RNA number at that rung with
nothing held out.

**Read r00 before any of it.** Jaeger calls 4 of 12 unmutated published genomes, because it
is a phage classifier and the panel is not all phage, so its rungs below r00 are about four
genomes — and the split says which four: 66.7% of the DNA genomes, 22.2% of the RNA ones.
geNomad misses two at r00 on the reduced set, both RNA.

**One non-monotonic tail, named rather than smoothed.** geNomad reads 1.7% at r60 and 6.7%
at r70, above its 3.3% at r50, on 60 sequences a rung — 4 calls at r70, which is inside
sampling noise at that count, and §6 says nothing aligns to its own proteins past r50 anyway.
Its shuffled rung is 0.0%, so this is not the field reading composition; it is a small count.
It is in the table because a tail that goes the wrong way is the kind of thing a report
should not quietly drop.

## 2. The control the benchmark did not have

Two arms of real sequence from the same water, both defined by the **nucleotide** routes
alone so the protein route being tested can fire on them. `results/viral_calls/` carries
their construction, the bound on each, and the fact that the first version of both could not
fail.

Full table in [`TABLES.md`](TABLES.md) §3.

| arm | hapax | Jaeger relaxed | Jaeger defaults | geNomad reduced | VirSorter2 |
|---|---:|---:|---:|---:|---:|
| `background_rrna`, 10,906 real ribosomal contigs | 0.25% | 1.52% | 0.04% *(scored 128)* | **0.00%** *(scored all)* | 0.00% *(≥1,500 nt only: 0 of 363)* |
| `background_taxonomic`, 7,046 real Kraken2-named contigs | 17.53% | 3.48% | 0.09% *(scored 126)* | **0.16%** *(scored all)* | 4.46% *(≥1,500 nt only: 12 of 269)* |

**Denominators are what each tool was asked**, never the rows it wrote, with the refusal
count beside each rate: Jaeger relaxed scores 5,338 of the 10,906 ribosomal contigs and 2,797
of the 7,046 Kraken2-named ones, so its rate over what it *answered* is 3.11% and 8.76%; at
defaults it scores 128 and 126, and over those its rates are 3.12% and 4.76%. Both
denominators are in the table because only the first is comparable across tools — and in
Jaeger's case the gap between them is a factor of 35 to 56.

**geNomad is the one that cannot be discounted.** It scores every contig in both arms, down
to 200 nt, and calls **0 of 10,906** on the ribosomal arm and **11 of 7,046** on the
Kraken2 arm. That is hapax beaten on specificity by two orders of magnitude on the arm that
matters, with no abstention and no length floor behind it. VirSorter2 is run at the
≥1,500 nt regime of each arm for cost, which is 363 and 269 contigs, so its rates are not
over the same population and §7 declines the match rather than taking it over a different
one.

## 3. Matched specificity — the only reading of "beats" that survives §3 above

For each competitor and each background arm, the most sensitive point on hapax's declared
grid whose false-call rate on that arm is no worse than the competitor's. Where no point
reaches it, the comparison is **refused** rather than approximated with the nearest one.

| competitor and arm | its rate | the hapax point that matches | hapax's rate there | hapax r20 / r30 / r40 | the competitor's r20 / r30 / r40 |
|---|---:|---|---:|---|---|
| Jaeger relaxed on `background_rrna` | 1.52% | bitscore 40, no coverage floor | **0.25%** | 100% / 100% / **95.0%** | 8.3% / 0% / 0% |
| Jaeger defaults on `background_rrna` | 0.04% | bitscore 80, coverage 0.9 | 0.02% | 0% / 0% / 0% | 33.3% / 11.7% / 0% |
| Jaeger relaxed on `background_taxonomic` | 3.48% | **no point on the grid reaches it** | — | — | — |
| Jaeger defaults on `background_taxonomic` | 0.09% | **no point on the grid reaches it** | — | — | — |
| geNomad on `background_rrna` | 0.00% | **no point on the grid reaches it** | — | — | — |
| geNomad on `background_taxonomic` | 0.16% | **no point on the grid reaches it** | — | — | — |
| VirSorter2 on `background_rrna_ge1500` | 0.00% | **no shared denominator — match declined** | — | — | — |
| VirSorter2 on `background_taxonomic_ge1500` | 4.46% | **no shared denominator — match declined** | — | — | — |

Four of the eight rows are refusals and two are declined, which is the honest shape of this
comparison: hapax can be read at Jaeger's relaxed specificity on one arm and nowhere else.
The two declined rows are an explicit census rather than an absence — VirSorter2's arms are
the ≥1,500 nt regime, 363 and 269 contigs, so its rate is real but not over the same
population, and matching across them would be the hit-only denominator defect in a new
costume.

**The one match that goes the other way.** At Jaeger's *default* rate on the ribosomal arm,
0.04%, hapax can reach 0.02% — at bitscore 80 and a coverage floor of 0.9, where the ladder
reads **0% at every rung**. The point exists and is worthless, exactly as on the other arm,
and it is in the table because a matched point that buys nothing is the clearest statement of
what the trade costs.

**hapax dominates Jaeger's relaxed setting on the ribosomal arm outright**: at Jaeger's own false-call rate it
can run *more* sensitive than its production setting — r40 goes 91.7% → 95.0% and r50
26.7% → 41.7% — while still being six times more specific. That is not a trade; it is one
tool inside the other's envelope on this arm.

**And it loses on the other arm, flatly.** No point on the grid — six bitscore floors ×
ten coverage floors — brings hapax's rate on protein-coding Kraken2-named background down to
Jaeger's 3.48%. The closest is 6.26% at a coverage floor of 0.9, where the ladder reads 0% at
every rung, so the point exists and is worthless. The sweep ([`TABLES.md`](TABLES.md) §8)
shows why: tightening coverage costs ladder retention far faster than it buys specificity —
r40 falls from 91.7% to 28.3% to buy two points of false-call rate.

**Two things bound that loss in opposite directions and neither rescues it.** A bacterial
contig carrying a prophage genuinely contains viral protein, so a share of those calls are
correct; and Kraken2 at confidence 0.1 is conservative on contigs, so a contig it placed
outside Viruses is not established as non-viral. The honest statement is the one in the
table: **on real protein-coding background hapax's viral route fires five times as often as
Jaeger's relaxed CNN and a hundred times as often as geNomad, and this benchmark cannot say
how much of that is prophage.** The experiment
that would say is a per-gene viral-against-cellular census on the same contigs, named as open
in `results/viral_calls/`.

## 4. VirSorter2's ladder — the column `results/opensource_bench/` recorded as missing

That report states it plainly: *"VirSorter2 therefore has no ladder column, and its absence
from §5 is my scheduling decision, not a property of the tool."* It is run here, on the same
552-sequence extended panel, with all five groups and `--min-score 0.5`. See
[`TABLES.md`](TABLES.md) §5 for the row and §3 for its two background arms, which are its own
≥1,500 nt length regime rather than the whole arm — 8m45s per 500 contigs makes 10,906
contigs a six-hour run and its null another six. The panel run took **1,775 s** on 4 vCPUs.

The column, now that it exists: **83.3% at r00, 81.7% at r05, 80.0% at r10, 45.0% at r20,
25.0% at r30, 6.7% at r40, 0% from r50 on, and 0% shuffled.** It tracks geNomad closely at
every rung — 45.0% against 50.0% at r20 — which is the result that matters most about it: two
tools built on different principles, marker profiles plus per-group classifiers against
marker profiles plus a CNN, land within five points of each other across the whole ladder and
both lose two thirds of the RNA genomes at r20 (31.1% and 35.6%). The split is in §5. Their
agreement is a stronger statement than either number alone: this is where the published
state of the art sits at this distance, and it is about half of what a protein search keeps.

It also scores **471 of the 552** panel sequences and declines 81, so its ladder is over what
it was asked and its refusal count is beside it, same as every other tool here.

## 5. What this settles and what it does not

**Settled: the pipeline now reports what it finds, and reporting it is what the comparison
was missing.** Before this change hapax's reported viral calls were zero on every arm
including the known positive; after it the withheld genome is reported with its distance and
the production run's 5,804 silent removals are a call list. `results/viral_calls/` has the
before and after.

**Settled: at the distance this project actually operates at, hapax keeps far more than any
published tool here.** r20 is 50.4% amino-acid identity, against hapax's measured 47.8%
operating point, and there hapax reads 100% (93.3% with the ladder genomes removed from its
index) against geNomad's 78.3% on its full marker set and Jaeger's 8.3%. The held-out-index
arm says that column is homology to *surviving relatives* rather than memorisation, and it
reproduces `results/opensource_bench/`'s number exactly.

**Settled: hapax does not beat Jaeger on real protein-coding background, at any operating
point on the grid.** §3. **Nor geNomad, by a wider margin and with no abstention to discount:
0.16% against hapax's 17.4%, while scoring all 7,046 contigs including every one of the 6,777
under 1,500 nt.** geNomad is the fair short-contig competitor; Jaeger is not.

**Settled: the short-contig gap is real, and it is a gap in the competitors, not only in us.**
The Kraken2-named background arm is 7,046 contigs with a **median length of 450 nt** and
**6,777 of them — 96.2% — under 1,500 nt**, which is what this library looks like. At its
defaults Jaeger scores **126** of those 7,046 and its shortest scored contig is 2,000 nt, so
it answers for **0 of the 6,777** and the 3.48% rate `results/opensource_bench/` published for
it describes 1.8% of the arm. With the window relaxed it reaches 2,797, still declining
everything under 500 nt — 60% of the arm. geNomad scores all 7,046 down to 200 nt. VirSorter2
is run here at the ≥1,500 nt regime only, for cost, which is stated as a limit of this run
rather than of the tool. hapax scores everything it is handed at every operating point, and
on the 1,500 shortest contigs of the production assembly it makes **178 viral calls** — 100
of them at family level or looser, 4 near-strain — at a *higher* median identity than the
long arm (43.2% against 34.4%) and far higher coverage (0.82 against 0.42), because one
protein hit covers most of a short contig. Short contigs are not where the calls are weakest;
they are where most of the competitors decline to look.

**Settled: the ladder is RNA-dominated, and the aggregate hides that.** 9 of the 12 panel
genomes are RNA and 3 are DNA, two of the twelve are single segments of segmented viruses
rather than genomes, and that composition is now declared in
`experiments/panel_genomes.json` with each record's GenBank `LOCUS` molecule as its basis.
geNomad's markers and VirSorter2's default groups both lean dsDNA phage, so every aggregate
rung percentage in §5 weights a tool by how well this panel matches its training. §5 prints
the RNA and DNA rows separately. It is reported and not corrected for: reweighting would
invent a composition nobody measured.

**Not settled: how much of that 17.4% is prophage.** A contig-level field cannot separate
them; `viral_share.py` is the contig-level approximation and
[`TABLES.md`](TABLES.md) §9 is what it buys.

**Not settled: the ladder is still substitution, not evolution.** No indels and no selection,
so every rung is an upper bound on what a tool retains at that distance, and the new
labelling makes the rung readable without making the mutation process realistic. The r60 and
r70 rungs establish that the method runs out before 60% substitution, which is a fact about
the ladder and not about any tool.

**Not settled: whether anything in the residue is viral.** Unchanged from
`results/opensource_bench/`: this report adds a call route over the pile tier 1 *removed*, and
the 11,491 redefined unidentified contigs still receive **0** viral calls from hapax, which is
what makes them the residue.

**Not a vindication.** hapax's route is a homology search against a viral index, so it is
answering an easier question than Jaeger's — *is anything in here named as viral* rather than
*is this a phage* — on sequence drawn from the database it searches. The ladder ranks curve
shapes under one mutation process; only the matched-specificity table ranks anything at a
common operating point, and it ranks two tools on two arms with opposite answers.

### The share field had a bias, and it is now controlled

The first version of §9 read a median share of **0.50** on the twelve known viral genomes of
the ladder and **0.00** on both real-background arms, which separates and looks like a working
field. It is not what it appears to be. Swiss-Prot — the cellular side of the ratio — holds
**18,111 entries of 576,073, 3.14%, whose description names a virus, phage, viridae or
viroid**, and on the ladder **5,982 of 5,982 significant Swiss-Prot rows, 100%, hit one of
them**. So on genuine viral sequence both indexes answered with the same viral protein, the
two unions were the same length, and the ratio landed at a half by construction. The number
was not "half of this contig is viral protein"; it was "the cellular index was also viral
here."

This is the distinction CLAUDE.md draws between a null and a bias statement. A shuffled
control cannot catch it, because the input is real; the bias runs on real sequence for the
wrong reason, its direction is **against** the viral side, and only a control removes it. The
control is `sprot_nonviral` — Swiss-Prot with those 18,111 entries dropped, 557,962 kept — and
both passes are reported side by side in §9 for every arm. The index class declaration says
how a hit is *read*; it was never a claim that the index is non-viral, and that gap is now
written into `experiments/reference_classes.json` beside the measurement rather than left to
be rediscovered.

The contamination barely fires on background, which is why the uncontrolled field separated
at all: 0 of 1,752 significant Swiss-Prot rows on the rRNA arm and 296 of 89,346 on the
Kraken2 arm, 0.33%.

**And the control did not weaken the field — it doubled it.** With the 18,111 entries removed,
the twelve known viral genomes read a share of **1.000 at every quartile, all 323 of 323 above
0.9**, while both real-background arms stay at **0.000** (704 of 731 rRNA contigs and 3,246 of
4,527 Kraken2 contigs below 0.1). The uncontrolled field was not merely biased; it was
understating its own separation by half, because the half it lost was Swiss-Prot answering
with the virus. Swiss-Prot's significant rows on the ladder fall from 5,982 to **320** once
its viral entries are gone, which is the same fact read from the other side.

### Jaeger's two operating points, and why `results/opensource_bench/` reads higher

Jaeger's published ladder column there is **36.7% at r05 and 28.3% at r10**; the first run
here read **21.7% and 16.7%** on the same rungs. The difference is entirely the flags:
`experiments/opensource_bench_jaeger.sh` ran the *panel* at Jaeger's defaults and the
*library* arms at the relaxed `--fsize 500 --stride 400 --min-len 500` window, so its
sensitivity and its false-call rate were measured at two different settings and cannot be
read as one tool. Relaxing the window turns out to **cost** Jaeger on the ladder while being
the only thing that lets it see short real contigs at all.

So Jaeger is run twice here, both settings across all three arms, and both appear in §5 and
§3 as separate rows.

**And the flags move the denominator, not just the score.** At its defaults Jaeger scores
**126 of the 7,046** Kraken2-background contigs it was handed — 1.8% — and **128 of 10,906**
on the rRNA arm. It declines the rest for being shorter than its window. So the 3.48% figure
`results/opensource_bench/` reports is a rate over the rows Jaeger *wrote*, and over what it
was *asked* the same run is 0.085%: at defaults Jaeger buys most of its specificity by
abstention. Relaxing the window makes it look at 2,797 of the 7,046 and its rate over those
rises to 7.8%. hapax scores everything it is handed, so every hapax rate in this report is
over what it was asked, and §3 prints both denominators for every tool rather than picking
the flattering one. This is the repo's own rule that a percentage of a library is of the
occurrence-weighted unit, applied to a competitor instead of to ourselves.

Defaults are also the *more* sensitive setting on the ladder — 57 calls of 552 panel
sequences against the relaxed window's 32 — which is the same trade in the other direction
and the reason neither setting can be called Jaeger's fair one. This does not change the finding that hapax loses to Jaeger on
protein-coding background — Jaeger's rate there is low at both settings — and it is recorded
because "the flags dominate every difference between them" was this benchmark's own
conclusion and the benchmark had not applied it to itself.

## 6. Provenance and known weaknesses

- **One pass per arm, one seed for the arms; five seeds per ladder rung.** The assembly is
  fixed and every tool is deterministic given its weights and database, so the expensive axis
  is the operating point. `arms_manifest_s1.json` records the arm build.
- **The grid is declared in `matched_specificity.py` before any result was read**, and the
  production point (bitscore 50, no coverage floor) is reported beside every match so the cost
  of matching is visible. No threshold anywhere in this change was chosen after seeing where
  the holdout sits — which is a claim `results/holdout_cascade/` could not make about its own
  seven-row shortlist and said so.
- **geNomad is the reduced 42,098-marker set here.** The full 227,897-profile index does not
  allocate in 15 GB. The published full-marker column is quoted where it is quoted and is
  labelled as published; the arms new in this report have the reduced set only, which costs
  geNomad sensitivity and is stated wherever its number appears.
- **No removal arm exists for the other tools.** The held-out-index control asks what hapax's
  ladder owes to its own database; there is no equivalent for geNomad's family-level markers
  or Jaeger's weights.
- **No cloud spend.** Everything in this report ran in one 4-vCPU / 15 GB container.
  `results/opensource_bench/`'s EC2 arm (~$0.30) is not re-run.
