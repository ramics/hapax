# Why hapax retains RNA viruses the published tools miss, and where that stops

`experiments/rna_margin.py`, declared in `experiments/rna_margin.json`, seed 1, $0 spend,
one 4-vCPU container. Tables are generated from this directory's JSON by
`experiments/rna_margin_tables.py` — read `TABLES.md` for every number cited here.

Built on `results/distant_range/`, which measured **that** the margin is an RNA margin: at a
real 20–30% amino-acid identity hapax calls 100% of the RNA genomes against geNomad's 90.3%
and Jaeger's 19.4%, and 78.8% of the DNA ones against geNomad's 87.9% — ahead on one half and
behind on the other. This report asks **why**, and answers by ablation rather than by
argument.

## The answer

**hapax does not have an RNA advantage. It has an advantage on queries that offer one piece
of alignable protein, and most RNA virus records are such queries.**

hapax decides from the single best protein alignment over a contig — `classify_contigs.py`
runs `blastx --max-target-seqs 1` and calls at bitscore ≥ 50. geNomad and VirSorter2 decide
from a statistic **aggregated over a genome's genes**: marker enrichment with a gene-count
term beside it. A statistic over genes has one observation on a genome that is one
polyprotein, and no threshold setting fixes a statistic with one observation.

So the split is not about RNA. It is about how much independent evidence the query carries,
and the two types differ enormously in that: in the 20–35% band, **27 of 74 RNA records offer
exactly one alignable region against 5 of 78 DNA records** (TABLES §8), and RNA records carry
a median of 2 annotated genes against DNA's 50 (§1).

## 1. The margin lives in one stratum and is gone in another

Binning the band's 152 genomes by how many of their own proteins still have a findable
relative after the index is stripped (TABLES §3):

| breadth | n | hapax tier | geNomad full | VirSorter2 |
|---|---:|---:|---:|---:|
| ≤1 | 36 | 91.7% | 75.0% | 66.7% |
| 2–4 | 59 | 98.3% | 91.5% | 83.1% |
| ≥5 | 57 | 100.0% | 100.0% | 98.2% |

**The entire margin is +6 of 36 against geNomad and +9 of 36 against VirSorter2 in the first
row, and zero in the third.** Every tool in this comparison finds every virus that offers
five independent homologies.

And the breadth effect is the one the data supports, not the type effect (TABLES §4):

- geNomad's **type** effect over all 152 genomes is 73/78 against 65/74, Fisher p = **0.27** —
  not distinguishable from noise on this panel.
- geNomad's **breadth** effect is 27/36 against 111/116, p = **0.0008**.
- VirSorter2's type effect *is* significant raw (72/78 against 57/74, p = 0.012) and
  **vanishes inside every breadth stratum** (p = 1.00, 1.00, 1.00), while its breadth effect
  reads p = 0.0012.

**hapax has a residual type effect of its own, in the other direction.** Inside the narrow
stratum it misses 3 of 7 DNA genomes and 0 of 29 RNA ones (p = 0.005 on 7 genomes). That is
the loss half of `results/distant_range/`'s split verdict showing up in the same table, and
it is not explained by anything in this report — and it has since been explained elsewhere:
`results/dna_gap/` (pending) measures that hapax's two false-call gates cost **12.5 points of
DNA retention in this band and 0.0 of RNA**, because both ask whether a cellular protein
explains the sequence better and DNA viruses carry the cellular-homologous machinery. So the
two columns differ for two independent reasons: homology width, measured here, and the price
of the false-call rule, measured there.

Standardising each type's retention to the other's gene-count mix closes part of the gap
(geNomad's RNA 87.8% → 91.6% at the DNA mix) but cannot close all of it, because no RNA
genome in this panel has 20+ genes and a weight with no stratum behind it is a number the
weighting invented. That limit is recorded in `strata.json` beside the number.

## 2. Index held fixed, rule changed — the causal arm

hapax's own calls recomputed from **one** `blastx --max-target-seqs 0` table against the
**same** stripped index, under three decisions (TABLES §6):

| arm | BEST, single best alignment | TWO_SUBJECTS, ≥2 index proteins | TWO_REGIONS, ≥2 query regions |
|---|---:|---:|---:|
| panel RNA | 100.0% | 95.9% | **63.5%** |
| panel DNA | 96.2% | 96.2% | **89.7%** |
| panel, 1 gene (n=28) | 96.4% | 85.7% | **7.1%** |
| real background (n=2,000) | 16.95% | 12.35% | 0.85% |
| shuffled null, 5 seeds | 0.0% | 0.0% | 0.0% |

**Giving hapax a two-observation requirement costs it 36.5 points of RNA retention and 6.5
of DNA, and 89 points on single-gene genomes** — 2 of 28 single-gene genomes survive it. That
is the mechanism, measured on hapax's own decision with everything else held still.

The region count is `false_call_cut._non_overlapping`, **imported**. The first version of this
arm used a local greedy maximum-independent-set over interval ends, which is a looser rule —
it maximises the number of non-overlapping intervals, so it makes a two-region requirement as
easy to satisfy as possible. It read RNA 73.0%, DNA 91.0% and single-gene 32.1%, so every
number above was a floor. The thread that measured `results/dna_gap/` caught it; the shared
rule is greedy **best-first by bitscore**, which `results/false_call_cut/` and
`experiments/survivor_census.py` both already count regions with, and a second spelling of
"a second region" inside a report about what a second region is worth is the duplication the
shared-module convention exists to prevent.

**The control passed exactly.** BEST, computed from a search re-run from the RefSeq release
in this container, reproduces `results/distant_range/`'s committed `id35` call set **149
against 149, genome by genome, with no genome on either side**. The panel itself was
regenerated from the release and its declaration hashes to the recorded
`8994b07039f96782…`. The search commands behind the committed run are not in the repository,
so this is also the independent reproduction that establishes the baseline. (At the deeper
`id25` tier the two read 121 against 125; that tier is not used here and the difference is
recorded rather than reconciled.)

**One declared prediction failed, and the failure is informative.** P1 said TWO_SUBJECTS
would cost RNA ≥10 points; it costs 4.1. P3 said it would cut the false-call rate by a
third; it cuts it by 27%. The reason is in TABLES §8: one viral gene hits a **median of 66
index proteins** on the RNA side and 225 on the DNA side, because RefSeq viral is redundant.
**Counting distinct subjects is not counting independent observations** — which is exactly
why geNomad counts markers per *gene* rather than per hit, and why only the region rule
reproduces its behaviour. P2 held: all three genomes TWO_SUBJECTS loses have at most one
protein with a surviving relative.

## 3. Rule held fixed, index changed — and it is not the index

geNomad's own `--use-minimal-db` against its full marker set is a 5.4× index change
(42,098 → 227,897 profiles) with its decision untouched (TABLES §5). In the stratum where
the margin lives it recovers **2 of 36**; the rule difference in the same cell is **6 of 36**.
In the single-gene-and-short cell (n=12) it moves 3 → 5 where hapax reads 11.

This does **not** show that geNomad's markers lack a relative for the genomes it misses —
that needs its gene table, which is not committed and was not re-run. What it shows is that
multiplying its index by 5.4 does not buy the margin, and that a public protein index does
contain a relative for **7 of the 9** narrow-breadth genomes geNomad misses.

## 4. Type held fixed, evidence changed — the independent confirmation

The sharpest evidence that this is about evidence and not about RNA comes from an axis where
type does not vary. `results/public_bench/` (PR #80, pending) fragments the same genomes:

> geNomad **16.4% → 86.4%** from 500 nt to whole genome. hapax **84.3% → 97.5%**.

A 500 nt fragment carries at most one partial gene whatever the virus is. Fragmentation
costs geNomad 70 points and hapax 13. Same mechanism, different axis, no type term.

## 5. What the single-hit rule costs, and how hapax pays it

The bare protein tier calls **16.95%** of a real non-viral background arm viral. That is the
price of a rule that fires on one alignment, and it is why the cascade has two more stages.

A reader is entitled to ask whether the region rule's lost sensitivity is just what any
stricter setting costs, so BEST was walked up a bitscore grid and read where its background
rate matches the region rule's (TABLES §7). At ~0.85% of background, interpolating between
bitscore 200 (1.75%, 73.7% retention) and 300 (0.45%, 48.0%), **BEST retains roughly 60% of
the panel where TWO_REGIONS retains 77.0%**. So the agreement cue is a better specificity knob
than the threshold.

**But the shipped cascade beats both on both axes.** Read at the denominator
`results/distant_range/cascade.json` uses, all 160 genomes: the region contest plus subject
witness call **142 of 160 (88.8%) at 0.50% of the background arm**, against the region rule's
**117 of 160 (73.1%) at 0.85%** and the bare rule's 149 of 160 (93.1%) at 16.95%. SPEC §11.23
already declared the genome-level agreement cue dead on aggregate; what this run adds is the
margin and the direction: **asking which index explains a region better beats counting how
many regions agree**, strictly, on both axes.

(The cascade cannot be stratified here. Its per-genome calls after the witness are a *count*
in `cascade.json`, not a list, so every breadth- and type-split cell in this report is the
protein tier's decision at one of the two significance gates SPEC §12.11 records as
unreconciled — not the cascade. The two gates differ by at most 1.6 points of band retention
in `results/distant_range/`, and both are shown in TABLES §2–5.)

geNomad is still **~3.7× better** on that background arm (0.15%). That stands and is not
softened here.

## 6. A defect this run found in the panel

The panel's `DNA`/`RNA` field is the **GenBank LOCUS molecule word**, which names the
molecule that was sequenced — so an RNA virus deposited as a cDNA clone reads `DNA`. Four of
the 160 records are RNA viruses labelled DNA (TABLES §9): Kolmioviridae, Potyviridae,
Botourmiaviridae, Fiersviridae. Four reverse-transcribing records are listed and scored
neither way, because a one-word label cannot be right about both molecules.

Correcting the four moves the headline by about a point and takes **hapax's RNA cell off
100.0% to 98.7%** (TABLES §10). Every ordering in `results/distant_range/` survives.

**And it removes an inference this report could otherwise have made.** All 28 single-gene
records in the band are RNA viruses by lineage, three of them labelled DNA — so **the panel
holds no single-gene record from a genuine DNA virus**, and no number here separates "few
genes" from "RNA" at the narrow end. That separation rests on the two type-free arms: the
within-stratum nulls at 2–4 and 5–19 genes, and the fragment ladder in §4.

## 7. Supported, inferred, refused

**Supported by a measurement in this directory**

1. The margin over geNomad and VirSorter2 is confined to the narrow-evidence stratum and is
   zero at ≥5 independent homologies (§1).
2. Giving hapax a two-region requirement costs 36.5 points of RNA and 6.5 of DNA, and 89 on
   single-gene genomes (§2).
3. Widening geNomad's marker set 5.4× recovers 2 of 36 in that stratum (§3).
4. BEST reproduces the shipped `id35` call set exactly, from a panel and index rebuilt from
   the release (§2).
5. Four of the panel's 160 type labels are wrong, and correcting them moves hapax's RNA cell
   to 98.7% (§6).
6. The single-hit rule reads 16.95% of real background; the shipped cascade dominates the
   agreement cue on both axes (§5).

**Inferred, and labelled as such**

7. That geNomad's and VirSorter2's gene-aggregated statistics are *the* reason they fail on
   narrow queries. The correlational evidence is strong and the hapax-side ablation is
   causal on hapax's rule, but no competitor's decision rule was modified here — their flags
   do not expose one.
8. That Jaeger's RNA failure (19.4% in the band) is out-of-domain rather than threshold:
   its prediction is an argmax over nucleotide-composition classes and `--rc`/`--pc` change
   nothing (SPEC §11.24). Not re-measured here, and its per-genome calls are not recoverable
   from the committed report (§8 below).

**Refused**

9. Any number below 20% identity. A translated pairwise search has no significant HSP there;
   `results/distant_range/` measures 0% for every tool and 2 cells in the whole band.
10. Per-genome analysis of Jaeger at either setting and VirSorter2's default two groups:
    `report.json` truncates each cell's `missed` list at 20 accessions, so their calls are
    not recoverable genome by genome. `committed_calls` refuses them by name rather than
    analysing a list missing its tail; their aggregates stand where they were published.

## 8. Limits

1. **No single-gene DNA virus in the band**, so gene count and type cannot be separated at
   the narrow end from this panel alone (§6).
2. **Gene count and length are collinear** on real genomes and the misses sit at their
   intersection: geNomad calls 5 of 12 single-gene genomes under 3 kb, and 16 of 16
   single-gene genomes at 3 kb or more. Neither variable is claimed as the sole cause.
3. **36 genomes in the decisive stratum**, with 7 on the DNA side of it. Fisher p-values are
   printed for every cell so an unpowered null is not read as a null.
4. **Every competitor number is an upper bound.** Their references were not stripped and
   hapax's was, so the comparison is asymmetric against hapax throughout — which is the
   direction that matters for the losses, not the wins.
5. **One tier, one seed for the searches.** DIAMOND is deterministic given its inputs; the
   background and shuffled arms carry 5 seeds and read 0.0% on all of them for all three
   rules. This is a first pass, not a multi-seed result.
6. **The stratification was exploratory.** It was computed and read before
   `experiments/rna_margin.json` was written, which that file records. Only the rule ablation
   was pre-declared, and one of its predictions failed (§2).
7. **A one-genome difference between these cells and another run's is not a difference.**
   Band membership here is read from `results/distant_range/axis.json`, the committed axis, so
   the 78/74 split matches the published report exactly. A re-staged search of the same query
   against the same index does not reproduce the HSP count to the row — `results/dna_gap/`
   records 227,900 against the published 227,902 — which moves realised identities by
   0.02–0.5 points and can reclassify a genome across the 30% or 35% boundary. That is why
   the bare tier reads 75/78 of band DNA here and 74/78 when pooled from a re-staged axis:
   one genome, binned differently, same call rule. Nothing at this resolution is quotable as
   a difference between the two reports.
8. **The specificity arms are one library's background** (`results/prod_SRR34217566/`), two
   denominators, both reported. The ≥1,500 nt arm holds 269 contigs and its rates are coarse.
9. **geNomad's marker content for the genomes it misses is untested** (§3).
10. **hapax's false-call rate is still ~3.7× geNomad's** after both extra stages (§5).

## 9. What this means for the tool

The regime hapax is pointed at — wastewater contigs, short, carrying one or two genes, at a
median 47.8% identity to anything published — is **the narrow-evidence regime in every
respect**. That is where its rule has its whole advantage, and it is also where its
false-call rate is worst: a rule that fires on one alignment fires on one spurious alignment
too. The two facts have the same cause and neither is separable from the other by a
threshold.

The useful corollary: **the advantage should be stated as a property of the query, not of the
virus.** "Better on RNA viruses" is true on this panel and misleading as a mechanism; "better
when the query offers one gene's worth of alignable protein" is what was measured, covers the
fragment axis as well as the type axis, and predicts where the advantage will not appear —
on long, gene-rich genomes, where every tool here reads 96–100%.

## 10. Provenance

- `strata.json` — the stratification, read from committed files; no tool re-run.
- `rule.json` — the decision-rule ablation, the P4 control and the matched-specificity grid.
- `labels.json` — the panel's type labels against ICTV placement.
- `TABLES.md` — generated; do not edit.
- Every manifest here carries one `script_sha256` and one `code_sha256`, and names the commit
  it ran under. The arms were re-run from the committed tree, so the hash pins the code that
  ran rather than a draft of it. Two of the three record `tree_dirty: true`, which is
  unavoidable: the later arms write into a directory the first has already committed. The
  content hash is what resolves that, which is why CLAUDE.md requires it beside the SHA.
- **Re-run twice and reproduced byte for byte both times.** Once after the region rule was
  changed to the shared one, and once after `main` was merged in — which changed an imported
  module (`opensource_bench_report.py`, a docstring) and so forced a re-run under this repo's
  provenance rule. `strata.json`, `rule.json`, `labels.json` and `TABLES.md` came back
  identical; only the manifests moved.
- Index: RefSeq viral `viral.1.protein.faa.gz`, 722,823 proteins, sha256 `a26b0e92…`.
  Release `viral.1.genomic.gbff.gz` and `viral.1.1.genomic.fna.gz` hash to the values
  `results/distant_range/panel_manifest.json` records, so the panel is the same panel.
- Searches: `diamond blastp --very-sensitive --evalue 1e-3 --max-target-seqs 0` for the
  tiers, `diamond blastx --sensitive --evalue 10 --max-target-seqs 0` for the calls.
  `--max-target-seqs 0` and not production's `1` because the production table keeps one
  subject per query and cannot be asked how many there were.
