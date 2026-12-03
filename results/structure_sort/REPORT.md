# A structural profile reads 65 of the 322 genes nothing else in the cascade reaches

**One in five of the residue's genes places in a SCOPe superfamily, with none of 176
length- and composition-matched null ORFs reaching the same threshold. The remaining
257 genes, on 155 contigs, are what this tool cannot name with anything it has.**

One run, seed 1, CPU, $0. `experiments/structure_sort.py`; the whole parameter set,
operating point, null census and bias statement is in
[`structure_sort_s1.json`](structure_sort_s1.json), which is the run manifest as well as
the result, and the per-gene table is
[`structure_calls_s1.tsv`](structure_calls_s1.tsv) — one row per gene asked, including the
257 nothing reached.

## What was asked, and on which pile

`results/family_sort/` sorts the contigs that assembled and could not be identified into
four findings and leaves a residue: genes that neither a pairwise search against published
viral proteins nor a Pfam profile at the gathering cutoff reaches. That residue is where
the product's question lives, because a gene that resembles nothing measured is either
genuinely unlike anything or a relative too distant for an amino-acid comparison to see,
and those two look identical from there.

**The pile is the corrected one.** `results/redefine_pile/` found that half the committed
24,442-contig pile was identifiable by a Swiss-Prot index the stage had been given and
never opened, and `results/known_positive/` found that the 81.74% family headline was
mostly that half. This stage runs on the **11,491-contig** pile and its residue: **322 of
542 genes** on 400 contigs, not the 465 of 2,722 the committed pile gave. A count taken on
the old pile would have been a count about bacterial housekeeping genes that should not
have been in it.

Nothing here scores novelty. This is a search, SPEC §1.1 holds, and its score ordering
tracks database proximity. A gene placed here has been given the **"like X"** half of
"new AND like X" and nothing at all about how new it is.

## Why a structural profile reaches further, measured elsewhere

The whole case for this stage is a benchmark in the sibling repository
(`ramics/cognate` PR 12, `notes/deep_families.md` §9–§10): 1,803 SCOPe ASTRAL-40
superfamily-holdout splits, 5,526 positives, 2,673,642 known non-homologues, 2.70M scored
rows, every number read at a **matched false-positive rate** rather than at a nominal
E-value, because a nominal E-value is not an operating point across alphabets.

Recall of held-out family members at a matched 1e-3 false-positive rate:

| identity to the training family | amino-acid profile | 3Di through HMMER | **3Di calibrated** | Foldseek |
|---|---|---|---|---|
| 0–10% | 0.082 | 0.293 | **0.374** | 0.645 |
| 10–15% | 0.228 | 0.362 | **0.446** | 0.739 |
| 15–20% | 0.458 | 0.382 | **0.429** | 0.769 |
| 20–25% | 0.665 | 0.367 | **0.404** | 0.787 |
| viral positives, overall | 0.174 | 0.190 | **0.280** | 0.664 |

Three things in that table decide the shape of this stage. It is **4.6x** an amino-acid
profile below 10% identity, which is why it runs. It **loses above 20%**, which is why it
runs *after* the cheaper arms and never instead of them. And **Foldseek is still better in
every band** — it needs coordinates, which a contig has none of, and that is the only
reason the token route exists at all.

## The result

322 genes, 1,245 SCOPe superfamilies with at least two ASTRAL-40 members, 0 failing to build,
profiles built from token strings on both sides so no structure is needed anywhere. 766 s of
pyhmmer on 4 threads, plus 2,077 s of ProstT5 at 16.3 ms per residue over 127,403 residues.

**This result was produced twice.** The first run was made against a dirty tree, which is
unresolved provenance rather than provenance (CLAUDE.md), so the stage was re-run from the
clean commit `81a3b26` with the token cache deleted, so the manifest carries a real
translation price rather than `from_cache: 498`. Every number below is identical across the
two runs — 65 of 322, the same 32 superfamilies, the same class spread, the same length bands,
the same loudest null at 64.39 bits. That is the cheap reproduction the provenance rule is for,
and it is the only kind this repository currently has.

| | genes | share |
|---|---|---|
| asked (the family sort's residue) | 322 | |
| **placed in a superfamily** | **65** | **20.19%** |
| still unplaced | 257 | 79.81% |
| **null ORFs placed** | **0 of 176** | **0.00%** |

The 65 spread over **32 superfamilies and all six SCOPe classes** (27 all-beta, 16
alpha/beta, 8 alpha+beta, 8 membrane and cell-surface, 4 multi-domain, 2 all-alpha), so
this is not one sticky profile. The largest blocks are `c.94.1` (periplasmic
binding-protein-like II, 11 genes), `b.2.2` (8 genes) and `f.4.3` (6). Median hit 199.6
bits against a 94.85 threshold.

## The operating point, imported and then checked

The threshold is cognate's matched 1e-3 false-positive-rate threshold for this exact arm,
**94.85 bits**, recorded with the run that fitted it. It is not chosen here: there is no
labelled negative among these genes to choose one from.

**An imported operating point is an assumption about a population, and cognate measured
one of these to fail.** At the threshold its benchmark fitted for the *amino-acid* arm,
28.1% of shuffled ORFs placed — so that arm's 180 placements of 465 were not placements.
So this stage carries the check and not the conclusion. On this population:

| | value |
|---|---|
| threshold | 94.85 bits |
| null ORFs scored | 176 |
| null ORFs at or above the threshold | **0** |
| loudest null ORF | 64.39 bits |
| margin | **1.47x** |

The null is `shuffle_control.dinuc_shuffle` through `shuffle_arm`, imported and never
reimplemented, over the **contigs** rather than the proteins — so the ORF caller and
ProstT5 are both inside the control. 253 of 253 contigs shuffled, 0 refused by the walk,
0 identical, 176 ORFs called from them at the same 60-residue floor.

**The margin is worth reading rather than just the zero.** On the committed pile's genes,
cognate's token-space shuffle sat 6.6x below the threshold. Here a nucleotide shuffle that
goes through gene calling and 3Di prediction reaches 64.39 bits, 1.47x below it. The
threshold still clears the null by a wide margin on a 176-ORF sample, but the headroom is
a third of what a token-space null implied, and a stage run at a looser threshold would
not have it.

## The bias, and the control that bounds it

**Length.** A bit score grows with alignable length, so a fixed bit threshold is a length
filter, and that shows:

| gene length | asked | placed | share |
|---|---|---|---|
| ≤150 aa | 74 | 1 | 1.4% |
| 151–250 | 61 | 4 | 6.6% |
| 251–400 | 97 | 24 | 24.7% |
| **>400** | 90 | **36** | **40.0%** |

The direction is up with length, and the control that says this is a *sensitivity*
gradient rather than a false-positive gradient is that the null is matched per contig: a
long contig's shuffle is that contig's own length and dinucleotide composition, and the
loudest ORF out of all of them reads 64.39 bits. **Short genes are being missed, not long
ones invented** — and the residue is short, with 135 of 322 genes at or under 250 aa.

**The translator, on viral sequence.** ProstT5 agrees with observed 3Di at **0.64** per
residue on bacterial PDB chains and **0.47** on viral ones (cognate §9f, length-matched,
release date measured to be worth nothing). Every token here is predicted, so the viral end
of this result is bounded by that, and the stage cannot say by how much.

## What is left, on the whole assembly

The question this stage was added to answer. Contig level, SRR34217566, after
`results/redefine_pile/`:

| | contigs | of 45,180 |
|---|---|---|
| assembled | 45,180 | |
| identified by the cascade's own indexes | 33,689 | 74.57% |
| **not identified** | **11,491** | **25.43%** |
| ↳ under the family sort's 1,000 nt floor, never asked | 11,015 | 24.38% |
| ↳ asked, no gene over 60 residues | 76 | |
| ↳ asked, ≥1 gene placed by Pfam or a named relative | 187 | |
| ↳ asked, nothing placed by either | 213 | |
| **of those 213, given a gene by the structural profile** | **58** | |
| **asked, and still nothing resembles them** | **155** | **0.34%** |

And at gene level: 542 genes scored, 220 placed by one of the family sort's two arms, 322
left, **65 placed here**, 257 left.

**So the honest headline is two numbers, not one.** The structural profile clears 58 of the
213 contigs on which nothing resembled anything — a 27% cut in the hard core of the pile.
And **11,015 contigs were never asked at all**, because they are under a 1,000 nt floor
that is a property of the family sort and not of recognition. The thing standing between
this tool and the rest of its own pile is that floor, not sensitivity: 96% of the
unidentified pile has never been put in front of either instrument. Lowering it is
arithmetic on the ORF caller's residue floor and is not measured here.

## Bounds, stated

* **No independent label exists for these genes**, so this is a count at an operating
  point and not an accuracy. A gene placed in `c.94.1` resembles that superfamily's
  profile; nothing here says it is a member.
* **The library is SCOPe ASTRAL-40, 1,245 superfamilies.** "Places in no superfamily"
  always means "none in this library", and a run whose report does not carry which library
  it consulted cannot be compared with another one. The corpus and its classification are
  two separate inputs because they can disagree, and the stage refuses when the
  classification does not cover the corpus.
* **The 0 of 176 is a census, not an empty search**: the same path scores every null ORF
  and reports the loudest. It is also a small null — 176 ORFs against 322 real genes —
  and a rate of zero on 176 draws bounds the false-positive rate at roughly 1.7% at best,
  not at zero.
* **One seed.** The seed drives the shuffle and the member cap only; the search is
  deterministic given the library and the queries, so a second seed would move the null
  census and nothing else.
* **The web view does not show this stage yet.** Its outputs are declared without a
  section for that reason: the plain-English claims on that page go through
  `experiments/virus_vocabulary.json`, and wiring a panel with its own vocabulary entries
  is a separate piece of work rather than a line of rendering.
