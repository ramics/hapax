# Below the pairwise floor the structural route reaches 98 of 160 genomes, and reaches a real non-viral background just as often

**On the 160-genome `distant_range` panel with every superfamily a translated search of
SCOPe can reach removed from the atlas, a calibrated 3Di profile places a gene for 98
genomes where the pairwise arm places none, against 19 for a served amino-acid profile
at its own matched operating point, and that reach sits on RNA viruses' long genes.
Length-matched against real non-viral wastewater
contigs under the identical removal, the two read the same rate. So the structural route
genuinely reaches into the band `results/distant_range/` measured as out of range for
sequence — and what it finds there is fold recognition, not a viral call.**

One seed, CPU, **$0** of the $20 authorised. `experiments/structure_range.py`, declared
before any arm ran in [`structure_range.json`](structure_range.json) with four dated
amendments, two of which are corrections to this experiment's own operating point and
control and are the reason the headline is what it is.

## The question this answers

`results/distant_range/` built this project's distance instrument — 160 real published
genomes, one per ICTV family, distance created by **removing relatives from the index**
rather than mutating the query — and hit a floor: a translated pairwise search has no
significant HSP below about 20% identity, so the declared `id15` tier read nothing for
160 of 160 genomes and the lowest realised identity any tier produced was 19.6%. SPEC
§12.12 names the one experiment that could put a number on the band underneath:
*whether a profile or structural route reaches into 10–20% on real queries*.

This is that experiment, on the index the structural route actually consults. The atlas
is SCOPe ASTRAL-40 2.08 — 15,176 domains with observed 3Di, 1,245 superfamilies with at
least two members, member cap 40 — and the removal is applied to **that** atlas, not to
RefSeq. Running it against a viral protein index would have left the queries' own
near-identical SCOPe relatives in place and measured nothing.

## The instrument, and the two things that make it readable

Distance is made the same way `distant_range` makes it, and the two defects that
instrument exposed are both load-bearing here:

- **The removal is the union over routes.** The tier is defined from a DIAMOND `blastp`
  of the panel's annotated CDS translations *and* a six-frame `blastx` of the nucleotide
  genomes, because the two routes do not reach the same subjects. `tests/test_structure_range.py`
  reproduces that bug in miniature so it cannot come back.
- **A tier is a hit filter, not 160 rebuilt databases**, valid only because every search
  runs `--max-target-seqs 0`.

Six tiers: `none`, identity tiers at 50/35/25%, and two significance tiers, `found_e3`
and `found_e10`, which remove **every** superfamily the search reports at that E-value.
`found_e3` is the cell this experiment is about: there the pairwise arm places **0 of
160 genomes by construction**, which is what makes any placement at all a reach below
the floor rather than a re-finding of a relative.

**A tier label is not a distance.** Below the pairwise floor there is no HSP to measure
an identity from, so `found_e3` says *what was taken away*, not *how far away what is
left is* (SPEC §11.18, §12.11).

## The harness, and two provenance couplings nobody had recorded

Before any panel number was read, the stage was made to reproduce `results/structure_sort/`
from the committed assembly — its 322 residue genes, scored by this code, against the
committed per-gene table. It did not reproduce on the first attempt: the same count of 65, 318 of 322 genes agreeing, 255 bit scores different
and 85 genes whose best superfamily differed. CLAUDE.md says that when two
instruments disagree about a control you chase that before any result, so that is what
happened, and there were two causes.

1. **`structure_sort` draws its superfamily member cap from the same `rng` the shuffled
   null has already drawn from**, so at a fixed seed the 40 members of a large
   superfamily depend on how many numbers the null consumed first. 69 of its 70 capped
   superfamilies get a different draw. This stage uses a dedicated stream, and
   `--library-rng structure_sort` replays the old consumption order.
2. **TOOLS.md's foldseek pin is not the build behind the committed structural result.**
   The committed manifest records release 9 (`427df8a`), which reads ProstT5 as
   `model.safetensors`; TOOLS.md pins release 10 (`941cd33`), which reads
   `prostt5-f16.gguf` and is what the stage uses if run today. The two translators
   disagree on **2.17% of the 105,211 harness residues**, and on up to 27.8% of one
   protein's.

With both replayed the harness reproduces **exactly**: 65 of 65 the same genes, 0 bit
scores differing, the same 32 superfamilies. The trap worth carrying: **the token cache
is keyed by the sequence alone**, so mixing builds silently blends translators inside one
result.

## The operating point, which this experiment got wrong once

Two nulls, because neither alone covers the arm:

- the declared **contig shuffle** (dinucleotide, from `experiments/shuffle_control.py`,
  imported) covers the gene caller and the translator, and **cannot be length-matched**:
  a shuffled genome holds no long reading frames, so its 448 ORFs have a median length
  of 141 residues against the real queries' 659;
- the **protein shuffle** (`shuffle_control.shuffle_arm(kind="mono")` on the real queries)
  is length- and composition-matched exactly and skips the gene caller.

A bit score grows with alignable length, so a threshold fitted on the contig shuffle
alone is permissive exactly where the placements live. Both are used, pooled, 1,019 null
queries in all.

**Amendment 4 is the one that matters.** The declaration imported cognate's threshold and
its false-positive *unit* together, and that unit is a (query, family) **pair**, which is
right there — cognate asks whether a held-out domain is recovered by its own family — and
wrong here, where the question is whether a gene places in **any** of 1,245 superfamilies.
The same nominal 1e-3 per pair is a rate of about 0.7 per query. Measured: the pair unit
fits the 3Di threshold at **43.14 bits, where 233 of the 1,019 null queries place —
22.9%**. The per-query unit fits it at **172.74 bits, where 1 of 1,019 places**. Every
count below is read at the per-query threshold; the pair-unit threshold is reported
beside it in [`TABLES.md`](TABLES.md). The amendment records that the tier tables had
already been read at the wrong unit, and that the correction moves every count **down**
(3Di `found_e3` genomes from 153 of 160 to 98) — not in the direction of the hypothesis.

The threshold cognate fitted for this arm on SCOPe, 94.85 bits, is reported as the
imported operating point and is **not** the headline, for the reason
`results/structure_sort/` already recorded: an imported threshold is an assumption about
a population, and this population is not that one.

## The result

571 genes asked (the five longest ORFs of at least 60 aa per genome, so every
genome-level figure is a **lower bound**), 160 genomes, at T = 172.74 bits:

| tier | 3Di genomes | 3Di genes | amino-acid genomes | amino-acid genes | pairwise genomes |
|---|---|---|---|---|---|
| `none` | 109 | 150 | 48 | 65 | 160 |
| `id50` | 105 | 143 | — | — | — |
| `id35` | 105 | 139 | — | — | — |
| `id25` | 99 | 122 | — | — | — |
| **`found_e3`** | **98** | **118** | **19** | **19** | **0** |
| `found_e10` | 86 | 102 | — | — | — |

The generated table carries every cell, both thresholds and both arms:
[`TABLES.md`](TABLES.md).

Three readings of that column:

- **The route reaches below the pairwise floor.** 98 of 160 genomes keep a placed gene in
  a cell where the pairwise arm has none, over 31 distinct superfamilies.
- **It is not re-finding its own relative.** 81 of the 160 genomes have a findable atlas
  relative at all; 79 never did. At `found_e3` the arm reaches **49 of the 81** whose
  relative was taken away and **49 of the 79** that never had one. Those are different
  questions and the first is the stronger of the two; they read the same.
- **Prediction P3 is refused upward.** It predicted the structural arm at 1.5–4x the
  amino-acid baseline; measured, it is **5.2x on genomes and 6.2x on genes**, both arms at
  their own matched per-query thresholds, which is a bigger margin than this experiment
  declared it would accept as evidence.

## And the control reads the same, which is the other half of the headline

The real non-viral arm is the whole ≥1,500 nt stratum of `background_taxonomic` — 269
contigs Kraken2 placed outside Viruses, 626 genes — put through the **identical removal**
(`--stage removal_set`, keyed by its own contigs: 202 of the 269 have a findable atlas
relative, and those superfamilies are taken away from it too). That correction was made
after the first background pass, which had scored it against the **full** atlas while the
panel had its relatives removed: a control running under easier conditions than the test,
which is the defect this repository keeps finding in its own work.

Pooled, the panel places 118 of 571 genes (20.7%) and the background 46 of 626 (7.35%) —
but the panel's genes are longer, and a pooled pair of rates compares two length
mixtures. Band by band, at the same threshold, with both sides' own removal applied:

| length | panel | background |
|---|---|---|
| ≤ 150 aa | 0/40 | 0/200 |
| 151–250 | 0/49 | 2/143 (1.4%) |
| 251–400 | 2/63 (3.2%) | 11/144 (7.6%) |
| **> 400 aa** | **116/419 (27.7%)** | **33/139 (23.7%)** |

**The long band is indistinguishable and the two middle bands favour the background.**
5 of the 31 superfamilies the panel reaches at `found_e3` are reached by the background
too. The pooled gap, 20.7% against 7.35%, is the length mixture and not the biology: 73% of
the panel's genes are over 400 aa (419 of 571) against 22% of the background's (139 of
626). So the measured claim is: the structural route *does* reach
into the band sequence cannot, and what it reaches there is a **fold**, not a virus. Used
as a detector it would call cellular wastewater contigs at very nearly the rate it calls
real viral genomes. Used as what SPEC asks of it — the **"like X"** half of "new AND like
X", attached to a contig something else has already flagged — it supplies a nearest
structural relative where nothing else supplies anything.

This is the reading SPEC §1.1 forces and it is worth stating plainly: **nothing here
scores novelty.** Every arm is a search, the score ordering tracks database proximity,
and the tier beside each number says what was removed, not how new the query is.

## What this experiment will not claim

- **Not a 10–20% identity number.** `found_e3` is a removal. There is no HSP under it to
  measure an identity from, so no cell here is labelled with a percentage identity.
- **Not a detector result.** The background reads the same in the length-matched band.
- **Not multi-seed.** One seed. The library draw is seeded and the nulls are seeded; the
  panel, the atlas and the removal are deterministic, so what a second seed would move is
  the member cap and the two shuffles, not the queries.
- **Bounded by the translator.** Every query token is predicted. ProstT5 agrees with
  observed 3Di at 0.47 per residue on viral chains against 0.64 on bacterial ones, which
  bounds the viral end of every number here and is a bias in the direction of *fewer*
  viral placements.
- **Bounded by the cap.** Five longest ORFs per genome, so every genome figure is a lower
  bound: the cap drops short ORFs, and short ORFs are the ones that place least.

## Controls, and what each one could have done

| control | what it could have shown | what it read |
|---|---|---|
| harness: reproduce `structure_sort` | this code is not the committed stage | exact, 65 of 65 genes, 0 bits differing |
| contig shuffle (448 ORFs) | the profiles fire on meaningless input | sets the threshold; not length-matched, and that is reported |
| protein shuffle (571 ORFs, length- and composition-matched) | the same, in the regime the placements live in | 1 of 1,019 pooled null queries at T |
| permuted grouping | a placement is not about the superfamily at all | 11 genes at its own matched rate, **93 at equal stringency** against 150 |
| pairwise arm at `found_e3` | the removal did not work | 0 of 160 genomes, by construction, verified |
| real non-viral background, same removal | a placement is not viral | **it is not: the long band reads the same** |
| the removal's own verification | the filter and a rebuild disagree | agreement, genome by genome |

Two of those could have killed the result and one of them did kill half of it. The
background arm is the reason this report's headline has two clauses rather than one.

**The grouping control is the caveat to read next to the first clause.** Its own null is
louder — random families of the same sizes score higher on meaningless input — so a
matched false-positive rate buys it a much stricter threshold, and at that threshold it
places 11 genes against the real atlas's 150. Read at **equal stringency**, the same
172.74 bits, permuted families place **93 of 571 genes in 74 genomes** against 150 in
109. So the superfamily label carries part of the placement and a large part of a raw
bit score here is grouping-independent. The matched-rate comparison is the declared one
and is the right one, because each arm's null calibrates it; the equal-threshold reading
is reported because a reader who takes a bit score at face value would be misled by
the first alone.

## The files here

- [`REPORT.md`](REPORT.md) — this page, hand-written, every figure cited from the files
  below.
- [`TABLES.md`](TABLES.md) — generated from `report_s1.json` by
  `experiments/structure_range_tables.py`. Nothing in it is typed.
- [`report_s1.json`](report_s1.json) — every arm, both operating points, both nulls, the
  two harness arms, the background, the length bands and the DNA/RNA split, written by
  `experiments/structure_range_report.py`.
- [`tiers_s1.tsv`](tiers_s1.tsv) — one row per (arm, tier).
- [`structure_range.json`](structure_range.json) — the declaration and its four amendments.
- `score_*_s1_*.json`, `removal_s1.json`, `removal_background_s1.json`,
  `tokens_s1.json`, `protnull_s1.json` — the run manifests, one per pass. The
  length-matched protein null was built by `experiments/structure_range_protnull.py` and
  the query sets by `experiments/structure_range_tokens.py`.

## Provenance

One scoring pass per arm became two when the length-matched null was added, and the
report refuses to merge parts whose code hash differs — **a mixture is not a result**.
It fired: the first passes predated the background-removal correction, so both were
**re-run under the final code**, which makes this one of the few results in the archive
whose headline arm has actually been re-run from clean and come back with the same
numbers. Each manifest carries the git SHA, the script's content hash, the hashes of
every shared module imported, the declaration's hash, and the timings.

## Where the reach actually is: RNA, and long genes

The declaration's P5 predicted the DNA/RNA difference here would be a statement about
gene length, as `results/dna_arm/` found from the other side. It is refused, and the
refusal is the most useful thing in the run. At `found_e3` the 3Di arm reaches **57 of
80 RNA genomes against 41 of 80 DNA**, and inside the >400 aa band, where a length
confound would close, the gene rate is **DNA 55/286 (19.2%) against RNA 61/133
(45.9%)** — the gap *widens*. The amino-acid arm in the same band is flat: 4.2% against
3.8%.

So the structural alphabet's whole advantage over the served baseline at `found_e3` sits
on **RNA viruses' long genes**. That is the third time this project has found its margin
to be an RNA margin (`results/dna_arm/`, `results/distant_range/`,
`results/rna_margin/`), and the first time with structure as the cause rather than a
single-hit rule.

## Predictions, scored

The declaration's six, as written:

| | prediction | outcome |
|---|---|---|
| P1 | `structure_sort`'s 65 of 322 and its 32 superfamilies reproduce exactly from the committed assembly; if not, nothing else is reported | **confirmed only under replayed conditions** — exact there, 318 of 322 genes and 31 superfamilies under TOOLS.md's current pin. Amendment 3 names both causes, and that is why anything below is reported at all |
| P2 | at `found_e3` the 3Di arm reaches at least 16 of 160 genomes where the pairwise arm reads 0 | **confirmed**, 98 of 160 |
| P3 | the amino-acid arm also reaches more than 0, and the 3Di arm is 1.5–4x it | **half confirmed, half refused upward**: the baseline reaches 19, and the ratio is 5.2x on genomes and 6.2x on genes, above the declared range |
| P4 | at least half the superfamilies that fire on the panel also fire on the background — in which case no placement is a detection | **refused as written, and its conclusion holds anyway**: 5 of 31, 16.1%. The panel does place in largely *different* folds. But the *rate* is indistinguishable in the length-matched band, which is the stronger form of the same finding, and it is the one the first paragraph reports |
| P5 | DNA genomes are reached more often at every tier and the gap closes length-matched | **refused, in both halves**: RNA is reached more often at every tier, and the gap widens in the >400 aa band |
| P6 | the loudest shuffled ORF is within 2x of the matched threshold, as `structure_sort`'s 1.47x was, not cognate's implied 6.6x | **confirmed**: 1.61x for the contig shuffle (107.05 against 172.74), and 1.0x for the length-matched protein shuffle, which *is* the threshold |

Three refused or part-refused of six, and every refusal moved against the hypothesis
except P3's. P4 is the one that would have made this a detection claim.

## What this changes

- **SPEC §12.12 is answered.** A structural route *does* reach below the pairwise floor
  on real queries — 98 of 160 genomes, where sequence reaches 0 — so the band is not
  empty, and `results/distant_range/`'s 20% floor is a property of the *alphabet*, not of
  the panel.
- **It is not a detector and must not be wired as one.** On a length-matched real
  non-viral background under the same removal, a placement is as likely as on a real
  viral genome. Any rule of the form "an unplaceable contig that places structurally is
  viral evidence" is dead, and it is dead with a number.
- **The reach is an RNA reach.** 57 of 80 RNA genomes against 41 of 80 DNA at
  `found_e3`, and 45.9% against 19.2% of long genes. Whatever is wired from this should
  be read as an RNA-side instrument until a DNA-side number says otherwise.
- **What it is good for is the other half of "new AND like X".** Attached to a contig
  something else has already flagged, it supplies a nearest structural relative in a band
  where nothing else in this tool supplies anything at all.

## What is open

- **Whether the placement is informative at the family level**, rather than the
  superfamily level, for the 31 superfamilies the panel reaches and the 5 it shares with
  the background. The experiment that would settle it is the same panel against a
  family-level atlas, reading whether the shared folds are the generic ones.
- **Whether a Foldseek-style route beats the profile here.** Every cognate band says it
  would, by 1.7–2x, and it needs coordinates a contig does not have; the open question is
  whether ESMFold or similar on the 419 long genes changes the background comparison. It
  is a GPU question and would be quoted before it ran.
- **Whether the length floor, not the alphabet, is the binding constraint again.** 116 of
  the 118 placements are in one length band. `results/structure_sort/` found the same thing
  about a 1,000 nt contig floor (SPEC §12.8), and this is the second time a structural
  number has turned out to be a long-gene number.
