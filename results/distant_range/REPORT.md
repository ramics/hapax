# The distant range: real genomes at a real 20-35% identity, and the floor below it

Pre-declared in [`experiments/distant_range.json`](../../experiments/distant_range.json)
before any arm ran — the question, the three arms, the asymmetry that is this design's real
weakness, six predictions and the kill conditions — with five dated amendments and its
sha256 in every manifest. Numbers are in [`TABLES.md`](TABLES.md), which is generated from
this run's JSON and not edited by hand.

The tool passes are
[`experiments/distant_range_run.sh`](../../experiments/distant_range_run.sh); the panel is
selected by
[`experiments/distant_range_panel.py`](../../experiments/distant_range_panel.py); every arm
and every control is [`experiments/distant_range.py`](../../experiments/distant_range.py),
and the tables by
[`experiments/distant_range_tables.py`](../../experiments/distant_range_tables.py).

**Cost: $0.** One 4-vCPU 15 GB container. There is no ladder here, so the competitors run
once on real sequence instead of once per rung, which is most of why it is free.

## 1. Why this experiment exists

Every comparison this repo has published against geNomad, VirSorter2 and Jaeger reaches
hapax's real operating point — a median 47.8% amino-acid identity to anything published, and
96.2% of the wastewater ORFs with no measured relative above 20% — by one of two routes, and
both are compromised.

- **The substitution ladder** (`results/bench_matched/`, `results/dna_arm/`) mutates a
  published genome: uniform substitution, no indels, no selection, no recombination. That
  report measured it reading nothing at all past 50% substitution, and
  `results/divergence_calibration/` already recorded the survivorship bias that makes rung 50
  read *higher* identity than rung 40.
- **The post-deposit public benchmark** (`results/public_bench/`) is leak-free for every tool
  and says in its own §12.11 that it does not reach the regime: 2 of 934 genomes below 25%
  identity, 35 in 25–35%, and 26.3% of its query set still carrying a ≥95% identity hit.

This is a third route, and the only one of the three that fills the band with real sequence:
**the distance is created by removing relatives from the reference, not by mutating the query
and not by waiting for deposition.**

## 2. The instrument

160 real, unmutated published genomes — 80 DNA, 80 RNA, 158 ICTV families — **selected by
rule** from the RefSeq viral release by
[`experiments/distant_range_panel.py`](../../experiments/distant_range_panel.py), not written
by hand: one genome per family, the family's **median-length** eligible record, families
drawn equally from three family-size **terciles**. Each of those choices removes a way the
panel could have been selected for difficulty. A family's type species is its best-studied
member, so it has the most relatives in the index and the most markers in geNomad's profile
set; taking the largest families selects for many relatives and the smallest for few.

Distance is then **measured**, per genome, as the realised best length-weighted amino-acid
identity to whatever survived the removal — never the tier's nominal threshold. Every
retention number in this report is binned on that measurement (TABLES.md §1).

**The small-cell rule was declared before any n was known**: a bin under 10 genomes prints as
a count, under 5 as the list. A percentage over three genomes has a resolution of 33 points
and reads as a rate.

## 3. The headline: the margin is gone on DNA and intact on RNA

At the band this experiment is about, with hapax's index stripped and no competitor's
reference touched (TABLES.md §3g–3m):

| | DNA 20–30% | DNA 30–35% | RNA 20–30% | RNA 30–35% |
|---|---|---|---|---|
| **hapax, shipped cascade** (lower bound) | **78.8%** (33) | 95.6% (45) | **100.0%** (31) | **97.7%** (43) |
| geNomad, full 227,897 markers (upper bound) | **87.9%** (33) | **97.8%** (45) | 90.3% (31) | 86.0% (43) |
| geNomad, reduced marker set | 81.8% (33) | 93.3% (45) | 87.1% (31) | 83.7% (43) |
| VirSorter2, all five groups (upper bound) | **84.8%** (33) | **97.8%** (45) | 74.2% (31) | 79.1% (43) |
| VirSorter2, default two groups | **84.8%** (33) | 91.1% (45) | 48.4% (31) | 41.9% (43) |
| Jaeger, defaults | **84.8%** (33) | 66.7% (45) | 19.4% (31) | 20.9% (43) |
| Jaeger, `--fsize 500` | 51.5% (33) | 55.6% (45) | 9.7% (31) | 16.3% (43) |

**Where hapax loses, plainly: on DNA in the band it is behind every other tool in the table
at 20–30% — 78.8% against geNomad's 87.9% and against 84.8% for both VirSorter2 and Jaeger at
their defaults — and behind geNomad and VirSorter2 at 30–35% as well, 95.6% against 97.8%.**
Prediction P2 said hapax's retention would cross a competitor's on DNA inside the band; it
crosses all three, and lower than predicted. `results/dna_arm/` found the DNA comparator to
be VirSorter2 rather than geNomad; on real divergence the two are level on DNA, 84.8% and
87.9% at 20–30% and 97.8% each at 30–35%, so the comparator on this axis is whichever of them
a reader prefers and hapax is behind both.

**On DNA, VirSorter2's two operating points are the same number in the band.** Its default
two groups cost it nothing at 20–30% (84.8% either way) and 6.7 points at 30–35% (91.1%
against 97.8%) — against 26 to 37 points on RNA, where the groups it does not load are the
ones that would score those genomes. That is the same structure `results/opensource_bench/`
recorded on the production assembly, where the default two groups cost 42 of 110 calls and 54
of the 110 sat in the RNA group.

**On RNA it keeps the whole margin**: 100% against geNomad's 90.3% and VirSorter2's 74.2% at
20–30%, and the
length-matched cell (RNA ≤10 kb, TABLES.md §3j/§3m) is 100% / 100% against geNomad's
89.5% / 79.3% and VirSorter2's 68.4% / 69.0%. So
the margin at the real operating point is an **RNA margin**, which is what
`results/dna_arm/` found by the other route, now on 160 genomes instead of 40 and without a
mutated base.

Two readings of the aggregate are therefore wrong and both are refused here: *hapax is 11–26
points ahead at distance* (it is not, on DNA), and *the published tools collapse at distance*
(geNomad does not — see §5).

## 4. What populated, and the floor that did not

| removal | median realised identity | genomes with no findable relative |
|---|---|---|
| `self` | 64.1% | 6 of 160 |
| `id50` | 38.9% | 7 |
| `id35` | 30.8% | 8 |
| `id25` | 23.8% | 25 |
| `id15` | — | **160** |

**The 20–35% band holds 369 genome/tier cells** against the 40 prediction P1 asked for, so
the instrument works. **The 10–20% band holds 2 cells in the whole experiment**, and that is
the result rather than a shortfall.

The declared `id15` tier reads **nothing**: remove every relative above 15% identity and
every one of 160 genomes has no findable relative, and the lowest realised identity *any*
removal produces is **19.6%**. That is the floor of a translated pairwise search, not of the
panel — below about 20% identity there is no significant HSP for a removal either to take out
or to find. No number in this report is a 10–20% number (amendment 5, written after reading
the axis and before any tool ran).

**This bears directly on `results/public_bench/` §12.11's second candidate experiment.** A
positive set restricted to members with no RefSeq relative above 30% identity would not
measure whether hapax is sensitive in the far regime; for the part of it below ~20% it would
measure whether hapax can fail to fire, which it must, by construction. The far regime is not
a threshold problem for a pairwise translated search — it is out of its range. What is worth
measuring there is whether a profile or structural route reaches in, and
`results/structure_sort/` already reports a calibrated 3Di profile reading 65 of the 322
genes the cascade cannot reach.

## 5. geNomad is flat and hapax falls — the prediction that was half right

Prediction P4 said geNomad would be roughly flat across the bins because a profile does not
degrade with pairwise identity the way a pairwise search does. On DNA it is: 97.8% → 87.9%
across 30–35% → 20–30%, against hapax's 95.6% → 78.8%. On RNA it is not flat and it is not
hapax that falls: 86.0% → 90.3% for geNomad, 97.7% → 100.0% for hapax, both effectively level
and 10 points apart.

So the shape P4 predicted is real on DNA and absent on RNA, and the mechanism
`results/dna_arm/` identified explains why: geNomad's decision is marker *enrichment* over
genes with a minimum gene count beside it, and an RNA virus hands it one polyprotein. A
profile's reach does not help a statistic with one observation.

**The marker set is worth 3–6 points here**, far less than the 40 points of r20 RNA retention
`results/dna_arm/` measured on the substitution ladder: full markers read 89.1% / 92.0% on
the band against the reduced set's 84.4% / 88.6%. A flag that dominates a mutated ladder does
not dominate real divergence, and any geNomad number quoted from a ladder carries that.

## 6. Specificity: hapax is clean on the null and behind on real background

| | shuffled null (5 seeds) | real non-viral, of 2,000 asked | ≥1,500 nt arm, of 269 asked |
|---|---|---|---|
| hapax protein tier alone | 0.0–0.0% | 18.10% | 39.03% |
| **hapax shipped cascade** | **0 of 160** | **0.55%** | 2.23% |
| geNomad, full markers | 1.875–4.375% | **0.15%** | **1.86%** |
| VirSorter2, all five groups | 0.0% (one seed scored) | 0.25% | 4.09% |
| VirSorter2, default two groups | 0.0% (one seed scored) | 0.15% | **1.12%** |
| Jaeger, defaults | 0.0–1.25% | 0.15% | 2.23% |

Three things in that table matter more than the ordering.

**The bare protein tier is not hapax.** It reads 18.10%, and the cascade on main does not
ship it alone: the region contest takes that to 2.20% and the subject witness to **0.55%** —
`results/region_contest/`'s 17.53% → 1.56% and `results/false_call_cut/`'s → 0.454%
reproducing on an arm neither was built from. Reporting 18.10% beside geNomad's 0.15% would
have been a comparison against a version of hapax that does not exist, in the direction that
flatters the competitor, and it is on this side of the table.

**geNomad still beats the shipped cascade about 3.7-fold on real background**, and so does
VirSorter2's default pair at the same 0.15%; VirSorter2 at five groups reads 0.25%, still
below the cascade's 0.55%. That ordering stands. On the ≥1,500 nt arm hapax's advantage over
Jaeger reverses, geNomad is ahead of both, and VirSorter2's default pair is ahead of
everything at 1.12% — though that arm's finest resolution is 0.372%, so it cannot separate
1.12% from 1.86%.

**The nulls are not interchangeable with the real negative, and here they disagree in
opposite directions.** hapax reads 0 on dinucleotide-shuffled sequence at every tier and all
five seeds while geNomad reads 1.9–4.4%; on real background the order flips. **VirSorter2's
null is one seed, not five**, and it is reported that way: it scored 136 of 160 shuffled
sequences on seed 1 and nothing at all on seeds 2–5, which the declaration anticipated
(amendment 2). A spread over one seed is not a spread over five, and 0.0–0.0% printed for
both is how *the tool declined four of the five null arms* reads as *the tool reads zero on
noise* — so the seed census travels inside the table cell (TABLES.md §4), not in prose beside
it. A null says what
a field reads on meaningless input; a bias statement says what it reads on real input for the
wrong reason, and only the second can be removed by a control.

**Both denominators are reported because they disagree by 60-fold.** Jaeger's defaults read
0.15% of the 2,000 contigs asked and **9.375%** of the 32 it was willing to score. A tool
that declines 98% of an arm must not look specific by not answering.

## 7. The controls, including the two that failed first

**The tiers are applied as a hit filter, not as 158 rebuilt databases** — valid only because
every search runs `--max-target-seqs 0`. That is proved, not assumed:
`verify_filter_equals_rebuild` rebuilds `id25`'s index for real, re-runs the search and
compares genome by genome. **125 calls against 125, exact agreement, no genome on either
side.** And it demonstrably can fail, because the first time it ran it did.

**Two route bugs, one cause, and the second was caught by that control.** The tier was first
defined from a blastp of the panel's *annotated CDS translations* while hapax calls from a
six-frame blastx of the *nucleotide genome*. The two routes do not reach the same index —
2,738 subjects only the blastx sees — so at `id15`, where the axis said every genome had lost
its relative, hapax still **called 45% of them**. That would have been this report's
headline. The removal is now the union of what both routes reach and that cell reads 0 of
160. The verification step then fired on the same bug inside itself, because its rebuild used
a removal rule that reads one hit table; with one shared removal set both sides agree.

**The leak census (TABLES.md §1b), at `results/public_bench/`'s own operating point** — a
surviving relative ≥95% identical over ≥50 aligned residues — and the run refuses if a tier
whose name promises an identity ceiling measures leaky. The identity tiers are clean at 0.0%.
**`self` is 30.6% leaky**: removing a genome's own proteins and nothing else leaves a
near-identical relative for 49 of 160 genomes, so for a third of this panel it is not a
holdout at all. That is the arm `results/bench_matched/` and `results/dna_arm/` report as
held out; the number is a property of RefSeq's redundancy, not of either report, and it is
recorded here because this is where it was measured. The **ICTV family holdout is 5.0%
leaky** — 8 genomes have a near-identical relative deposited outside their own family, either
a lineage the gpff does not place or a duplicate deposit across families, not separated here.

**The shuffled null is the shared module, imported.** The first version of the writer treated
`shuffle_arm`'s return value as the sequences and wrote a **two-record** null that every tool
would have read as clean; it now raises below 90% of the arm and carries the census. The null
can fail: the same search that finds nothing in 800 shuffled sequences finds 227,902 HSPs in
the 160 real ones.

**Both significance gates are run on every tier**, because SPEC §12.11 records that
`classify_contigs.py` applies no gate while `region_contest.read_hsps` uses E=1e-5 and the
mismatch is open. It is worth at most 1.6 points of retention in the band — 96.9% against 95.3% at 20–30% for the bare tier, identical at 30–35% — and nothing qualitative;
every number carries its gate in the manifest rather than inheriting the mismatch.

**VirSorter2's second pass reuses the first pass's gene search, and that is recorded rather
than hidden.** Its expensive step is one `hmmsearch -T 30` of the run's 13,997 called
proteins against the shipped 84,390-model `combined.hmm`, about four core-hours. The two
passes' `all.pdg.faa` are byte-identical (md5 `c26799d79b06c63b`) and the database and
settings are the shipped ones, so the five-group pass's table *is* the default-two pass's
table; it was copied across instead of recomputed, and everything downstream of it —
featurisation, both classifiers, the calls — ran for real in each workdir.

**That reuse was checked against the thing it could have been mistaken for.** The five-group
pass's `final-viral-score.tsv` carries a score column per group, so the default-two result
looks derivable as `max(dsDNAphage, ssDNA) ≥ 0.5` without running anything. It is not:
derived and run agree on 106 of 107 calls and **disagree in both directions on one genome
each**. The columns are not quite independent of which groups were loaded, so an operating
point taken off another run's columns is right to about one part in a hundred and wrong in a
way no manifest would show. Both passes were run.

## 8. The second distance instrument, and why it cannot replace the first

An identity tier is **fitted to the query** — it removes exactly what the query matches — so a
band it produces could be an artefact of the fitting. An ICTV family holdout is not: it
removes a taxonomic group chosen off the gbff's own lineage without looking at a single
alignment.

It produces a far wider spread, which is prediction P6 confirmed: realised identity 22.4% to
96.5%, IQR 27.3–40.3, against `id35`'s 28.3–32.6. A family is not a fixed distance, so it
cannot be the axis. Read as a band it agrees with the tiers — 81.0% at 20–30% against the
cascade's 89.1% — and the gap is the 5.0% leak above plus the 15 genomes whose family holdout
still leaves a ≥50% relative.

## 9. What this does not claim

- **Nothing here scores novelty with a search.** A retention figure says whether a tool
  *recognises* a genome at a distance. It says nothing about whether an unrecognised contig
  is new, and searching only ever removes background.
- **Not a tool comparison, strictly.** geNomad's markers, VirSorter2's classifiers and
  Jaeger's weights were built on public sequence containing this panel and nothing done here
  touches them, so hapax's column is a **lower** bound and every competitor's an **upper**
  bound, and both words are on every cell. The symmetric arm is
  `results/public_bench/`'s, whose distant cells are too small to decide — which this
  experiment's own prediction P5 said in advance.
- **Not a statement about hosts.** What a record *is* stays a different axis from what it
  *infects*. No cell here is a claim about human risk.
- **Not a reproduction.** First pass, one seed per search (DIAMOND is deterministic given its
  index), five seeds on the null.
- **Nothing about giant viruses**, and nothing below 20% identity.
