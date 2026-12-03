# The 8,130 contigs nothing has named are ~7,800 separate things, and one of them is a join

**The pile is not the assembler's fault.** A join test that catches 477 of 500 planted
joins and fires on 2 of 1,933 intact named contigs fires on **1 of 7,869** contigs in the
pile. **It is not noise either**: 3,967 of its 5,518 genes score above anything the same
contigs reach once shuffled, in their own gene-length band. **And it is barely redundant**:
8,130 contigs are 7,767 distinct sequences at nucleotide level, against the named contigs
of the same assembly at 1,976 of 1,997. What it does have is **415 recurring protein
groups**, the largest holding 176 genes on 175 different contigs, where the shuffled
control produced four groups of two or three.

One run, seed 1, **188 seconds on 4 CPU threads, $0**. `experiments/unknown_census.py` at
`script_sha256 4713a9031a6102e3`, git `2a3d4b7`, `tree_dirty: false`. Everything below is
in [`unknown_census_s1.json`](unknown_census_s1.json), with the per-contig rows in
[`per_contig_s1.tsv`](per_contig_s1.tsv), every gene and every null gene in
[`orfs_s1.tsv`](orfs_s1.tsv), the protein groups in
[`protein_groups_s1.tsv`](protein_groups_s1.tsv) and every link the groups were built from,
real and null, in [`protein_links_s1.tsv`](protein_links_s1.tsv).

Nothing here scores novelty. Every arm is a comparison against sequence already in hand,
and a search answers *is this already known* (SPEC §1.1). What these arms can do is take
things out of the pile, which is the only direction this tool's searches run.

## The pile this is about

`results/family_floor/` put all 11,491 contigs of the re-derived pile in front of a curated
family atlas and a named-relative search and placed 3,361 of them. The **8,130** with no
calibrated call are this pile; **7,780** of them are under the 1,000 nt floor that stage
removed. The set is re-derived here from the committed `placed_band_calibrated` column and
reproduces that run's counts exactly, which is the join between the two results.

## Reproducing it

```sh
python3 -I experiments/unknown_census.py \
    --contigs results/prod_SRR34217566/sample_contigs.fa.gz \
    --pile results/redefine_pile/pile_after_s1.txt \
    --calls results/family_floor/family_calls_s1.tsv \
    --seed 1 --threads 4 --comparator-n 2000 --constructed-n 500 \
    --out results/unknown_census/unknown_census_s1.json \
    --table results/unknown_census/per_contig_s1.tsv \
    --orf-table results/unknown_census/orfs_s1.tsv \
    --group-table results/unknown_census/protein_groups_s1.tsv \
    --link-table results/unknown_census/protein_links_s1.tsv

python3 -I experiments/unknown_family_discordance.py \
    --calls results/family_floor/family_calls_s1.tsv \
    --pile results/redefine_pile/pile_after_s1.txt --seed 1 \
    --out results/unknown_census/family_discordance_s1.json
```

Both read only committed files. The assembler is MEGAHIT at k141 — it is in every contig
name — and no read data is needed or available here, which bounds the join arm below.

## 1. Are they joins the assembler invented?

A mis-join is novel by construction: it is absent from every database for the same reason a
new virus is, and it lands in exactly this pile. Longer contigs that are wrong are worse
than short contigs that are right (CLAUDE.md), and this pile had never been asked.

**The test, and why it is a third one rather than a repeat.** The two chimaera flags this
repo already has both ask whether the ends of a contig point at different *references*,
which is what a genuine divergent virus does too: ORF-subject disagreement fires on 46.3%
of divergent contigs against 39.3% of a near-reference control
([`divergent_contigs/`](../divergent_contigs/REPORT.md)), and the split-mapping call fires
on 0.04% of unidentifiable against 0.15% of identified contigs, the wrong way round
([`partial_alignment/`](../partial_alignment/)). This one needs no reference: **does one
part of this contig occur almost base for base inside one other contig of this same
assembly while a different part occurs inside another, with no single contig explaining the
whole?** A real molecule's pieces occur nowhere else or occur together in one place; a
mis-join's parents occur apart, in the contigs that assembled them correctly. The breakpoint
is fitted over every position rather than assumed at the midpoint — assuming it measured
36% on joins it should have caught every one of.

| arm | tested | flagged | rate |
|---|---|---|---|
| **the unknown pile** | 7,869 | **1** | **0.01%** |
| intact named contigs, length-matched (false flag) | 1,933 | 2 | 0.10% |
| **500 constructed joins (sensitivity)** | 500 | **477** | **95.4%** |
| the same contigs dinucleotide-shuffled (noise) | 7,869 | 0 | 0.00% |

The one flagged contig is `SRR34217566_NODE_35090_length_325_cov_1.0000`. It is **not**
removed from the pile here and nothing else is: at 0.01% against a 0.10% false-flag rate on
named sequence there is nothing to remove, and a flag whose own error rate is larger than
its yield is a flag to report, not to subtract on. It is excluded from the structural
stage's candidate list, which is the one place a flag should bite.

**The bound, and it is the important sentence.** This sees a join only when **both parents
also assembled separately** and survived into the committed assembly. A join whose parents
did not assemble is invisible to it, so the 0.01% is a **floor on the join rate, not an
estimate of it**, and the 95.4% is sensitivity on the detectable class only. Exact 21-mers
also see identity rather than homology — about 2% divergence over a 190 nt side — so a join
between two diverged copies of one family reads as one parent. The read-level evidence that
would close this, a coverage discontinuity at the junction, needs the reads; `data/` is
gitignored and this container has no NCBI access, and
[`cov_step_join/`](../cov_step_join/) has already measured a within-read depth step not to
mark a junction anyway (+0.011, CI −0.054 to +0.075).

**The compositional channel is dead, and that is a result.** Tetranucleotide distance
between a contig's halves, with its bar fitted at the 95th percentile of intact named
contigs — so a 5.0% false-flag rate by construction — reads **9.0% on constructed joins**
against 7.4% on the pile and 3.8% on shuffles. A test that reads 9% on real joins and 5% on
intact sequence cannot separate them. The bias is why: a real genome has internal
composition variation, so the field reads high on intact sequence for a reason that is not
a join and no control here removes it. Reported with its direction alone, per CLAUDE.md.

**And the "halves hit different families or taxa" test is not answerable on this pile.**
Not a matter of rate: of 8,130 contigs, **162 carry two or more genes and 0 carry two genes
that point anywhere at all**, so the test has no eligible subject
([`family_discordance_s1.json`](family_discordance_s1.json)). On the pile's *called*
contigs it is answerable for 2.4% of them and fires on 89% of those — different Pfam
families on one contig is what a genome looks like, not what a chimaera looks like, which
is the same verdict `divergent_contigs/` reached by a different route. Recorded as an
explicit census rather than an empty table.

## 2. Are they genes, or noise from very short fragments?

pyrodigal in meta mode at the family sort's own 60-residue floor calls **5,518 genes** on
5,328 of the 8,130 contigs. The control is `shuffle_control.dinuc_shuffle` through
`shuffle_arm`, imported and never reimplemented, over the **contigs**, so the gene caller is
inside the control; 8,130 of 8,130 shuffled, 0 refused, 0 identical. A gene counts only
against the loudest score reached by a null gene **of its own length band**, because
pyrodigal's score grows with length and this pile is short.

| gene length (aa) | genes | null genes | loudest null | real median | over the null |
|---|---|---|---|---|---|
| ≤100 | 1,443 | 1,204 | 29.13 | 23.30 | 530 (36.7%) |
| 101–150 | 2,689 | 457 | 26.93 | 41.94 | 2,158 (80.3%) |
| 151–250 | 1,030 | 209 | 22.62 | 62.68 | 928 (90.1%) |
| 251–400 | 208 | 8 | 20.77 | 105.39 | 205 (98.6%) |
| 401+ | 148 | 1 | 36.37 | 177.48 | 146 (98.7%) |
| **all** | **5,518** | **1,879** | | | **3,967 (71.9%)** |

So the answer is length-shaped and the shortest band is the one to be careful with: a gene
of 100 residues or less is where a shuffle of this library's own composition gets closest,
and 63% of that band's genes do not clear it. Everything above 150 residues clears
comfortably. At contig level, **3,905 of 8,130 contigs** carry a gene that beats its band's
null, concentrated exactly where length allows it: 64 of 261 contigs under 300 nt, 2,710 of
5,902 at 300–499, and 42 of 51 above 2,000.

**The bias, stated with the direction and no control.** pyrodigal's score is a codon and GC
model, so it reads coding-like on real non-coding sequence of ordinary composition too, and
the direction is that a real untranslated region scores higher than a shuffle of itself.
A gene clearing its band's bar is therefore evidence that it is **not a shuffle artefact**,
not evidence that it is translated. The control that would remove this — ribosome profiling,
proteomics — does not exist for this sample, so the number ships with the direction alone.

**The 401+ band's null is thin for the reason `results/family_floor/` records** (SPEC
§12.8): a dinucleotide shuffle cannot leave a long open reading frame, so it drew one null
gene. Its bar is that one gene's score and its 98.7% is read against a sample of one.

## 3. How many distinct unknowns are there?

### At nucleotide level: almost no redundancy

Containment of the smaller contig's distinct canonical 21-mers, both linkage rules at four
thresholds, because connected components chain and a greedy centroid pass cannot, and the
gap between them is the readout of how much chaining there is.

At the 0.50 operating point:

| arm | contigs | components | centroid clusters | in a multi-contig group | largest |
|---|---|---|---|---|---|
| **the unknown pile** | 8,130 | **7,767** | 7,850 | 523 (6.4%) | 25 |
| named contigs, length-matched | 1,997 | 1,976 | 1,977 | 40 (2.0%) | 4 |
| dinucleotide-shuffled pile | 8,130 | **8,130** | 8,130 | **0** | 1 |

The shuffled arm is zero at every threshold, which is the check that this measures shared
sequence and not shared composition. The pile is about three times as self-redundant as
named contigs of the same assembly and still only 6.4% of it is in a group, so **the count
of contigs is very nearly the count of distinct pieces**: 8,130 contigs are ~7,800 separate
nucleotide sequences, not a handful of molecules over-counted. Exact k-mers see identity and
not homology, so this counts pieces of the same molecule and says nothing about relatives.

### At protein level: 415 things that recur

All-against-all phmmer over the 5,518 genes, with the identical pass over the 1,879 null
genes as the bar — because an E-value from an all-against-all pass over thousands of related
queries is not the E-value its model assumes. The null's loudest link is **20.29 bits**
(45 links at E≤10), and a real link counts only above that and under E 1e-3.

| | groups | genes in a group | largest |
|---|---|---|---|
| the pile | **415** | 1,919 | **176** |
| the null arm, at the same E-value bar | 4 | 9 | 3 |

Which leaves **4,014 distinct protein-level unknowns** — 415 groups plus 3,599 one-offs —
and at contig level **3,840 groups** over the 5,328 contigs that carry a gene, with 1,885 of
them in a multi-contig group.

The large groups are one protein seen once each on many separate contigs:

| group | genes | contigs | median aa | with any raw family or relative hit |
|---|---|---|---|---|
| 1 | 176 | 175 | 130 | 4 |
| 2 | 87 | 87 | 153 | 0 |
| 3 | 74 | 74 | 155 | 4 |
| 4 | 68 | 68 | 142 | 3 |
| 5 | 49 | 49 | 150 | 3 |

That shape — one gene per contig, across tens to hundreds of contigs, essentially none with
a database hit even below the calibrated bar — is a gene family carried by many related
molecules that the assembly could not join, and it is the most concentrated thing in the
pile. **The low-complexity reading is checked and refused**: the big groups' contigs have a
median 16-mer duplicate fraction of 0.000 and a median best tandem identity of 0.312–0.357
against the whole pile's 0.000 and 0.315, so they are not clustering on repeats.

## 4. What the pile is not distinguished by

**Coverage does not separate it.** Median assembler coverage is 2.0 in both the pile and the
length-matched named comparator; 51.3% of the pile sits at coverage ≤2 against 67.3% of the
comparator, which runs the *opposite* way to "the unknown is the thin end". That field
understates mapped-back depth about fourfold ([`divergent_contigs/`](../divergent_contigs/REPORT.md))
so it is comparable between arms and is not a depth.

## What this changes, and what it does not

* **"7,780 unknown" survives as a count of distinct things.** The three ways it could have
  been inflated — redundancy, assembler joins, gene-shaped noise — are measured, and the
  first two are small. The third is real and length-shaped: about 4,200 of the 8,130 contigs
  have no gene that beats its own length band's noise control, and "too short to say" is the
  honest label for them.
* **The pile has a structure nobody had looked for**: 415 recurring protein groups, five of
  them over 45 genes, none of them nameable by the cascade's indexes. That is the sampling
  frame for anything that comes next, and `experiments/structure_candidates.py` uses it.
* **No number here is a novelty score**, and none of the arms could produce one.

## Bounds, stated

* **One seed.** The seed drives the shuffle, the comparator sample and the constructed-join
  pairing. The searches are deterministic given their inputs. A second seed would move the
  null census, the comparator and the sensitivity arm's pairs, and nothing else; the pile's
  own counts do not depend on it.
* **The join rate is a floor, for the reason in §1**, and the only test that could lift it
  needs reads this container does not have.
* **The protein groups are single-linkage** over phmmer links above a null-derived bar.
  Single linkage chains, and the 176-gene group is where that risk concentrates; the
  contig-level and gene-level counts are both reported so the chaining is visible, and the
  null arm's four groups of two or three bound how much of it is noise.
* **1,879 null genes against 5,518 real ones** is a smaller control than the test, so a
  band's "loudest null" is a sample maximum, and in the 401+ band a sample of one.
