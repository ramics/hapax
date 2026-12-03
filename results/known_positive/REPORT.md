# 81.74% was not a statement about the pile: named sequence places at 92.02%

Seed 1, CPU, $0, 89 minutes of pyhmmer on 4 threads. `experiments/known_positive_arm.py`
runs PR #67's `experiments/family_sort.py` — invoked, not reimplemented, content hash
`aeafae083c4a09df` recorded per arm — over three contig sets in one pass against one atlas.
Numbers in `known_positive_s1.json` and the three `*/family_sort_s1.json`; manifest beside
them.

## Why this exists

`results/family_sort/` reports that **81.74%** of the unidentified pile's genes land in a
curated Pfam family. Its three arms are real, dinucleotide-shuffled and non-viral, and the
non-viral arm is one *E. coli* contig and eleven genes — which calibrates the viral **role**
channel, correctly, and leaves the **placement share** with no comparator at all. A share
with nothing beside it cannot tell "the pile is recognisable" from "this atlas places four
fifths of any coding sequence you hand it", and those are opposite findings about one
number.

The comparator costs one more pass: the **1,279 contigs of ≥ 1,000 nt that this cascade's
own indexes did identify**, from the same assembly. Real environmental sequence with this
sample's assembly errors and fragment lengths (1,278 of the 1,279 yield a called ORF); length-matched to the pile's 1,597 by
accident at the same floor, which matters because placement is weakly length-dependent; and
identified by Kraken2 or by DIAMOND against proteins, so a Pfam placement on it is not the
atlas agreeing with itself.

## The three shares

| arm | contigs | genes | **placed at Pfam's gathering cutoff** | at E < 1e-3 | unplaced |
|---|---|---|---|---|---|
| `identified` — **the known positive** | 1,278 of 1,279 | 2,568 | **92.02%** (2,363) | 94.43% | 4.6% |
| `pile_as_committed` — what 81.74% was | 1,521 | 2,722 | **81.74%** (2,225) | 86.63% | 12.5% |
| `pile_redefined` — the residue | 400 | 542 | **35.79%** (194) | 59.96% | 41.1% |

**The committed pile sat 10.3 points below sequence the cascade could already name.** That
is the answer to the question this experiment was built to ask, and it is the deflationary
one: 81.74% was close to what this atlas reads on ordinary named coding sequence from the
same water, so it was never evidence about the pile. After the pile is defined against both
of the run's declared protein indexes (`results/redefine_pile/`), the residue is **56.2
points** below the known positive. The gap that 81.74% appeared to deny is real; it was
being hidden by half a pile of bacterial housekeeping genes.

**81.74% reproduced exactly, on different bytes.** `ftp.ebi.ac.uk` refuses this container
outright, so this atlas was assembled family-by-family from the InterPro API
(`experiments/fetch_pfam_api.py`, 53,275 models, `sha256_16 8918fdb274e52f5d`) where PR #67
used the bulk release file (`4f86f23f7d673cf6`). Same 2,722 genes, same 2,225 placed, same
0.8174, same 210 pairwise-significant, same 0.8663 at E < 1e-3. A provenance change forces a
re-run and this is that re-run: the headline is insensitive to which copy of Pfam serves it.
`pile_redefined` likewise reproduces `redefine_pile/`'s arithmetic derivation exactly — 194
of 542, 35.79% — by an independent route, an HMM pass rather than a subset of a committed
table.

## The two columns that are not comparable across arms, and why they are reported anyway

This is the mirror image of the defect that made the experiment necessary, so it is stated
before the numbers rather than after.

- **The pairwise column.** `pile_as_committed` and `pile_redefined` were *defined* by failing
  a DIAMOND search against RefSeq viral proteins; `family_sort`'s pairwise arm re-searches
  those same 722,823 proteins at a looser cutoff. The piles are selected **against** it and
  `identified` is selected partly **for** it. So 48.13% against 7.71% and 10.70% is
  construction, not a finding.
- **The viral-role column**, for the same reason: contigs named by DIAMOND against viral
  proteins are enriched for viral content by definition.

Only the **profile** column is a fair comparison between arms: Pfam was never applied at
pile-definition time to any of them.

What the role column *does* say, as a detection question rather than an enrichment one, is
that the channel fires when real viral structural sequence is in front of it: **98 calls on
the identified arm** — `Phage_mat-A` 29, `Levi_coat` 14, `Rhv` 5, `Viral_coat` 4, `MP` 4,
`PhiCb5_coat` 4, `TMV_coat` 3, `Phage_capsid` 2 — against 3 on either pile. Leviviridae
maturation and coat proteins, picornavirus and plant-virus capsids: wastewater's expected
virome, in this assembly, at these fragment lengths. The channel works and the pile has
almost nothing for it to find.

## The gathering cutoff holds on all three arms and E < 1e-3 does not

Each arm carries its own dinucleotide-shuffled control through the identical path, ORF caller
included (`shuffle_control.shuffle_arm`, imported; 1,597 / 1,279 / 476 contigs offered, all
shuffled, 0 refused by the walk, 0 identical).

| arm | shuffled genes | **shuffled share at gathering** | shuffled share at E < 1e-3 | real at E < 1e-3 |
|---|---|---|---|---|
| `identified` | 845 | **0.00% (0)** | 6.39% | 94.43% |
| `pile_as_committed` | 1,055 | **0.00% (0)** | 3.32% | 86.63% |
| `pile_redefined` | 285 | **0.00% (0)** | **14.39%** | 59.96% |

Three independent censuses of zero at the curated cutoff — not one borrowed across arms, and
not an empty search, since the same nulls place 3.32–14.39% of their genes at E < 1e-3 and
return 1–3 pairwise-significant genes each. **The E-value point is unreadable on the
residue**: 59.96% against a 14.39% null is a different kind of claim from 35.79% against
0.00%, and that is why the gathering cutoff is the reported point. The null worsens as the
arm shrinks and its genes shorten, which is the direction that flatters the residue, so the
E-value column is the one to distrust first.

## Two further readings, both unflattering to the residue

**The profile's rescue of what pairwise cannot see collapses on the residue.** Of the genes
no pairwise search places, the profile rescues **89.79%** on named sequence and **81.49%** on
the committed pile, but only **33.47%** on the redefined residue (162 of 484). The claim that
a profile reaches what pairwise alignment misses is strongly true where sequence is
recognisable and only a third true where it is not — the regime the tool exists for.

**The distance axis separates the arms in the same direction.** Among genes with a
significant published-viral relative, median identity **over the whole query** is **28.0%**
on the identified arm (n=1,236, max 100.0) against **12.3%** on the committed pile (n=210)
and **11.1%** on the residue (n=58). Local `pident` over the aligned span runs higher on all
three and is reported beside it; the over-query figure is the one that behaves like a
distance.

The evidence breakdown says the same thing in counts. `both` (profile and pairwise agreeing)
is 1,167 of 2,568 on named sequence and **32 of 542** on the residue; `none` is 118 (4.6%)
against **223 (41.1%)**.

## What this does not say

- **Nothing about accuracy.** There is still no independent label for any of these contigs.
  The known positive bounds the placement share in the only sense that matters — if the pile
  and the named contigs place alike, the share is a property of the atlas and of coding
  sequence, not of the pile — but the gap between them is **not** a measurement of novelty. A
  search cannot answer *is this new* (SPEC §1.1), and this is two searches.
- **The identified arm is not a clean positive control for placement either**, only a far
  better one than eleven genes of *E. coli*. It is enriched for the families Pfam models best
  by the same route that named it. It therefore bounds the share from above; a residue
  reading *below* it is informative and a residue reading *at* it would have been fatal.
- **The length floor is still the flattering unit.** ≥ 1,000 nt is 6.5% of the committed pile
  by count and 19.36% by bases; 4.14% and 12.84% of the redefined one. Every share here is
  about that slice.
- **One seed.** The assembly is fixed, the atlas is pinned by content hash and HMMER is
  deterministic; the only stochastic arm is the shuffle, which reads 0 at the reported
  operating point on all three arms. A five-seed spread would be five copies of one number.
- **This does not restate any production figure.** `results/PROVENANCE.md` debt 7 still
  stands: everything downstream of the pile was computed from the one-index pile.
