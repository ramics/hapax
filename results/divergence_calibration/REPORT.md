# Family placement calibrates against database proximity, not against divergence

**Negative result.** Seed 1, 5 walk seeds per rung, CPU, $0, 173 s (80 s of pyhmmer for the
gathering pass over 53,275 models and 4,250 ORFs; one pass, placement read twice).
`experiments/divergence_calibration.py`; numbers in `divergence_calibration_s1.json`,
per-ORF rows in `ladder_s1.tsv`, manifest beside them.

## The question

`results/family_sort/` grades each placement by `family_bits_per_pos`, and
[`../redefine_pile/`](../redefine_pile/REPORT.md) records that the graded column is still
calibrated against nothing. This is the third of the three experiments proposed in PR #68. The deliverable it serves is *distance
to the nearest family we hold, shipped with that family's name or not at all* — never
novelty, which SPEC §11.1 kills. So: **does placement share, or bits-per-position beside it,
order known divergence once the query's own family is held out?**

Thirteen pinned reference genomes (rhinovirus A1B, SARS-CoV-2, norovirus GI, dengue 1, HCV,
HIV-1, Ebola, Sindbis, HBV, phage λ, φX174, AAV-2, TMV; 172,286 nt, each sha256-pinned),
walked by `spike_holdout.mutate` to 0, 5, 10, 20 and 30% substitutions per site at five seeds
each, ORFs called by `divergent_contig_workup.call_orfs` (pyrodigal meta, ≥ 60 aa), scored in
one profile pass. Placement is read twice from that pass: against all 53,275 models, and with
the **182 families the genome's own d=0 ORFs land in** removed at scoring time. That is legal
because Pfam's gathering cutoffs do not depend on model-set size (`results/profile_reach/`),
and it is why the E-value column here is full-atlas only: E-values *do* depend on it.

## The ladder

Medians over five walk seeds, with the observed min–max — a five-seed spread, not an estimate
of dispersion.

| substitutions/site | realised protein identity | **placed, all families** | **placed, own families held out** | bits/pos, all | bits/pos, held out | ORFs called ÷ reference ORFs |
|---|---|---|---|---|---|---|
| 0% | 100% | **0.957** | **0.000** *(tautological)* | 1.365 | — | 1.00 |
| 5% | 88.8% (86.8–91.3) | **0.830** (0.796–0.853) | **0.181** (0.174–0.205) | 0.646 | 0.614 | **1.94** |
| 10% | 78.3% (75.0–81.1) | **0.709** (0.692–0.730) | **0.169** (0.158–0.194) | 0.444 | 0.427 | **1.97** |
| 20% | 59.6% (55.9–63.7) | **0.437** (0.351–0.494) | **0.084** (0.067–0.122) | 0.306 | 0.353 | 1.51 |
| 30% | 44.2% (41.0–50.0) | **0.206** (0.137–0.229) | **0.038** (0.031–0.048) | 0.207 | 0.293 | 1.14 |

**Dinucleotide-shuffled null** (`shuffle_control.shuffle_arm`, imported): **0 of ~73 ORFs
placed at the gathering cutoff**, all five seeds, full atlas and held out alike; 1 per cell at
E < 1e-3. Clean — and its own ORF survival is 0.66, so the null's denominator is a third
smaller than the real arm's, which is a bias statement about the null and not a correction to
apply.

## What the ladder says, in order of how much it is worth

**1. The full-atlas curve is a clean, well-separated calibration of something the tool
cannot use.** 0.957 → 0.206 across the ladder, every pair of adjacent rungs separated with
no overlap in min–max. It is *database proximity*: the atlas contains the query's own family,
so this measures how much mutation it takes to stop recognising a copy of yourself. That was
never in doubt, and the project's first non-negotiable is that score ordering tracking
database proximity is the failure the whole design is built around.

**2. Held out, placement collapses to at most 18% and cannot resolve the near end.** From 5%
onwards it does decline monotonically — 0.181, 0.169, 0.084, 0.038 — but **5% and 10% do not
separate** (0.174–0.205 against 0.158–0.194, overlapping), and at every rung four fifths or
more of the ORFs are unplaceable once their own family is gone. The two rungs that matter for
"divergent but related" are the two it cannot tell apart.

**3. The 0% held-out zero is a tautology and must not be read as a data point.** Own families
are *defined* as the families the d=0 ORFs land in, so removing them guarantees zero there.
The verdict field `held_out_orders_the_rungs: false` is driven entirely by that constructed
zero, and the honest statement is the one above: ordered from 5% on, unresolved between 5%
and 10%, and near the floor throughout.

**4. The denominator moves with the treatment, non-monotonically, so part of the decline is
not recognition at all.** Mutation introduces stop codons, so pyrodigal calls **1.94×** the
reference ORF count at 5% and **1.97×** at 10%, then **1.51×** and **1.14×** as the fragments
fall below the 60 aa floor. `share_of_reference_orfs` is therefore 1.58 and 1.40 at those two
rungs — above 1, so not a share. Both denominators are reported for that reason. The
confound rises and then falls across the ladder, so it cannot be divided out of either curve,
and its direction at the near end is to depress the share for reasons that have nothing to do
with how recognisable the sequence is.

**5. Bits-per-position is not a distance once the right family is gone.** Held out, it reads
0.614, 0.427, 0.353, 0.293 with min–max 0.341–0.450 at 10%, 0.293–0.409 at 20% and
0.241–0.543 at 30% — flat within spread from 10% onwards. It also sits **above** the
full-atlas figure at 20% and 30% (0.353 against 0.306, 0.293 against 0.207), which is
survivorship: the only ORFs still placing on a foreign family at that distance are the
conserved ones, and they score well per position. A column that rises as the sequence gets
more divergent is not a distance.

## The answer

**No.** Neither the placement share nor `family_bits_per_pos` is calibrated as a distance to
sequence the query is not a member of. What is calibrated is recognition of the query's own
family — monotone, well separated, and useless for the deliverable, because in production the
family is either in the atlas (in which case the contig is identified and leaves the pile) or
it is not (in which case this is the held-out curve: ≤ 18%, blind between 5% and 10%, and
confounded by ORF fragmentation).

So the graded column's open question closes as a negative rather than as a threshold.
`results/family_sort/`'s graded column should be read as *how well this ORF matches the family
it matched*, which is what it is, and not as a distance; and a placement share quoted against
a divergence should carry the ORF-survival ratio of the arm it came from, because that ratio
doubles in the band the share is most often quoted in.

## Bounds, stated

- **Simulated divergence is not evolution.** `spike_holdout.mutate` applies uniform
  substitutions; real divergence is codon-biased, indel-bearing and unequal across genes, all
  of which run in the direction of *more* recognition at the same nucleotide distance.
  Realised protein identity is measured on reference coordinates with a local codon table and
  reported per rung rather than assumed, so the x-axis is the measured one.
- **Thirteen genomes, pooled per seed.** Each cell pools all 13 genomes' ORFs, so a cell is a
  seed and not a genome; per-genome rows are in `ladder_s1.tsv` for anyone who wants the
  breakdown. λ contributes 78 of the 182 own families and therefore dominates the pooled
  share.
- **Held out at scoring time, not by rebuilding the atlas.** Equivalent at the gathering
  cutoff and not at E < 1e-3, which is why no held-out E-value column is reported.
- **Five seeds give an honest range and a useless variance**, so every figure above is a
  median with its observed min–max, and no standard deviation is computed.
