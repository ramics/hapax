# Resemblance families among the contigs that could not be identified

**The pile is not unidentifiable. 81.74% of the genes in it land in a curated protein
family at Pfam's own gathering cutoff, and 3 of 2,722 carry a viral structural role.**

One run, `prod_SRR34217566/run_s1`, seed 1, 28.8 minutes on 4 CPU threads, $0.
`experiments/family_sort.py` at `script_sha256 aeafae083c4a09df`, `code_sha256
0216bcaea417bf9d`, git `5c0b654`, `tree_dirty: false`. Every parameter, operating point,
arm, control and bias statement is in [`family_sort_s1.json`](family_sort_s1.json), which
is the run manifest as well as the result; the complete per-gene table is
[`family_calls_s1.tsv`](family_calls_s1.tsv), one row per gene asked, including the ones
nothing reached. The JSON's own `orfs` list is trimmed to 600 rows for the page — the table
is the census.

## What was asked

"Unidentified" is one word over four findings, and the stage exists to say which each
contig is: a named relative at real distance, a curated family with no relative, a thing
that resembles only other contigs out of this water, and a thing that resembles nothing
measured.

Neither arm scores novelty. Both are searches, and a search can only answer whether
something is already known (SPEC §1.1).

## Coverage, and the bound on all of it

| | |
|---|---|
| contigs in the assembly | 45,180 |
| named unidentified by the run | 24,442 |
| **scored here (≥1,000 nt)** | **1,597** |
| contigs with a gene ≥60 aa | 1,521 |
| genes asked | 2,722 |

**This covers 1,597 of 24,442 unidentified contigs — 6.5% by count.** The other 22,845 are
under the 1,000 nt floor. Nothing here says what is on them, and the floor is a parameter,
not a property of the water: it is in `parameters.min_contig_nt` and can be lowered at the
cost of calling genes on fragments too short to place.

## The two arms, each at its operating point

| arm | reached | at | shuffled null | non-viral arm |
|---|---|---|---|---|
| pairwise, RefSeq viral proteins (722,823 seqs) | **7.71%** (210/2,722) | E<1e-3 | **0.28%** (3/1,055) | 18.18% |
| profile, Pfam-A (53,275 models) | **81.74%** (2,225/2,722) | gathering cutoff | **0.00%** (0/1,055) | 90.91% |
| profile, same models | 86.63% (2,358/2,722) | E<1e-3 | **3.32%** (35/1,055) | 100.00% |

**The operating point decides whether the number is readable.** The E-value floor buys 4.9
points over the gathering cutoff and costs the null: 0.00% becomes 3.32%. Every placement
in this report is read at the gathering cutoff for that reason, and both points are
recorded for every count. `report_at: gathering`.

**The profile rescues 81.49% of what pairwise misses** (2,047 of 2,512) — which replicates,
on real contigs, the 83.5% cognate measured on each ORF's nearest *published relative*
(`cognate: notes/viral_families.md`). That number was an upper bound built on surrogates;
it survived contact with the sequences themselves.

**The pairwise arm's identities must not be read as relatives.** Median identity over the
whole query is 12.3% (min 2.6, max 42.6), and the shuffled arm's three pairwise hits sit at
13.1–16.7%. Only 67 of 210 clear the null's maximum, 49 clear 20%, 11 clear 30%, and 1
clears 40%. The arm that reached half of cognate's surrogate ORFs reaches 7.71% of the real
genes, and that difference is the measured price of the surrogate.

Identity is reported twice per gene — over the aligned span and over the whole query —
because local alignment over one conserved motif reads 100% on the span and says nothing
about the protein.

## What the pile actually is

**953 distinct families.** The largest single block is **435 genes (16.0%) in 45
ribosomal-protein families**; `Ribosomal_L16` alone takes 22. Then ATP synthase, 4Fe-4S
binding, carboxypeptidase-regulatory domains. This is cellular genome fragment that the
cascade's own databases did not name, not a reservoir of unrecognisable sequence.

**3 genes of 2,722 (0.11%) carry a viral structural role**, by the committed vocabulary in
`experiments/virus_vocabulary.json` rather than by reading family names. A regex over family
descriptions returns 48 families, and is wrong: `Choline_bind_1`, `Myosin_tail_1` and
`Por_Secre_tail` are not viral. The vocabulary is the number because it is attributable and
wrong in one place.

## The 465 genes nothing reached

17.08% of the genes asked are unplaced by both arms. 41 mutual-resemblance groups cover 124
of them; the largest holds 12, which is 9.7% of the grouped genes, so single linkage has not
chained the pile into one component. **The same grouping over the shuffled arm returns 0
groups from 1,052 genes**, so it is not grouping length and composition. 182 mutual pairs
from 365 directed ones: half of what pointed somewhere did not point back.

## Controls, and what each can say

- **Shuffled** (dinucleotide, from `experiments/shuffle_control.py`, imported): 1,597 of
  1,597 contigs shuffled, 0 refused by the walk, 0 identical. Says what the whole path —
  ORF caller included — reads on sequence carrying no information. 0.00% at gathering,
  3.32% at E<1e-3, 0.28% pairwise.
- **Non-viral** (E. coli): says what the path reads on real sequence for the wrong reason,
  which no shuffle can say. The calibrated quantity is the **viral-role** share, not
  placement: Pfam is a cellular resource, so a bacterial helicase call there is correct.
  90.91% placed, **0.00% viral role**, so the viral-role channel is not firing on cellular
  protein. **This arm is one contig and 11 genes** — the right direction, a weak null in
  size, and the first thing to widen.

## Bias, stated because a null cannot state it

- **Profile placement is biased up** on real non-cellular-free sequence, because Pfam is
  overwhelmingly cellular. Removed by the non-viral arm's viral-role share, not by the
  shuffle.
- **Pairwise identity is biased up** by local alignment. Removed by reporting identity over
  the whole query beside the aligned span.
- **"Hits no family" means "no family in this atlas."** `Pfam-A.hmm`, `sha256_16
  4f86f23f7d673cf6`, 53,275 models, HMMER3/f 3.3 — in the manifest so a second run can be
  compared with this one.

## What this does not say

- Nothing about the 22,845 unidentified contigs under 1,000 nt.
- Nothing about accuracy. The 0.978 and 0.994 figures cognate measured for these two arms
  were measured elsewhere, on reviewed proteins with every hit ≥30% identity discarded, and
  are not re-measured here. There is no independent label for these contigs to check a call
  against, and scoring a Pfam call against a Pfam label would be the model agreeing with
  itself.
- Nothing about novelty, in either direction.
- One seed. The seed drives the shuffled arm only; both search arms are deterministic given
  the atlas, the reference set and the ORF caller.
