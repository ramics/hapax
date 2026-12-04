# The structural profile on the pile the length floor used to hide: 95 of 332 genes

**Pointed at the longest genes and the recurring groups of the 8,130 contigs with no family
call, a calibrated 3Di profile places 95 of 332 — 28.6% — with 0 of 196 length- and
composition-matched null ORFs reaching the same threshold. The largest recurring thing in
this library's unidentified pile, 176 genes on 175 separate contigs, is an outer-membrane
channel fold. Seven genes carry a polymerase fold and no database hit of any kind.**

One run, seed 1, **42 minutes on 4 CPU threads, $0** of the $20 authorised — 1,852 s of
ProstT5 at 12.76 ms per residue over 145,201 residues, 668 s of pyhmmer over 1,245
superfamilies. `experiments/structure_sort.py` at `script_sha256 0990937d55867e7c`, foldseek
`427df8a6`. The whole parameter set, operating point, null census and bias statement is in
[`structure_sort_s1.json`](structure_sort_s1.json); the per-gene table, including the 237
genes nothing reached, is [`structure_calls_s1.tsv`](structure_calls_s1.tsv).

This is a search. It answers *is this already known* and its score ordering tracks database
proximity (SPEC §1.1). A gene placed here has been handed the **"like X"** half of "new AND
like X" and nothing at all about how new it is.

**One provenance note, stated rather than hidden.** The manifest's `git_sha` is `934eee1`,
a commit made four minutes after this run started. It touched `results/unknown_census/`,
`SPEC.md`, `results/README.md` and `results/PROVENANCE.md` and no code: `structure_sort.py`,
`token_profile.py`, `provenance.py` and `shuffle_control.py` are byte-identical across it,
which is what `script_sha256` and `modules_sha256` are in the manifest to show. The commit
should have waited for the run; the content hashes are the pin, and they are clean.

## What it was pointed at, and why not everything

The pile's whole residue is **5,518 genes, about 1.1 M residues** — most of a day of
translation. `experiments/structure_candidates.py` selects by a rule fixed before the run
(`results/unknown_census/structure_candidates_s1.json`):

| | genes |
|---|---|
| the pile's genes over 60 residues | 5,518 |
| every gene of 251 residues or more | 356 |
| the longest gene of each of the 70 recurring protein groups with ≥5 members | 70 (34 already long) |
| on a join-flagged contig, dropped | 0 |
| **selected** | **392** |
| of those, in this stage's own residue (neither family-sort arm fired) | **332** |

**The selection biases the share upward and is not an estimate of the residue's share.**
Both rules — length and recurrence — run the same way as the stage's own sensitivity, which
is why the denominator quoted everywhere below is the 332 and never the 5,518.

```sh
python3 -I experiments/structure_candidates.py \
    --census results/unknown_census/unknown_census_s1.json \
    --orfs results/unknown_census/orfs_s1.tsv \
    --groups results/unknown_census/protein_groups_s1.tsv \
    --calls results/family_floor/family_calls_s1.tsv \
    --contigs results/prod_SRR34217566/sample_contigs.fa.gz --seed 1 \
    --out-calls work/structure_unknown/candidate_calls_s1.tsv \
    --out-contigs work/structure_unknown/candidate_contigs_s1.fa \
    --out results/unknown_census/structure_candidates_s1.json

python3 -I experiments/structure_sort.py --seed 1 \
    --calls work/structure_unknown/candidate_calls_s1.tsv \
    --contigs work/structure_unknown/candidate_contigs_s1.fa \
    --scop-tokens <cognate>/data/derived/scop_3di_observed.json \
    --scop-sccs <cognate>/data/raw/scop/astral40.fa \
    --prostt5 data/prostt5/model --foldseek <foldseek>/bin/foldseek \
    --threshold 94.85364532470705 \
    --threshold-from "ramics/cognate runs/deep_families/report_sprof_nofilt, fpr=1e-3" \
    --threads 4 --work work/structure_unknown/run_s1 \
    --table results/structure_unknown/structure_calls_s1.tsv \
    --out results/structure_unknown/structure_sort_s1.json
```

The SCOPe token corpus is rebuilt in eleven seconds by cognate's `scripts/scop_tokens.py`
from ASTRAL-40 and SCOPe's own pdbstyle coordinates; neither is committed here (`data/` is
gitignored) and both hosts answered this container on 2026-12-03.

## The result

| | genes | share |
|---|---|---|
| asked | 332 | |
| **placed in a superfamily** | **95** | **28.6%** |
| still unplaced | 237 | 71.4% |
| **null ORFs placed** | **0 of 196** | **0.00%** |

34 superfamilies over all six SCOPe classes (32 all-beta, 25 alpha/beta, 24 membrane and
cell-surface, 7 multi-domain, 6 alpha+beta, 1 all-alpha), so this is not one sticky profile.

**The imported operating point holds here too, and its margin reproduces.** The threshold is
cognate's matched 1e-3 false-positive-rate threshold for this exact arm, 94.85 bits, and it
is not chosen here — there is no labelled negative among these genes to choose one from. The
null is `shuffle_control.dinuc_shuffle` through `shuffle_arm`, imported, over the **contigs**,
so the ORF caller and ProstT5 are both inside the control: 322 of 322 contigs shuffled, 0
refused, 196 ORFs called at the same 60-residue floor, **0 at or above the threshold, loudest
64.96 bits, a 1.46x margin**. `results/structure_sort/` measured 64.39 bits and 1.47x on a
different population of genes from the same library. Two independent populations landing on
the same margin is the strongest thing said about this threshold so far — and 1.46x is still
a third of the headroom a token-space null implied, so a looser threshold would not have it.

## What the pile's recurring groups turn out to be

This is the part the count does not say. `results/unknown_census/` found 415 recurring
protein groups in the pile; 70 of them have five or more members and 68 had a
representative in this stage's residue. **13 of those 68 representatives placed.**

| group | genes | contigs | superfamily | SCOPe name | bits |
|---|---|---|---|---|---|
| 1 | 176 | 175 | f.4.7 | Outer membrane carboxylate (Occ) channels | 230.3 |
| 3 | 74 | 74 | b.2.2 | Carbohydrate-binding domain | 271.2 |
| 4 | 68 | 68 | c.94.1 | Periplasmic binding protein-like II | 278.3 |
| 7 | 41 | 41 | c.1.2 | Ribulose-phosphate binding barrel | 107.2 |
| 8 | 40 | 40 | b.1.6 | Cadherin-like | 120.5 |
| 12 | 18 | 18 | f.4.3 | Porins | 164.2 |
| 14 | 17 | 17 | b.2.2 | Carbohydrate-binding domain | 332.0 |

**The thirteen groups whose representative placed hold 476 genes on 475 contigs between
them. That is an inference from the grouping, not 476 measurements**: one member of each
group was scored and the rest were not. The grouping it rests on is single-linkage phmmer
above a null-derived bar, which is the weakest link in the chain and is why the number is
stated this way.

Across all 95 placements the commonest folds are **porins (20), periplasmic binding
protein-like II (14), carbohydrate-binding domains (10)** and then DNA/RNA polymerases (7).
Read plainly: the recognisable structural content of this library's unidentified pile is
largely **bacterial outer-membrane and transport machinery** — the surface of the organisms
in the water, which is also the most divergent part of them and the last part a sequence
search places. That is a finding about what the residue of a wastewater assembly is, and it
is not what anyone looking for a virus would have guessed the pile was full of.

## The seven polymerase-fold genes

The one block with a direct bearing on SPEC's goal. Seven genes place in **e.8.1, DNA/RNA
polymerases**, at 146–381 bits, and **not one of them has a Pfam family or a named relative
at any threshold, calibrated or raw**:

| contig | nt | coverage | gene aa | bits | recurring group |
|---|---|---|---|---|---|
| NODE_24136 | 1,465 | 9 | 487 | 380.7 | 4 genes |
| NODE_15864 | 5,337 | 11 | 1,294 | 310.4 | — |
| NODE_40287 | 848 | 3 | 282 | 230.1 | — |
| NODE_5436 | 1,980 | 10 | 660 | 209.6 | — |
| NODE_36109 | 4,718 | 5 | 1,572 | 199.1 | 19 genes |
| NODE_40858 | 984 | 10 | 280 | 180.1 | — |
| NODE_41949 | 908 | 4 | 302 | 146.0 | 19 genes |

**What this is allowed to mean, and what it is not.** A polymerase fold is carried by
cellular replicative polymerases, phage and viral polymerases and reverse transcriptases
alike, so "e.8.1" is a fold and not a taxon: nothing here says viral, and the stage has no
instrument that could. What it does say is that these are long genes, at ordinary assembly
depth, which the cascade's indexes could not name at all and whose shape is a polymerase —
the "like X" half of SPEC's combined signal, with the distance half still missing, and
`results/divergence_calibration/` has already established that no placement score may be
read as that distance (SPEC §11.18). Two of them sit in one 19-gene recurring group, which
is the only property here that points at an abundance rather than a single molecule.

## The bias that shapes every count above

**Length.** A bit score grows with alignable length, so a fixed bit threshold is a length
filter:

| gene length | asked | placed | share |
|---|---|---|---|
| ≤150 aa | 14 | 0 | 0.0% |
| 151–250 | 22 | 3 | 13.6% |
| 251–400 | 208 | 59 | 28.4% |
| >400 | 88 | 33 | 37.5% |

The direction is up with length, as in `results/structure_sort/` (1.4% to 40.0%). The
control that makes this a *sensitivity* gradient rather than a false-positive gradient is
that the null is matched per contig — a contig's shuffle has its own length and
dinucleotide composition, and the loudest ORF out of 196 of them reads 64.96 bits. **Short
genes are being missed, not long ones invented.** And the pile is short: 4,132 of its 5,518
genes are at or under 150 residues, which this stage cannot reach at this threshold and
which no arm in the cascade now can.

**The translator.** ProstT5 writes every query token from sequence and agrees with observed
3Di at 0.64 per residue on bacterial PDB chains and **0.47 on viral ones** (cognate
`notes/deep_families.md` §9f, length-matched, release date measured to be worth nothing).
Every token here is predicted, so the viral end of this result is bounded by that and the
stage cannot say by how much.

## What is left, on the whole assembly

| | contigs | of 45,180 |
|---|---|---|
| assembled | 45,180 | |
| identified by the cascade's own indexes | 33,689 | 74.57% |
| not identified | 11,491 | 25.43% |
| ↳ with a calibrated family call (`results/family_floor/`) | 3,361 | |
| ↳ no family call, this thread's pile | **8,130** | 17.99% |
| ↳↳ carrying no gene over 60 residues | 2,802 | |
| ↳↳ carrying a gene, not asked here (short, or not recurring) | 5,006 | |
| ↳↳ asked (380 selected, 322 of them in this stage's residue) | 322 | |
| ↳↳↳ **given a fold here** | **95** | |
| ↳↳↳ asked and nothing resembles them | 227 | |

So the honest summary is three numbers. **95 genes got a fold.** **About 4,200 contigs have
no gene that beats its own length band's noise control** and "too short to say" is their
label. **And the 5,006 contigs in the middle — a real gene, no name, not long enough and not
recurrent enough to have been asked — are now the largest unexamined block in this tool**,
where before this thread the largest was the 11,015 under a length floor.

## Bounds, stated

* **No independent label exists for any of these genes**, so this is a count at an operating
  point and not an accuracy. A gene placed in `f.4.7` resembles that superfamily's profile;
  nothing here says it is a member of it.
* **The library is SCOPe ASTRAL-40, 1,245 superfamilies with at least two members.** "Places
  in no superfamily" always means "none in this library".
* **The 0 of 196 is a census, not an empty search** — every null ORF was scored and the
  loudest is reported. It is also a small null, and a rate of zero on 196 draws bounds the
  false-positive rate at roughly 1.5%, not at zero.
* **One seed**, driving the shuffle and the superfamily member cap. The search is
  deterministic given library and queries.
* **The 476 genes on 475 contigs is an inference from a single-linkage grouping**, as §
  "recurring groups" says. Scoring every member is 5,042 more genes of translation and is
  the experiment that would replace the inference with a measurement.
