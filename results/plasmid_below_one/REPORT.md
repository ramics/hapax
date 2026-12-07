# Below 1% on the plasmid arm: reachable, three ways, and all three priced

Declared in [`experiments/plasmid_below_one.json`](../../experiments/plasmid_below_one.json)
before anything was staged. Every invocation is in
[`experiments/plasmid_below_one_run.sh`](../../experiments/plasmid_below_one_run.sh).
All numbers are generated into [`TABLES.md`](TABLES.md) from
[`plasmid_below_one_s1.json`](plasmid_below_one_s1.json) by
[`experiments/plasmid_below_one_tables.py`](../../experiments/plasmid_below_one_tables.py);
none is typed. Seed 1, CPU only, $0, one 4-vCPU 15 GB
container, about three hours end to end.

**The ask, in Imo's words: "i think we really need to get below 1% here without sacrificing
our AUROC."**

## The answer in six lines

Below 1% is reachable. It is reachable three different ways, and the cheapest of them keeps
**17.0% of 400 real dsDNA phage fragment calls where the shipped cascade keeps 59.0%**. The
gap to geNomad is **not** an artefact of where the two tools sit on one curve — geNomad's
curve is above ours at every false-call rate on this pair, 0.940 against 0.749 by AUROC —
so the premise of the target survives, and nothing measured here closes it. The single most
useful thing this run returns is a closed door: with geNomad's **own** curated per-marker
specificity as an oracle, the best per-gene plasmid-evidence rule reaches **7.14%**, not 1%,
so a better plasmid annotation is not the route. And the price of the one route that needs
no new machinery — a score floor — is **40.2% retention of the 152-genome divergent panel
against the shipped cascade's 88.8%**, which is the population this tool exists for.

## 1. The baseline was under-served, and serving it changes the question

Three runs have priced rules on this arm (`results/plasmid_calls/`,
`results/plasmid_ambiguity/`, `results/mobile_gene_gate/`) and every one reported a
**point**: a rate before, a rate after, a cost in phage calls. A point cannot answer a
question about AUROC, because the shipped cascade already has a free parameter that reaches
1% on its own. So this run computes the curve first and scores everything else against it.
That ordering is [[cognate-serve-the-baseline]] applied here, and it immediately pays:

| score | AUROC vs plasmid | at <1% plasmid | dsDNA phage recall there |
|---|---:|---:|---:|
| `R1_bits`, the winning HSP's bitscore | 0.7474 | 0.90% | 7.25% |
| `R2_pident` | 0.7388 | 0.90% | 5.50% |
| `R3_bits_per_aligned_residue` | 0.7385 | 0.90% | 4.50% |
| `R4_contest_margin`, the region contest's own margin | **0.7488** | 0.90% | **9.00%** |

The shipped point is 10.75% of 995 plasmid fragments (7.52% of the 731 adjudicable ones) at
59.0% recall. **So "below 1%" costs 50 points of dsDNA phage fragment recall by threshold
alone**, and the clean-tier rate at that cut is 0.00%: every plasmid fragment still called
at 341 bits sits on a record `results/plasmid_ambiguity/` had already tiered as likely-viral
or ambiguous.

P5 predicted that the contest margin would be the better score, because a bare bitscore
confounds evidence strength with alignment length. It is the best of the four and it is the
only one that keeps the RNA arm at 100% at the 1% cut — but +0.0014 of AUROC is inside its
own bootstrap range (0.7232–0.7767), so the prediction is **directionally right and not
established**. Reported as a direction, not a result.

## 2. The number nobody had measured, and it kills my own kill condition

geNomad's 0.6% and VirSorter2's 11.6% were measured on the plasmid fragments **only**.
Neither tool had ever been run on `nonrefseq_dsDNAphage_b1500`, so the 23×-worse comparison
this project quotes at itself had never been at a matched recall. Both reproduce, which is
what makes the new column readable:

| tool | plasmid fragments | dsDNA phage fragments | published here before |
|---|---:|---:|---|
| geNomad, reduced markers (its published setting) | **0.60%** (6 of 995) | **17.25%** | 0.6%, recall unmeasured |
| geNomad, full 227,897 markers | 0.90% | 21.75% | — |
| VirSorter2 2.2.2, all five groups | **11.56%** (115 of 995) | 58.00% | 11.6% |
| hapax, shipped cascade | 10.75% | 59.00% | 13.77% / 10.75% |

**K1 was declared to fire if geNomad's recall at its own 0.6% were at or below ours at a
matched 0.6%. It does not fire.** Ours at 0.6% is 3.75%; geNomad's is 17.25%, and its whole
curve sits above ours:

| plasmid rate | hapax `R4` | geNomad reduced | geNomad full | VirSorter2 |
|---|---:|---:|---:|---:|
| 0.6% | 3.75% | 38.00% | 26.50% | — |
| 1.0% | 9.00% | 43.25% | 35.00% | — |
| 5.0% | 38.50% | 66.75% | 72.75% | 24.50% |
| 10.75% | 58.25% | 79.00% | 85.00% | 58.00% |
| highest reached at any threshold | **59.00%** | 99.75% | 99.75% | 58.00% |

So P1 is half right. Its first clause holds — geNomad's recall on 1,500 nt fragments is
17–22%, far below its 86.4% on whole genomes and below the 40% the declaration guessed. Its
second clause, that the 0.6% is therefore a strict operating point rather than a better
curve, is **wrong**, and that is the finding: the discrimination gap on this pair is real.

VirSorter2 lands almost exactly on hapax's shipped point — 11.56% against 10.75% for 58.0%
against 59.0% — which is the first time the two tools have been placed at a matched
operating point on this arm. Its AUROC of 0.743 is a **lower bound**: its score table is its
call table, so its curve does not exist below its own preset (the limit SPEC §12.18 records
for its scored set).

### SPEC §12.13 said these tools' decision rules cannot be ablated from outside. For geNomad they can

`marker-classification` and `nn-classification` each write their own table, so the
gene-level marker aggregation and the nucleotide neural network have separate curves and
the shipped score is a blend:

| geNomad component | AUROC | at <1% recall |
|---|---:|---:|
| marker aggregation alone, full markers | 0.9115 | 32.75% |
| neural network alone | 0.8456 | 19.75% |
| both, as shipped | 0.9398 | 35.00% |

Marker aggregation carries most of it, but **both halves individually beat hapax's 0.749**.
That matters for what to do next: the advantage is not one mechanism we could copy, and the
half that is a composition model is the half this repo has ruled out for itself five times
(SPEC §11.3).

## 3. Our ceiling is 65% and it is the single-hit rule

The protein tier finds any viral HSP at the operating bitscore on **260 of 400** phage
fragments. The cascade only removes calls, so no threshold, rule or classifier can lift this
arm above 65%, and the shipped cascade is already at 59%. geNomad reaches 99.75% because it
can call a fragment with no recognisable gene.

That is `results/rna_margin/`'s mechanism arriving from the specificity side. hapax's
advantage is on queries offering one piece of alignable protein; its disadvantage is on
queries offering none, and a 1,500 nt plasmid fragment and a 1,500 nt phage fragment are
both in that regime. **The production unit is the same regime**: the discriminating library's
named background has a median contig length of 450 nt and 96.2% of it is under 1,500 nt.

## 4. The oracle: a better plasmid annotation is not the route

Arm O is arm G's declared aggregation grid with geNomad's own per-marker specificity
(SPM_C/P/V over 227,897 markers) in place of a Pfam-name proxy. It is an **upper bound** on
any per-gene plasmid-evidence rule and it is declared unshippable, because it would make
hapax's specificity a function of the tool it is benchmarked against.

| rule | plasmid after | clean tier | phage fragment calls lost | whole-genome calls lost |
|---|---:|---:|---:|---:|
| `any_plasmid_gene` | 7.14% | 4.10% | 3 of 236 | **20 of 910** |
| `plasmid_genes_outnumber_viral` | 7.54% | 4.38% | 1 of 236 | 0 of 910 |
| `plasmid_score_sum_exceeds_viral` | 7.34% | 4.24% | 2 of 236 | 0 of 910 |
| `a_plasmid_hallmark` | 10.15% | 6.84% | 0 of 236 | 0 of 910 |

**P4 holds: the oracle does not reach 1%.** A perfect per-gene plasmid annotation takes the
rate from 10.75% to 7.14%, which is the same exchange rate every rule on this arm has
bought at for three runs. The reason is in the oracle's own census: on hapax's 107 plasmid
false calls the commonest resolved marker class is **`VP`, shared virus-plasmid, 83 of 166
resolved genes**, against 23 genuinely plasmid-specific `PP`. On the phage calls `VP`
appears 152 times. The class that would discriminate is there and is small; the class that
dominates is shared by construction. That is `results/plasmid_calls/`'s diagnosis one level
up: it said no *index* can tell a plasmid's transposase from a phage's, and this says no
per-gene *annotation* can either, including the best one that exists.

**Arm G is therefore foreclosed, by the conditional declared before the run.** The
declaration says arm O gates it: if the oracle cannot reach 1% above the reference curve,
the Pfam-name channel cannot either. It also cannot reach further — `results/mobile_gene_gate/`
already measured that a profile reaches 1 call a RefSeq description misses and misses 11 it
catches.

The whole-genome column is why C7 is not optional. `any_plasmid_gene` costs 3 of 236 phage
fragment calls and **20 of 910 whole genomes** — a cost that is invisible at 1,500 nt, the
same shape (smaller) as the dominance rule that `results/plasmid_calls/` killed for deleting
227 of 911.

## 5. What does lift the corner: the per-call evidence, re-ranked

Arm S is a logistic regression over the evidence the cascade already has in hand — the four
scores, aligned length, log E-value, surviving regions and distinct subjects, the presence of
a cellular rival, the subject span — trained plasmid-against-phage with **whole source
records held out** by `GroupKFold`.

| pass | AUROC | at <1% recall | at <0.6% recall |
|---|---:|---:|---:|
| all features | 0.7556 | 18.75% | 6.00% |
| every name-derived feature dropped | 0.7544 | **17.00%** | 14.75% |
| the reference curve, `R4` | 0.7488 | 9.00% | 3.75% |

**K2 was declared to fire if no arm reached 1% at a recall above the reference curve. It
does not fire either.** Arm S roughly doubles the recall at the 1% operating point while its
AUROC moves +0.007, inside its bootstrap range. Both statements are true and they are not in
tension: AUROC is an average over the whole plane and the 1% corner is a sliver of it. **So
P2 is wrong**, and the useful form of the result is that the per-call feature space holds
discrimination the rules were leaving on the table — about half of it recoverable without
any new data, and still less than half of geNomad's.

Three things keep this from being a proposal. It is a trained model in a repository whose
whole design is rules with stated operating points. Its 0.6% column is unstable — 6.00%
with the name features and 14.75% without, two thresholds landing either side of a cluster
of nine negatives. And **K3 is unevaluated**: nothing here measures what it costs on
`results/distant_range/` at `id35` and `id25`, which is exactly where SPEC §12.16 held the
mobile-gene gate for a full run before it shipped. The degeneracy census K4 passes — per-fold
predicted probabilities span 0.55 to 0.76, so this is not the near-constant model
[[cognate-degenerate-model-trap]] records.

## 6. The price of the threshold route, where this project operates

A plasmid rate without the retention beside it is unreadable. `results/rna_margin/` already
walked the bare best-hit rule up a bitscore grid against the 152-genome divergent panel, so
this is a committed number read programmatically rather than a new run:

| operating point | bitscore | divergent panel retained | DNA | RNA |
|---|---:|---:|---:|---:|
| `R1_bits` at <1% plasmid | 399 | **40.2%** | 30.9% | 50.1% |
| `R1_bits` at <0.6% plasmid | 500 | 32.2% | 23.1% | 41.9% |
| the shipped cascade, for comparison | — | **88.8%** | — | — |

It is an **upper bound** on what the floor costs the cascade, because the cascade is
strictly stricter than the bare rule, so the real cost is at least this bad.

**And a correction to this run's own first reading.** On the `nonrefseq_RNA` arm a 1% cut
leaves RNA at 98–100%, which reads as "RNA is untouched". That arm is 88.8% near-exact leak
and every record is full length. On the divergent panel the same floor costs **42 points of
RNA retention**. The honest statement is that a score floor is cheap for RNA *that the index
already holds nearly exactly* and expensive for the divergent RNA this tool is for.

## 7. What this does not establish

* **No distance arm for arm S or for the oracle.** K3 is unevaluated for both, and the
  threshold route is priced only through a committed grid for a *different rule* (the bare
  tier) on the same panel.
* **The positive sets are leaky, and it flatters us.** 7.00% of the phage fragments and
  88.77% of the RNA records have a ≥95%-identity protein in the r222 index; the set is
  declared `measured_leaky_for_hapax` and `leaky_for_virsorter2`. hapax loses the dsDNA
  comparison while leaking on it, which makes that comparison stronger rather than weaker;
  the RNA arm is not usable for anything but its own operating point.
* **geNomad is flattered the other way**: its markers and network are fixed artefacts that
  cannot be date-shifted here, so it may have seen these 2020-deposited contigs.
  `experiments/public_benchmarks.json` declares that asymmetry and it cannot be removed.
* **One seed.** Every arm here is deterministic given the committed call sets except arm S's
  fold assignment and the bootstrap; neither is a five-seed quantity, and the spread this
  repo would want on a headline is not claimed.
* **VirSorter2's `at <1%` row is not a threshold.** It writes `max_score = nan` for 3 of 115
  rows on the plasmid arm and 45 of 232 on the phage arm. Those are scored at +inf here
  because the tool wrote them into the table it calls from, so the row reads 11.25% recall
  at 0.30% — which is the unscored rows themselves. VirSorter2 cannot be placed below 1% on
  this unit. Before this was caught, `bisect` over a list containing a NaN produced that
  11.25% as an apparent headline that VirSorter2 beats hapax in the low-false-call corner.

## 8. Controls, and the one that failed

* hapax reads **0.00%** on all three shuffled arms; geNomad full markers reads **0 of 995**
  and **0 of 399** on the two shuffled arms it was given.
* The cascade reproduces fragment by fragment before anything new is computed:
  995/377/188/137/107 and 400/260/245/238/236, asserted by `--expect`, plus 910 of 934 whole
  genomes.
* Both denominators on every rate: 995 as labelled and the 731 adjudicable.
* The fixed-total random null of `results/mobile_gene_gate/`, imported: 0 of 2,000 draws at
  or below the measured phage cost for seven of the eight oracle rules — **and 167 of 2,000
  for `a_plasmid_hallmark_excluding_the_called_gene`**, which removes 2 calls and is
  therefore indistinguishable from a random cut of its own size. That arm is reported as a
  null result rather than as a free removal, and it is what the control existing for.
* C4, the positive census, is why arm O means anything: the gene table carries **no**
  per-class score, only a marker name and two hallmark flags. Reading `pscore` off a raw row
  would have scored every gene zero, refused nothing on all eight rules, and produced a
  clean inert ceiling. `aggregation_grid` now refuses a gene list that has not been through
  the marker lookup, and the census counts genes whose marker **resolved** (166 of 325 on the
  plasmid calls, 535 of 812 on the phage calls).

## 9. The decision, laid out rather than taken

Nothing here is wired. The three routes to below 1%, with what each costs:

1. **A score floor on the shipped cascade.** No new code, no new data. 0.90% plasmid at 9.0%
   dsDNA phage fragment recall, and about 40% retention of the divergent panel against 88.8%.
   Not recommended: it spends the thing the tool is for.
2. **A per-gene plasmid-evidence rule.** Closed by arm O: the ceiling is 7.14%, and arm G's
   Pfam channel is foreclosed by the declared conditional.
3. **A trained re-ranking of the per-call evidence.** 1% plasmid at 17.0% recall, held-out
   by source record, not degenerate, and with its distance cost unmeasured. If the target is
   a decision rather than a measurement, this is the only arm worth another run, and that
   run is `results/distant_range/` at `id35` and `id25` — the same measurement SPEC §12.16
   held the mobile-gene gate behind.

The fourth option is to leave the operating point where it is and report both numbers with
their denominators, which is what the shipped report already does.
