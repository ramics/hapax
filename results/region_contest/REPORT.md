# Which index explains the region — cutting the false-call rate 11x at no measured sensitivity cost

**Run:** [`experiments/region_contest.py`](../../experiments/region_contest.py), rule and grid
pre-declared in [`experiments/region_contest.json`](../../experiments/region_contest.json).
Predecessor: [`results/bench_matched/`](../bench_matched/REPORT.md), which measured the problem
and established that no global threshold solves it.

## The problem, and why the obvious fix was already ruled out

`results/bench_matched/` measured the protein tier's viral route firing on **1,235 of 7,046**
real contigs Kraken2 placed outside Viruses — **17.53%**, against geNomad's 0.16% — and
measured that **no point on a declared 6 × 10 bitscore-by-coverage grid reaches any
competitor's rate on that arm**. Tightening coverage costs ladder retention far faster than it
buys specificity: r40 falls from 91.7% to 28.3% to buy two points. The reason is that a
distant real virus and a shared protein domain sit at the same identity — the calls' own
identity quartiles are 32.9 / 40.2 / 50.0.

So the question was what distinguishes them, and the census answers it:

| of the 1,235 calls on real Kraken2-named background | contigs | |
|---|---:|---:|
| **a CELLULAR protein explains the same region of the same contig better** | **1,142** | **92.5%** |
| the viral hit wins its own region | 55 | 4.5% |
| no cellular hit over the region at all | 38 | 3.1% |

Median bitscore margin where both hit: **−109.3** against the viral hit. Not marginal, and not
a threshold being too low. It is a question the run never asked, whose answer was already
sitting in its own evidence table: **the discriminating quantity is not how good the viral hit
is, it is whether anything else is better.**

## The rule

> A viral call is reported for a contig region only where the best viral HSP over that region
> has a strictly higher bitscore than the best **cellular** HSP overlapping at least `overlap`
> of it, by at least `margin` bits. Where no cellular HSP overlaps, the viral hit stands.

The rule, the 12-point grid, the production point, **the ways the rule could be wrong** and the
list of things that had to be measured before it could be reported are all in
`experiments/region_contest.json`, written before the panel or the ladder had been measured
under the rule at all. The module reads that file and raises rather than carrying a default:
a rule whose operating point is chosen after the result is not a rule. The manifest carries
the file's own `sha256`, so "pre-declared" is checkable rather than asserted.

### The cellular comparator has to be the controlled index, and that is the whole result

Swiss-Prot as shipped is **3.14% viral by entry** — 18,111 of 576,073 — and on the twelve
known viral genomes of the ladder **5,982 of 5,982 of its significant rows hit one of those
entries**. Comparing against it is therefore virus-against-virus on precisely the material the
rule must not reject, and whichever index happened to hold the nearer relative decides. The
comparator is `sprot_nonviral`, the same file with those entries dropped, and
`region_contest.py` **refuses a comparator declared `viral`** at preflight.

This is not a technicality. It is the difference between a rule that works and a rule that
would have been abandoned — see the control arm below.

## What it does

| arm | asked | viral calls before | after | rate before | rate after |
|---|---:|---:|---:|---:|---:|
| `background_taxonomic`, real Kraken2-named contigs | 7,046 | 1,235 | **110** | 17.53% | **1.56%** |
| `background_rrna`, real ribosomal contigs | 10,906 | 27 | **8** | 0.25% | **0.07%** |
| the production assembly | 45,180 | 5,795 | **1,133** | 12.83% | **2.51%** |

An **11.2-fold** reduction on the arm that matters.

*(5,795, not the 5,804 `results/viral_calls/` reports. This experiment applies one E < 1e-5
significance floor to both sides of the contest, because a floor applied to one index and not
the other is a bias statement dressed as a comparison; nine calls sat above the bitscore floor
and below that. The difference is stated rather than reconciled away.)*

## What it costs: nothing measurable, at any rung, in either nucleic-acid type

| rung | in-index, all | in-index RNA | held-out index, all | held-out RNA |
|---|---|---|---|---|
| r00 | 100 → **100** | 100 → **100** | 100 → **100** | 100 → **100** |
| r05 | 100 → **100** | 100 → **100** | 93.3 → **93.3** | 91.1 → **91.1** |
| r10 | 100 → **100** | 100 → **100** | 96.7 → **96.7** | 95.6 → **95.6** |
| r20 | 100 → **100** | 100 → **100** | 93.3 → **93.3** | 91.1 → **91.1** |
| r30 | 100 → **100** | 100 → **100** | 90.0 → **90.0** | 86.7 → **86.7** |
| r40 | 91.7 → **91.7** | 88.9 → **88.9** | 75.0 → **75.0** | 68.9 → **68.9** |
| r50 | 25.0 → **25.0** | 17.8 → **17.8** | 13.3 → **13.3** | 11.1 → **11.1** |
| shuffled | 0 → **0** | 0 → **0** | 0 → **0** | 0 → **0** |

Not one sequence lost, at any rung, on either arm, in either type. The split by nucleic-acid
type is not decoration: `results/bench_matched/` established that the entire margin over the
published tools is an **RNA** margin, so a rule that kept the DNA genomes and lost the RNA ones
would have taken the whole result while leaving the aggregate looking survivable.

**And the known positive survives with its published numbers intact.** The withheld genome's
3,990 nt contig is kept, calling `YP_010771404.1` at 66.5% identity over 620 aa, bitscore 812,
span 6–1850 — reproducing `results/holdout_cascade/` exactly on a fresh container. Zero
cellular HSPs touch either holdout contig, so it is not close to being contested. If the rule
had rejected it, the rule was wrong whatever the background arms said; that was written into
the declaration before it was run.

## The control, which had to be able to fail — and does

A zero sensitivity cost with no arm capable of producing a non-zero one is not a measurement,
it is a dead code path. So the same rule runs with the comparator swapped for the uncontrolled
Swiss-Prot:

| comparator | `background_taxonomic` rate after | r20 RNA retention | r40 RNA retention |
|---|---:|---:|---:|
| `sprot_nonviral` — **the rule** | 1.56% | **100%** | 88.9% |
| `sprot` as shipped — **the control** | 1.45% | **42.2%** | 26.7% |

The contest machinery can reject a genuine virus, emphatically: the uncontrolled comparator
destroys **58 points of r20 RNA sensitivity**. It buys 0.11 points of specificity for that.
So the controlled arm's zero cost is a property of the comparator and not of a rule that never
fires — and the contamination control built for `results/bench_matched/`'s share field, which
looked like a tidy-up at the time, is what makes this rule possible at all. Without it this
measurement reads as a catastrophic sensitivity-for-specificity trade and gets abandoned.

The shuffled rung stays at 0% under every comparator and every grid point. A rule that raised
calls on shuffled sequence would be reading composition.

## The grid: the rule is insensitive to its own parameters, and the declared point is the worst one

| | margin 0 | 10 | 25 | 50 |
|---|---:|---:|---:|---:|
| overlap 0.25 | 1.55% | 1.26% | 1.12% | 1.02% |
| **overlap 0.50** | **1.56%** ← declared | 1.28% | 1.12% | 1.02% |
| overlap 0.75 | 1.62% | 1.33% | 1.21% | 1.14% |

Every one of the twelve points gives **identical** sensitivity — 100.0% / 91.1% / 68.9% at
r20 in-index, r20 held-out and r40 held-out — and the specificity spans 1.02% to 1.62%. A
result that does not move when its parameters move is not a tuned threshold.

The pre-declared production point is the **second-worst specificity of the twelve** — only
`overlap 0.75, margin 0` at 1.62% is worse — and it is the headline anyway. That is what
pre-declaration is for: **1.02% exists on this grid, costs nothing in sensitivity, and is not
claimed**, because the point was fixed before these twelve numbers existed.

*(An earlier draft of this paragraph said "the worst of the twelve". It is the second worst.
The test that pins the grid caught it, which is the argument for pinning the grid.)*

## What the pipeline actually ships, which is not quite what was measured

The measurement above searched with `--max-target-seqs 25`, because the contest wants the best
cellular HSP *over the region* and a one-subject search may have its single best subject
somewhere else on the contig. The cascade searches with `--max-target-seqs 1`, so the shipped
rule has one viral and one cellular HSP per contig to work with.

Measured, rather than assumed:

| | `background_taxonomic` after | `background_rrna` after |
|---|---:|---:|
| 25 subjects per index — as measured above | 1.56% | 0.07% |
| **one subject per index — what the cascade records** | **1.80%** | 0.05% |

So the shipped rule gets essentially all of it — 17.53% → **1.80%**, a 9.7-fold cut — from
**two new columns and no extra search**. DIAMOND already had `qstart` and `qend` in hand; the
cascade was computing coverage from them and discarding them. `viral_calls.py` now applies the
contest, importing its overlap and margin from the declaration rather than retyping them, and
the integration reproduces the 1.80% exactly from an evidence table shaped the way the cascade
writes one: 1,108 removed, 89 with no cellular hit over the region, 38 where the viral hit wins.

**And the already-committed evidence tables are unchanged, deliberately.** They predate those
columns, so nothing in them can be contested and every call stands — `results/viral_calls/`'s
5,804 still reproduces to the row. The census says *that* is why, because "nothing was
removed" and "the contest could not run" otherwise look identical. A row with no recorded span
standing is the right default here and the wrong one to leave silent.

## Where this leaves us against the published tools

On `background_taxonomic`, every rate over what the tool was **asked**:

| tool | false-call rate | contigs it scored | ladder r20 (RNA) |
|---|---:|---:|---:|
| geNomad 1.9 | **0.16%** | all 7,046, down to 200 nt | 50.0% (35.6%) |
| hapax, **after this rule** | 1.56% measured / **1.80% as shipped** | all 7,046 | **100% (100%)** |
| Jaeger 1.26.5, relaxed | 3.48% | 2,797 | 8.3% (0%) |
| VirSorter2 2.2.2 | 4.46% | 165 of 269, ≥1,500 nt only | 45.0% (31.1%) |
| Jaeger 1.26.5, defaults | 0.09% | 126 of 7,046 | 16.7% (0%) |

**hapax now beats Jaeger's relaxed setting and VirSorter2 on specificity outright**, 1.56%
against 3.48% and 4.46%, while keeping twelve and two times their r20 retention and infinitely
more of their RNA retention. Those were losses in `results/bench_matched/` and are wins now.

**It still loses to geNomad, by about ten-fold, and that stands.** 1.56% against 0.16%, with
geNomad scoring every contig down to 200 nt and no abstention to discount. The trade is now
legible rather than lopsided — geNomad is ~10× more specific, hapax keeps 2× as much of the
ladder overall and ~3× as much of the RNA — but it is a trade, not a dominance, and nothing
here makes it one. Jaeger at its defaults reads 0.09%, over the 126 contigs of 7,046 it is
willing to score.

## What is left, and the length control that decides how to read it

The rule removes regions a cellular protein explains better. It cannot say whether the **110**
survivors on `background_taxonomic` are genuine prophage-borne calls or residual error, and
both reports name that as open. A weak proxy is available from data already in hand: a contig
carrying significant cellular protein **outside** the called region is shaped like a host
contig with a viral island; one whose only protein content is the called region is not a host
contig at all.

| `background_taxonomic` survivors | n | prophage-shaped | cellular only in the region | no cellular protein anywhere |
|---|---:|---:|---:|---:|
| all | 110 | 24.5% | 50.0% | 25.5% |
| **≥1,500 nt** | 26 | **57.7%** | 26.9% | 15.4% |
| **<1,500 nt** | 84 | **14.3%** | 57.1% | 28.6% |

**The split is the result and the "all" row is a confound.** The survivors sit on a median
**634 nt** contig and 84 of the 110 are under 1,500 nt — on 634 nt there is not room for a host
gene *and* a viral island, so the proxy cannot fire for reasons of length rather than biology.
Read uncontrolled it says a quarter of what is left is prophage-shaped. Length-controlled it
says **the majority of survivors long enough to show it are** — 57.7% against 14.3%, a
four-fold difference tracking contig length. On the production assembly the same split reads
35.1% against 8.2% over 1,133 survivors.

So the residual 1.56–1.80% is not well described as the rule's error rate. On the contigs where
the question can be asked at all, most of what survives looks like viral protein sitting in a
host contig, which is what a prophage is — and `results/bench_matched/` already recorded that a
bacterial contig carrying a prophage genuinely contains viral protein. The uncontrolled figure
would have understated that four-fold, in the direction that flattered the rule's apparent
precision.

**It is a shape and not a prophage call.** Cellular protein elsewhere on the contig is equally
consistent with a prophage, with a chimaera, and with two genes of one organism of which the
viral index recognises one. n = 26 above the floor. Naming it needs an index of prophage
regions, which does not exist here, and `region_contest.py` **skips this census entirely
without `--arm-fasta`** rather than reporting the uncontrolled number alone.

## What this does not establish

- **That a removed call was wrong.** A bacterial contig carrying a prophage genuinely contains
  viral protein, and the comparator is a **name test** that leaves prophage genes annotated as
  bacterial inside the index — so the rule refuses some genuine prophage-borne calls. The
  direction is stated; separating them needs an index of prophage regions, which does not exist
  here. This is why the three strata are reported apart rather than pooled.
- **That Kraken2 placing a contig outside Viruses makes it non-viral.** At confidence 0.1 it is
  conservative on contigs, so the arm bounds the false-call rate from one side while the
  prophage argument bounds it from the other.
- **That the surviving calls are novel.** A call is an identification of the nearest named
  relative. SPEC §11.1 and §11.19 stand unchanged: searching removes background, it does not
  score novelty, and nothing here changes that.
- **That the 1,133 surviving library calls are right.** Their bands are unaudited; what changed
  is the denominator of the claim, not its evidence.
