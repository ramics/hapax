# The mobile-gene gate at distance: it does not charge divergence, and the one genome it costs is archaeal

Read `experiments/mobile_gate_distant.json` first — the population, the two units, the
distance axis, the rule, four controls, four predictions and five kill conditions were
committed before a genome was fetched. Numbers: [`TABLES.md`](TABLES.md), generated from
`report.json`. Companion: [`../mobile_gene_gate/REPORT.md`](../mobile_gene_gate/REPORT.md)
(the rule and its benefit) and [`../distant_range/REPORT.md`](../distant_range/REPORT.md)
(the instrument). Every invocation behind this directory, in order, is
[`experiments/mobile_gate_distant_run.sh`](../../experiments/mobile_gate_distant_run.sh),
including what it needs staged and the one flag that is not the production default.

## The answer

**SPEC §12.16's one missing measurement is answered: the gate is safe to ship on the
distance axis.** On the 1,500 nt fragment unit — the shipped unit — it refuses **0.795% of
real phage calls at `id35` and 0.683% at `id25`**, against the 1.69% that would have put it
below the already-shipped subject witness's exchange rate. Its rate at those tiers is
**3.80 and 4.42 points of plasmid false-call rate per 1% of phage calls lost**, against the
witness's 1.79. **No phage genome, at any tier, loses every call it had**: 0 of 35, 0 of 35,
0 of 35, 0 of 35 and 0 of 32 across `none`/`self`/`id50`/`id35`/`id25`. On the whole-genome
unit the gate refuses **0 of 35 phage genomes at every tier**.

**Prediction P1 is WRONG, and that is the finding.** The gate was expected to charge
divergence — a divergent phage whose only surviving relative is a transposase is exactly
what the rule refuses, which is why the measurement was held out. It does not. The cost on
phage fragment calls runs **0.939% → 0.927% → 0.889% → 0.795% → 0.683%** as relatives are
removed: flat, and if anything falling. The mechanism is visible in the census the
declaration required be read first: the number of calls whose winning subject carries a
mobile family at all falls **43 → 39 → 32 → 24 → 7**, faster than the call count falls, so
the shared mobile gene is not what survives removal. A conserved gene is not the same thing
as a gene with a *close* relative, and at these tiers the mobile-gene relatives are removed
along with everything else.

**One genome is lost and it should be named.** `NC_028256.1`, *Betaguttavirus
kodakarajimaense* (Guttaviridae, an archaeal virus of *Sulfolobus*), is the gate's only
whole-genome refusal at `id35` and `id25`, and at `id25` it is the one genome of 115 whose
every fragment call is refused. Its winning HSP at that distance is `YP_002221478.1` at
**23.4% identity**, carrying **`Phage_integr_3`**, and no other surviving row on it names a
virion family. It is not phage-named, so it is outside the headline arm and inside the group
[`../archaeal_gap/`](../archaeal_gap/) was built to widen. That is the honest cost: the
gate's only detection loss at distance falls on the one host group this project has already
spent a run trying to reach.

## What was NOT measured, before anything else is read

**The benefit side at distance, and the false-call rate at distance.** The benefit is the
committed plasmid arm — 30 of 137 calls, 3.02 points — and it does not move when the viral
index is stripped of this panel's relatives. The specificity arms of
`results/distant_range/` are Berlin assembly contigs, `data/` is gitignored and SRA is
unreachable from this container, so **no specificity number at any tier is claimed here.**
The earlier run recorded the ladder as un-restageable on that basis; that is true of the
specificity arm and not of this one, and the declaration says so under
`what_is_in_scope_and_what_is_not` rather than discovering it afterwards. A pass here means
the gate does not cost real divergent prokaryotic-virus calls. It does not mean its benefit
has been re-measured at distance.

## That the staging reproduced, before any gate number was read

K4 has two halves and both passed.

**The cascade reproduces the committed run exactly at four of five tiers.** Protein tier and
contest survivors on the panel, committed against here: `none` 160/160 against 160/160,
`self` 154/153 against 154/153, `id50` 151/150 against 151/150, `id35` 148/146 against
148/146, `id25` 124/120 against **122/118**. The axis lands in the same place: this run's
phage medians are 39.7 / 31.0 / 23.8% at `id50`/`id35`/`id25` against the committed
panel-wide 38.9 / 30.8 / 23.8%.

**The 2-genome difference at `id25` has a cause and a direction, recorded as amendment 2
rather than reconciled.** This run's searches pass `--max-target-seqs 0`, which the
declaration requires because the tier removal is applied as a hit filter and DIAMOND's
default top-25 would make that filter invalid. More subjects therefore clear each identity
threshold and every tier is **deeper** than the committed one — 166,984 index proteins
removed at `id25` against 154,319, while `self` matches exactly at 8,502. The direction is
conservative for everything reported here: fewer calls survive, so the gate has fewer calls
to charge.

**The filter equals a real rebuild.** `distant_range.py verify` rebuilt `id25`'s index for
real — 8,595 self proteins out, then the tier's removal, then a fresh blastx — and the two
routes agree **123 calls against 123, genome by genome, with no disagreement in either
direction**. That check is the only thing that licenses the hit filter, and it is the check
that caught the route bug that would have been the parent run's headline.

**The instrument is the same instrument.** Pfam-A.hmm.gz hashes to
`277356d1ceeba7ed3fc554bfe0ad58fdd87e52c26c1cf490cc90610dbc098f0e`, the release
`results/plasmid_ambiguity/` and `results/mobile_gene_gate/` hashed, and the family
selection reproduces it family for family: `mobile_strict` 282, `virion` 465,
`mobile_strict_unaudited` 299, all three **identical** to the committed sets. K5 is clear,
so this run changes the distance and nothing else.

**The panel rebuilds from the release, not from a re-selection.** All 160 accessions came
out of `viral.1.genomic.gbff.gz` at sha256 `c2a2f2cb…`, byte-identical to the file
`experiments/distant_panel.json` was selected from, and every one of the 160 lengths matches
the panel's committed field. The 7,446 CDS translations extracted match the panel's
committed `n_proteins` sum exactly. No efetch was needed.

**The nulls can fail and do not.** Five dinucleotide-shuffled arms per tier, from
`experiments/shuffle_control.py` imported, 160 of 160 genomes shuffled with **0 dropped as
invariant**: 800 sequences asked per tier, **0 protein-tier calls, 0 shipped-route calls, 0
gate refusals**, at every tier. The searches did run and did return rows — the shuffled hit
tables are not empty, they are all below the 50-bit operating point — which is the
distinction between a null and a search that never happened.

## The control that could have said the gate is a coin flip

K2's fixed random gate, pooled across the committed plasmid arm and this one, 200 draws. At
`id35` on fragments the gate costs **7** where a random removal of the same total costs
**32.0** on the positive arm, and **0 of 200** draws are at or below 7. At `id25`,
**2** against **21.8**, **0 of 200**. On the whole-genome unit, **0** against 6.1 and 5.8,
with 0 and 1 of 200 draws at or below. The gate is not a random cut of its own size at this
distance.

C7, the mirror, is reported and is **not** independent evidence: PR #90 established that at
`Hnone` it is C1 restated, and it reads that way here too (the virion-family census on the
winning subjects, 265 → 78 fragment calls across the tiers).

## What the refusals are made of, and the one thing a reader should argue with

The per-family census is in TABLES.md §5. A subject can carry several families, so those
counts sum above the number of refusals and are not a partition. On the fragment unit at
`none`, the largest contributors are `Phage_integrase` (10 refusals), `YqaJ` (6),
`OrfB_IS605` (5) and `rve` (4); at `id25` only six refusals remain and `OrfB_IS605`
accounts for 3.

**Families whose own Pfam name begins with `Phage_` do a large share of the refusing** —
`Phage_integrase`, `Phage_int_SAM_4`, `Phage_int_SAM_5`, `Phage_int_M`, `Phage_integr_3`,
and `YqaJ`, which Pfam curates as a viral recombinase domain. Whether they belong in
`mobile_strict` is a judgement the declared split rule did not settle: that rule makes a
family matching **both** word lists virion, and the virion vocabulary is capsid, tail,
portal and terminase — it has no `phage` in it, so a phage integrase matched `integrase`
alone and went to the mobile set. There is a defensible reading either way. A prophage
integrase on a contig *is* weak viral evidence, because plasmids and ICEs carry the same
gene — which is the gate's whole premise — and it is also the gene that a genuinely viral
contig most often shows first. **This run does not settle it and does not try to**: the
measured consequence is reported, with its direction. If those families were moved to the
virion side the cost here would fall and the plasmid benefit would fall with it by an unknown
amount, and measuring that means re-staging the plasmid arm. It is listed as open rather
than done.

## The resolution this run has

33 phage-named DNA genomes means the smallest non-zero whole-genome reading is 1 of 35,
2.86%, which is above K1's 1.69% threshold — so the whole-genome unit **cannot** decide K1
and the fragment unit is the deciding one. That was declared before the run, not chosen
after it. The fragment unit's resolution at `id25` is 1 of 293, 0.34%.

**Fragments of one genome are not independent** and every fragment count above is reported
beside the number of distinct genomes its refusals come from: at `none` the 13 phage
refusals are spread over 11 genomes, at `id35` 7 over 6, at `id25` 2 over 2. There is no
genome absorbing a cluster of refusals, which is the shape that would have made a fragment
percentage misleading.

## What this does not claim

- **Not a specificity measurement at distance.** See above; no such number is here.
- **Not a statement about the gate's benefit at distance.** The 3.02 points are the
  committed plasmid arm's, measured with the index untouched.
- **Not a reproduction of `results/distant_range/`.** It reproduces that run's cascade, at
  one seed per search, with a deeper tier at `id25`; the two differences are named above.
- **Not a tool comparison.** No competitor was run. The gate is compared against hapax's own
  shipped witness and against a random cut.
- **Nothing below 20% identity.** The lowest realised identity any tier here produces on the
  phage arm is 22.4%, which is the parent run's measured ~20% floor of translated pairwise
  search, not a choice.
- **Not a statement about hosts.** No cell here is a claim about human risk.
