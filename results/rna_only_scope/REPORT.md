# An RNA-only scope: zero plasmid false calls at zero cost in RNA recall, and 65% of the calls given up

Declared in [`experiments/rna_only_scope.json`](../../experiments/rna_only_scope.json)
before a label table was built. Every invocation is in
[`experiments/rna_only_scope_run.sh`](../../experiments/rna_only_scope_run.sh). All numbers
are generated into [`TABLES.md`](TABLES.md) from
[`rna_only_scope_s1.json`](rna_only_scope_s1.json) by
[`experiments/rna_only_scope_tables.py`](../../experiments/rna_only_scope_tables.py); none
is typed. Seed 1, CPU only, $0, one 4-vCPU 15 GB container, about 25 minutes of search.

**Imo, 2026-12-07: "I believe shrinking this tool to *just* RNA viruses is still hugely
valuable."** This prices it. It is a measurement, not a proposal: `src/` is untouched.

## The answer in six lines

Inside an RNA-only scope there is no specificity/recall trade left to make. The plasmid
false-call rate goes from **10.75% to 0.00%** — 0 of 995, and 0 of the 731 adjudicable —
while RNA recall stays at **100%** on both units, and 0 of 2,000 random cuts of the same
size do that well. AUROC on RNA positives against the plasmid negatives is **0.9964** at
the 1,500 nt unit against this cascade's 0.7488 on dsDNA phage, so "below 1% without
sacrificing AUROC" has a trivial answer here that it does not have on DNA. The scope rule
does not charge divergence at `id35` and charges 5.3% at `id25` on one of the two units.
The price is everything else: **65% of what the shipped production run reports** falls
outside the scope, and the negative that would actually matter for an RNA-only tool — this
sample's cellular background, not plasmids — is not measurable in this container.

## 1. The number that did not exist, and it is the one the decision turns on

`results/public_bench/` measured the protein tier on `nonrefseq_RNA` at **full length
only**. So every RNA number this project has ever quoted is on 365 whole genomes, while
every plasmid number is on 995 fragments of 1,500 nt, and the two had never been placed on
one unit. The arm was staged and never searched. It is now:

| arm | asked | protein tier | contest | after the witness | after the gate |
|---|---:|---:|---:|---:|---:|
| RNA, 1,500 nt | 365 | **365** | 365 | 365 | **365** |
| RNA, full length | 365 | 365 | 365 | 365 | 365 |
| dsDNA phage, 1,500 nt | 400 | 260 | 245 | 238 | 236 |
| plasmid fragments | 995 | 377 | 188 | 137 | 107 |

**100% at 1,500 nt, against 65% for dsDNA phage at the same length.** I had predicted the
opposite (P2) and the prediction was wrong for a reason that is not luck: an RNA virus
genome is almost entirely coding, so a 1,500 nt piece of one carries alignable polymerase or
polyprotein nearly always, where a 1,500 nt piece of a 50 kb phage often carries nothing the
index recognises. `results/plasmid_below_one/` found the same mechanism from the other side —
this cascade's advantage is on queries offering one piece of alignable protein, and its
ceiling on dsDNA phage fragments is the 260 of 400 that offer one.

That is the single most useful fact in this run, because the fragment regime is the
production regime: 96.2% of the discriminating library's named background is under 1,500 nt.

## 2. The scope rule, and what it costs

One condition: keep a call only if a surviving row's subject is an RNA virus by NCBI
lineage. The brief's "refuse DNA-virus-only hits" is its exact negation over the same rows,
so it is the same rule and is reported once — declared in advance as a tautology, because
`results/mobile_gene_gate/` shipped a control declared independent that was its own test
mirrored.

| rule | plasmid | RNA 1,500 nt | RNA full | dsDNA phage | whole genomes |
|---|---:|---:|---:|---:|---:|
| the shipped cascade | 10.75% | 100% | 100% | 59.00% | 97.43% |
| `N_scope_any_surviving_row` | **0.00%** | **100%** | **100%** | 0.00% | 36.40% |
| `N_strict_the_winning_row` | 0.00% | 100% | 100% | 0.00% | 36.08% |
| `N_riboviria_any_surviving_row` | 0.00% | 100% | 100% | 0.00% | 37.15% |
| `R_rdrp_narrow` (declared) | 0.00% | **0.00%** | 0.00% | 0.00% | 26.98% |
| `R_rdrp_narrow` + amendment 1 | 0.00% | 75.34% | 100% | 0.00% | 33.19% |
| `R_rdrp_wide` (declared) | 0.00% | 7.95% | 15.34% | 0.25% | 42.51% |

**All 107 surviving plasmid false calls rest on a DNA-virus subject. Every one.** That is
why the rate is 0.00% and not 1%: the stratum `results/plasmid_calls/` diagnosed — relaxases,
partition ATPases, transposases shared with the phages that mobilise them — is a *phage*
stratum, and phages are DNA viruses. The clean-tier rate goes 7.52% → 0.00% likewise. On the
50 RNA fragments with **no** near-exact relative in the index the rule reads 50 of 50.

The strict form, which requires the row the call actually rests on rather than any surviving
row, reads identically on the three arms that matter. It is reported because it is a
different rule, not a second spelling: it differs on the whole-genome arm by 3 genomes.

## 3. An evidence rule does not do what a scope rule does, and one word is why

Arm R required the subject's product to name a polymerase. The declared narrow list read
**0 of 365** on the RNA arm. The product census says why, and it is a defect in my own
pre-declaration rather than a fact about biology: the declaration says
`rna-dependent rna polymerase`, and **RefSeq writes `RNA-directed RNA polymerase`** — 217 of
the 365 winning subjects on the fragment arm are called exactly that, and 354 of 365 on the
full-length arm. One word, *dependent* against *directed*, took the arm from most of the set
to none of it.

The declaration is **not edited**: every manifest pins it by sha256, and editing a
pre-registration breaks the link to the runs that cite it, the convention
`results/mobile_gene_gate/` set by leaving a stale section number in place on purpose. The
corrected list is amendment 1 in the script, labelled `POST_HOC` wherever it appears, and
the declared arm's zero stands as measured.

Corrected, the RdRp requirement still costs **24.7 points** of RNA recall at the fragment
unit (275 of 365) where the lineage rule costs nothing, because a third of those fragments
carry the maturation or coat protein rather than the polymerase. So the useful statement is
the comparison: a hand-written vocabulary is both fragile and strictly worse than a taxonomy
lookup here, which is the reverse of what `results/mobile_gene_gate/` found for the plasmid
gate, where a curated profile reached *fewer* calls than a RefSeq description.

That arm's zero is also the reason the census exists. A word test that reads zero and a word
test that never ran are the same empty table, which is why this repo records "no significant
hits" as an explicit census.

## 4. The deciding control fired

Under the scope rule the 400 real dsDNA phage fragments go from **236 calls to 0**, 100% of
them. If restricting to RNA had cost nothing on a set of 400 real phage fragments, the label
table or the rule would have been broken and nothing else here would be readable — a gate
that refuses nothing and a gate that was never applied look identical in a results table,
which is the defect the witness's own wiring shipped with.

The label table checks out on its own terms too: **10,585 subjects, 99.87% resolved** to a
lineage against a declared floor of 99%, and the lookup raises below that floor rather than
reading unresolved as not-RNA and reporting perfect specificity. Both shuffled arms read 0
from searches that returned rows.

## 5. Two instruments disagree about 7 of 160 records, and the disagreement is not an error

The panel's committed DNA/RNA split is the LOCUS molecule word; the scope rule uses the
taxonomy lineage. They disagree on 7 of 160, and chasing that before reading any retention
number is the rule CLAUDE.md states:

* **Four** are molecule word `RNA`, lineage `reverse_transcribing` — Riboviria but not
  Orthornavirae. Not an error in either instrument; it is the kingdom boundary, and it is
  why the scope is declared as Orthornavirae and Riboviria is reported as a variant.
* **Three** are molecule word `DNA`, lineage `rna`. These are the class
  `results/distant_range/` already recorded as mislabelled by the molecule word (it found 4
  of 160 wrong).

The distance arms therefore split the queries by lineage, so one definition runs through
both ends of the measurement rather than two. The molecule-word split is carried beside it in
the manifest.

## 6. Distance: free at `id35`, 5.3% at `id25`, on one of the two units

The panel rebuilt **byte-identically** — `viral.1.genomic.gbff.gz` hashes to the
`c2a2f2cb…` that `experiments/distant_panel.json` declares — and the whole-genome arm
reproduces `results/mobile_gate_distant/gate.json`'s shipped-route column at every tier
(**160 / 152 / 149 / 145 / 116**), asserted by `--expect-tier` before any retention number
is read. That is a reproduction of a committed result from clean, and it is what makes the
rest of this section mean anything.

| tier | whole genomes: RNA called → in scope | fragments: RNA called → in scope |
|---|---:|---:|
| `none` | 79 → 79 (100%) | 76 → 76 (100%) |
| `self` | 74 → 74 (100%) | 74 → 74 (100%) |
| `id50` | 74 → 74 (100%) | 74 → 74 (100%) |
| `id35` | 73 → 73 (100%) | 73 → 73 (100%) |
| `id25` | 55 → 55 (100%) | 57 → 54 (**94.74%**) |

**P4 holds at `id35` and fails at `id25` on the fragment unit**, by the mechanism declared as
the risk direction: three divergent RNA genomes keep a fragment call only because its
surviving relative is a DNA-virus protein, and the scope rule refuses it. A taxonomic label
does not decay with identity, but *which* relative survives does, and at 25% identity the
surviving one is sometimes out of kingdom. The whole-genome unit reads 100% at every tier,
so this is a fragment-level loss that a genome-level reading cannot see — the inverse of
§11.33's defect, where a fragment-only positive set could not see what a rule did to whole
genomes.

One shuffled seed per tier, against `results/mobile_gate_distant/`'s five, declared in the
run script: 0 calls and 0 in-scope at every tier, from searches that returned rows. No
specificity at any tier is claimed, for the reason that run gives — the background arms are
Berlin assembly contigs and `data/` is gitignored.

## 7. The price, and it is the whole decision

The scope keeps **340 of 934** post-snapshot viruses and **36.4%** of them as a rate. That
is not a defect of the rule; it is what "just RNA viruses" means. The question is what
fraction of a real sample's calls that is, and the shipped production run's own committed
evidence answers it:

| population | n | RNA | reverse-transcribing | DNA | in scope |
|---|---:|---:|---:|---:|---:|
| every contig with a viral protein row | 5,804 | 275 | 102 | 5,426 | **4.74%** |
| the calls the false-call gates kept | 742 | 257 | 98 | 386 | **34.64%** |

Two things to read off that. An RNA-only scope gives up **65%** of what the tool currently
reports on a real wastewater library. And the false-call gates are *already* an RNA filter
without anybody designing them as one: 93% of the RNA-subject rows survive them against 7%
of the DNA-subject rows. The pile the gates throw away is overwhelmingly DNA, which is the
same observation as §2 from the sample's side rather than the benchmark's.

## 8. What this does not establish, and the first item is the important one

* **The 0.00% is against a DNA negative set.** For an RNA-only tool the false calls that
  matter are host transcripts, rRNA and cellular mRNA, not plasmids. That negative is this
  sample's own named background — 2,000 taxonomically named contigs in
  `results/rna_margin/`, where the bare best-hit rule reads 16.95% — and it cannot be
  re-staged in a container. The only thing provable from here is a bound: the scope rule
  only removes, so its background rate is **at most** the shipped cascade's. The real
  number is unmeasured and it is what I would want before any ship decision. **Nothing in
  this report should be read as "an RNA-only tool would have no false calls."**
* **The RNA positive set is leaky and it flatters us.** 88.77% of the records have a ≥95%
  identity protein in the index; at the fragment unit 315 of 365 do. The non-leaky subset is
  50 fragments, and the rule reads 50 of 50 there, but n = 50.
* **geNomad is flattered the other way.** Its markers and network are fixed artefacts that
  cannot be date-shifted here, so it may have seen these 2020-deposited contigs.
  `experiments/public_benchmarks.json` declares that asymmetry and it cannot be removed.
  Note the direction: hapax wins the RNA comparison **while leaking**, which makes that win
  weaker, not stronger.
* **One seed.** Every arm is deterministic given the committed call sets except the
  bootstrap and the one shuffled panel seed.
* **No RNA-specific *recall* work is attempted.** This measures what restricting to RNA
  costs. It does not ask whether a tool scoped to RNA could then afford a looser operating
  point and find RNA viruses it currently misses — which is the obvious next question and is
  the one that would actually make the scope "hugely valuable" rather than merely cheap.

## 9. Against geNomad, at a matched unit

| | plasmid fragments | RNA 1,500 nt | RNA full length |
|---|---:|---:|---:|
| geNomad, reduced markers | 0.60% | 91.23% | 100% |
| hapax, shipped cascade | 10.75% | 100% | 100% |
| hapax, RNA-only scope | **0.00%** | **100%** | **100%** |

**K3 was the kill condition most likely to fire and it does not fire.** geNomad's 91.23% on
the RNA fragment arm was already committed; what was missing was hapax's number at that
unit, and it is 100% at a lower false-call rate. So the RNA lead `results/rna_margin/`
measured survives being placed on the fragment unit, which is the first time it has been.
Set against `results/plasmid_below_one/`, where geNomad's curve is above this cascade's at
every false-call rate on dsDNA phage, the two results together say the same thing from
opposite directions: this cascade is a good RNA instrument and a mediocre DNA one, and the
scope proposal is the decision to stop pretending otherwise.

## 10. The decision, laid out rather than taken

Nothing is wired. If an RNA-only scope is adopted, the rule is one lineage lookup on the
subject the call already rests on, it needs no new index, no new search and no threshold,
and it reads 0 of 995 on the hardest negative set this project has. Against that: it gives
up 65% of what the tool reports today, it loses 5.3% of divergent RNA fragment calls at
`id25`, and the false-call rate that would matter for it has not been measured.

The measurement I would want before the decision is the one §8 names first: the scope rule
on this library's own 2,000 named background contigs. That is a re-staging problem, not a
method problem, and it is the same shape as the gap `results/plasmid_below_one/` left open
for the supervised arm.
