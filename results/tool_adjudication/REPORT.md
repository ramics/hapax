# Adjudicating hapax's viral calls against geNomad, VirSorter2 and Jaeger

Pre-declared in [`../../experiments/tool_adjudication.json`](../../experiments/tool_adjudication.json)
(`sha256_16 dc5150b2d3166b38`) before any call set had been compared and before the hapax
call set had been re-derived at all. Generated tables:
[`TABLES.md`](TABLES.md). Seed 1, one 4-vCPU container, **$0**.

Every invocation, staging included, is
[`../../experiments/tool_adjudication_run.sh`](../../experiments/tool_adjudication_run.sh),
and the tables come from `experiments/tool_adjudication_tables.py`. The whole thing is
about 25 minutes of DIAMOND and pyhmmer on four threads once the indexes are down; none of
geNomad, VirSorter2 or Jaeger is re-run, because their call lists and their per-band scored
censuses are committed under `results/opensource_bench/` and re-running them at another
operating point would make this a different experiment.

`results/opensource_bench/` ended on the gap this closes: *"nothing adjudicates between
the tools' residue calls: geNomad's 66 and Jaeger's 682 are different contigs, and the
overlap is the next measurement."* Imo's question on top of it was whether a call only
hapax makes can be **confirmed by an instrument that did not make it**.

---

## 0. The question's premise, corrected before the answer

The question names the *unidentified* contigs. On that population hapax calls **zero**
viral, and that is arithmetic rather than a finding: the pile is defined as the contigs
that failed a search against the same 722,823 RefSeq viral proteins the viral route calls
from, so the route cannot call what it has already failed to name. Reporting a count there
would be reporting a definition.

So the subject here is the whole committed **45,180-contig assembly**, and the pile is one
arm of it. The pile's own answer is in §5: it is the *reverse* direction that is non-empty
there, and it is large.

## 1. The answer, in four numbers

- hapax ships **742** viral calls on this library (1.642%).
- **14** of them were scored by geNomad, Jaeger and VirSorter2 and called by none of the
  three. **123** were scored by the two comparators whose scored sets are actually
  established, and called by neither. **383** are called by no comparator once each
  tool's refusals are allowed for.
- **15 of those 383 are corroborated** by an independent channel — a Pfam-A family
  carrying a viral structural role, at Pfam's own gathering cutoff — where a
  length-matched arm of real non-viral contigs reads **0 of 383** and three
  dinucleotide-shuffled nulls read **0**.
- **None of the 15 is a novel family, and none can be.** Every corroboration is a
  placement *in a known viral family*, and SPEC §11.18 measured placement to be database
  proximity rather than distance. What the channel establishes is *viral*, and the
  distance beside it comes from the nearest named relative, which for the best of these
  sits at 26–31% identity.

So: hapax-only calls exist, they are not all artefacts, and the most divergent of them are
corroborable as viral by a second instrument — but the headline Imo asked about, one
confirmed novel virus family, is **not** reached, and this experiment cannot reach it.

## 2. The call set is re-derived from clean, and that is the other result

The shipped call set was never committed as a contig list. `calls/protein_tier.txt` in the
bench is the **bare tier** (5,806 contigs), which predates both false-call gates and is
92.5% explained-better-by-a-cellular-protein on real background; adjudicating it would be
adjudicating a set the tool does not ship.

So it was re-derived: both indexes re-fetched (**722,823** RefSeq viral proteins,
**576,073** Swiss-Prot entries, **557,962** kept in `sprot_nonviral` — every count
identical to `TOOLS.md`'s pins), DIAMOND 2.1.10, then the bare tier, then
`region_contest.contest`, then `false_call_cut.witness_refuses`, each imported from the
module that declares it.

| stage | committed | here |
|---|---|---|
| bare tier | 5,795 | **5,795** |
| after the region contest | 1,133 | **1,133** |
| after the subject witness | 742 | **742** |
| `background_taxonomic` | 110 → 32 | **110 → 32** |
| `background_rrna` | 8 → 4 | **8 → 4** |
| dinucleotide-shuffled library | 0 | **0** |
| withheld genome | YP_010771404.1 / 66.5% / 620 aa / 812 bits | **identical** |

That is a clean-room reproduction of PR #77 and PR #79 on a fresh container, from
re-fetched indexes, and it is the first one this repo has of this stage. It was not free:
**one defect of this script was found by the reproduction failing.** The witness was
applied per surviving region here and refuses the contig on its *best* surviving call in
`false_call_cut.apply_arms`; the quantifier alone read 768 against 742. Nothing about the
rule moved — only which of two readings of it was implemented — and without four committed
integers to land on, a 768 would have been reported as the shipped number.

## 3. Who called what, and why "hapax-only" needs three numbers instead of one

A contig a tool never scored is a **refusal**, not a miss. geNomad scored all 45,180;
Jaeger's relaxed window scores nothing below 500 nt (17,884 of 45,180); VirSorter2 was
given the 1,416 contigs ≥ 1,500 nt and its own census says it scored **695 of them without
saying which**.

| | geNomad (full) | Jaeger (f500) | VirSorter2 |
|---|---|---|---|
| hapax called, it scored and did not call | 463 | 230 | 22 |
| hapax called, it never scored | 0 | 343 | 648 |
| it called, hapax did not | 88 | 2,200 | 38 |

The three hapax-only sets and what each rests on:

- **14, strict over all three.** An **upper bound**: for any contig VirSorter2 did not
  call, whether it scored it is unestablished, so these 14 are contigs it was *given*.
  The matching lower bound is 0, and this is why the number to quote is the next one.
- **123, strict over geNomad and Jaeger** — the two whose scored sets follow from their
  own censuses. This is the defensible figure.
- **383, weak**: no comparator called it, refusals allowed. The gap between 383 and 123 is
  **length floors, not disagreement**: the single largest pattern is 260 contigs that only
  geNomad was in a position to score.

## 4. What the hapax-only calls are, and the thing that surprised me

| set | contigs | median nt | median % id | mobile-element shaped |
|---|---|---|---|---|
| hapax-only, strict (3 tools) | 14 | 1,868 | 32.4 | 2 (14.3%) |
| hapax-only, strict (2 known) | 123 | 746 | 42.5 | 15 (12.2%) |
| hapax-only, weak | 383 | 430 | 46.7 | 33 (8.6%) |
| shared with ≥ 1 comparator | 359 | 729 | 43.1 | 9 (2.5%) |

**The hapax-only calls are not the divergent ones.** Their median identity to a named
relative is 46.7% against the shared calls' 43.1%, and 32% of them sit below any band a
name survives against the shared set's 41%. The calls no other tool makes are mostly
*short*, not *distant* — which is the same mechanism `results/rna_margin/` found from the
sensitivity side: the margin lives where there is one piece of alignable protein, and a
400 nt contig is the commonest way to have one.

**Mobile elements are 3.4x over-represented** among hapax-only calls (8.6% against 2.5%),
rising to 12.2% and 14.3% in the stricter sets. Two of the 14 strict calls are
transposases carried in phage records. That is the predicted shape of the plasmid
false-call weakness the sibling thread is measuring, visible here by subject description
and Pfam family, and those contigs are reported and not counted as candidates. The 18.9%
plasmid-fragment figure itself is not reproduced here — this is a different instrument on
a different population and the two numbers are not comparable.

## 5. The other direction, which is the pile's answer

| arm | contigs | hapax calls | a comparator called, hapax did not |
|---|---|---|---|
| the library | 45,180 | 742 | 2,320 |
| the redefined unidentified pile | 11,491 | **0** | **733** |

On the pile hapax calls nothing and the comparators call 733 contigs — 682 of them
Jaeger's, 66 geNomad's. hapax scored every one of them, so none of that is a refusal of
hapax's: it is the measured consequence of a protein-alignment route being asked about
sequence selected for having no protein alignment. Whether those 733 are viruses is not
settled here and the two tools disagree with each other about them almost completely
(geNomad ∩ Jaeger = 18 of 66 and 682, from the committed bench).

## 6. The confirmation channels

**C1, Kraken2's own assignment** — a different index, a different algorithm, run before the
protein tier in the same production pass. It has an opinion on **32 of the 742** calls:
9 under Viruses, 23 outside it. For 710 the instrument is simply absent, which is an
absence of the instrument and not a negative. **None of the 9 is in any hapax-only strict
set.** The channel reaches near-reference material and stops, which is what a nucleotide
k-mer index does; it has no null of its own and the declaration says so rather than
reporting one it did not run.

**C2, Pfam-A at the gathering cutoff**, 53,275 models, pyhmmer 0.12.3, the viral claim
restricted to the imported five-role vocabulary (`coat`, `capsid`, `maturation`, `lysis`,
`movement`) and never to a regex over family descriptions, which `results/family_sort/`
measured wrong.

*One deviation from the declaration, in the direction of the right instrument.* The
declaration said the family would be mapped to a role by
`divergent_contig_workup.gene_role`; that function reads a **subject title** and the
function that reads a **Pfam family** is `conserved_positions.role_of`, which is what
`family_sort` itself applies and what is used here. `gene_role` is still used, on the
viral subject's description, which is its own domain. The declaration named one of two
imported functions wrongly and this is the correction, not a choice made after seeing the
result — both were fixed before any family pass ran.

| arm | contigs | real: a viral role | its own shuffled null |
|---|---|---|---|
| hapax-only (weak) | 383 | **15** | 0 |
| length-matched real non-viral | 383 | **0** | 0 |
| shared with a comparator | 359 | **99** | 0 |

This is a channel that can fire (99 of 359 where another tool agrees), reads zero on real
non-viral sequence matched band by band, and has an empty null on all three arms at the
gathering cutoff. At E < 1e-3 the same nulls place 28–38 contigs with a family and one
with a viral role, so that operating point is unreadable here exactly as
`results/family_sort/` measured — which is why the gathering cutoff is the reported one and
both are in the table.

The 15, in full, are table 6 of [`TABLES.md`](TABLES.md). The two highest-scoring are
**tobamovirus movement proteins at 95.9% identity** on 657 and 942 nt contigs — near-
reference plant viruses that both comparators scored and neither called, which is the
cleanest illustration in this run that "no other tool called it" says nothing about
distance. The most divergent are two separate contigs placing in **`Circo_capsid`** at
28.0% and 31.2% identity to a circovirus-like genome, an **`Rhv`** picornavirus-like capsid
fold at 26.1% against *Hubei leech virus 4*, a **`Phage_mat-A`** maturation protein at
37.6%, and a **`Tenui_N`** nucleocapsid at 25.6%. Those are the contigs this run would put
in front of a virologist.

**C3, the structural channel, was not run**, and the declaration is why: it was declared
conditional on a non-mobile candidate that neither C1 nor C2 reaches *and* an ORF over 150
aa, since `results/structure_sort/` measured 0 of 14 placements below that length. The
candidates C2 left uncorroborated are short — the weak set's median contig is 430 nt — so
the condition is not met, and running it anyway after seeing the C2 result is the decision
the declaration exists to prevent. This is recorded as a declared arm that did not fire its
precondition, not as an absence.

## 7. The predictions, as written

| | prediction | outcome |
|---|---|---|
| P1 | the weak set will far exceed the strict one, mostly short contigs only geNomad scored | **held** — 383 against 14, largest single pattern 260 |
| P2 | most hapax-only calls will be below any band a name survives, on contigs under 1,500 nt | **half failed** — the length half held (median 430 nt) but 201 of 383 are family-level-or-looser against 123 below any band, and the set is *less* divergent than the shared one |
| P3 | mobile-element shapes over-represented among hapax-only calls | **held** — 8.6% against 2.5% |
| P4 | at most 5 corroborated, and 0 corroborable as a novel family | **failed on the count** — 15 corroborated, three times the prediction. The novel-family half held, and could not have failed: placement is not distance |
| P5 | the reverse direction will be larger on the pile | **held** — 733 against 0 |

P4 failing in the generous direction is the useful one: the channel I expected to be nearly
dead on this population is live, and the reason is that it was being read at the right
operating point with a null that could have said otherwise.

## 8. What this does not establish

- **Not an accuracy, and not a novelty score.** There is no independent label for these
  contigs. Agreement between two instruments is agreement; disagreement is not an error
  rate in either direction. Nothing here is ranked by identity (SPEC §11.12) and a viral
  call is not a novelty call (SPEC §11.19).
- **Corroboration is not a gate.** SPEC §11.26 killed "require a second viral gene" as a
  specificity rule — it deletes 5 of 9 Kraken2-confirmed viral contigs and 30–56 points of
  RNA ladder retention. Both channels here annotate calls that already stand, and nothing
  in this run licenses turning either into a filter on the shipped output.
- **VirSorter2's scored set is unknown**, so the three-tool strict figure is an upper
  bound with a lower bound of 0. Recovering it needs its per-contig feature table, which
  the committed outputs do not carry.
- **The comparators are upper bounds on themselves**: each ran at one operating point, and
  `results/opensource_bench/` measured the flags dominating the tool.
- **C2's vocabulary is narrow by design** — five roles — so 15 is a floor on how many
  hapax-only calls a family channel could corroborate, not an estimate of it. Widening it
  is the obvious next move and the obvious way to make the negative arm easy to pass, which
  is why it is not done here.
- **The negative arm is itself a name test**: `background_taxonomic` is what Kraken2
  named, and a contig it named as bacterial can carry a prophage.
- **One seed.** The searches are deterministic given the indexes; the seed drives the
  shuffles and the negative sample, and the shuffle census records `dropped_identical: 0`
  on all three arms, so no sequence fell through the walk unshuffled.
