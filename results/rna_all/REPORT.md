# "All the RNA": a looser operating point inside the RNA scope

**The question.** `results/rna_only_scope/` showed that restricting the output to
Orthornavirae takes plasmid false calls from 10.75% to 0.00% at no measured RNA cost, and
closed with the question that makes a scope worth having rather than merely cheap: **could
an RNA-scoped tool then afford a LOOSER operating point and find RNA the shipped one
misses?** This run prices that, and proposes the scoped call set as a **second output**
beside the existing one rather than a mode that replaces it.

Pre-declared in [`experiments/rna_all.json`](../../experiments/rna_all.json) — the grid,
the positives, the negatives, six controls, four kill conditions, five predictions and what
would remain unmeasured whatever the result — before a hit table was read. Every manifest
pins it by sha256, so it is **not edited**: both corrections below are labelled post-hoc
amendments in the script and in the manifest.

All numbers are generated into [`TABLES.md`](TABLES.md) from
[`rna_all_s1.json`](rna_all_s1.json) by
[`experiments/rna_all_tables.py`](../../experiments/rna_all_tables.py); none is typed. Every
invocation is in [`experiments/rna_all_run.sh`](../../experiments/rna_all_run.sh).

---

## 1. The answer

**Yes, and the clean operating point is E ≤ 1e-3 at 35 bits.** On this library's own 45,180
contigs that point puts **353 contigs in scope against the shipped point's 321 — 32 more RNA
calls** — with:

- **0 of 45,180 shuffled contigs in scope** (the dinucleotide-shuffled twin, evaluated at
  every grid point, not only at the strict one),
- **0 of 14,934 named-cellular contigs called** — the host-transcript, rRNA and taxonomic
  background partition, which is the negative an RNA-only tool actually faces,
- **0 of 995 plasmid fragments and 0 of 400 dsDNA phage fragments in scope**,
- **more** divergent-panel retention, not less: panel fragments at `id35` go 216 → 226 and at
  `id25` 53 → 59, and whole genomes at `id25` 57 → 59.

Looser than that, the trade turns over: at E = 0.1 the gain doubles to **+75** but the
shuffled arm reads **19**, the cellular partition **13** (0.087%) and the plasmid arm leaves
zero at 1 of 995. At E = 1 and 25 bits the gain is **+229** and the shuffled arm reads
**215** — a sizeable share of the extra calls arriving from sequence that carries no
information at all.

**K1 does not fire.** The loosening recovers divergent-panel RNA that the shipped point
misses at both `id35` and `id25`, with ground truth behind it, so the gain is not an artefact
of the one real library. **K2, K3 and K4 do not fire at the chosen point** either — the
shuffled arm is at 0, the cellular rate is 0 against the shipped point's 0, and the plasmid
arm has not left 0.00%.

---

## 2. Amendment 2: the declared axis was not the binding floor

**The declaration swept the operating bitscore from 50 down to 25.** That sweep does
almost nothing, and the reason is a filter nobody in this repo had reported:
`region_contest.read_hsps` drops every HSP above **E = 1e-5 before any bitscore applies**.
The tell was unmissable once the first grid landed — the protein tier reads 5,442 rows at 50
bits and 5,758 at 40, 35, 30 and 25 alike, and **the shuffled arm read exactly 0 at every
declared bitscore although its own hit table is 1.48 MB**. A control that cannot move is a
control that is not being asked anything.

So the real axis is the E-value, and the fix is a keyword: `read_hsps` now takes
`significance=`, **defaulting to the module constant so no existing number changes**, and the
grid sweeps it post hoc at 1e-5, 1e-3, 0.1 and 1.

**The consequence is wider than this run.** Every "operating bitscore 50" this project has
published is conditional on an E-value of 1e-5 that no table, report or manifest carries.
That is a reporting defect against this repo's own rule that every number ships with its
operating point, and it is now SPEC §11.38. The sibling
amendment below is SPEC §11.39.

## 3. Amendment 3: the label table had its own operating point

The scope rule needs a class for every subject a call could name. The first version built
the label table from the hit tables **as read at the shipped significance**, so a subject
reachable only at a looser E-value was absent from the table, labelled `unresolved`, and read
as not-RNA. It was found by a control that was not aimed at it: running the grid twice with
different arm sets gave **343 in scope at E = 1e-3 with four arms and 351 with eight, from
identical hit tables**. The four-arm manifest that read 343 is still on disk; the committed
eight-arm invocation with the complete table reads 353 (§6).

The table is now built from **every subject in every hit file at any E-value** — 203,616
subjects, 99.72% resolved — and `grid_point` **raises** on a subject reachable at the point
being read but absent from the table. Two tests separate the two cases that look alike: a
subject absent from the table is an error, a subject present but outside every known lineage
is the declared `unresolved` class.

---

## 4. Why the loosening is affordable, and it is not the floor

The scope gate is doing the work. At E = 1 and 25 bits the library's raw call count goes from
752 to **2,350**, and the shuffled twin's from 0 to **1,554** — a floor that loose is
indefensible on the shipped output. The Orthornavirae scope then removes **86.2% of the
shuffled arm's calls and 99.1% of the plasmid arm's**, against **76.6%** of the real
library's. That asymmetry is the whole result: noise and DNA mobile elements arrive carrying
DNA-virus subjects, and the kingdom boundary is what makes a floor the primary output could
never carry affordable inside the scoped one.

`TABLES.md` §5 carries that column for every arm and point.

## 5. What the extra calls are

**Nameable, not diffuse.** At the chosen point the 32 extra calls rest on 24 distinct subject
products — commonest 4× maturation protein, 3× RNA-dependent RNA polymerase, 2× putative
viral capsid — with 28% of them in the top three. By the committed fate partition
(`results/contig_fates/`), 13 are contigs whose raw call its own control could not keep, 8
are contigs the shipped run already reports (they move into scope rather than being new), 5
had nothing reach them at all, 4 carried only a curated family, and 2 were refused by the
false-call gates.

The same census is the useful warning at the loose end. The 13 cellular false calls at
E = 0.1 are nameable too (3× replicase), and so are the shuffled arm's 215 in-scope calls at
E = 1 / 25 bits: 26× polyprotein, 15× RdRp, 8× RNA-directed RNA polymerase. **A product name
is not evidence that a call is real** — at a loose enough floor, noise produces the same
words. P4 was right about the shape and for a reason that cuts both ways.

## 6. The predictions

| | declared | measured |
|---|---|---|
| P1 | the bitscore floor is the lever, the margin and the witness are not | **half right.** The declared bitscore axis is not the lever (amendment 1); the witness is worth +3 in scope and the margin +8, but the margin **loses a call** — see below |
| P2 | the shuffled arm stays at 0 to ~35 bits and turns on below | **wrong on the axis, right on the mechanism.** It stays at 0 at every declared bitscore and turns on along the E-value axis: 0 at 1e-5, 0 at 1e-3, 19 at 0.1, 47 at 1 |
| P3 | more divergent RNA recovered at id35 than at id25 | **holds.** Panel fragments +45 at id35 against +25 at id25, and the id35 arm is the one that gains at the clean point (+10 against +6) |
| P4 | the cellular false calls will be concentrated and nameable | **holds where there are any.** 0 at the chosen point; 13 at E = 0.1 on 11 distinct products, and `TABLES.md` §8 carries them |
| P5 | the 500 nt RNA band reads well below the 1,500 nt band's 100%, and the loosening helps it most | **wrong, and it is the second time this prediction has been wrong in this direction.** The 500 nt band reads **363 of 365 at the shipped point** and 364 at the loosest. RNA genomes are nearly all coding, so a 500 nt piece still carries alignable polymerase or capsid |

**One disagreement was chased before any of this was written.** An earlier hand invocation
of the same script read **351** in scope at the chosen point where the committed one reads
353. The two differ only in the label table — 150,912 subjects against 203,616 — because the
hand run was given fewer hit files to build it from, which is amendment 3's defect in its
milder form: the table was complete for the arms it had and not for the question. The
committed invocation in `experiments/rna_all_run.sh` was then run twice from the committed
tree and every point of every arm is identical, so the numbers above are a reproduction and
not a single run. Only the reproduced ones are reported.

**The contest margin is not monotone, and that is a finding about the axis.** 25 of 90 grid
points lose a call the shipped point had, and every one is a point where the margin was
loosened: a negative margin keeps the cellular rival in the contest too, so a call the
shipped point keeps can be taken off it. Loosening an axis is not the same as gaining calls.
The bitscore and E-value axes lose none.

---

## 7. What is wired

The scoped call set is an **additive output**, behind its own config key, at the **shipped**
operating point:

- `[databases] rna_scope` names a directory holding `catalog.tsv` (accession → taxid for the
  release the protein index was built from) and the NCBI `nodes.dmp`.
- Given, the contig stage writes **`viral_calls_rna.tsv` beside `viral_calls.tsv`** — the
  calls whose winning subject is Orthornavirae by lineage (arm N-strict, the rule
  `results/rna_only_scope/`'s production census was taken with) — and records a census with
  the class of **every** call, not only the kept ones.
- Omitted, the file is not written and the census says why, the convention `witness`,
  `mobile_gate` and `nonviral_control` already set.
- The rule and its label table are `experiments/rna_only_scope.py`'s own functions,
  imported. A second lineage walk would be a second instrument answering under one name.
- `tests/test_rna_scope_output.py` is **control C6**: the primary call set is byte-identical
  with the scoped output on and off, the subset keeps its order, the input list is not
  filtered in place, an unresolved subject is dropped *and counted*, the realm variant keeps
  a reverse-transcribing call the kingdom drops, and a missing catalogue or a truncated
  taxdump is refused rather than labelling everything unresolved.

**One cost of the wiring, recorded because the census found it.** Importing the measured
rule rather than re-typing it means the contig stage now reaches `rna_only_scope.py`, and
through it `plasmid_below_one.py`, `distant_range.py`, `dna_arm.py` and
`opensource_bench_protein_tier.py` — four scripts `experiments/LAYOUT.md` classified as
`provenance` and now classifies as `product`, because a started script imports them. The
import is lazy and only happens when the key is set, so a run without `rna_scope` loads
none of it. It is still a real widening of the product graph, and the alternative was a
second copy of the lineage lookup, which this repo has twice paid for.

**The looser operating point is NOT wired.** It is measured and reported here; turning it on
is a decision, not a measurement, and §8 says what a decision would still be taking on
trust.

`hapax fetch-db` cannot fill `rna_scope`, and says so by name: the taxdump has a stable URL
and the release catalogue does not — NCBI's `release-catalog` directory carries the current
release only, and a catalogue from another release labels the subjects it does not hold
`unresolved`, which the rule reads as not-RNA and which shrinks the scoped output in
silence. The release number has to come from whoever built the protein index.

---

## 8. What this does not say

- **There is still no true false-positive rate for an RNA-only output.** The named-cellular
  partition is a second instrument, not truth, and its bias runs **both** ways: a genuine RNA
  virus whose contig Kraken2 named taxonomically counts as a false call here, so the rate is
  an over-count; and Kraken2 calling a contig cellular is not proof it carries no virus. What
  makes it usable is that the protein route never saw the taxonomic assignment. The one
  measurement of this quantity in the repo is `results/rna_margin/`'s **16.95%** for the bare
  best-hit rule on this library's named background — which is a different rule at a different
  point, and is why "0 of 14,934" is reported as a partition rate and never as an RNA-only
  false-call rate.
- **Nothing here adjudicates a call.** The extra 30 are calls, not novel viruses; SPEC §11.18
  and §11.19 forbid reading a viral call as a novelty claim or as a statement about a host,
  and that does not change because the call set is new.
- **No multi-seed spread.** The grid is deterministic given the committed inputs; only the
  shuffled arm and the 500 nt band carry a seed, and both were run at one.
- **The 0.00% plasmid figure is an operating-point property, not a property of the scope.**
  It holds at E ≤ 1e-3 and breaks at 1 of 995 at E = 0.1 and 2 of 995 at E = 1. Quoted
  without its E-value it is the same unreadable fraction this repo's own rule forbids.
- **The scoped output gives up roughly two thirds of what the tool reports** on this sample
  (34.64% of 742 shipped calls are in scope). That is why it is a second file.
