# Cutting the residual false viral calls

**What was asked.** `results/region_contest/` (PR #77) took the false viral-call rate on real
protein-coding background from 17.53% to 1.56% at zero measured sensitivity cost. geNomad on
the same arm is at 0.16%. The ask was to close that gap **without losing sensitivity**, where
sensitivity means the divergence ladder at r20 — hapax's own operating point, 50.4% amino-acid
identity — read separately for RNA and DNA genomes, against both the full viral index and the
held-out one, plus the withheld genome of `results/holdout_cascade/`.

**The answer, in one line.** One of the four pre-declared arms works and ships: requiring the
viral subject itself to have no better cellular explanation takes `background_taxonomic` from
**1.561% to 0.454%**, a 38.6x cut from where PR #76 left it, with **every ladder rung
unchanged** — all, RNA and DNA, in-index and held-out — the withheld genome kept with its
published numbers, the shuffled null at 0, and zero losses on all three positive sets. The
residue that survives is **not all error**: most of its top identity band is named RNA virus,
and excluding that band the rate is 23/7,046 = 0.33%.

**The other three are negative results, and the one I expected most from is among them.** A
60x wider cellular comparator (UniRef50, viral clusters removed by taxonomy lineage rather
than by name) cuts harder than anything else here — 0.596%, two and a half times better than
Swiss-Prot's 1.561% — and it **costs recognition at every rung**, including 1 of the 3 DNA
genomes at *zero* divergence. That is not a tuning problem; it is the declared failure mode
of the arm, firing. A corroboration requirement deletes 99.8% matches to named plant viruses
and takes 30 to 56 points of RNA retention, against my own written prediction that the ladder
would be blind to it. A dominance requirement is clean on everything measured and is still not
shipped, because no threshold for it was declared in advance.

Everything below is generated into [`TABLES.md`](TABLES.md) from the JSONs beside this file.
Nothing in this prose is a typed number that is not in one of those tables. Every invocation
behind those JSONs, in order, with the staged counts that confirm the right releases, is
[`experiments/false_call_cut_run.sh`](../../experiments/false_call_cut_run.sh) — including
the copies that put the committed files here, so no file in this directory was placed by
hand.

## 1. The arms were declared before any of them was measured

[`experiments/false_call_cut.json`](../../experiments/false_call_cut.json) was committed first,
before the wide comparator existed as an index at all — the UniRef50 download was in flight
when it was written and nothing in it had been searched. It carries the four arms, their
grids, their production points, the decision rule, and one written prediction per arm. Its
sha256 is recorded in every result manifest here, so a reader can check that the declaration
was not edited after the numbers existed.

The decision rule, quoted from that file: an arm ships only if it reduces the rate, r20
retention is **unchanged** in all four of {in-index, held-out} x {RNA, DNA} — not within
noise, unchanged, because `results/region_contest/` set that bar at zero sequences lost and a
successor rule does not get a looser one — the withheld genome keeps its published numbers,
the shuffled arm stays at 0, and its control comparator demonstrably **can** cost sensitivity.
Otherwise it is reported here as a negative result with its cut and its cost both stated.

## 2. What the 110 survivors are, before cutting anything

This came first because an arm aimed at the wrong class is a threshold tuned on noise. The
census is [`survivor_census_s1.json`](survivor_census_s1.json), summarised in TABLES.md §5.

All 110 survivors carry **exactly one** surviving viral region. Their median length is 637 nt.
By the viral subject's own RefSeq description: 24 are transposases or other mobile-element
proteins, 10 nucleotide metabolism, 8 replication/polymerase, 6 unnamed, 4 structural, and 50
fall outside every pattern — and reading those 50 is what pointed at the arm that worked.
They are host-type genes sitting in phage and giant-virus records: ubiquitin, elongation
factor 2, aquaglyceroporin, peptide deformylase, and an LSU ribosomal protein L19p deposited
in an *E. coli* phage. The description is a name, not a verdict — an integrase call is not
established as wrong by the word, since integrases are genuinely viral and genuinely all over
bacterial genomes — but a ribosomal protein in a phage record is a protein the phage took from
its host, and a contig matching it is a contig matching a host gene.

That is a property of the **subject**, not of the contig, and nothing in the region contest
looks at it. The contest asks whether the contig's viral HSP beats a cellular HSP over the
same part of the **contig**. It cannot see that the viral protein it matched is itself a
cellular protein with a viral accession number.

## 3. Arm B, the subject witness — the one that ships

**The rule.** A surviving viral call is refused when the best cellular HSP over the *subject's*
own matched span scores more than `margin` bits above the contig's own viral bitscore. The
subject sequences come out of the viral index's own FASTA
([`experiments/witness_subjects.py`](../../experiments/witness_subjects.py), 15,119
implicated, 0 absent), so the sequence the witness reasons about is the sequence the call
named rather than a re-fetch of it. Production point, declared in advance: `overlap 0.5`,
`margin_bits 0`.

Two things make it a different test from the contest rather than a second pass of it. It
compares against the **contig's own** bitscore, so it is not a database property that would
refuse a whole family outright; and it reads the subject's span, so a viral protein with a
cellular domain and a genuinely viral domain is only refused where the contig matched the
cellular part.

**The cut.** `background_taxonomic` 1.561% → **0.454%** (110 → 32 calls). `background_rrna`
0.073% → 0.037%. Against the 17.528% that PR #76 shipped, 38.6x.

**The cost, measured and not inferred.** Zero, everywhere it was looked for:

* Every ladder rung identical to the contest, r00 through r70, in-index and held-out, all /
  RNA / DNA (TABLES.md §2). r20 held-out RNA stays at 91.1%.
* The withheld genome `YP_010771404.1` kept, at 66.5% identity, 620 aa, bitscore 812 — its
  published numbers (TABLES.md §4).
* The shuffled dinucleotide null stays at 0.
* Zero losses on all three positive sets: `kraken2_viral` 9/9, `near_reference_viral` 40/40,
  `near_reference_viral_clean` 38/38 (TABLES.md §3).

**On the production assembly.** 45,180 contigs, 5,795 with a viral HSP at the operating
point, **1,133** surviving the contest — which is `results/region_contest/`'s own published
library figure, reproduced here on a fresh container, and the check that the staging behind
every other number on this page is the right one. Arm B takes those 1,133 to **742**. The
corresponding wide-comparator pair is 603 → 341, and the two are not comparable to each other:
a library count against a different comparator is a different denominator.

**Its control can fail.** The contest it sits on top of is controlled by the unfiltered
comparator, which costs sensitivity where the filtered one does not (§4 and TABLES.md §6).
That is what makes a zero cost here a property of the comparator rather than a rule that
never fires.

## 4. Arm A, the wider comparator — the biggest cut, and it is not free

**The rule.** The region contest unchanged, at the same production point, with the cellular
comparator swapped from Swiss-Prot's 557,962 non-viral entries to UniRef50's **41,045,899** —
60x wider. The filter is a lineage test rather than a name test, which is the point:
Swiss-Prot's `sprot_nonviral` removes what Swiss-Prot *calls* viral, so a prophage protein
annotated as a bacterial gene stays in; UniRef50 carries a TaxID on every header, so
[`experiments/uniref_nonviral.py`](../../experiments/uniref_nonviral.py) walks the taxonomy to
10239 instead of matching four words. It kept 41,045,899 and dropped 197,625 by lineage, with
**0** headers carrying no parsable TaxID — a count that is reported rather than assumed either
way. No new code: the same module, the same rule, the same point.

**The cut, and it is the largest in this experiment.** `background_taxonomic` 17.528% →
**0.596%**, against the shipped 1.561%. `background_rrna` 0.248% → 0.046%. On specificity
alone this is the arm that gets closest to geNomad.

**The cost.** It fails the decision rule in every cell the rule names (TABLES.md §2, §6):

| | before | arm A | change |
|---|---|---|---|
| in-index r20, RNA | 100.0% | 97.8% | −2.2 |
| in-index r20, DNA | 100.0% | 66.7% | −33.3 |
| held-out r20, RNA | 91.1% | 75.6% | −15.5 |
| held-out r20, DNA | 100.0% | 66.7% | −33.3 |

The DNA column is the same sequence at every rung, r00 included: one of the three DNA genomes
is refused at **zero divergence**, as a published RefSeq genome against the index that
contains it. Its best cellular hit over the called region outscores its own viral protein,
because UniRef50 clusters all of UniProt and therefore holds the cellular homologues of viral
polymerases, helicases, proteases and structural folds. The declaration said exactly this:
"a divergent virus whose gene has drifted further from any viral record than from a conserved
cellular homologue of the same fold loses its own region and the call is refused". It did not
need divergence to happen — a conserved fold is enough.

**Its control can fail, and did.** The same rule with the dropped viral clusters put back
(`uniref50`, the unfiltered comparator, reconstructed by union — see the note in the run
script) cuts to 0.326% and takes in-index r20 to 65.0% / 64.4% RNA. So the code path is live
and the comparator is what moves it, which is the thing the control exists to show.

**The honest reading, and it is sharper than "it costs something".** Arm A is **dominated by
arm B**. Arm B reaches 0.454% — lower than arm A's 0.596% — while changing no rung at all. So
the wider comparator is not a precision/recall trade a reader has to weigh: on this data it is
both less specific than the arm that ships and the only one of the two that costs recognition.

The exchange rate is still the number worth keeping, because it says what *any* rule of this
shape costs once it starts rejecting on fold-level cellular homology. Against the shipped
contest, arm A buys 0.965 points of false-call rate for 10.0 points of in-index r20 and 20.0
points of held-out r20 — roughly **10 and 21 points of retention per point of rate**. A tool
whose goal is flagging a possible novel virus cannot pay that, which is why retention is a
hard condition in the pre-declared rule rather than one term in a score.

**What it does establish.** The comparator was the obvious lever and it is now measured, so it
does not have to be proposed again: `sprot_nonviral`'s narrowness is not what was holding the
false-call rate at 1.56%, and widening it by 60x does not get the rate to geNomad's 0.16%
either — it reaches 0.596%, and 0.326% only with a knowingly viral-contaminated comparator
that costs a third of the ladder.

## 5. Arm C, corroboration — dead two ways, and my prediction was wrong

**The rule as declared.** Require ≥2 non-overlapping surviving viral regions on contigs with
room for two genes; grid `min_nt_for_two_genes` ∈ {900, 1500}; **no production point was
declared**, because the declaration said the ladder could not validate it.

**It cuts.** 1.561% → 0.951% (min900) or 1.192% (min1500).

**It deletes real viruses.** Of the 9 Kraken2-confirmed viral contigs it removes 5 at min900
and 3 at min1500: 95–99.8% matches to Pepper mild mottle virus replication-associated
protein, Tomato brown rugose fruit virus 183 kDa replicase, and Tobacco mild green mosaic
virus. It also refuses the `leak_already_referenced` holdout contig — 99.8% identity, 6,383
nt, one region. A rule that throws away a 99.8% match to a named plant virus because the
contig carries only one gene is not a precision improvement, it is a length filter wearing a
corroboration argument.

**And the ladder was not blind to it, which is where I was wrong.** The declaration predicted
the ladder would be unable to see arm C's cost because every ladder sequence is a whole
published genome carrying many genes. It saw it immediately: r20 in-index retention falls from
100% to 70.0% all / 62.2% RNA at min1500, and to 63.3% / 53.3% at min900; held-out r00 RNA
falls to 44.4%. The reason is the one the declaration half-stated and then reasoned past — the
RNA genomes in the panel are small, so "many genes" is not true of them, and the arm that was
supposed to be free on the panel takes 30 to 56 points of RNA retention. The prediction is
wrong as written and is recorded as wrong.

Arm C is a negative result. It is not shipped at either grid point.

## 6. Arm D, dominance — reported, not shipped

**The rule.** Require the viral-best share of the *protein-explained* span to be ≥ f. The
denominator is the union of positions some protein explains, not contig length, so a contig
that is mostly non-coding is not penalised for it. Grid f ∈ {0.25, 0.5, 0.75}; **no production
point was declared.**

It behaves better than predicted: 1.561% → 0.923% at f=0.75, every ladder rung identical to
the contest, the withheld genome kept, zero losses on any positive set.

It is still not shipped, and the reason is procedural rather than empirical: choosing f now
would be picking a threshold after seeing which one wins, which is the thing the
pre-declaration exists to prevent. Two further facts belong beside it. 20 of its 45 removals
are the ≥1,500 nt class whose survivors look like prophage regions on host contigs, which are
arguably legitimate reports rather than errors. And the positive sets cannot adjudicate that
part: their median contig is ~500 nt and they contain almost none of that class. An arm whose
cut is concentrated where the positive control is empty is an arm with an unmeasured cost, not
a free one.

If a successor wants arm D, the honest route is to declare f in advance on the strength of
these numbers and measure it on something that contains long viral contigs.

## 7. The positive control is contaminated, and the contest is right

`near_reference_viral_clean` loses 11 of its 49 contigs to the region contest itself, before
any arm here. Reading them: 10 are ubiquitin and one is ribosomal protein S21, matched to
viral records at ≥97% identity. The contest is correct and the control is wrong — those
contigs are host genes that happen to sit in viral deposits, which is the same contamination
the census found in the survivors, now on the other side of the test.

[`experiments/viral_positive_sets.py`](../../experiments/viral_positive_sets.py) says in its
docstring, written before these numbers existed, that each of the three sets is wrong in a
different direction and none is ground truth. This is that caveat firing. The honest positive
baseline for this experiment is `kraken2_viral` at 9/9 = 100%, and the two near-reference sets
are reported with it rather than instead of it.

## 8. What the residue is, after arm B

32 calls on 7,046 contigs. By identity band (TABLES.md §5): 9 are reference-or-near-reference,
1 a divergent strain, 1 same genus, 9 family-level or looser, and 12 below any band where a
name survives. Most of that top band is **real virus**, and calling it false is a labelling
error in the arm rather than a failure of the rule: the subject list in the census holds
replication-associated protein of Pepper mild mottle virus at 99.6% and 99.8%, the 183 kDa
replicase of Tomato brown rugose fruit virus at 99.8%, a Tobacco mosaic virus replicase at
99.3%, a Hubei picorna-like virus 36 protein at 99.1%, an ssRNA phage maturation protein at
98.8%, and the major head protein of *Escherichia* phage K1F at 100%. The one entry in that
band that is **not** evidence of a virus is a 100% match to an IS26-family transposase
deposited in *Escherichia* phage RCS47 — a mobile element shared with the host, which is the
same class as the rest of the residue and lands in the top band only because the deposited
copy is identical.

Excluding the near-reference stratum the rate is **23/7,046 = 0.33%**, and most of that
remainder is transposases at 25–50% identity — mobile elements, which are genuinely shared
between phage and host and which no comparator built from either side will separate cleanly.
That is the floor this approach reaches. The gap to geNomad's 0.16% on the same arm
(`results/region_contest/` §, from `results/opensource_bench/`) was ~10x before this
experiment; it is **2.8x** on the full residue and **2.1x** once the near-reference viruses
are taken out of hapax's numerator, with geNomad still scoring every contig down to 200 nt and
hapax keeping 2x as much of the ladder at r20. Both of those remain comparisons against a tool
whose own flags dominate every difference between the published identifiers
(`results/opensource_bench/`).

## 9. What ships in production

The rule is a stage, not only a measurement.

* `experiments/classify_contigs.py` records `sstart`/`send` beside `qstart`/`qend` — DIAMOND
  already had them and the columns were being discarded — then, once the protein tier has
  run, pulls every viral subject a call names out of the index's **own** FASTA and searches
  those records against the cellular comparator. Only subjects an actual call names are
  searched: a few thousand of RefSeq viral's 722,823 records for this library, minutes of
  `blastp` rather than another pass over the assembly.
* `experiments/viral_calls.py` applies arm B to the best surviving region of each contig —
  the same place this report measures it, so the rule in the code and the rate above are the
  same rule. Its point is imported from the declaration, and a test asserts no literal copy
  of it exists in that file.
* `experiments/prod_run.sh` and the EC2 template pass the two new inputs and build the
  de-contaminated comparator, whose filter is now one module
  ([`experiments/sprot_nonviral.py`](../../experiments/sprot_nonviral.py)) rather than a
  heredoc about to be copied into a second recipe.

**It cannot be skipped quietly, which was the requirement.** Four ways it could have been,
each now loud:

| how it could silently not run | what happens |
|---|---|
| a viral index on `--dmnd` with no FASTA declared for it | the preflight **refuses to start** and names the flag to pass |
| the comparator index absent | the preflight refuses |
| a **viral** comparator passed by mistake | the preflight refuses, quoting the 58 points of r20 RNA retention that mistake costs |
| the wrong FASTA for an index, so the query set is empty | `WitnessSearchFailed`, because an empty query searches cleanly and reads as the rule finding nothing |

**The stage was run, not only unit-tested.** Against the staged RefSeq viral index and
`sprot_nonviral`, three real subjects: `YP_009666471.1` (viral ubiquitin, *Lonomia obliqua*
nucleopolyhedrovirus) is refused, because Acanthamoeba ribosomal protein L40 — a ubiquitin
fusion — scores 119 bits over the subject's span against the 100 the contig was given;
`YP_010771404.1` (the withheld genome's own subject, at 812 bits) and `NP_049753.1` are
kept, with no cellular hit at all. A rule that fired on all three or on none of them would
be a rule whose output does not depend on its input, and that is what this pair rules out.

**Where the comparator comes from.** `hapax fetch-db --only witness` downloads Swiss-Prot,
runs [`experiments/sprot_nonviral.py`](../../experiments/sprot_nonviral.py)'s own
`filter_stream` over it and builds `prot/sprot_nonviral.dmnd` from what is left, writing the
dropped half beside it because that half is the control arm. It is a separate reference set
from `sprot` rather than the same download used twice: the shipped index is 3.14% viral by
entry, and `fetch-db` printing one path for both keys is exactly how a run ends up
comparing a virus against a virus. The filter is imported rather than re-typed, for the
reason [`experiments/SHARED.md`](../../experiments/SHARED.md) gives — it was a heredoc in
two recipes before it was a module — and it refuses an input that yields under 100,000
non-viral entries, because a small index searches cleanly and removes almost nothing.

Turning it off takes `--no-subject-witness`, and then the manifest and the call census both
say the rule did not run and that the rate reverts to 1.56%. A test asserts that every
committed runner either feeds the rule or says in a comment why it does not —
`holdout_cascade_run.sh` and `path_settings_run.sh` do the latter, because their committed
results predate the rule and a recipe whose output is a published number does not get a new
rule folded into it in passing.

**What is still true of the committed production runs.** They predate `sstart`/`send`, so on
those tables every row stands with the reason recorded, exactly as it does for the contest
whose columns arrived the same way one PR earlier. The 1,133 → 742 figure above is what a
fresh run produces.

## 10. What none of this establishes

* **It is one library.** Every background rate here is Berlin wastewater SRR23973193 at its
  own operating point. A different library's protein-coding background would give a different
  rate.
* **The background arms are "real sequence the nucleotide routes already removed", not a
  truth set.** A contig the taxonomic route placed in Bacteria can still carry prophage. The
  census is the only thing here that looks at what the survivors *are*, and it looks through
  the depositor's chosen words.
* **The positive sets are small and short.** 9, 53 and 49 contigs, median ~500 nt. They can
  catch an arm that deletes near-reference virus; they cannot measure an arm's cost on long
  divergent viral contigs, which is exactly where arm D's removals sit.
* **No arm here was tuned on the ladder or the withheld genome.** Those are the sensitivity
  tests. The production points were fixed in the declaration and are unchanged.
