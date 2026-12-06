# Production over an unseen library: SRR34217566

**Municipal wastewater, Szeged, Hungary, collected 2024 (the archive gives the year only and
does not say influent or effluent), RNA, 11,589,124 pairs (PRJNA1282049), 2 x 151 nt. Five
seeds of 200,000 pairs, one instance, one command, $3.82.**

This is the production record for this library: what the run did with every read and every
contig, what it reports, what it refuses to report, and what has moved since the pass ran.
Numbers are regenerated — [`TABLES.md`](TABLES.md) from this directory by
`experiments/report_prod.py`, and the contig-level partition from
[`../contig_fates/`](../contig_fates/REPORT.md) — and nothing below is typed by hand that
is not in one of them.

**Six things in this report were not in the version the pass itself produced.** The contig
split it recorded was taken against one of its two declared protein indexes and understated
identification by 29 points; the run made 5,804 viral calls and reported none of them; the
false-call rate that made those calls reportable had not been cut; the residue was a
number with no account of what it was; the comparison with published tools has since been
run on real divergence and one of its headlines withdrawn; and the three gates between a
viral hit and a reported call had not been measured against what they cost. Each is marked
**[changed]** where it appears, and §9 lists them in one place with what the old text said.

*One water on one date. The same plant eight months apart moves its identifiable fraction
from 22.7% to 40.7% (`results/dna_rna_pair/`), so nothing below is a statement about Szeged,
about Hungary or about wastewater.*

---

## 1. Summary

| quantity | value | source |
|---|---|---|
| read pairs the cascade removes | **94.10%** (92.40–96.54 over 5 seeds) | [`TABLES.md`](TABLES.md) |
| read-level residue | **5.90%** (3.46–7.60) | [`TABLES.md`](TABLES.md) |
| reads no tier could place at all (tier 3) | **3.05%** (2.11–3.74) | [`TABLES.md`](TABLES.md) |
| whole-library assembly | **45,180 contigs, 25,843,777 nt**, N50 574, 215 at ≥3 kb | [`TABLES.md`](TABLES.md) |
| contigs an index names **[changed]** | **33,689 — 74.57% of contigs, 78.75% of bases** | [`../contig_fates/`](../contig_fates/TABLES.md) |
| contigs reported as a viral call **[changed]** | **742** (1.64% of the assembly) | [`../tool_adjudication/`](../tool_adjudication/REPORT.md) |
| contigs with a viral protein hit the gates refuse **[changed]** | **5,062** | [`../contig_fates/`](../contig_fates/TABLES.md) |
| false-call rate on real non-viral background **[changed]** | **0.454%** (from 17.53% bare) | [`../false_call_cut/`](../false_call_cut/REPORT.md) |
| contigs left unidentified | **11,491** (25.4% of contigs, 21.3% of bases) | [`../redefine_pile/`](../redefine_pile/REPORT.md) |
| of those, a curated family places | **3,361** (29.25%) | [`../family_floor/`](../family_floor/TABLES.md) |
| of those, nothing reached at all | **7,899** (68.7% of the residue) | [`../contig_fates/`](../contig_fates/TABLES.md) |
| assembled viruses below 90% protein identity | **14 of 34** | [`TABLES.md`](TABLES.md) |
| anything pointing at a human host | **none; host confidence never exceeds 0.30** | `run_s1/public_health_profile_s1.json` |

**What this page is not.** No number here is a novelty score. Searching only ever removes
background: an index can answer *is this already known*, and it cannot answer *is this new*,
because score ordering tracks database proximity (SPEC §11.1). A viral call is an
identification statement — "like X" — and the absence of one is "nothing named this", never
"this is not a virus" (SPEC §11.19). Family placement is not a distance either (SPEC §11.18).
Every fraction above is of the unit named beside it, at the operating point its own stage
declares; read-level and contig-level shares answer different questions and are not
comparable.

---

## 2. What the pass was testing

The Yeongdok pass (`results/prod_SRR23702504/REPORT.md`) asked whether the pipeline would
run end to end on water nobody had measured. It did, after five things were edited in code.
This pass asked a narrower and harder question: whether the **documented install and the
documented command** reach a finished report.

```
conda env create -f environment.yml && pip install .
hapax fetch-db --all
hapax run --config run.toml --seed N --report
```

`experiments/prod_oneshot.sh` runs those three and nothing else between them. It writes its
own `run.toml`, appending the `[databases]` block that `fetch-db` prints, so the handover
between commands is the tool's own output rather than a path typed twice. They reach a
finished report. §7 is the ledger of what a person still had to supply and §8 of what
reading the page it produced found.

The library was chosen under the Yeongdok constraints plus one: it is not a member of any of
the six studies the cross-plant panel was drawn from, because a library must not be
subtracted against a panel it is inside — its own reads are abundant in that panel by
construction, giving 54% false growth against a 6% swap control (`results/crossplant/`).
That condition costs the cross-plant stratum, which is why that stage is absent here with
its reason rather than run on a pairing that would compare continents while reporting a
plant. It also adds something no library here has had: **2 x 150 nt** as deposited, 151 as
measured, where Berlin is 107 and 93 after its trim and the holdout is single-end.

---

## 3. The read-level cascade

Percentages are of read **pairs**, the occurrence-weighted unit, which is what a read sees;
averaging over distinct k-mers instead differs by two orders of magnitude for conserved
sequence. Spread is the observed range over five seeds and is **not** an estimate of
dispersion: the seeds are contiguous blocks of one flow cell, and off five of them this
repo's own dispersion statistic reverses its sign (`results/block_position_bias/`).

The union of every tier removes **94.10%** (92.40–96.54), so the residue is **5.90%**,
against 22.90% on the discriminating dataset and 21.58% on Yeongdok. The ribosomal fraction
is the reason: it is about three quarters of this library, where Yeongdok effluent had almost
none. Read every one of these as "on this sample".

**The sample's own assembly is where the efficiency is, and this is the third library to say
so.** By marginal contribution: SILVA takes 79.32 points on 1.05 GB, the sample's own
ribosomal contigs take **7.47 points on 0.007 GB**, and the 16 GB Kraken2 PlusPF database
takes **1.21**. Per byte of reference that is four orders of magnitude between the first and
the last. Which index you consult beats how fast you consult it.

**3.05% of pairs are tier 3** — matched by nothing, not even the sample's own contigs. That
is the floor this tool's distance claims have to live above, and `results/residue_census/`
measures it to be thin rather than hidden: exact whole-library 31-mer counts put the
equivalent Berlin pile at median depth 1, with 32.5% of it fully unwitnessed, below the
~1-in-100,000 floor where neighbourhood grouping dies.

The per-tier table, each tier's own index size, and the operating point every figure was
read at are in [`TABLES.md`](TABLES.md).

---

## 4. The contig level, and the correction to it **[changed]**

### 4a. What the run recorded, and why it was low

`run_s1/contig_identification.json` records `protein_dbs: ["viral"]` from a run whose
configuration declared the viral release **and** Swiss-Prot. `prepare.py` passed one index
while the read cascade got the declared pair, and `classify_contigs.py` then skipped a
declared index absent from disk and exited 0, recording what existed rather than what was
asked for. Both defects are fixed and under test (PR #69); the pass ran before the fix.
This is `results/PROVENANCE.md` **debt 7**, the only debt in that file that moves a number.

[`../redefine_pile/`](../redefine_pile/REPORT.md) re-derived the split at the run's own
operating point — DIAMOND, bitscore ≥ 50, the same call — and opened the index that was not
handed over:

| identification | contigs | of the assembly | of the bases |
|---|---|---|---|
| **re-derived, both declared indexes** | **33,689** | **74.57%** | **78.75%** |
| as the run recorded it | 20,738 | 45.90% | 50.08% |

The index that was skipped names **12,951 contigs** at median **56.1%** identity over median
**87.9%** of the contig — flagellin, ATP synthase, ribosomal proteins, RNA polymerase, by
subject name. The unidentified pile is therefore **11,491 contigs, not 24,442**, and the
dinucleotide-shuffled arm reads **0 of 24,442 at 50 bits** (7 at 40, 2,740 at 30), so the
production threshold sits clear of chance and 30 bits does not.

**The read-level cascade in §3 is unaffected**: it received the declared pair, and
`removed_by_tier` carries `prot_viral` and `prot_sprot` separately in every seed.

### 4b. The fate of every contig

Until now no committed file said what happens to all 45,180 contigs: every result reported a
fraction of a different denominator. [`../contig_fates/`](../contig_fates/REPORT.md) derives
one mutually exclusive partition from committed files, asserted to sum to the assembly in
both contigs and bases.

| fate | contigs | share | bases | share of bases |
|---|---|---|---|---|
| **reported as a viral call** | **742** | 1.64% | 677,038 | 2.62% |
| viral protein hit, refused by the false-call gates | 5,062 | 11.20% | 3,510,876 | 13.58% |
| named cellular, ribosomal or taxonomic background | 14,934 | 33.05% | 8,754,281 | 33.87% |
| named by the protein index the run never opened | 12,951 | 28.67% | 7,410,800 | 28.68% |
| residue: curated family placed | 3,361 | 7.44% | 1,630,570 | 6.31% |
| residue: structural superfamily placed only | 58 | 0.13% | 98,466 | 0.38% |
| residue: a raw call its own control could not keep | 173 | 0.38% | 160,742 | 0.62% |
| residue: nothing reached it | 7,899 | 17.48% | 3,601,004 | 13.93% |
| **total** | **45,180** | **100.00%** | **25,843,777** | **100.00%** |

Three things about this table are worth more than the shares in it.

**The 28.67% slice is a measurement, not a subtraction.** It was previously read as
`45,180 − 20,738 − 11,491`. It is now the distinct contigs of
`../redefine_pile/newly_identified_s1.tsv`, counted at 12,951, and the generator refuses
unless that set is disjoint from both others and the three tile the assembly exactly. The
census and the arithmetic agree, which is a result rather than an assumption.

**The fate is a declared priority order and not a property of the contig.** 2,992 identified
contigs carry two tier-1 routes and 13 carry all three, so the order — a shipped viral call,
then a refused viral hit, then any other name — is a rule, and the overlap census is printed
beside it.

**Two censuses on the viral route differ by nine and the gap is not attributed.** The
evidence table holds 5,804 contigs with a viral protein hit at bitscore 50; the false-call
gates scored 5,795. Which nine differ is not recoverable from committed output, because the
gates commit the count and not the membership, so they sit inside the refused row and are
neither named nor subtracted.

---

## 5. The viral calls, which this run made and did not report **[changed]**

### 5a. The run had them and threw them away

`results/holdout_cascade/` found the withheld genome removed in tier 1 at 66.5% identity
over 620 aa at bitscore 812 and **reported nowhere**, while all three published tools report
it. Two defects in `experiments/classify_contigs.py`, each of which would have survived
fixing the other:

1. **No index knew what it was.** `identified` was a union over every index and no output
   carried which *kind* of index fired, so a RefSeq viral hit and a Swiss-Prot hit were one
   word. The class is now declared as data in `experiments/reference_classes.json` and read
   through a module that **raises for an undeclared index**, because defaulting one to
   background is how the virus was lost.
2. **The evidence table kept one protein row per contig** by maximum bitscore across
   indexes, so the viral row vanished whenever anything outscored it: **4,850 of 5,804 viral
   calls have a higher-scoring Swiss-Prot hit**, 83.6% of them. The key is now
   `(contig, index)`.

The two hid each other, because the run that would have exposed the second is the run that
opened only one index. On this production assembly the fix surfaces **5,804 contigs that
were viral calls the run removed and never reported**, at median 41.1% identity and 0.80
coverage: 52 near-reference, 38 divergent strain, 144 same genus, **2,902 at family level or
looser**, 2,668 below any band in which a name survives. Nothing new is searched, no
threshold is added, nothing extra is subtracted. The withheld genome is reported at
`YP_010771404.1`, 66.5%, 620 aa, 812 bits, coverage 0.4624.

**The 11,491 unidentified contigs still get 0 viral calls, and that is arithmetic rather
than a finding**: the pile is defined as the contigs that failed a search against the same
722,823 proteins the viral route calls from. The fix adds a route over what tier 1
*removed*; it says nothing about the residue.

### 5b. From 5,804 hits to 742 calls

The bare tier is unusable as output: on the 7,046 contigs Kraken2 places outside Viruses —
real non-viral sequence from this same water, membership decided by the nucleotide route so
the protein route under test can fire on it — it reads **17.53%**. Two gates cut that, both
pre-declared before they ran, and both asking the same question: *does anything else explain
this sequence better?*

| stage | calls on this assembly | false-call rate, Kraken2 arm | ribosomal arm |
|---|---|---|---|
| bare protein tier at bitscore 50 | 5,795 | 17.53% | 0.25% |
| after the region contest | 1,133 | 1.561% | 0.073% |
| **after the subject witness — shipped** | **742** | **0.454%** | **0.037%** |

The **region contest** reports a region's viral call only where its best viral HSP beats the
best overlapping cellular HSP. The census is why it works: for 1,142 of 1,235 false calls,
92.5%, a cellular protein explains the same region of the same contig better, at a median
bitscore margin of 109. The **subject witness** refuses a call whose viral subject has a
better cellular explanation over the subject's own matched span — the 50 survivors that fit
no description pattern were host genes deposited in viral records: ubiquitin, elongation
factor 2, a ribosomal protein L19p in an *E. coli* phage. That is a property of the subject,
which the contest cannot see.

**Every ladder rung is identical before and after both gates**, all / RNA / DNA, in-index and
held out, with the withheld genome kept at its published numbers, the shuffled null at 0 and
zero losses on all three positive sets. The witness is a pipeline stage and not only a
measurement: `classify_contigs.py` records the subject span and searches the implicated
subjects against a de-contaminated comparator, and it **refuses to start** rather than
reporting the pre-witness rate under the post-witness label (PR #81). A viral index with no
FASTA, a missing comparator, a *viral* comparator and a FASTA holding none of the named
subjects are four separate refusals. One missing configuration key silently disables the
stage, which is why the census records whether it ran.

**What is left is not all error.** 9 of the 32 surviving false calls are at ≥97% identity to
a named virus, so excluding that stratum the rate is 23/7,046 = **0.33%**, mostly
transposases at 25–50% identity. geNomad's 0.16% is 2.8x away, or 2.1x on the stratified
rate, and that gap stands.

**One quantifier was wrong and the reproduction caught it.** The witness decides on the
contig's **best surviving call**, not per region: `false_call_cut.apply_arms` takes
`max(surv, key=bits)`. Per-region logic reads **768** against 742 with nothing in the rule
changed (`../tool_adjudication/`). Quantifiers are part of a rule.

### 5c. What the gates cost, and who pays

**The whole bill is charged to DNA.** At a measured 20–30% amino-acid identity the bare
protein tier calls 90.6% (29/32) of DNA genomes — above geNomad's 87.9%, VirSorter2's 84.8%
and Jaeger's 84.8% — and the two gates take it to 78.1%: the contest 6.2 points, the witness
6.3. **On RNA in the same band the two gates cost 0.0 points.** Both ask whether a cellular
protein explains the sequence better; a phage, a polinton or a giant virus shares genes with
cellular life, and an RNA virus hands the search one polyprotein. So the 34-fold specificity
gain is paid for entirely in DNA recognition (`../dna_gap/`). The repo's own manifest already
said this would happen — *stated, not separated* — and that run separates it.

**One free move came out of it.** The witness was only ever asked about one region per
contig although the contest returns every region that passed, so a contig whose best row
named a badly-explained subject was dropped whole. Refusing a *row* instead recovers 2 of
160 panel genomes at the band tier and 3 at `id25`, **loses nothing at any of four tiers**,
holds the shuffled null at 0 on five seeds, and costs one contig in two thousand
(0.50% → 0.55%). It is now the default in `viral_calls.calls_from_rows`, with
`--no-witness-fallback` to reproduce the older reports.

### 5d. One index-content gap closed

The protein tier is `viral.1.protein.faa.gz` and nothing else, and **36 of the 82 ICTV
archaeal-host families have zero proteins in it** (`../archaeal_gap/`). Adding those
families' INSDC proteins is **9,963 proteins** — 23,822 of 33,785 fetched were already there,
14,909 by byte-identical sequence — taking the index 722,823 → 732,786, +1.38%. It is worth
**+1 genome of 160 shipped** at three tiers and +3 on the ICTV family holdout, every gain
archaeal and DNA, and it is **free on specificity**: background unchanged to the resolution
of both denominators, shuffled null 0 on five seeds in both arms. The one measured cost is
the family holdout getting leakier, 5.0% → 6.25%.

The prediction that failed is the useful part: one genome was predicted unreachable by any
index content because the gates kill it, and the addition recovers it by giving the contest
a *different* viral subject for the same region. **A gate is a barrier given the subject the
index offered, not an absolute one.**

---

## 6. What the residue is **[changed]**

**11,491 contigs, 25.4% of the assembly and 21.3% of its bases.** The November text reported
this as a size and nothing else. [`../contig_fates/`](../contig_fates/REPORT.md) classifies
every one of them by cause, mutually exclusive, summing to the pile:

| cause | contigs | share of the residue |
|---|---|---|
| curated family placed over its own band's null | 3,361 | 29.25% |
| structural superfamily placed, no family | 58 | 0.50% |
| raw family call withdrawn by its band's null | 113 | 0.98% |
| raw family call only in the uncalibrated 401+ aa band | 60 | 0.52% |
| gene asked, nothing reached it | 5,097 | 44.36% |
| no gene of 60 aa or more was called, so nothing was searched | 2,802 | 24.38% |
| **total** | **11,491** | **100.00%** |

Read it as how far the pipeline got, never as a property of the sequence.

**Nothing in this residue is too short for the instrument.** A 60-residue gene needs 183 nt
and the shortest contig in the whole assembly is 200 nt, the assembler's own floor, so **not
one** of the 2,802 contigs with no gene called is too short to carry the gene the family sort
asks for. On those contigs pyrodigal looked and declined; their median length is 368 nt and
76 are over 1,000 nt. What length does explain is the *rate*: placement runs 20.18% at
≤299 nt to 37.78% at 750–999 nt, so length is a sensitivity ceiling here and not a floor on
whether anything could be asked. The bias has no control: pyrodigal's score is a codon and
GC model, so failing it means "not distinguishable from a shuffle artefact" and never "does
not translate".

**Low complexity is measured and accounts for almost none of it.** Over the 8,130 residue
contigs with no calibrated family call, the tandem-repeat channel's **maximum sits below its
bar** (0.6393 against 0.80), so a repeat shape explains no part of this residue; the
16-mer duplicate channel clears 0.50 on 78 contigs, 0.99% of those read. The reference-free
join test, 95% sensitive on 500 planted joins, fires on **1**. So this is not a
low-complexity pile and not an assembly-artefact pile.

**A mobile-element shape can only be asked where something was placed.** 64 genes on 64
contigs carry a Pfam family described as transposase, integrase or plasmid-borne. That is a
floor from a non-exhaustive word list, and it is **undeterminable for the other 8,130**: with
nothing placed there is no description to read. It is reported for the placed residue and is
not a category of the partition.

**What the placed part is**: 3,437 genes standing over their own band's null in 1,505
families, headed by bacterial envelope and transport — `Campylo_MOMP` 234 genes,
`HemolysinCabind` 69, `Porin_4` 37, the two phasins 62 between them. The committed viral
vocabulary fires on 12 genes in a structural role.

**Two things were never asked, and neither is a negative.** A structural profile was asked
about 253 of the 11,491 — `../structure_sort/` ran on the earlier long-contig residue — so
its 58 contigs are a **floor** on what that stage would reach, and costing the full ask is
most of a day of compute. And the 401+ aa gene band has no control at all: a dinucleotide
shuffle cannot leave a long ORF, so it drew 1 null gene in 8,299 over three replicates, 152
genes sit in it, and for 60 contigs that is the only raw call there is. This is why the two
contig bands above 1,000 nt read lower than the four below them. SPEC §12.8 carries the
experiment that fills it.

**A stricter reading of the same bar is committed and moves this table.** Read band-wide
rather than matched on model length, placement is 1,902 contigs rather than 3,361 and
`nothing reached it` becomes 9,531. The matched reading is the one used above and it is the
one that flatters the stage; both are in `../family_floor/`.

**And 733 of these contigs are called viral by geNomad or Jaeger where this tool, having
scored all 11,491, calls 0** (SPEC §12.16). That is not a cause — those contigs sit inside
the rows above — but it is reach this partition does not have, and it is the largest open
item about the residue.

---

## 7. What this library itself contains

Every figure in this section is in [`TABLES.md`](TABLES.md).

**Nothing is pointed at a person, and the page says so rather than scoring it.** Of the
leftover mates carrying a named relative at all, none points at a record whose host is
human-associated, and host confidence never exceeds 0.30 across the matched records, so no
relative is close enough for its host label to transfer. The closest resemblance in the
residue is 96.3% identity over **31 amino acids**, a ratio of small integers, printed with
that length beside it.

**The watchlist fires low, with its control beside it.** The highest row is *Leptospira* at
about one pair in 44,000; 9 of 44 taxa are detected at the working confidence; the same panel
over composition-matched shuffled reads detects 23 of 44 at confidence zero and **none** at
the working setting. The shuffled arm is why the detected rows are readable at all.

**At contig level the gene-by-gene asymmetry reproduces on a third library.** Fourteen of
thirty-four assembled viruses sit below 90% protein identity to their closest published
protein. Within one contig the genes disagree by a median **8.6 points** against **0.95** on
contigs that match their reference, so a single identity per contig reports whichever gene
won on bitscore. By role, divergent against near-reference: polymerase 80.9 / 98.6,
maturation 83.0 / 96.3, coat 81.5 / 98.7 — the same ordering, drawn by the same code.

**The chimaera flag carries almost no information here either**, and it ships beside the
contiguity claim because a longer contig that is wrong is worse than a short contig that is
right. Over the contigs it *could* fire on it reads 100% on the divergent arm against 84.6%
on the near-reference control, which is what its own bias row says: it tracks how the
assembler joined genes, not how far they sit from a reference. Nothing is dropped on it, and
both denominators are printed because the unconditional pair (40.0% against 36.7%) invites
the reading that the flag separates the arms a little.

**Two stages are absent with reasons rather than estimated.** The cross-plant stage refuses
because Szeged is not one of the thirty-two plants in the panel and no library from this
plant is, so there is no within-plant stratum; searching it against the existing 530 would
measure how far Hungary is from four other continents, which is a real quantity and not the
one the stage reports. The calibration ladder was not requested here, so **no
sensitivity-at-divergence figure may be read off this page** — it was run on this same
library in [`../prod_SRR34217566_oneshot/`](../prod_SRR34217566_oneshot/REPORT.md), where
tier 1 removes 100% of spiked material at no divergence and 3.4–16.4% at 30%, and where the
spread *between* genomes is wider at every rung than the spread between seeds.

---

## 8. How it compares with the published tools **[changed]**

The November text made no comparison. Four directories now do, and one of them withdraws a
headline this project had been quoting.

**On real post-snapshot divergence** (`../public_bench/`): 934 genomes deposited after every
tool's database snapshot, over four index dates including one with all 76 query families
removed. Whole-genome, hapax **97.5%** (RNA 93.8) against geNomad's **86.4%** (RNA 88.1, DNA
83.7) and Jaeger's 58.0% at defaults, 48.7% relaxed. On the family holdout hapax still
calls 93.0% whole-genome and 85.6% of RNA with the shuffled arm flat at 0.0%.

**THE RETRACTION.** `../bench_matched/` publishes geNomad at 35.6% on divergent RNA and
Jaeger at 0%. **Neither reproduces on real divergence**; geNomad is slightly *better* on RNA
than DNA there, the opposite sign; and both published figures were artefacts of uniform
random substitution. The ~11-point overall margin survives. The "far better on distant RNA"
framing does not, and must not be quoted from this page or any other.

**A time split is not a divergence split**, which is why that benchmark needed four index
dates: at the 2024 index 26.3% of the query set still has a ≥95% identity hit and the median
is 68.6%, where the family holdout reads 4.1% and **44.8%** — the only arm at this project's
measured 47.8% operating point. The leak census fired on the first arm it was pointed at and
is now run before any held-out claim.

**On real sequence at 20–35% identity** (`../distant_range/`), with distance made by removing
relatives from the index rather than by mutating the query, the verdict splits and half of it
is a loss. **On DNA the shipped cascade is behind**: 78.8% against geNomad's 87.9% at 20–30%
and 95.6% against 97.8% at 30–35%, and behind Jaeger's defaults at 20–30% too. **On RNA it
keeps everything**: 100% against 90.3%, and 97.7% against 86.0%. `../dna_gap/` then showed
the DNA deficit is this tool's own false-call rule and not its search (§5c).

**Why the RNA margin exists, and where it stops** (`../rna_margin/`): it is a
**narrow-evidence** margin, not an RNA margin. It is +6 of 36 against geNomad and +9 of 36
against VirSorter2 among genomes with at most one protein having a surviving relative, and
**zero** among genomes with five or more. The causal arm: giving hapax a two-region
requirement costs 36.5 points of RNA retention and 6.5 of DNA, 89 on single-gene genomes. The
mechanism is structural and visible in geNomad's own gene table — its decision is marker
enrichment over genes with a minimum gene count beside it, and an RNA virus is one
polyprotein. No threshold fixes a statistic with one observation.

**Specificity is where this tool loses and the loss is not softened.** On plasmid fragments
38.1% before the region contest and **18.9%** after, against geNomad's **0.6%**. On real
non-viral background from this water, 0.454% against 0.16%. The nulls run the other way:
geNomad calls 3.2% of shuffled genomes (6.6% at 3 kb) where hapax reads 0.0% at every date
and band.

**And the 742 calls adjudicated** (`../tool_adjudication/`), with each tool's own scored
census as the denominator because a contig a tool never scored is a refusal and not a miss:
**14** were scored by all three comparators and called by none, **123** by the two whose
scored sets are established, **383** by no comparator once refusals are allowed for — and
the gap is **length floors, not disagreement**. The hapax-only calls are **shorter, not more
divergent** (median 430 nt / 46.7% identity against the shared calls' 729 nt / 43.1%), and
mobile-element shapes are 3.4x over-represented in them. A Pfam viral-role family fires on
15 of 383 hapax-only calls against **0** of 383 length-matched real non-viral contigs, 0 on
three shuffled nulls and 99 of 359 shared calls. **No novel family is established and none
can be** by this route: a placement is in a known family, and placement is database
proximity.

---

## 9. What changed since the pass, in one place

| # | what the November text said | what the record says now |
|---|---|---|
| 1 | "identification names 45.9% of those contigs and 50.1% of their bases" | **74.57% / 78.75%.** The split ran against one of two declared protein indexes; `../redefine_pile/` opens the other at the same operating point. `PROVENANCE.md` debt 7 |
| 2 | the unidentified pile is 24,442 contigs | **11,491.** Everything derived from the pile moves with it; §6 |
| 3 | the pile is a size, with no account of what it is | **six exclusive causes summing to 11,491**, and nothing in it is too short for the instrument; §6 |
| 4 | no viral calls are reported | **5,804 hits, 742 reported calls** after two pre-declared gates; §5 |
| 5 | no false-call rate for the viral route | **17.53% → 1.561% → 0.454%** on real background from this water, with the DNA cost of the gates separated; §5b, §5c |
| 6 | no comparison with published tools | four benchmark directories, and `bench_matched/`'s RNA headline **withdrawn**; §8 |

Nothing in this file is a quiet deletion: each old reading is above with the measurement
that replaced it, and the directories that produced both are committed.

---

## 10. What a person had to supply, and what the run refused

Seven refusals, every one correct. The table is the ledger; the three worth reading are below
it.

| # | where | what it refused | what was supplied | right? |
|---|---|---|---|---|
| 1 | `library_facts.resolve_args` | every stage, on an accession with no entry | a committed entry in `experiments/libraries.json`: the archive's facts, the read paths and the two panel pointers, each with its basis | Yes, and it is the one refusal a new library cannot avoid |
| 2 | `stage_refs.resolve` | the truth-panel, positive-control and cross-plant stages | `truth_panel: null`, `crossplant_panel: null` and `positive_control_absent_because`, each with a reason | Yes. Absent with a reason is not zero recovery |
| 3 | `experiments/trim_from_prefix.py` | naming a mate-2 trim, on an ample measurement | `--trim-r2 0` with the measurement as its written basis | Yes, and it is the most interesting result of the pass |
| 4 | the classify preflight | the whole run, 3 minutes in | nothing: the preflight itself was wrong | The ordering was right and the check was wrong |
| 5 | `nontemplate_prefix_map.py` | the prefix measurement, 29 minutes in | `--libraries` in place of `--r1/--r2` | Yes. That script resolves read paths through the registry so a caller cannot point it at one library's reads while reading another's facts |
| 6 | nothing | nothing: the per-gene workup reported `0 divergent contigs, 0 near-reference controls` and DIAMOND then exited on a blank query | the taxa stage's output in place of `strains.json` | **No.** The one fault in the pass that did not announce itself |
| 7 | `hapax run`, after every stage of seed 1 | writing a page, on a second committed file the renderer reads | `results/web/controls.json` in the payload | Yes, and it is refusal 5 one import further out |

### The trim cannot be inherited, and this time the measurement was good

The one fact production cannot carry across libraries is how much non-template 5' sequence
to cut from mate 2. Berlin's is 14 nt, measured; a silent default of 14 on a library with no
prefix deletes fourteen real bases from every mate, in the direction of less recognition.

Over 5 x 100,000 pairs this library anchored **17,930 to 18,192 mate-2 reads per seed**, nine
times the floor and two orders of magnitude more support than Yeongdok, and read a mate-2 5'
clip **mode of 0 in 5 of 5 seeds**. It refused anyway, on two of its four conditions: the
mode holds only **21.4–21.9%** of anchored reads against a floor of 25%, and mate 1's mode is
0 as well where the rule requires the two to differ. Both are the same observation — the clip
histogram is **flat**. Mate-2 5'-minus-3' mean runs +4.96 to +5.06 against mate 1's −3.08 to
−3.25, an excess with no spike under it. A fixed length of non-template sequence makes a
spike; priming and end quality make a tail.

So the refusal is correct and the reading is clear: **this library has no non-template prefix,
and "no prefix" is not a prefix of length zero.** The rule is written to detect a prefix and
cannot certify its absence, which is why a person states the 0. The bias runs the safe way:
adapter read-through clips 3' ends and inflates the within-read control, so every failure of
this test errs towards refusing to trim. `--trim-r2-basis` now exists so the sentence travels
with the value into the run config and onto the page.

### Two files in one run directory answer to the word strains

`divergent_contig_workup.py --strains` documents `known_strain_divergence_s*.json` and reads
it under a `taxa` key. The package passed it `strains.json`, which is the `strains` stage's
own output and a read-level table with no such key. Both sides are a `Path`, so nothing a
type checker reads was wrong and nothing raised: selection found no contig in either arm, the
ORF file came out empty, and DIAMOND exited 1 on a blank query after eleven stages. The log
line was `0 divergent contigs, 0 near-reference controls`, **which is a statement about the
water**. With the file the script documents there are 15 divergent contigs and 30
near-reference controls here.

It is the fault worth keeping, because it is the only one that produced a plausible number
rather than a traceback, and because the standing rule covers it exactly: a plausible zero
and an absent measurement look identical, so an empty search is recorded as a census.
`divergent_contig_workup.py` now writes that census and runs no search rather than handing
DIAMOND an empty file, and `tests/test_stage_inputs.py` compares the filename the package
passes against the filename each script's `--help` declares, for every file-valued flag in
the glue.

### What a person did not have to supply

The part that had been written into about twenty scripts as a default. The mate-2 trim was
measured on the instance against SILVA before the expensive half of the pass and came back 0,
which is the answer a Berlin default would have got wrong by fourteen bases. The seed stride
was measured off the read count at 2,500,000 pairs, 200,000 read per seed, where Berlin's
committed stride would have crowded all five seeds into part of this library. The archive
states a 150 nt read and the file is 151, and the table prints both sides and which one ran
rather than reconciling them.

What remains hand-written is the registry entry itself. Most of it is sample facts the
archive answers for and panel pointers that are absences with reasons; letting the run
configuration carry the panel pointers too would leave an accession and a pair of FASTQs as
the whole input. That is not done here, and the Methods numbers for this library are still
unwritten: twelve of the fifteen entries print their design and say that no number is
recorded for this water.

---

## 11. What reading the page found

The stages exited zero on every seed and the generator refused nothing. Thirteen faults were
found by **reading the page the run produced**, and not one of them would have been found by
reading an exit code. Each is now covered by a test, asserted where the quantity is computed,
or made impossible by resolving a declaration against the run instead of asserting it.

They fall into three shapes, and the shapes matter more than the count.

**A declared absence that was false.** The distance spectrum — the figure the whole class-A
output *is* — drew nothing and said "the spectrum stage was not run on this library", with
1.7 MB of that stage's output sitting in the run directory next to it. `inputs.spectrum` is
required to be exactly one of a path or `{"not_run": reason}` so that nobody-said and
does-not-apply cannot render the same, and a hardcoded `not_run` satisfied that contract while
being false. It now resolves by looking in the run directory. This is the harder direction to
notice: an input declared present but absent is a refusal and the generator raises; an input
declared absent but present renders as scrupulousness, in the register the rest of the page
uses for genuine limits. Also here: the controls that said their stage had not run, the ring
legend for marks that were not drawn, four table sections whose files had moved, and a third
of the Methods table — 28 of 90 rows reading "Not measured on this library", nine of them
describing a *procedure* (which control arm a figure carries, which way its bias points) that
holds whatever water is in the tube. Each such row now carries a committed design sentence
printed on every page, and says that the number is not recorded for this library rather than
that nothing was measured. The two are different claims and the page was making the stronger
one.

**A number computed and discarded.** The chimaera flag, computed for both arms, kept in the
payload and read by no line of the renderer — the one Methods entry nothing cited, which the
build reports and no test failed on. Surfacing it exposed a second fault in the number: it can
only fire on a contig with two or more named genes and the summary divided by every contig in
the arm. Both denominators are written out now, the conditional one is `None` rather than
`0.0` where nothing was testable, and the numerator is asserted against its own denominator.
Also here: the borrowed-correction flag, the closest row's own alignment length, and a
measurement that rendered as its own absence — a bare number where the calibration table
expected a mean and a standard deviation, whose fallback is the same dash it uses for *not
measured*, so `frame_identifiable_frac` printed empty cells on both arms at 0.1615 against a
null of 0.0950 with "calibrated" beside them.

**A sentence true of another library.** Ten of them. The heading read "untreated wastewater"
where the archive does not say influent or effluent and the ribosomal fraction differs by two
orders of magnitude between them. The watchlist panel read "No row reaches 1 pair in 100,000"
directly under its own top row of 1 in 44,000. The composition ring read "0% of that is
viral" above a table listing eight named virus taxa and 448 reads. The host paragraph
identified "those 0 reads" as enteric viruses "matched over about 34 amino acids", an
alignment length measured on another library in a sentence whose own number was zero. The
cannot-move table priced the mate-2 trim as "two measured runs, 14 and 16, 1.7 points apart"
on a page whose own trim is 0. The spectrum's reading note quoted a 12.8-point gene spread
from an 11,361-contig pile elsewhere where this run measured 8.6 against 0.95 and had printed
both two sections above, and taught a three-colour code for rings over a count of zero. The
interval widening said "measured over all 8.7 million pairs" with "borrowed" in the final
clause. And the linkage stage's bias statement told a library of two 151 nt mates that its
mates were 93 and 107.

The convention this repo arrived at for numbers, and then for the vocabulary file, had not
reached the renderer's own prose — and the claims beside a number are usually larger than the
number. Each reason that is general now prints everywhere; each number is stored under the
accession it was measured on.

Two more were structural. **A directory is not a seed**: fetching the run while its last seed
was still going left four manifests and a fifth directory holding one file, and the stage
census read "0 of 5 complete" off that while the cascade table two sections above correctly
said four. Counts are now over the seeds that produced a manifest. **The named band lost every
Kraken2 tier to a database release date**: `fetch-db` names each directory after the release,
so the tiers arrive as `k2_viral_20261022.d`, two panels held a literal map keyed on the
undated names, nothing matched, and every Kraken2 read moved into recognised-but-unnamed — the
band reading 2.24% against the cascade's own 4.07% while a reconciliation panel went on
printing "agrees with the row above" beside two figures fifteen points apart. A tier is now
classified by what it is, with an unrecognised one reported as unknown rather than defaulting
into the larger band. Two faults in the same figure came out with it: a sub-label blaming
artefact filters that had removed 0.61% for a 14.18% band, and a ribosomal band carrying its
index's own reach while the band beside it was computed from marginals, so the stacked parts
summed to more than the stack. Every band is a marginal now and the five are asserted to sum
to the library, because a stacked bar normalises by its own total and will draw any set of
numbers as a full width.

---

## 12. Cost and wall clock

[`LEDGER.md`](LEDGER.md) carries the table, generated by `experiments/run_ledger.py` from the
committed launch manifests and each instance's own writes to S3. Every figure there is a
**lower bound**: a terminated instance leaves `describe_instances` within hours and every one
of them had already gone, so the gap between an instance's last upload and its terminate call
is not recoverable and is not estimated.

The pass that produced the committed result is the last row, `r6i.2xlarge` on-demand with a
300 GB volume, at **$3.82 for five seeds** against its launcher's own projection of $6.39 and
the 720-minute dead-man timer's worst case of $6.36. The five seeds took 65.2, 65.9, 66.1,
68.7 and 68.3 minutes, so a seed is about an hour on eight cores. The eight launches before it
cost **$5.76** between them and every one bought a defect in staging rather than in the
pipeline; the two that wrote nothing to S3 at all died before their first upload. That is the
cost of a one-command path being genuinely one command: each failure was a line in a shell
script that only a clean machine could expose.

Everything in §4b, §5 and §6 was derived on 4 vCPU in a container for **$0**.

---

## 13. Provenance

- `launch_i-*.json`, one per launch, keyed by the commit the payload was built from. The
  launcher refuses to ship a dirty tree, so the commit identifies the code that ran.
- `LEDGER.md` and `ledger.json`, generated, with the rate table and the date it was taken
  written into the script rather than queried, so regenerating the table cannot re-price this
  run.
- [`TABLES.md`](TABLES.md), generated by `experiments/report_prod.py` from the run
  directories. No number in it is typed by hand.
- `nontemplate_prefix/nontemplate_prefix_s{1..5}.json`: the trim measurement, which refused,
  with the rule it applied and the direction of its bias.
- `run_s{1..5}/library_measured.json`: what the launcher measured off the FASTQ before any
  stage ran, which is the only answer to what the reads are as against what the archive says.
- `run_s{1..5}/manifest.json`: per seed, the git SHA, the script content hash, the parameters
  and the per-stage status and timings. **Read the per-seed manifest rather than the
  directory**: the pages were rebuilt in-container at a later commit than the one the stages
  ran at, and each page records both.
- `pip_freeze.txt`, `run.toml`: the environment and the configuration.
- The contig-level and residue-level partitions are `../contig_fates/`, derived from committed
  files by `experiments/contig_fates.py` with its own manifest; `tests/test_contig_fates.py`
  re-derives both and fails if either stops summing, if any two categories overlap, or if this
  report stops quoting what the JSON says.

The pages in this directory were rebuilt in-container rather than taken from the instance. The
run executed at the commit in its manifests; every fault in §11 was found by reading what that
build produced and fixed after it. Rebuilding is what CLAUDE.md's rule about a provenance
change forcing a re-run asks for, and it is free: the page generator reads committed result
files and takes about two seconds a seed.

**The one thing this record still cannot claim** is that the pipeline reproduces end to end:
re-running the cascade on this library is hours of compute and indexes this container cannot
hold. What has been reproduced from clean is the stage that decides the output — the shipped
742-call set, re-derived from both indexes re-fetched with every gate imported, landing on
every integer PRs #77 and #79 committed (`../tool_adjudication/`) — and the read-level
cascade, which agrees to the digit with
[`../prod_SRR34217566_oneshot/`](../prod_SRR34217566_oneshot/REPORT.md) across a refactor of
the driver.
