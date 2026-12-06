# What happened to all 45,180 contigs, and why each of the 11,491 is unidentified

**Nothing here is re-run.** Two mutually exclusive partitions are derived from committed
files, each asserted to sum to its own total: the **fate** of every contig the production
assembly produced, and the **cause** for every contig the cascade left unidentified. The
tables are [`TABLES.md`](TABLES.md), generated from
[`contig_fates_s1.json`](contig_fates_s1.json) by `experiments/contig_fates_tables.py`;
the per-contig row dump is [`contig_fates_s1.tsv`](contig_fates_s1.tsv), one line per
contig with its fate, its cause and the tier-1 routes that fired on it.

**Neither partition is a novelty score and neither is an accuracy.** Every category is an
identification statement or the absence of one. `nothing reached it` means no instrument in
this cascade named it, which is not a claim that it is new (SPEC §11.1), and there is no
independent label for any contig here, so every number is a count at the operating point
its own stage declares.

## Why it exists

Every other result in this tree reports a fraction of a different denominator — read
pairs, identified contigs, genes asked, the pile before or after its redefinition — so no
committed file said what happens to all 45,180 contigs. The shipped report
([`../prod_SRR34217566/REPORT.md`](../prod_SRR34217566/REPORT.md)) quoted a 24,442-contig
pile that [`../redefine_pile/`](../redefine_pile/REPORT.md) had already replaced, and the
one quantity that bridged the two was being worked out by subtraction. It is counted here
instead.

## The fate of the assembly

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

The base column is a check as well as a reading. Those lengths come from two different
committed files — a row dump for the pile, the evidence table for everything named — and
their sum is asserted against the assembly's own 25,843,777, so a file read with the wrong
key fails the script rather than shifting a share. Identification re-derived over both
declared protein indexes is **33,689 contigs, 74.57% of the assembly and 78.75% of its
bases**, against the **45.90% / 50.08%** the run itself recorded with one index open.

**The 28.67% slice is now a measurement rather than a subtraction.** It is the set of
contigs named by the Swiss-Prot index the run declared and `prepare.py` never handed over
(`results/PROVENANCE.md` debt 7). The earlier reading of it was
`45,180 − 20,738 − 11,491`. Here it is the distinct contigs of
[`../redefine_pile/newly_identified_s1.tsv`](../redefine_pile/newly_identified_s1.tsv),
counted directly at **12,951**, and the script refuses unless that set is disjoint from
the 20,738 the cascade named and from the 11,491 that survive, and unless the two together
tile the committed 24,442 exactly. They do. The arithmetic and the census agree, which is
the result rather than the assumption.

**The fate is a declared priority order, not a property of the contig.** 2,992 identified
contigs carry two tier-1 routes and 13 carry all three, so a contig with a viral protein
hit and an rRNA match has to be put somewhere; the order is a shipped viral call, then a
refused viral hit, then any other name, and the full overlap census is table 2. A contig
in `named cellular, ribosomal or taxonomic background` is one no viral route reached, not
one proved to be cellular.

**Two censuses on the viral route do not line up and the gap is not attributed.** The
evidence table holds **5,804** contigs with a viral protein hit at bitscore 50; the
false-call gates scored **5,795**. Which nine differ is not recoverable from committed
output, because the gates commit the count and not the membership, so the nine sit inside
the refused row and are neither named nor subtracted.

## Why each residue contig is unidentified

| cause | contigs | share of the residue |
|---|---|---|
| curated family placed over its own band's null | 3,361 | 29.25% |
| structural superfamily placed, no family | 58 | 0.50% |
| raw family call withdrawn by its band's null | 113 | 0.98% |
| raw family call only in the uncalibrated 401+ aa band | 60 | 0.52% |
| gene asked, nothing reached it | 5,097 | 44.36% |
| no gene of 60 aa or more was called, so nothing was searched | 2,802 | 24.38% |
| **total** | **11,491** | **100.00%** |

Read it as how far the pipeline got. Three readings follow, and the first is the one that
answers the question the shipped report was asked.

### Nothing in this residue is too short for the instrument

The intuitive account — the residue is short junk the gene caller cannot work with — does
not survive the arithmetic. A 60-residue gene needs 183 nt. The shortest contig in the
whole assembly is **200 nt**, which is the assembler's own floor, so **not one** of the
2,802 contigs with no gene called is too short to carry the gene the family sort asks
for. On those contigs pyrodigal looked and declined. Their median length is 368 nt, and
76 of them are over 1,000 nt.

What length does explain is the *rate*: placement runs 20.18% at ≤299 nt to 37.78% at
750–999 nt (`../family_floor/TABLES.md`), and a 400 nt contig carries one short gene whose
call the control can barely keep. So length is a sensitivity ceiling on this residue and
not a floor on whether it could be asked at all. The 2,802 are contigs whose coding model
score did not clear pyrodigal's own bar at 60 residues — a bias with no control here,
because that score is a codon and GC model, so failing it means "not distinguishable from
a shuffle artefact" and never "does not translate" (`../unknown_census/REPORT.md`).

### Low complexity is measured, and it accounts for almost none of it

Two per-contig channels over the 8,130 residue contigs with no calibrated family call,
each with its bar stated:

| channel | bar | contigs read | median | max | over the bar |
|---|---|---|---|---|---|
| `kmer16_duplicate_frac` | 0.50 | 7,869 | 0.0000 | 0.8811 | 78 |
| `tandem_identity` | 0.80 | 7,869 | 0.3145 | 0.6393 | 0 |

**The tandem channel's maximum over every contig in the pile sits below its bar**, so a
repeat shape accounts for no part of this residue; the duplicate-k-mer channel accounts
for at most 78 contigs, 0.99% of those read. A further 261 carry no reading. The
reference-free join test, 95% sensitive on 500 planted joins, fires on **1**
(`../unknown_census/REPORT.md`), so this is not an assembly-artefact pile either.

### A mobile-element shape can only be asked where something was placed

64 genes on 64 contigs carry a Pfam family whose description is transposase, integrase or
plasmid-borne — `DDE_Tnp_1` 11, `HTH_Tnp_1` 4, `DUF772` 3 and a long tail. That is a
floor, read off a description with a non-exhaustive word list, and it is **undeterminable
for the other 8,130 contigs**: with nothing placed there is no description to read. So
mobile-element shape is reported for the placed residue and is not a category of the
partition. The same word list over the shipped viral calls finds the shapes 3.4x
over-represented among the calls no other tool makes
(`../tool_adjudication/REPORT.md`), which is where that measurement belongs.

### What the placed residue is

3,437 genes stand over their own band's null in 1,505 families, and the head of the
distribution is bacterial envelope and transport: `Campylo_MOMP` 234 genes,
`HemolysinCabind` 69, `Porin_4` 37, `Phasin` and `Phasin_2` 62 between them, `SusD_RagB`
20. The committed viral vocabulary fires on 12 genes in a structural role — coat 6, capsid
4, maturation 2 — and on 10 polymerases and 7 helicases, which are not role-specific. This
reproduces `../unknown_census/`'s reading of the same pile by a different route.

## What was never asked, which is not a negative

- **The structural profile asked 253 of the 11,491.** `../structure_sort/` ran on the
  322-gene long-contig residue of the earlier family sort, not on the 9,071 genes the
  floor-free run asks. Its 58 contigs are therefore a **floor** on what a structural
  profile would reach on this residue, and the 11,238 it never saw are not evidence that
  it would reach nothing. Costing the full ask: ProstT5 at 16.3 ms a residue over 5,634
  genes is most of a day of GPU-free compute (`../structure_sort/REPORT.md`).
- **The 401+ aa gene band has no control.** A dinucleotide shuffle cannot leave a long
  ORF, so that band drew 1 null gene in 8,299 across three replicates and carries no bar.
  152 genes sit in it, and for **60 contigs** that is the only raw call there is, so they
  are uncalibrated rather than failed. This is why the two contig bands above 1,000 nt
  read lower than the four below them. SPEC §12.8 carries the experiment that fills it:
  about 90 replicates with genes filtered to the thin bands before the search.
- **733 of these contigs are called viral by geNomad or Jaeger and by nothing here**
  (`../tool_adjudication/REPORT.md`, SPEC §12.16). Those are not a cause — they sit inside
  the rows above — but they are the measured reach this partition does not have.

## Reproducing it

```sh
python3 -I experiments/contig_fates.py \
    --out results/contig_fates/contig_fates_s1.json \
    --table results/contig_fates/contig_fates_s1.tsv --seed 1
python3 -I experiments/contig_fates_tables.py \
    --json results/contig_fates/contig_fates_s1.json \
    --out results/contig_fates/TABLES.md
```

Seconds on one core, no spend, no network. Every input is a committed file and every rule
is a set operation, so `--seed` is a label: it names the seed of the upstream directories,
all of which commit seed 1 only. `tests/test_contig_fates.py` re-derives both partitions
and fails if either stops summing, if any pair of categories overlaps, or if the prose
above stops quoting what the JSON says.

## Bounds

- One library on one date. The same plant eight months apart moves its identifiable
  fraction from 22.7% to 40.7% (`../dna_rna_pair/`), so no share here is a statement about
  Szeged, about Hungary or about wastewater.
- Contig-level throughout, and not the read-level 94.10% the cascade reports. The two
  denominators answer different questions and are not comparable.
- The residue causes inherit every upstream operating point: Pfam's gathering cutoff with
  a per-gene-length null, pyrodigal at 60 residues, DIAMOND at bitscore 50, SCOPe
  ASTRAL-40 at cognate's matched 1e-3 threshold. Moving any of them moves this partition,
  which is the honest form of the claim and not a weakness in it.
- `results/family_floor/` reports a stricter band-wide reading of the same placement bar:
  1,902 contigs placed rather than 3,361, which moves `nothing reached it` to 9,531. Both
  readings are committed; this partition uses the matched one, which is the reading that
  flatters the stage, and says so.
