# Half the unidentified pile was identifiable, and the family headline was mostly that half

Seed 1, CPU, $0. `experiments/redefine_pile.py` (133 s of DIAMOND on 4 threads, plus 110 s
for the shuffled arm) and `experiments/pile_definition_effect.py` (no search; arithmetic
over the committed call table). Numbers in `redefine_pile_s1.json` and
`pile_definition_effect_s1.json`; manifests beside them.

## The defect, which is two defects

`results/prod_SRR34217566/run_s1/contig_identification.json` records

```
"protein_dbs": ["viral"]
```

from a run whose config declared `protein = viral.dmnd` **and** `sprot = sprot.dmnd`. One
word, in the stage that defines the 24,442-contig pile tiers 2 and 3 are entirely about.
Both halves of the cause are in this change:

1. **`src/hapax/prepare.py` passed one index.** The call read
   `"--dmnd", cfg.database("protein")`, while the read-level cascade (`hapax.cli`) is given
   the declared ordered pair. Swiss-Prot was fetched, declared, pinned in `TOOLS.md`, and
   never handed to the stage that defines the pile.
2. **`experiments/classify_contigs.py` skipped silently.** `if not db.exists(): continue`,
   so even the correct pair would have been reduced to whichever half was on disk, with the
   stage exiting 0 and `protein_dbs` recording `[d.stem for d in args.dmnd if d.exists()]`
   — what existed, not what was asked for, in the one field a reader could have checked it
   against. That is `loud.py`'s rule 1 in the one stage that had no preflight, and the kind
   `results/fail_loudly_audit/` was written to find.

Fixing either alone leaves a run that still measures against the wrong indexes, so
`tests/test_contig_indexes.py` holds both, plus a tripwire on the deleted line.

## What the pile actually was

Re-derived against Swiss-Prot at the run's own operating point (DIAMOND blastx,
`--sensitive`, `--max-target-seqs 1`, bitscore ≥ 50 — the same call, the same nine columns):

| | contigs | bases | ≥1,000 nt |
|---|---|---|---|
| pile as committed, defined against `viral` | 24,442 | 12,901,582 | 1,597 |
| **identified by Swiss-Prot at 50 bits** | **12,951 (52.99%)** | 7,410,800 (57.44%) | 1,121 |
| pile re-derived against `viral` + `sprot` | **11,491** | 5,490,782 | **476** |

**Half of what this tool called unidentified was identifiable by an index it had been given
and did not open.** These are not marginal hits: median identity **56.1%** to the nearest
Swiss-Prot protein (p10–p90 35.0–85.3) over a median **87.9%** of the contig. The subject
names say what it was — `FLA` 100, `NIFJ` 76, `ATPA`/`ATPB` 76/73, then `RL10`, `RS3`,
`RS1`, `EFG`, `RL2`, `RPOB`: flagellin, pyruvate-ferredoxin oxidoreductase, ATP synthase,
ribosomal proteins, RNA polymerase. Bacterial housekeeping, named at face value.

**The one production headline this moves arithmetically.** Contig identification was
reported as `identified_frac` 0.4590 and `identified_bases_frac` 0.5008. With both declared
indexes it is **0.7457 of contigs and 0.7875 of bases** — so the assembly this tool called
"45.90% identifiable" is 74.57% identifiable by the indexes it was handed, and the
unidentified fraction falls from 54.10% to **25.43%**. This is a contig-level figure and is
*not* the read-level cascade's removal fraction (94.10% on this library), which is a
different instrument over reads and cannot be derived from contigs. Everything else
downstream of the pile — the tier-2 census, the blind-spot, ranking and public-health
stages — is computed inside a production run and is not restated here; `PROVENANCE.md`
debt 7 lists what is still owed.

**No re-run of the nucleotide tiers was needed and none would change this.**
Identification is a union over routes, so adding an index can only move contigs *out* of
the pile; the committed pile already carries Kraken2's and SILVA's verdicts per contig in
`removal_evidence.tsv`. The 16 GB Kraken2 database is not on this machine and is not
required for the claim. What this therefore says nothing about is the 20,738 contigs
already identified: the denominator here is the pile.

### The operating point, and the null that makes it readable

Contigs of the pile identified by Swiss-Prot, against a dinucleotide-shuffled arm of the
same contigs through the same search (`shuffle_control.shuffle_arm`, imported; 24,442 of
24,442 shuffled, 0 refused, 0 identical):

| bitscore ≥ | real | shuffled |
|---|---|---|
| 30 | 68.03% | **11.21%** |
| 40 | 56.91% | 0.03% |
| **50 (production)** | **52.99%** | **0.00% (0 of 24,442)** |
| 60 | 49.17% | 0 |
| 80 | 42.33% | 0 |
| 100 | 35.92% | 0 |

The zero at 50 is a **census**, not an empty search: the same null fires 7 contigs at 40
and 2,740 at 30, and its best score anywhere is 43.5 bits. So the production threshold sits
clear of chance and 30 bits does not — a 68% figure at 30 bits would be 11 points of noise.

## What it does to the family-placement headline

`results/family_sort/` scored the pile's 1,597 contigs of ≥1,000 nt. 1,121 of those leave.
Restricting its committed call table to the surviving contigs is exact — the re-derived pile
is a subset, so every gene already carries its call against the same atlas at the same
cutoffs — and needs no second HMM pass, which is also the only way to avoid mixing an atlas
difference into a pile-definition answer. The committed census recomputes exactly from the
committed table first (`harness_check`: 2,722 genes, 2,225 placed, 0.8174, 210 pairwise).

| | before | after |
|---|---|---|
| genes scored | 2,722 | **542** (−80.1%) |
| contigs scored | 1,521 | 400 |
| **placed at Pfam's gathering cutoff** | **81.74%** | **35.79%** |
| placed at E < 1e-3 | 86.63% | 49.08% |
| distinct families | 880 | 148 |
| ribosomal-protein genes | **435** in 45 families | **0** |
| `role = ribosomal` calls | 465 | 0 |
| **viral structural role calls** | **3** | **3** |
| pairwise-significant genes | 7.71% | 10.70% |
| contigs with every gene placed | 1,113 (73.2%) | 128 (32.0%) |
| contigs with no gene placed | 246 (16.2%) | 236 (59.0%) |

**81.74% was mostly the half that should not have been in the pile.** The removed genes
place at **93.17%** at the gathering cutoff; the residue places at 35.79%. Pfam was being
asked to recognise bacterial housekeeping genes, and it did, which is not news about the
water. The honest form of the claim is now: *Pfam places about a third of the genes on the
pile this cascade cannot name with both of its declared protein indexes.*

**Nothing viral was lost.** All three viral structural calls survive, and the role census
goes from `ribosomal` 465 / `other` 172 / `protease` 32 / `glycosyltransferase` 26 /
`polymerase` 13 to `other` 53 / `polymerase` 5 / `coat` 2 / `capsid` 1 / `protease` 1 /
`glycosyltransferase` 1. The pile lost 80% of its genes and kept its entire viral signal:
the index that was skipped was removing background, exactly as tier 1 is supposed to.

The residue is also harder in the way the product cares about. 59.0% of its contigs now
have no gene placed at all, against 16.2% before, and the largest family block is five
genes (`HemolysinCabind`) against 22 (`Ribosomal_L16`). The pairwise arm's *share* rises to
10.70% while its absolute count falls from 210 to 58 — a smaller, less recognisable pile in
which what little a search can name is a slightly larger fraction.

## Bounds, stated

- **The length floor is still the flattering unit.** The scored set is contigs ≥ 1,000 nt:
  6.5% of the committed pile by count, **19.36% by bases**, and it selects median coverage
  5.0 against 2.0. After re-definition it is 476 contigs, **4.14% of the new pile by count
  and 12.84% by bases**. Everything in the family table above is about that slice.
- **`pident` here is an upper bound on distance**, measured against this index only, and
  over the aligned span. Query coverage travels with it for that reason.
- **Swiss-Prot's bias on real sequence is the point, not a confound.** It is a cellular
  resource, so a bacterial genome fragment matching it is correct behaviour and no shuffle
  removes that. The shuffled arm says what the search reads on no information; what the
  real arm reads is what tier 1 exists to subtract.
- **Run twice, byte-identical on the pile.** The first pass and the pass that added the
  restated fraction above both give 24,442 → 11,491 with 12,951 identified, which is the
  determinism the single seed rests on rather than an assertion of it.
- **One seed, and the convention's reason does not apply.** The input is a fixed committed
  assembly and the search is deterministic; the only stochastic step is the shuffled arm,
  whose figure at the operating point is 0 of 24,442. A five-seed spread here would be five
  copies of one number.
- **The family half depends on an unmerged branch.** `results/family_sort/` is PR #67
  (`claude/project-thread-jpet24`, commit 69243a3); its two files are read, not copied here.
  `pile_definition_effect_s1.json` records their sha256 so a reader can tell whether the
  table it has is the table this was computed from.

## What this does not settle

- **81.74% now has a known-positive comparator and 35.79% does too**, in
  [`../known_positive/`](../known_positive/REPORT.md): the same path over the 1,279 contigs
  this cascade *did* identify places **92.02%**. So the committed pile sat 10.3 points
  *below* named sequence from the same water, and the residue sits 56.2 points below. That
  arm also reproduces 81.74% exactly on an independently assembled atlas, and reproduces
  this page's 35.79% by an HMM pass rather than a subset of the committed table.
- **The distance half is still absent.** 92.0% of the committed placements had no named
  relative; re-defining the pile does not change that, and the graded column
  (`family_bits_per_pos`) is still calibrated against nothing.
- **Every number upstream of the pile moves.** `identified_frac` 0.4590,
  `route_protein_only` 0.1012, the tier-2 population census, the blind-spot and ranking
  stages, and the public-health view are all computed from a pile defined against one index.
  Re-running the production run is a separate job with a 16 GB index on it; what is settled
  here is the size and composition of the error, not its propagation.
