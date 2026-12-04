# The family sort with no contig-length floor, calibrated per gene length

**Of the 11,015 unidentified contigs the old 1,000 nt floor never tested, 3,235 (29.4%)
now carry a gene in a curated protein family that beats its own length band's noise
control. 7,780 stay unknown. 10 of the 12 surviving viral structural-role calls are on
contigs that floor hid.**

One run, seed 1, 67.1 minutes on 4 CPU threads, $0. `experiments/family_sort.py` at
`script_sha256 b275445b4583d7f4`, git `8dafa68`, `tree_dirty: false`. Every parameter,
operating point, arm, bar and bias statement is in
[`family_sort_s1.json`](family_sort_s1.json); the tables are
[`TABLES.md`](TABLES.md), generated from it by `experiments/family_floor_report.py`; the
per-gene census is [`family_calls_s1.tsv`](family_calls_s1.tsv) and the control's own rows
are [`null_calls_s1.tsv`](null_calls_s1.tsv), which is what makes every bar below
recomputable without re-running the searches.

Neither arm scores novelty. Both are searches, and a search can only answer whether
something is already known (SPEC §1.1).

## Reproducing it

The stage takes the names to keep as a run's `contigs.jsonl`, and the pile is a committed
line-per-name text file, so the one derived input is built from a committed one:

```sh
python3 -I -c 'import json,sys
src="results/redefine_pile/pile_after_s1.txt"
with open(src) as fh, open("work/family_floor/pile_after_s1.jsonl","w") as out:
    for line in fh:
        n=line.strip()
        if n: out.write(json.dumps({"contig": n, "source": src})+"\n")'

python3 -I experiments/family_sort.py \
    --contigs results/prod_SRR34217566/sample_contigs.fa.gz \
    --names work/family_floor/pile_after_s1.jsonl \
    --pfam data/db/pfam_pinned/Pfam-A.hmm \
    --viral-proteins data/db/prot/viral.1.protein.faa.gz \
    --nonviral tests/fixtures/genomes/background_ecoli.fa \
    --null-replicates 3 --group-max 12000 --threads 4 --seed 1 \
    --work work/family_floor/run3 \
    --out results/family_floor/family_sort_s1.json \
    --table results/family_floor/family_calls_s1.tsv \
    --null-table results/family_floor/null_calls_s1.tsv

python3 -I experiments/family_floor_report.py \
    --json results/family_floor/family_sort_s1.json \
    --out results/family_floor/TABLES.md
```

`--group-max 12000` is above the 11,491 contigs so the mutual grouping sees the whole
unplaced set rather than a cap; the two reference files are read-only copies whose hashes
are in the manifest, fetched per `data/MANIFEST.md`.

## What was asked, and what changed on the way

`results/family_sort/` scored 1,597 contigs — 6.5% of the pile by count — because the
stage refused below 1,000 nt. The ask was to lower that to about 300 nt and read the rest.

**The floor turned out to be redundant and was dropped entirely.** The stage already
refuses a gene under 60 residues, and 176 of the 327 pile contigs under 300 nt carry a
gene above it: a contig-length floor discards those for a reason about the contig rather
than about the query the search actually sees. So this run used **no contig-length floor**
and scored all 11,491 contigs of the re-derived pile (`results/redefine_pile/`), with 300
nt kept only as a reporting band edge. That is wider than asked, in the direction the ask
was pointing.

**Lowering the floor and rereading the old census would have published a wrong number.**
Placement at a fixed cutoff is a strong function of query length — in this run it runs
from 31.9% at or below 100 residues to 47.4% at 251–400 — so the single pile-wide shuffled
null that read clean on ≥1,000 nt contigs says nothing about whether a 90-residue gene's
call is reachable by noise. The whole of the new work is therefore a **separate shuffled
null per gene-length band**, and a call counts only if it beats the loudest score noise
reached among genes of its own length.

## The answer, in the units the floor was stated in

| contig length (nt) | contigs scored | with a family call | still unknown | share |
|---|---|---|---|---|
| ≤299 | 327 | 66 | 261 | 20.2% |
| 300–499 | 8,134 | 2,232 | 5,902 | 27.4% |
| 500–749 | 2,059 | 750 | 1,309 | 36.4% |
| 750–999 | 495 | 187 | 308 | 37.8% |
| **below the old floor** | **11,015** | **3,235** | **7,780** | **29.4%** |
| 1000–1999 | 421 | 122 | 299 | 29.0% |
| 2000+ | 55 | 4 | 51 | 7.3% |
| all | 11,491 | 3,361 | 8,130 | 29.2% |

**The two bands above the old floor are not comparable to the four below it**, and the
reason is a hole in the control rather than a property of long contigs: their genes mostly
sit in the 401+ residue band, where a dinucleotide shuffle produced **1 null gene in
8,299** even over three replicates, so that band is UNCALIBRATED and its 152 genes are
counted nowhere. Of the 61 long contigs that have a raw call and no calibrated one, 60 are
there for that reason and not because they failed a control. §12 of the spec carries the
experiment that would fill it.

Per gene-length band, with each band's own false-call rate and bar, is
[`TABLES.md`](TABLES.md). 9,071 genes were asked on 8,689 contigs; 3,618 were placed by
either arm raw, 119 were withdrawn by their band's control, 152 are in the uncalibrated
band, and **3,437 stand**.

## The false-call rates the bars were read from

| gene length (aa) | null genes | placed at the curated cutoff | at E<1e-3 | pairwise |
|---|---|---|---|---|
| ≤100 | 5,277 | 0.00% | 0.49% | 0.42% |
| 101–150 | 2,112 | 0.05% | 0.71% | 0.24% |
| 151–250 | 873 | 0.00% | 0.69% | 0.57% |
| 251–400 | 36 | 0.00% | 0.00% | 0.00% |
| 401+ | 1 | — uncalibrated — | | |

**At the curated gathering cutoff the control is nearly silent at every gene length the
pile actually holds** — one false placement in 8,299 shuffled genes, in one band — which
is the result that lets the floor come down. At the plain E<1e-3 floor it is 0.49–0.71%,
an order of magnitude worse, and that is the operating point this report does not use.
Every number here is read at `gathering`.

**A band with more null genes gets a stricter bar, because the bar is a maximum.** There
is no control that removes this; `null genes` is in every row so two bands are not
compared without it. Three shuffle replicates deepen the null where it is thin, which
makes the bar stricter still — the bias on the calibrated share is DOWN, in the bands the
replicates helped most.

## A defect in this control, found and fixed before publishing

The first clean run was discarded and re-run. The profile arm is scored on **bits per
model position** as well as raw bits, because a 700-position model and a 40-position model
do not produce comparable bit scores — but bits per position is a **ratio**, and a bar
read as the maximum over it is set by the shortest model the null happened to hit. In the
101–150 band the only null placement above the curated cutoff was a 13-position
low-complexity repeat (`CXCXC`, PF03128) at 1.2737 bits per position, and applying that
band-wide withdrew **1,557 of that band's 1,758 real calls** — calls whose models have a
median length of 127 positions, only 3 of which sit on a model that short. A bar that
withdraws nearly everything because of the one thing it cannot be compared to is not a
control.

The channel now judges a call only against null placements on models within a factor of
two of its own, and **declines** where the null offers none — which is not a free pass,
because the raw-bits bar and Pfam's curated cutoff both still apply. The reasoning for two
bars was right; reading one of them as a band-wide maximum was not.

**Loosening a control flatters the result, so both readings ship.** 3,437 genes stand
under the matched reading and 1,947 under the unmatched one; the gap is 1,490 genes in the
101–150 band, all of it that one 13-position model. Every table carries both columns and
the manifest carries both totals. (`cognate: serve the baseline`.)

## What the pile is, now that the short contigs are in it

**1,519 distinct Pfam families are hit raw and 1,505 stand behind a calibrated call**,
against 953 on the long contigs alone. The 403 mutual-
resemblance groups over the 5,453 genes neither arm placed cover 1,732 of them, largest
118, which is 6.8% of the grouped genes — single linkage has not chained the pile into one
component. **The same grouping over 8,266 shuffled genes returns 0 groups**, so it is not
grouping length and composition. The grouping was offered the raw unplaced set, so the 181
genes later withdrawn or left uncalibrated were not offered to it.

**22 genes carry a viral structural role raw and 12 survive their band's control**, by the
committed vocabulary in `experiments/virus_vocabulary.json` rather than by reading family
names. **10 of the 12 are on contigs under 1,000 nt** — maturation and coat proteins of
ssRNA phages and small capsid proteins, on contigs of 339 to 809 nt. That is the part of
this run that bears on the goal: they were invisible to the published census, not because
they scored badly, but because nothing asked.

## Controls, and what each can say

- **Shuffled** (dinucleotide, `experiments/shuffle_control.py`, imported): 34,473 shuffles
  offered over 11,491 contigs at 3 replicates, 0 refused by the walk, 0 identical, 8,299
  genes called. Says what the whole path — ORF caller included — reads on sequence
  carrying no information. Refusals are counted by contig-length band in the manifest,
  because a dead-ended Eulerian walk is likelier on a short low-complexity contig and the
  short bands are the ones the lower floor added; the count is 0 in every band here.
- **Non-viral** (E. coli): says what the path reads on real sequence for the wrong reason,
  which no shuffle can say. The calibrated quantity is the **viral-role** share, not
  placement, because Pfam is a cellular resource and a bacterial helicase call in it is
  correct. 90.9% placed, **0.0% viral role**. **This arm is one contig and 11 genes** — the
  right direction, a weak null in size, and still the first thing to widen.

## Bias, stated because a null cannot state it

- **Profile placement is biased up** on non-cellular sequence, because Pfam is
  overwhelmingly cellular. Removed by the non-viral arm's viral-role share, not by the
  shuffle.
- **The calibrated share is biased down in the bands with the deepest null**, because the
  bar is a maximum. Not removable; read `null genes` first.
- **The matched bits-per-position reading is biased up** relative to the band-wide one, by
  construction. Both are reported rather than reconciled.
- **Pairwise identity is biased up** by local alignment. Removed by reporting identity
  over the whole query beside the aligned span. Median identity over the query is 19.9%
  across 528 significant hits.
- **"Hits no family" means "no family in this atlas."** `Pfam-A.hmm`, `sha256_16
  4f86f23f7d673cf6`, 53,275 models — byte-identical to the atlas `results/family_sort/`
  used, so these numbers compare to its 81.74% directly. The manifest hashes both
  references at the start AND at the end of the run and refuses if either moved: it was
  written because a background download replaced the atlas mid-run and the arms were
  calibrated against different files.

## What this does not say

- **Nothing about the 401+ residue band.** 152 genes, counted nowhere.
- Nothing about accuracy. There is no independent label for these contigs, and scoring a
  Pfam call against a Pfam label is the model agreeing with itself.
- Nothing about novelty, in either direction.
- **Nothing the structural profile stage would add.** That stage (PR #70) is not on main
  and needs ProstT5 at 16.3 ms/residue; the residue it would receive here is **5,634 genes
  on 5,438 contigs**, against the 322 genes it was built for, so it is most of a day of
  inference rather than a step in this run.
- One seed. The seed drives the shuffled arm, which now sets every bar, so this is no
  longer a run where the seed is incidental. The within-run spread across the three
  replicates is 0.0 bits on the one bar that exists; that bounds the question rather than
  answering it, because the replicates share their contigs.
