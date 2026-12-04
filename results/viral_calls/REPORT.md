# The cascade had the virus and threw it away: where, and what reporting it costs

**Run:** [`experiments/viral_calls_run.sh`](../../experiments/viral_calls_run.sh), which calls
[`viral_calls.py`](../../experiments/viral_calls.py),
[`viral_call_arms.py`](../../experiments/viral_call_arms.py) and
[`viral_share.py`](../../experiments/viral_share.py). The cross-tool half of the same run is
[`results/bench_matched/`](../bench_matched/REPORT.md).

## The question

`results/holdout_cascade/` ran the committed cascade blind over a library holding a virus
withheld from every index, and asked whether a person running the tool would have seen it.
The answer was no, and **not because the signal was weak**: the genome assembles at 96%
breadth into one 3,990 nt contig, DIAMOND hits a RefSeq viral RdRp at **66.5% identity over
620 aa at bitscore 812**, and tier 1 removes the contig as background. `strains` and
`layers` then read the residue — correctly, and well-calibrated — and the contig was not in
it. Nothing in any output mentioned it.

`results/opensource_bench/` then ran three published virus identifiers over this assembly
and found that **geNomad, VirSorter2 and the protein tier all call that genome**, and all
three published tools *report* it. hapax hit it and reported nothing. So the benchmark's
hapax column was scoring a capability the pipeline did not deliver, and Imo's instruction was
to find where the drop happens and fix it.

**There are two drops, not one, and both are measured below.** Neither is a threshold and
neither is sensitivity.

## Drop 1: no output said what kind of index had fired

`classify_contigs.py` builds one set:

```python
identified = set(k2_hit)
for s in prot_hit.values():
    identified |= s
identified |= rrna_hit
```

A hit against RefSeq viral and a hit against Swiss-Prot both land in `identified`, and
nothing downstream can tell them apart. `removal_evidence.tsv` carried the index's *name*,
which left every consumer to join a database name to background knowledge that lived
nowhere; `removal_shortlist.py`, the one stage that reads that file, is index-blind. The
production run's own record is the clearest statement of it: `removal_evidence.tsv` holds
**5,804 contigs whose removal was justified by a hit against the viral index**, and
`results/prod_SRR34217566/`'s report mentions none of them as anything but background.

The fix is one word per index, declared as data in
[`experiments/reference_classes.json`](../../experiments/reference_classes.json) and read
through `reference_classes.py`, which **raises for an index it does not know**. Same shape as
`library_facts.py`: there is no default, because defaulting an undeclared index to background
is precisely the behaviour that lost this virus. Declaring it viral is not allowed by default
either — that would call most of a metagenome.

The nucleotide taxonomic route is declared `taxonomic_mixed` and is deliberately **not** a
viral call even on a viral Kraken2 database: its evidence row carries a taxid and a
confidence rather than an identity and a coverage, so it cannot populate a distance on SPEC
§5.1's continuum. That understates this pipeline's sensitivity rather than overstating it.

## Drop 2: one evidence row per contig deleted the viral row — 4,850 times

The second drop is the one that would have survived the first fix. The evidence table kept
**one protein row per contig**, by maximum bitscore over every index:

```python
prev = evidence.get(q)
if prev is None or bits > prev["bitscore"]:
    evidence[q] = {...}
```

So for a contig matching both a viral index and a cellular one, only the higher-scoring row
left the script. Classing the index would not have recovered the other: there was nothing
left to class.

**Measured on this assembly, searching both indexes the production configuration declared**
— RefSeq viral, 722,823 proteins, and Swiss-Prot, 576,073 — at the production
`--operating-bitscore 50.0`:

| | contigs |
|---|---:|
| viral calls over the library | **5,804** of 45,180 |
| of those, whose best row across both indexes is the Swiss-Prot one | **4,850 (83.6%)** |

So on a run that searched both, five sixths of the viral evidence never reached any output.
The production run happens to have searched only the viral index — which is itself the defect
`results/redefine_pile/` records, a declared index skipped and the stage exiting 0 — so its
own table kept all 5,804. The holdout run searched both, and its committed table holds
**2,544** viral rows where the full count is larger. **The two defects hid each other**: the
run that would have shown this one was the run that only opened one index.

The evidence key is now `(contig, index)`. One row per contig per matching index, which costs
one row and loses nothing. **The identification decision is unchanged** — still the maximum
bitscore over all indexes against `--operating-bitscore` — because widening what is recorded
must not widen what is subtracted.

## What is now reported, and what it is not

A new first-class output, `viral_calls.tsv`, and the `viralcalls` stage (SPEC §13.1) that
writes it from any committed `removal_evidence.tsv`. **Nothing is searched, no threshold is
added, and nothing extra is subtracted**: a row is a call because it already cleared the
operating point that removed the contig, and the contig is still removed, because the reads
really are explained by it. What changes is that the removal stops being silent about kind as
well as distance.

### The known positive, before and after

| | before | after |
|---|---|---|
| the withheld genome's 3,990 nt contig | **in no output** | reported: `YP_010771404.1`, **66.5%** identity, 620 aa, E 5.44e-282, bitscore 812, coverage **0.4624**, band *family-level or looser — the subject is a nearest neighbour, not an identification* |
| Swiss-Prot's independent removal of the same contig at 36.6% over 456 aa | indistinguishable from the above | **not a call** — `sprot` is declared cellular, and only one of the two indexes says anything about kind |

`tests/test_viral_calls.py` asserts those numbers rather than asserting that some call
exists.

### The production run, before and after

0 reported, against 5,804 after. The distance distribution is the reason reporting them is
worth anything — this is not a pile of near-reference material being announced:

| band (SPEC §5.1) | contigs |
|---|---:|
| reference or near-reference (≥97%) | 52 |
| divergent strain of the named taxon (≥90%) | 38 |
| same genus or thereabouts (≥70%) | 144 |
| **family-level or looser — a nearest neighbour, not an identification (≥40%)** | **2,902** |
| below any band a name survives | 2,668 |

Median identity **41.1%** (quartiles 33.7 / 41.1 / 50.4), median query coverage **0.80**.
The band labels travel with the sentence SPEC §5.1 fixes them to: **a reading at 30–45%
amino-acid identity is a new species or genus borrowing a named relative's name — a bigger
claim than a strain, not a smaller one.**

### What a call refuses to claim

The subject is the **nearest named relative in a name test**. The complement of a viral call
is *nothing named this as viral*, never *this is not viral*. What a record IS stays a
different axis from what it INFECTS (SPEC §5.2), so there is no host and no threat reading:
the Berlin panel's near-complete divergent genomes are ssRNA bacteriophage. And geNomad calls
98.3% of contigs over 3 kb viral, so *is it viral* on its own carries almost nothing — the
distance beside it is what carries. SPEC §11 item 19 now records the misreading this output
makes available, so that it is refused in the same place as a novelty score.

## The control the whole benchmark was missing

`results/opensource_bench/` controlled every one of its five runs with a dinucleotide shuffle
and with nothing else. CLAUDE.md's own rule says why that is not enough: **a null is not a
bias statement.** A shuffle says what a field reads on sequence carrying no information; only
a known negative made of **real** sequence says what it reads on real input for the wrong
reason.

Two arms, both from the production run's own evidence table, both real sequence from the same
water:

- **`background_rrna`** — every contig SILVA identified as ribosomal, 10,906 of them. Not a
  virus. **Its bias, stated:** rRNA is non-coding, which is the easy case for a protein
  homology tool, so a homology tool's rate here is a floor on its false-call rate rather than
  a general one.
- **`background_taxonomic`** — every contig Kraken2 named, 7,046. Real and protein-coding.
  PlusPF-16 contains viral records, so this arm is split by the NCBI taxonomy rather than
  read as a false-call rate whole.

### A control that could not fail, and the version that can

**The first cut of both arms was wrong, in the direction that flattered the thing being
controlled, and it is recorded rather than tidied away.** They were defined as contigs where
SILVA or Kraken2 was the **only** route that named them — which puts "has no protein hit at
this operating point" inside the membership test. The viral route then read **0 of 9,122 and
0 of 4,055**, two clean zeroes that were clean by construction. That is the third time this
group of repos has made that mistake, and here it was caught only by the zeroes being too
good.

Membership is now decided by the nucleotide routes alone, whatever else named the contig. The
route can fire, and does.

### What it reads

| arm | asked | viral calls | rate |
|---|---:|---:|---:|
| `background_rrna`, real ribosomal sequence | 10,906 | 27 | **0.25%** |
| `background_taxonomic`, real Kraken2-named sequence | 7,046 | 1,234 | **17.5%** |

Split by lineage, over the taxonomy's 293,438 viral taxids:

| | protein route calls it viral | protein route silent |
|---|---:|---:|
| **Kraken2 places it inside Viruses** | 9 | 0 |
| **Kraken2 places it outside Viruses** | **1,225** | 5,812 |

So the false-call rate on contigs Kraken2 placed outside Viruses is **17.4%** (1,225 of
7,037). The nine in the top-left cell are two instruments agreeing and are not false calls;
the zero beside them says Kraken2 found nothing viral that the protein route missed.

**17.4% is the number this change costs, and it is the one place hapax does not beat a
published tool** — Jaeger reads 3.5% of the same contigs. Two things bound it, in opposite
directions, and neither rescues it:

- a bacterial contig carrying a **prophage** genuinely contains viral protein, so a share of
  those 1,225 are correct calls on host contigs. SPEC §5.2 already records that as
  irreducible at the protein level — one protein can truthfully be both;
- Kraken2 at confidence 0.1 is itself conservative on contigs — `results/public_health_view/`
  measured its viral calls collapsing from 1,021 to 11 at that setting, the survivors being
  the short ones — so a contig it placed outside Viruses is not established as non-viral, and
  17.4% is an upper bound rather than a rate.

## The field that separates a prophage from a virus, and what it is worth

Prophage is irreducible per protein and not per contig: a host contig with a prophage has a
small stretch explained by viral records and most of itself explained by cellular ones, where
a viral contig has most of what is explained at all explained by viral records. So
`viral_share.py` measures the **viral share of the explained sequence** — the union of query
intervals covered by significant hits to the viral index, over that union plus the union
covered by hits to Swiss-Prot. Unions over subjects, because a divergent multi-gene genome's
genes each drift onto a different nearest relative, which is the mechanism
`results/holdout_cascade/` measured as a 36.6-point gap.

**Its bias, its direction, and the control that removes it.** The bias stated before the
field was run was that a cellular index is larger and better annotated than a viral one, so
the denominator is served by the richer index and the share leans **low**. The direction was
right and the mechanism was wrong, and the mechanism turned out to be much larger: Swiss-Prot
holds **18,111 entries of 576,073 — 3.14% — whose description names a virus, phage, viridae
or viroid**, and on the ladder of twelve known viral genomes **5,982 of 5,982 significant
Swiss-Prot rows, 100%, hit one of them**. Both sides of the ratio were answered by the same
viral protein, the two unions came out the same length, and the ladder read a median share of
**0.50** by construction rather than because half of a viral genome is viral.

That is a bias statement and not a null: it fires on real input, for the wrong reason, so no
shuffled control can reach it — only an index with those entries removed can. The control is
`sprot_nonviral`, Swiss-Prot with the 18,111 dropped and 557,962 kept, declared in
`experiments/reference_classes.json` beside the measurement. Both passes are run on all four
arms and reported side by side in [`TABLES.md`](TABLES.md) §9; neither number is readable
alone. Declaring `sprot` *cellular* was always a statement about how a hit is **read** and
never a claim that the index is non-viral, and the gap between those two is now written down
rather than left to be rediscovered.

The contamination barely fires on background, which is why the uncontrolled field appeared to
separate at all: **0 of 1,752** significant Swiss-Prot rows on the rRNA arm and **296 of
89,346** on the Kraken2 arm, 0.33%. With the control in place the field reads **1.000 at every
quartile on the twelve known viral genomes** — all 323 of 323 above 0.9 — against **0.000** on
both real-background arms. Removing the contamination doubled the separation rather than
reducing it, because what it removed was the cellular index answering with the virus. The ladder arm remains the known-positive comparison that
says what the share reads on material that genuinely is viral — it is just that until the
control existed, what it read there was the index's own viral entries.

**It is swept, not thresholded.** A cut chosen to improve the Kraken2 arm would be tuning
against the benchmark, so the field is a continuum and
[`results/bench_matched/`](../bench_matched/REPORT.md) reads it at each competitor's own
false-call rate instead. A contig with no significant hit to either index has **no** share and
is recorded as absent, not as 0 or 1 — the same convention as Jaccard(empty, empty).

See [`results/bench_matched/REPORT.md`](../bench_matched/REPORT.md) for what it buys.

## What this does not fix

- **The web view does not show the call list.** `viral_calls.json` is a run-directory output
  and a stage, like `removal_shortlist.json`, which the renderer also does not read. Wiring a
  panel means a vocabulary entry for every plain-English claim beside it
  (`architecture_call.py`'s rule), and that is named as open rather than half-done here.
- **The taxonomic route still produces no call.** Declared, not approximated: it needs a
  lineage test over the assigned taxid and a distance comparable to the protein route's.
- **One pass per arm, one seed.** The assembly is fixed and DIAMOND is deterministic given
  its index; the stochastic arms are the shuffle and the ladder, which carry five seeds per
  rung in `results/bench_matched/`.
- **No per-gene call.** The experiment that would turn the 17.4% into two numbers is a
  per-gene viral-against-cellular census on the same contigs: a contig with one viral gene in
  thirty is a prophage-bearing host contig and a contig whose genes are mostly viral is not.
  The share field above is the contig-level approximation of it, and it is an approximation.
