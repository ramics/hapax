> **Archived 2026-12-03, same day it was written, and its headline number is withdrawn.**
> This review reads the family-sort stage against `main` at `2aea071` plus PR #67. PR #69
> then carried out its own experiment 1: half the pile it is written about was identifiable
> by an index the run never opened, which takes the 81.74% placement rate quoted throughout
> below to 35.79% on the redefined pile. The three biases it names are what led to that
> re-run, so it is kept for the argument and not for the figures. For the current numbers
> read `results/family_sort/`, `results/redefine_pile/` and `results/known_positive/`.

# Review — hapax's science, read against "pfamming contigs with degree of distance is the whole product"

Imo, 2026-12-03: *"it seems to me that pfamming contigs with degree of distance is the whole
product"*.

This reviews `ramics/hapax` at `2aea071` (main) plus PR #67 (`claude/project-thread-jpet24`,
`results/family_sort/`) against that reading. Everything below is checked against committed
files; where I computed something myself the command is in §7 so it can be re-run. No pipeline
code was changed and nothing was merged.

---

## 0. The verdict in four lines

**The family half is strong and the distance half does not exist yet.** 81.74% of the
unidentified pile's genes land in a curated Pfam family; **2,047 of the 2,225 placements —
92.0% — have no named relative at all**, and the only graded column in the output
(`family_bits_per_pos`) is explicitly disclaimed as not a distance and is calibrated against
nothing. So today the stage is *pfamming contigs with no degree of distance*.

**Three things flatter the family half, all in the same direction.** The pile's own definition
consulted no cellular protein reference (§1); the pairwise arm it is compared against is the
filter that defined the pile (§2); and there is no same-library known-positive arm, so 81.74%
has nothing to be read against (§3).

**The distance half is reachable, cheaply, and the calibration already exists** — in cognate,
as profile recall against true identity on a held-out-family protocol (§5). Read backwards it
already says something the report does not: a placement rate of 81.74% is only reachable if
this pile sits well inside the near regime.

**Imo's thesis is right about the spine and wrong about "whole"** (§6): family-plus-distance
is the correct spine for class A and the only instrument that has ever reached class C, but it
is silent on depth, recovery and recurrence, and a Pfam family is not a nearest relative — "new
AND like X" at family resolution is a weaker X than the goal needs.

---

## 1. F1 — the pile's definition silently dropped every cellular protein reference

**Severity: highest. It moves the headline number and it is a code defect, not a framing one.**

`results/prod_SRR34217566/run_s1/contig_identification.json` records
`operating_point.protein_dbs: ["viral"]`. The 24,442 contigs that PR #67 calls unidentified were
defined by Kraken2 PlusPF-16 at confidence 0.1 plus DIAMOND blastx against **RefSeq viral
proteins only**, at bitscore ≥ 50. No Swiss-Prot, no UniRef, at contig level, in the committed
production run.

The cause is `experiments/classify_contigs.py:188`:

```python
for db in args.dmnd:
    if not db.exists():
        continue
```

The script's own default is `[sprot.dmnd, uniref50_10pct.dmnd]`. A declared index that is not on
disk is **skipped and the run continues**, and the manifest then records the databases that
happened to exist rather than the databases that were asked for. That is item three of SPEC §8's
list of "the bugs that fake a result" — *"a stage that silently skipped a missing index"* —
living in the stage that defines the pile every other finding is about.

Direction of the bias: **up, on everything**. It inflates the unidentified pile, it inflates
Pfam's apparent rescue rate, and it is the most likely explanation of the report's largest
single block — **435 genes (16.0%) in 45 ribosomal-protein families**. Bacterial ribosomal
proteins are the best-represented proteins in Swiss-Prot. The report's conclusion
("cellular genome fragment that the cascade's own databases did not name") is literally true and
reads as a fact about the water when it is a fact about one index choice.

Note also that the read-level cascade (SPEC §4.4) *does* carry a Swiss-Prot tier, at 0.294 GB,
and `hapax fetch-db` already fetches it (`src/hapax/fetchdb.py:163`). So the reference exists,
costs 0.3 GB, and was consulted on reads and not on contigs. Nothing in the spec says that is
intentional.

**What to do:** make a declared-but-absent protein index a refusal (`status: "skipped"`, run
marked incomplete) rather than a `continue`; then re-derive the pile with sprot in the list.
That is experiment **E1** in §6.

---

## 2. F2 — the 81.74% vs 7.71% comparison is a filter measured against itself

**Severity: high. The number is not wrong; the comparison is not a comparison.**

PR #67's framing is that the profile arm reaches 81.74% where the pairwise arm reaches 7.71%,
and that it rescues 81.49% of what pairwise misses. But the pile was *defined* by failing a
pairwise protein search against RefSeq viral proteins (§1), and the family-sort pairwise arm is
phmmer against **the same 722,823 RefSeq viral proteins** at a looser cutoff (E < 1e-3 against
bitscore ≥ 50). So the pairwise arm is re-running the filter that selected these contigs, and its
7.71% is that filter's leak rate at a looser threshold — not a baseline for an instrument.

The profile arm faces no equivalent selection: Pfam was never consulted at pile-definition time.
A 10.6× ratio between an un-applied instrument and an already-applied one measures the
application, not the instruments.

The PR shows the authors understood this effect in one place and not the other: a test pins that
the stage is handed the unidentified pile rather than the assembly, *"because handing over the
assembly would report a far higher placement rate for a reason that is a property of the input"*.
That is exactly the reasoning F2 needs, applied to the placement rate and not to the
between-arm margin.

The honest claim, which survives intact and is still the strongest result in the PR, is:
**Pfam-A places 81.74% of the genes on contigs that hapax's own nucleotide-plus-viral-protein
cascade could not name.** That is a statement about the cascade as configured, and it is the one
that supports Imo's thesis.

It also resolves what otherwise looks like a contradiction with `results/profile_reach/`, which
measured Pfam **weaker than translated search at every rung** of the read ladder (91.5% vs 39.9%
at 0% divergence, 10.0% vs 5.8% at 20%). A reader who knows that number will not believe
81.74% vs 7.71% until the two differences — query length, and the reference breadth of §1 — are
named. SPEC §11.5 kills *read-level* profile reach; PR #67 is contig-level and does not
re-propose it, and the report should say so in one line.

---

## 3. F3 — there is no known-positive arm

**Severity: high. It is the control the rest of this repo ships everywhere else.**

`family_sort_s1.json` has three arms: `real` (1,597 contigs), `shuffled` (1,597), `nonviral`
(**one contig, 11 genes**). CLAUDE.md requires that *"a known-positive comparison against
subtracted reads says whether it carries anything about the residue"*, and SPEC §5.1 requires
that *"every row ships with its control arm … near-reference material from the same library"*.

The non-viral arm is a *bias* arm, not a known-positive arm, and the report is right that it
calibrates the viral-role channel rather than placement. But that leaves placement — the headline
— with no comparator at all. 81.74% is unreadable without the rate the **identified** contigs from
the same library get through the identical path. If they read ~85%, the residue is unremarkable
and the finding is "Pfam places wastewater contigs"; if they read ~95%, the residue is
measurably harder and the gap is the finding. Nothing committed distinguishes those.

The material is sitting in the same run directory
(`sample_contigs_identified_norrna.fa`, 20,738 contigs) and the holdout fixture is two contigs
in `results/holdout_cascade/holdout_contigs.fa`. This is experiment **E2**, and it is one extra
arm through code that already exists.

Secondary: the non-viral arm at n=11 cannot fail in any useful way. The report says so ("a weak
null in size, and the first thing to widen") — agreed, and it should be widened in the same pass
as E2, since both are "run the existing path on more real sequence".

---

## 4. F4 — the distance half, measured

**Severity: high, and this is the one that bears directly on Imo's sentence.**

From `family_calls_s1.tsv`, 2,722 rows:

| | |
|---|---|
| genes placed in a family at the gathering cutoff | 2,225 (81.74%) |
| of those, with a significant named relative | **178** |
| of those, with **no** named relative | **2,047 (92.0% of placements)** |
| genes with a significant relative at all | 210 (7.71%), median identity over query **12.3%** |
| shuffled arm's three pairwise hits | 13.1–16.7% identity |

So for 92% of the family calls there is no identity column at all, and for the 7.71% that have
one the median sits *below* the shuffled arm's maximum. Only 67 of 210 clear the null's maximum,
11 clear 30%, one clears 40%. The report states this plainly, to its credit — "the pairwise
arm's identities must not be read as relatives" — but the consequence is not drawn: **at this
operating point hapax has a family for most of the pile and a distance for almost none of it.**

The output does carry one graded quantity, `family_bits_per_pos` (population p10–p90:
0.297–1.597), and the script is careful to say it is not a distance. Correctly: a profile bit
score is a function of the family's own information content and length as much as of the query's
distance from it. Uncalibrated, it cannot be read; calibrated, it is the whole missing half. That
is experiment **E3**.

Two important distinctions that keep the distance half honest:

- **Identity works where there is a real relative.** `results/divergent_known/REPORT.md` is
  explicit, and the holdout settles it: a genome 30.28% diverged read **66.5% protein identity
  over 620 aa** against a 66.45% genome truth, with a referenced comparator from the same library
  at 99.9% — correctly ordered, 30 points apart. The "identity is not readable as distance"
  reading from PR #67 is a statement about a search at its noise floor, not about identity.
- **Placement is binary in the output and graded in the data.** `placed_at_gathering` is a
  boolean; `families_graded` carries the whole ranked list. The product Imo describes needs the
  second to become a stated quantity rather than a column nobody reads.

---

## 5. F5 — the distance calibration already exists, in the sibling repo, and is not used

**Severity: medium as a defect, highest as an opportunity.**

cognate's `notes/deep_families.md` §4 measures profile recall against **true** identity on
ASTRAL-40, holding out a whole family and training on the rest of the superfamily (1,806 splits,
5,550 positives):

| true identity band | median identity | recall, profile | recall, pairwise |
|---|---|---|---|
| 0–10% | 7.8 | 0.0366 | 0.0183 |
| 10–15% | 12.4 | 0.1057 | 0.0639 |
| 15–20% | 17.3 | 0.2383 | 0.1745 |
| 20–25% | 21.7 | 0.4232 | 0.3581 |
| 25–30% | 26.6 | 0.4828 | 0.5057 |
| 30–40% | 32.1 | 0.4857 | 0.5857 |

Read forwards, this is the crossover result (profiles win only below ~25% identity, and their
margin grows with distance). **Read backwards it is a distance instrument on the population:
placement rate is a monotone function of true distance, and a pile placing at 81.74% cannot be
sitting at the depth hapax's own operating point describes** (median 47.8% identity to anything
published, divergent tail 30–45%, `results/reach/TABLES.md`, `results/divergent_contigs/`). The
placement rate is itself evidence that this particular pile is near, which is the same
conclusion the report reaches from the family names — and it is a quantitative route to it
rather than an impression.

Caveats I would state with it: the held-out-family protocol is *harder* than production Pfam
(where the true family is present), so 0.037–0.48 is a floor on recall, not the production
number; and the curve is measured on SCOP domains, not on wastewater ORFs. Both are reasons to
re-measure it on hapax's own ladder — which is E3 — not reasons to ignore it.

---

## 6. F6, F7, F8 — bounds, the missing contig-level answer, and the null

### F6 — the coverage bound is stated in the flattering unit

The report says the stage covers **1,597 of 24,442 unidentified contigs, 6.5% by count**, and is
right to lead with the bound. Computed from the committed `contigs.jsonl` (§7):

- **19.36% by bases** (2,497,573 of 12,901,582) — three times the count figure;
- the ≥ 1,000 nt floor selects **median coverage 5.0 against 2.0** for what it excludes.

Both belong in the report. The first is more generous than 6.5% and the second is less: the
floor selects the *abundant* end of the pile, which is the end the cascade's indexes had the best
chance of naming already, so the scored 1,597 are the least likely part of the pile to be deeply
novel. Say both, in the same sentence, as this repo does everywhere else.

### F7 — there is no contig-level answer, and the contig is the product unit

Imo's sentence is about contigs. The stage emits genes. Computed from the committed table:

- 1,521 contigs carry a gene; **73.2% have every gene placed, 10.7% are mixed, 16.2% have none**.
  No rule is stated for the 162 mixed contigs, which is where the interesting material would be.
- **811 of 1,521 contigs (53.3%) carry exactly one gene**, so the project's own discriminating
  shape — the within-genome spread of §2.2 — is unavailable for half of this pile by
  construction.
- For contigs with ≥ 2 placed genes (n=561), the **within-contig spread of
  `family_bits_per_pos` has median 0.521**, against a whole-population p10–p90 of 0.297–1.597.
  The spread inside one contig is roughly 40% of the range across the entire pile.

That last number is the family-space analogue of the 17.4-point gene identity spread, and it
carries the same warning: **a single contig-level family score would be as misleading as
whole-contig identity is** (§2.2, §11.12). It is also confounded — bits per position depends on
the family, not only on the query — which is why it has to be calibrated before anyone rolls it
up, and why §12.5's "unclaimed" result has a natural second half here.

### F8 — the shuffled null is not census-matched (nit, with its bound)

The shuffled arm asks **1,055 ORFs from 774 contigs** where the real arm asks 2,722 from 1,521:
a dinucleotide shuffle destroys long ORFs, so the null tests the path on 39% as many queries,
clustered at the short end. The real arm's own length profile bounds the effect: placement is
0.626 below 80 aa against ~0.84 above. So the null could be deflated by at most ~25% relative —
immaterial at the gathering cutoff where it reads 0.00%, possibly material at the E-value point
where it reads 3.32%. Worth one line and a length-matched arm if the E-value point is ever
quoted.

Credit where due: this null **can** fail, and does — 0.00% at gathering, 3.32% at E < 1e-3 — and
the 4.9-point/3.32-point trade is the cleanest operating-point demonstration in either
repository.

---

## 7. The proposal — restructure around distance-graded family placement

Three experiments, in order, each using machinery that already exists. No spend, no new data, no
GPU. Ordered so that each one's result changes what the next one should be.

### E1 — re-define the pile against a cellular protein reference *(fixes F1; half a day)*

Make a declared-but-absent index a refusal in `classify_contigs.py`, then re-derive the pile with
`sprot.dmnd` in `--dmnd` (0.294 GB, already fetched by `hapax fetch-db`). Report the pile size
at both configurations as two operating points, the way the trim and the Kraken2 confidence are
reported.

What it settles: how much of 24,442 is novel-to-the-water and how much is unnamed-for-lack-of-an-
index. My prediction, stated so it can be wrong: the 435 ribosomal genes mostly gain a named
relative, the pile shrinks by a double-digit percentage, and **the genes that gain a relative
gain an identity — hence a distance — for free.** That is the cheapest distance half available.

### E2 — the known-positive arm *(fixes F3; a day)*

Run `family_sort.py` unchanged over (a) `sample_contigs_identified_norrna.fa` from the same run,
(b) the two holdout contigs, (c) a widened non-viral arm. One extra arm, same code path, same
pass. Report 81.74% beside the identified pile's rate, and state the gap rather than the level.

What it settles: whether the family placement rate says anything about the residue at all, or
only that Pfam places wastewater contigs. This arm can kill the stage's headline, which is why it
has to run.

### E3 — calibrate placement and score against *true* distance *(the one that creates the product; a few days)*

Run the profile arm down the ladder this repo already owns — `spike_holdout.py` /
`nucleotide_ladder.py`, genomes walked to 0 / 5 / 10 / 20 / 30% divergence, **assembled, at
contig level**, five seeds — and measure, against known divergence:

1. the **placement share** at the gathering cutoff;
2. the distribution of **`family_bits_per_pos`** for placed genes;
3. the same two with the query's **own family held out of the atlas**, which is the arm that
   says whether the number reads distance or reads database proximity;
4. `shuffle_control.py` at matched length, imported.

Metric: whether (1) and (2) order the rungs, and whether the held-out arm still does. Report the
curve, not a threshold.

**The trap, stated because it is the one §11.1 exists to prevent.** A profile score ordering
queries is score ordering, and score ordering tracks database proximity — which is exactly the
novelty score this project killed. Three guards:

- the quantity is *"distance to the nearest family we hold"*, never *novelty*, and the output
  prints it that way;
- it ships with the family name or not at all. A distance with no "like X" is the half-answer
  SPEC §1 refuses;
- the family-held-out arm is the calibration. If the held-out arm does not order the rungs, the
  field is reported as `cannot discriminate here` and the product keeps the binary call. **That
  is a real possible outcome and it should be written up as a negative, not worked around.**

### Then the output shape

One row per gene, four evidence classes (named relative / family only / mutual group only /
nothing), and a **distance in whichever of three currencies applies, with an explicit refusal
where none does**:

| evidence | "like X" | distance | status |
|---|---|---|---|
| named relative | the subject, with its role | protein identity over the query, with coverage and aligned length | works today; holdout-validated (§4) |
| family, no relative | the family, with its description | calibrated placement/score band from E3 | **does not exist today** |
| mutual group only | the other contigs in the group | none | refuse, and say so |
| nothing reached | none | none | refuse, and say so |

Rolled up to the contig **only with the spread drawn**, per §2.2's rule and F7's number, and with
the mixed contigs (10.7%) given a stated rule rather than left to the reader.

---

## 8. The thesis both ways: do the three output classes earn their place?

**For Imo.** The spec already concedes most of this: A and B are *"one table with a column, not
two products"* (§2.3), because *"the line between 'new strain of old thing' and 'new thing'
doesn't exist in evolution"*. And for class C, family placement is the only instrument that has
ever reached: §2.1 kills every read-level route, and §7.2's honest gap is *"distance and no
identity"*. A graded family call turns that into *family-level identity with a stated distance*,
which is a smaller gap than the one §12.2 is holding open for structure. On this reading the
three classes are a presentation of one measurement, and family-plus-distance is the
measurement.

**Against.** The classes carry different **refusals**, and a refusal is not presentation. Class B
has the 3.8% assembler fusion floor and the per-read identity bias that lands squarely in the
90–99% band. Class C has median depth 1, where nothing that needs two observations of a molecule
has anything to work with. Class A has the measured shortlist cell — 69 contigs, 0.91% of the
removed pile, with the positive control in it — which is a coverage-ranked mechanism, not a
family one, and the only mechanism measured to catch the holdout. Collapse the classes and those
three refusals have nowhere to live.

Two further limits on "whole product":

- **A Pfam family is a weaker X than the goal needs.** "New AND like X" where X is
  `Ribosomal_L16` or `DUF4214` does not answer *"might this be pointed at humans"*. The goal
  needs a taxon and a role; a domain family gives a role at best. The committed vocabulary is
  the right machinery for that step and it currently fires on 3 of 2,722 genes.
- **Importance is not in the sequence at all.** §5.2 and §12.6 are explicit: distance and
  gene-level shape come out of sequence, and the reason to care comes from occurrence across
  dates and plants. Family placement cannot supply it, and the growth detector as built points
  the wrong way (§9).

**Net:** family-plus-distance is the right **spine** — it is where class A's ranking, class C's
only identity route, and the §12.5 spread result all meet — and it is not the whole product,
because depth/recovery, recurrence and the host axis sit outside it. I would restructure the
pipeline so the spine is foregrounded and the three classes become what they already nearly are:
bands on it, each carrying its own refusals.

## 9. §12 triage against this thesis

| open question | verdict |
|---|---|
| §12.3 full protein index (~160 GB, "the single highest-value infrastructure") | **Still first, and its cheap half is E1.** F1 shows the pile's definition is reference-limited at 0.3 GB before disk is the binding constraint. Do E1 before buying the machine; it changes what the machine would measure. |
| §12.2 structure as identity for class C | **Second, and reframe it.** With a graded family call, class C's gap goes from *no identity* to *family-level identity, no taxon*. That is a different and much easier question to point structure at. |
| §12.5 the within-genome spread, unclaimed in the literature | **Promote.** F7 gives it a second half in family space (within-contig score spread 0.521 against a 0.297–1.597 population range), and the conservation-inside-a-protein arm that was "cannot tell" for lack of shuffled alignments has a cleaner null at family level. |
| §12.1 paired search mode | **Keep, deprioritise.** It buys read-level identification and the product is contig-level. Its swapped-partner control is the right shape and should be copied into E3. |
| §12.4 Berlin path-settings arm | Unchanged by this thesis. |
| §12.7 the coverage-explained gap | Unchanged; nothing rests on it and nothing here adds to it. |

## 10. What I checked, and how

Read: `SPEC.md` (all 14 sections), `CLAUDE.md`, `results/README.md`, `results/PROVENANCE.md`
index, `results/divergent_known/REPORT.md`, `results/profile_reach/REPORT.md`,
`results/spike_holdout` row, `experiments/classify_contigs.py`,
`results/prod_SRR34217566/run_s1/{manifest,contig_identification}.json`, PR #67's
`experiments/family_sort.py`, `results/family_sort/REPORT.md`, `family_sort_s1.json`,
`family_calls_s1.tsv`, and cognate's `notes/deep_families.md`.

Computed by me, from committed files only:

```bash
# F6 — bases and coverage behind the 1,000 nt floor
python3 -I - <<'PY'
import json, statistics as s
L, cov = [], []
for line in open('results/prod_SRR34217566/run_s1/contigs.jsonl'):
    d = json.loads(line); L.append(d['length'])
    cov.append(float(d['contig'].split('_cov_')[1].split('_')[0]))
ge = [l for l in L if l >= 1000]
print(len(ge), '%.2f%% by count' % (100*len(ge)/len(L)),
      '%.2f%% by bases' % (100*sum(ge)/sum(L)))
print('median cov >=1000 %.1f  <1000 %.1f' % (
    s.median([c for l,c in zip(L,cov) if l>=1000]),
    s.median([c for l,c in zip(L,cov) if l<1000])))
PY
# 1597 6.53% by count 19.36% by bases ; median cov >=1000 5.0  <1000 2.0

# F4, F7, F8 — placements without a relative, contig rollup, within-contig spread, length bands
python3 -I - <<'PY'
import csv, collections, statistics as s
r = list(csv.DictReader(open('results/family_sort/family_calls_s1.tsv'), delimiter='\t'))
placed = [x for x in r if x['placed_at_gathering'] == 'True']
print('genes', len(r), 'placed', len(placed),
      'with a relative', len([x for x in r if x['relative_significant'] == 'True']),
      'placed AND relative', len([x for x in placed if x['relative_significant'] == 'True']),
      'placed with NO relative', len([x for x in placed if x['relative_significant'] != 'True']))
by = collections.defaultdict(list)
for x in r: by[x['contig']].append(x)
cls, spreads = collections.Counter(), []
for g in by.values():
    p = [x['placed_at_gathering'] == 'True' for x in g]
    cls['all' if all(p) else 'none' if not any(p) else 'mixed'] += 1
    b = [float(x['family_bits_per_pos']) for x in g if x['family_bits_per_pos']]
    if len(b) >= 2: spreads.append(max(b) - min(b))
print('contigs', len(by), dict(cls), 'single-gene', sum(1 for g in by.values() if len(g) == 1))
print('within-contig spread n=%d median %.3f' % (len(spreads), s.median(spreads)))
v = sorted(float(x['family_bits_per_pos']) for x in placed if x['family_bits_per_pos'])
print('bits_per_pos p10 %.3f median %.3f p90 %.3f' % (v[len(v)//10], s.median(v), v[9*len(v)//10]))
band = lambda n: next((h for h in (80,100,150,200,300,500) if int(n) < h), 999)
L = collections.defaultdict(lambda: [0, 0])
for x in r:
    k = band(x['aa_len']); L[k][0] += 1; L[k][1] += x['placed_at_gathering'] == 'True'
for k in sorted(L): print('aa <%s: n=%d rate %.3f' % (k, L[k][0], L[k][1]/L[k][0]))
PY
```

Each of those reads `family_calls_s1.tsv` and nothing else. None of these are experiments — they are re-readings of
committed tables — so none of them carry a seed or a manifest, and none should be quoted as a
measurement without being promoted into a script first.

---

*Review written 2026-12-03 against `2aea071` and PR #67 at `5c0b654`. No pipeline code changed,
nothing merged.*
