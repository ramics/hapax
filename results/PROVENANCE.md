# Provenance debts: the committed record's own weak points

Every entry here is already measured and recorded somewhere in the tree. What was missing
was one place that lists them, so that a reader of a headline can tell in one look whether
its provenance is clean. The convention they are read against is in
[`CLAUDE.md`](../CLAUDE.md): a manifest carries the seed, the git SHA, the parameters and a
content hash of the script, a `-dirty` SHA is unresolved provenance rather than provenance,
and a provenance change forces a re-run.

**Debt 7 moves a number, and it is the largest number in this tree.** Debts 1-6 do not;
where one could have, that is said explicitly and the direction is given. Debt 7 is
debt 1's twin with the opposite answer, and it is the reason this file is read before a
headline rather than after: the same manifest-writing defect, in a stage where the index
that was named and not consulted decided what the number was ABOUT. A withdrawn number stays in its table with its item closed; nothing
here is a quiet deletion.

| # | debt | state | moves a number? |
|---|---|---|---|
| 1 | Manifests name SILVA in `parameters` for stages that never consulted it | recorded, open | no — the census never read it |
| 2 | `subtract_known/`'s five seeds sit under two commits, three of the five `-dirty` | **closed by a clean re-run**: `subtract_recut/` | no — the headline is the clean directory's |
| 3 | 47 scripts import shared code whose hash their manifests never recorded | fixed forward in `provenance.py`, not retrofitted | no |
| 4 | `divergent_known` and `divergent_contig_workup` mapped back at a mate-2 trim of 16 where the measured prefix is 14 | pinned with the discrepancy stated; **decision below** | no load-bearing number; see 4 |
| 5 | Three scripts default their read paths to `data/ww_berlin/`, which neither `libraries.json` nor `data/MANIFEST.md` documents | **found 2026-11-23, open, not fixed here** | no — it fails loudly |
| 6 | A *correct* dinucleotide shuffle is not interchangeable with the canonical one, so "switch it to the shared module" is a re-run | measured and pinned by a test | no — but it would if switched blind |
| 7 | `prod_SRR34217566/run_s1` identified contigs against `viral` alone while its config declared `viral` **and** `sprot`, because `prepare.py` passed one index and `classify_contigs.py` skipped the other silently | **found and fixed 2026-12-03**; the pile re-derived in `redefine_pile/`, both defects under test | **yes — 52.99% of the pile, and the family headline from 81.74% to 35.79%**; the shipped report and tables now carry the re-derivation (2026-12-05, `results/contig_fates/`); see 7 |

## 1. SILVA is named in manifests that did not read it

`results/fail_loudly_audit/audit.json` records the verdict in the stage's own words:
*"numbers unaffected (the census never read SILVA); these manifests name an index in
`parameters` that was not consulted"*. It is a manifest-writing defect, not a measurement
defect: `parameters` was written from the argument namespace, so an index the run was
*offered* appears whether or not a tier reached it.

It is open on purpose rather than retrofitted. Rewriting a committed manifest to remove a
key would change the file that pins a result without re-running the result, which is the
one thing the convention exists to prevent. The forward fix is the consulted-index record
that PR #30 added — since then a run states what it actually read, and a stage that cannot
reach a named index refuses to start rather than skipping it silently. So a manifest written
before PR #30 is read as "these indexes were available", and one written after it as "these
indexes were consulted".

**What a reader should do with it:** take the index list in a pre-PR-#30 manifest as an upper
bound on what was consulted, and read the tier table in the same directory for what actually
removed anything. A tier that removed nothing and a tier that never ran look identical in
`parameters` and are distinguishable in the curve.

## 2. The 77.10% headline comes from the clean directory, and it is the recut

This one is closed, and the closing is worth stating because the two directories are easy to
confuse.

| directory | git SHA per seed | `script_sha256` |
|---|---|---|
| `subtract_known/` | `c7dfe7f9…-dirty` (s1, s2), `74ea377c…` (s3), `74ea377c…-dirty` (s4, s5) | absent |
| `subtract_recut/` | `1278233f…` for all five seeds | absent |

So `subtract_known/` is exactly the mixture `CLAUDE.md` says is not a five-seed result: two
commits, three trees that were not committed, and no script hash to pin the code whatever
the tree looked like. `subtract_recut/` is five seeds under one clean commit.

**The 77.10% (77.02–77.28) union is the recut's number**, and `subtract_known/REPORT.md`
§table quotes it from `subtract_recut/TABLES.md` rather than from its own run. SPEC §10 names
both directories on that row because the report and the numbers live apart; the number itself
has one source.

Neither directory carries `script_sha256`, because both predate the field. That is debt 3.

## 3. The import-hash gap is fixed forward, not retrofitted

`subtract_known.provenance` hashed only the calling script, and 47 scripts import `provenance`,
`kraken2`, `map_filter`, `_mm_index` and `dir_bytes` from it. A change to any of that shared
code was therefore invisible to the caller's `script_sha256`: two runs could carry the same
hash and different code.

`experiments/provenance.py` (PR #35) closes it, adding `modules_sha256` — every module loaded
from this repo, hashed — and `code_sha256` over the script and those modules together. Two
runs with equal `code_sha256` ran the same Python from this repo.

**Nothing in `results/` carries `modules_sha256` yet**, because switching a script to the
shared module changes its `script_sha256`, and under the re-run convention that means
re-running the directory it wrote. The ranked list of what is still copied, with each copy's
measured behaviour, is `experiments/SHARED.md`; each script switches when it is next touched
for its own reason. New code imports, and a tripwire test fails on a new copy.

**What a reader should do with it:** a `script_sha256` on a pre-PR-#35 directory pins the
entry script and not the shared code underneath it. Where that matters, the git SHA is the
stronger field, and a clean one pins everything.

## 4. The mate-2 trim of 16 in the two divergent stages: the decision is not to re-run

`divergent_known.py` and `divergent_contig_workup.py` trimmed 16 nt off mate 2 when mapping
reads back onto contigs, where the measured non-template prefix is 14
(`results/nontemplate_prefix/`, mode exactly 14 in 5/5 seeds on both RNA libraries). It is
pinned as `trim_r2_for_mapback` in `experiments/libraries.json` with the discrepancy stated,
rather than reconciled behind the results' back.

**Asked to decide rather than leave it pinned forever: do not re-run, and retire the pin when
either stage next re-runs for its own reason.** The reasoning, so the decision can be
overturned on evidence rather than re-argued:

- **What it can touch is depth and evenness only.** The trim applies to the map-back stage.
  Identity, aligned length, subject and query coverage, the gene-level spread, the role
  ordering and both artefact controls come from the protein search over contig sequence,
  which never sees a trimmed read.
- **Nothing load-bearing is a depth number.** Of the rows SPEC §10 draws from these two
  directories, none is a depth or an evenness figure. Depth appears in the description of the
  six or seven near-finished genomes (171–467x) and in the evenness field of
  `divergent_contigs/` §4; both are read as bands, and a 2-base over-trim on one mate of a
  107/93 pair is a ~2% uniform reduction in mapped bases. It cannot reorder contigs, because
  it applies to every read in the arm equally.
- **It is the conservative direction.** Over-trimming removes real template, so every depth
  and breadth figure in those two directories is a *floor*. A re-run at 14 would move them up
  slightly, which is the direction that makes the near-finished genomes look better, not
  worse.
- **The cost is not the objection.** `divergent_known` is 951 s on 4 cores and fits
  in-container; the re-run is affordable. The objection is that it would move committed
  numbers for no gain in what those numbers are used for, and a re-run that changes a figure
  buys a reconciliation debt of its own in every report and figure that quotes it.

What *does* change here is one line of prose: `divergent_contigs/REPORT.md` said mate 2 was
trimmed 16 nt "as everywhere in this repo", which was true of neither the repo nor the measured
prefix. Corrected in place, with the discrepancy named.

## 5. Three scripts defaulted to a data path the manifest does not document — resolved, and the premise corrected

`absence_curve.py`, `absence_residual.py` and `rrna_match_source.py` default `--r1`/`--r2`
to `data/ww_berlin/SRR23973193_{1,2}.fastq.gz`. Every other script, `libraries.json`'s `r1`
and `r2`, and every Berlin entry in `data/MANIFEST.md` say `data/berlin/`. Both spellings
appear in committed manifests — 62 occurrences of `data/berlin/` against 18 of
`data/ww_berlin/` — so the directory was renamed at some point and three defaults were left
behind.

**It cannot corrupt a number.** A wrong path is a missing file, so the run fails rather than
reading the wrong library; this is the loud kind of defect, which is why it has survived. The
three scripts do resolve `trim_r2` through `library_facts`, and because the stale path still
carries the right accession it satisfies `paths_name_library`, so the refusal that catches a
*different* library's reads correctly does not fire here.

**Resolved as recommended, 2026-11-23.** A read path is a fact about a sequencing run, so
`library_facts.resolve_args` now fills `r1`/`r2` from `libraries.json` where they appear in
its `keys`, and the three scripts carry `default=None`. Nothing points at a path this file
chose: Berlin's entry already recorded `data/berlin/SRR23973193_{1,2}.fastq.gz`, which is
the spelling 62 committed manifests use. Two refusals come with it, both asserted in
`tests/test_library_facts.py`: **agreement is decided before any path is filled**, so giving
mate 1 of one run and letting mate 2 default refuses rather than handing over the named
library's mate 2; and a library whose entry has no `r1` refuses rather than borrowing
Berlin's, which is the holdout library's case. A resolved path is made absolute against the
repo root, because the same command is run from scratch directories and EC2 mounts.

**And the premise of this entry was half wrong, which is worth more than the fix.** The
directory was not simply renamed. The READS are documented under `data/berlin/` (62 against
18), but every committed manifest that names an ASSEMBLY subset says
`data/ww_berlin/spades_sample*.fa` — 11 to 13 occurrences, and **none** under
`data/berlin/`. So `absence_residual.py --ref` and `rrna_contigs.py --contigs` are not
stale: they name the spelling their own results were produced under, and "correcting" them
to match the reads would have pointed them at a path nothing documents. They are still
sample-specific defaults and belong here as an `assembly` fact, which needs somebody who
can see `data/` on disk — the one thing this container cannot check is which spelling
exists. **Open, scoped, and smaller than it was.**

**What moved as a consequence.** The `script_sha256` of `absence_curve.py`,
`absence_residual.py`, `rrna_match_source.py` and `library_facts.py` changed, so
`results/absence_curve/`, `results/absence_residual/` and `results/rrna_match_source/` now
carry a hash that does not match the committed code. No number moved — a read path cannot
corrupt one, because a wrong path is a missing file — and this is recorded rather than
regenerated, the same decision as §3 and the same precedent as the trim-and-stride pass.

## 6. Not a debt, but the trap next to one: a correct copy is still not interchangeable

Worth a section because a tidy-up is exactly when this gets broken, and because it was nearly
broken during this one.

`holdout_run.dinuc_shuffle` is **correct**. Over 400 real sequences from this repo's corpus it
preserves length, dinucleotide composition and both endpoints on every one, and never fails.
So does `shuffle_control.dinuc_shuffle`. They agree on **0 of 400**, because Altschul-Erikson
admits many valid walks and the two consume the generator differently.

So the instinct that follows from `CLAUDE.md`'s rule — a shuffle lives in one module and is
imported, never re-typed — has a measured exception for the *existing* dinucleotide copies:
switching `reach_queries.py` or `holdout_run.py` to the canonical module **redraws every
shuffled sequence** and so moves the null in `results/reach/` and `results/holdout_run/`.
Both of those nulls read 0.00%, so the **conclusion** survives a redraw and any **count**
does not. That makes it a re-run, not a switch.

This is the opposite of the mononucleotide case, where
`test_mono_copies_draw_identically` proves the switch changes nothing but the hash — which is
why `experiments/SHARED.md` could say a switch is free there and cannot say it here.

**Correctness is what to check on a copy; interchangeability is a separate question, and here
the answer is no.** Pinned by
`tests/test_shuffle_control.py::test_dinuc_copies_do_not_draw_identically`, which fails if a
walk is ever changed in a way that makes them agree — at which point the committed nulls that
used the old one need re-running.

## 7. The pile was defined against one of the two protein indexes the run declared

**This is debt 1 with the opposite answer.** Debt 1 is a manifest naming an index a stage
never read, where the number was unaffected because the stage was not supposed to read it.
Here the stage *was* supposed to read it, the manifest recorded the omission in a field
nobody compares, and the index decided the composition of the pile that tiers 2 and 3 are
entirely about.

`results/prod_SRR34217566/run_s1/contig_identification.json`:

```
"protein_dbs": ["viral"]
```

against `invocation.json`'s own config text, which carries both
`protein = "/opt/hapax/db/prot/viral.dmnd"` and `sprot = "/opt/hapax/db/prot/sprot.dmnd"`.
Two causes, both now under test in `tests/test_contig_indexes.py`:

- `src/hapax/prepare.py` passed `cfg.database("protein")` — one index — where
  `hapax.cli.legacy_argv` passes the declared ordered pair to the read-level cascade. A
  test already asserted the pair reaches the *read* stage; nothing asserted it for the
  stage that defines the pile.
- `experiments/classify_contigs.py` then did `if not db.exists(): continue`, and wrote
  `"protein_dbs": [d.stem for d in args.dmnd if d.exists()]` — so the one field that could
  have exposed the first defect was filtered by the second. The stage had no preflight at
  all, which is `loud.py` rule 1 in the one place it was never applied.

**What it moves.** `results/redefine_pile/`: the pile is 24,442 contigs, Swiss-Prot
identifies **12,951 of them (52.99%)** at the run's own bitscore of 50, at median 56.1%
identity over 87.9% of the contig, and the family-placement headline over the surviving
contigs falls from **81.74% to 35.79%**. The dinucleotide-shuffled arm reads 0 of 24,442 at
that threshold, so this is not a threshold artefact.

**What it does not move, and this is the part worth reading twice.** All three viral
structural calls survive. The pile lost 80% of its scored genes and kept its entire viral
signal, so the removal is background removal — which is what the tier is for — and no
viral finding in `results/` is withdrawn by this.

**What was still owed, and what has been paid, 2026-12-05.** The shipped report and its
generated tables quoted the one-index pile throughout, so the largest number in this tree
had to be corrected by hand in every sentence that cited it. `results/contig_fates/` now
re-derives the split at the run's own operating point — **33,689 contigs named, 74.57% of
the assembly and 78.75% of its bases**, against `identified_frac` 0.4590 and
`identified_bases_frac` 0.5008 — and partitions the whole 45,180-contig assembly into
mutually exclusive fates asserted to sum in contigs and in bases.
`experiments/report_prod.py` prints that re-derivation inside
`prod_SRR34217566/TABLES.md`, beside the run's own split and labelled as a re-derivation,
so the tables and the report can no longer disagree, and `prod_SRR34217566/REPORT.md` §9
lists each old reading against the measurement that replaced it. The one quantity that had
been read as `45,180 − 20,738 − 11,491` is now counted from
`redefine_pile/newly_identified_s1.tsv` at **12,951** and checked for disjointness.

**What is still owed.** Three things, and none of them is the pile's size.

- `route_protein_only` 0.1012, the tier-2 population census, and the blind-spot, ranking
  and public-health stages downstream of them are still the one-index pile's. Re-deriving
  the pile does not re-run those, and a production re-run needs the 16 GB Kraken2 database,
  which is not on the container this was measured on. Until that run exists, a reader
  comparing a tier-2 figure from `prod_SRR34217566/` with one from `redefine_pile/` or
  `contig_fates/` is comparing two different piles.
- The run's own `contig_identification.json` is left exactly as the run wrote it. Rewriting
  a committed manifest to carry a number the run did not produce is the one thing this
  convention exists to prevent, which is why the correction lives beside it and is labelled
  rather than substituted for it.
- `prod_SRR34217566_oneshot/` ran before the fix as well and says so in its own §"The
  contig split in this pass saw one protein index"; its read-level cascade, ladder and
  field calibration are unaffected and stand as written.

## 8. Two discarded runs of `family_sort.py` for `results/family_floor/`

Neither is committed and neither contributed a number; this entry exists because the
reason the first was discarded is now a guard in the stage and the reason the second was
discarded is now a test.

**Run 1, discarded for unresolved reference provenance.** A background fetch of the Pfam
atlas from the InterPro API was believed killed and was not. It completed mid-run at
17:21 UTC on 2026-12-03 and overwrote `data/db/pfam/Pfam-A.hmm`, replacing the bulk
release file (`sha256_16 4f86f23f7d673cf6`, first model `023R_N`) with an API-assembled
atlas (`8918fdb274e52f5d`, first model `7tm_1`) — the same 53,275 families, the same byte
count, a different order. The stage opens the atlas afresh per arm per operating point,
six opens in a run, so the real arm and the shuffled arm it is calibrated against read
different files, and the manifest, which hashed the atlas at the end, stamped the final
file's identity onto all six. Fixed in the stage: both references are hashed at the start
AND at the end and a run whose reference moved **raises before writing any manifest**
(`tests/test_family_bands.py`). The references are now read-only copies under
`data/db/pfam_pinned/` and `data/db/prot/`, and the committed run's atlas is
byte-identical to `results/family_sort/`'s.

**Run 2, discarded for a defect in its own control.** The per-band bits-per-position bar
was read as a band-wide maximum. It is a ratio, so the maximum was set by the shortest
model the null happened to hit — one 13-position repeat (`CXCXC`, PF03128) at 1.2737 bits
per position — and it withdrew 1,557 of the 101–150 aa band's 1,758 real calls against
models of median length 127. The numbers were in hand and were not published. The channel
now judges a call only against null placements on models within 2× its own and declines
where there are none, both readings are reported, and the committed run is the third.

## 9. Two discarded runs of `unknown_census.py` for `results/unknown_census/`

Neither is committed and neither contributed a number. Both are recorded because what they
cost is now a test and a rule rather than a memory.

**Run 1, discarded for a defect in its own test, not in its control.** The join arm split
each query at its midpoint and asked for a parent per half. A join's junction sits wherever
its two parents' lengths put it, so one "half" of a constructed join contained sequence from
both parents and the arm measured **36% sensitivity on 500 joins it should have caught every
one of**. The breakpoint is a parameter of a split test and is now fitted over every
position, which took the same arm to 95.4% with its false-flag arm unchanged. What makes
this an entry rather than a commit message: the number that exposed it was the
**constructed-positive** arm, and a version of this test shipped without one would have
read 0.01% on the pile and been believed.

**Run 2, discarded for unresolved provenance.** The first complete run was made against a
dirty tree and its manifest carried `9a7cb611...-dirty`, which names HEAD and not the code
that ran (CLAUDE.md). The scripts were committed and the whole run was repeated from
`2a3d4b7` with every output deleted first; every number is identical across the two, which
is the cheap reproduction the provenance rule exists to produce. The run is 188 seconds, so
there was no reason to argue about it.

---

## 10. Not a debt: `results/public_bench/` has an actual reproduction, and it was accidental

Every other entry here is something the record is weak about. This one is the opposite, and
it belongs in the index because the index is where a reader looks to find out which numbers
have been re-run and which only could be.

`results/public_bench/` was produced by running `experiments/public_bench_run.sh` end to end
four times, as each defect it exposed was fixed. The last two runs were from a clean tree,
at `0489ec1` and then at `c8407e5`. **Between those two, every measured number is
byte-identical.** The only lines that differ in any of the twelve manifests are the
provenance fields themselves and one timing — `protein_tier` on `timesplit_b500`, 0.0 s to
0.1 s. All twelve carry `tree_dirty: false` and one git SHA, and the seven tool manifests
share one `script_sha256` because they are one script.

**It was not planned.** The second clean run was forced by this repo's own rule that a
provenance change forces a re-run: pinning the spreadsheet engine in
`experiments/public_bench_labels.py` changed that script's hash, so what it describes had to
be run again. CLAUDE.md predicts exactly this — "nobody schedules a reproduction campaign, so
the rule is the cheap version" — and it is the second time the mechanism has delivered one,
after `results/residue_structure/` (§6c).

**What it does not establish.** A re-run inside one container reproduces the code, not the
staging: the same RefSeq downloads, the same geNomad database build, the same tool binaries.
Determinism across containers is claimed only for the three columns `results/bench_matched/`
reproduced on a fresh machine, not for this directory. And the arms' tool outputs are cached
on their own output across runs — each row says `reused` where they were — so the second
clean run re-executed the code and the report, and re-ran VirSorter2's two new arms, but did
not re-execute the cached geNomad and Jaeger searches. Seed 1 only, so nothing here is a
spread.

## 11. `results/plasmid_below_one/` reads four merged runs as inputs, by hash, and re-derives none

Every committed number this run consumes is read through `provenance._sha` and recorded in
the manifest beside the value: `results/plasmid_calls/plasmid_calls_s1.json` for the call
sets, `results/mobile_gene_gate/mobile_gene_gate_plasmid_s1.json` and `family_set.json` for
the shipped gate's operating point, `results/plasmid_ambiguity/tiers.tsv` for the adjudicable
stratum, and `results/rna_margin/rule.json` for the divergent-panel retention grid. None is
recomputed. That is deliberate and it is a limit: the four PRs those files came from are the
provenance for them, and if one is later corrected this directory does not notice — the
hashes say *which* version was read, not that it was right.

The one quantity re-derived rather than read is the cascade itself, asserted by
`--expect ARM:BEFORE/CONTEST/SHIPPED/GATED` before any new number is computed: 995/377/188/
137/107 on the plasmid arm, 400/260/245/238/236 on the dsDNA phage arm, 910 of 934 whole
genomes. The assertion exists because `results/plasmid_calls/` was produced against a
still-streaming release catalogue once and gave a complete-looking manifest for 34 query
genomes.

**The retention figures in §7 of the report are an upper bound on the damage, not a
measurement of this cascade.** `results/rna_margin/rule.json`'s grid prices a *bare best-hit
bitscore floor* on the divergent panel; the shipped cascade is strictly stricter, so its
retention at the same floor is at most that and probably less. The report says so and the
number is not labelled as the cascade's.

## 12. `results/rna_all/` carries two post-hoc amendments and does not edit its declaration

Both corrections this run made are in the manifest as `amendment_2_*` and `amendment_3_*`
rather than in `experiments/rna_all.json`, which is unchanged: every manifest pins the
declaration by `declaration_sha256`, so editing a pre-registration breaks the link to the
runs that cite it. The same convention `results/rna_only_scope/`'s amendment 1 and
`results/mobile_gate_distant/`'s amendment 2 follow.

Amendment 2 is the one that reaches other directories. The declared axis — the operating
bitscore — is not the binding floor, because `region_contest.read_hsps` filters at
E ≤ 1e-5 before any bitscore applies. **That filter is an operating point no manifest in
this repository records**, including the ones that quote a bitscore as though it were the
threshold that decided. The fix is additive: `read_hsps` takes `significance=` with the
module constant as its default, so every committed number stands and the 26 existing tests
pass unchanged. Nothing has been re-run to add the field retrospectively, and until
something is, a "bitscore 50" elsewhere in `results/` should be read as "bitscore 50 at
E ≤ 1e-5" (SPEC §11.38).

Amendment 3 is local but worth the entry because of how it was found: running the grid twice
with different arm sets gave different answers from identical hit tables, which is the
`chase a disagreement about a control before any result` rule paying for itself a second
time. The label table is now built from every subject in every hit file at any E-value, and
the grid raises on a subject it cannot find rather than labelling it `unresolved`.

The committed inputs this run reads by hash and does not re-derive:
`results/contig_fates/contig_fates_s1.tsv` for the fate partition and the named-cellular
negative, and the two release catalogues. The cascade itself is re-derived and asserted with
`--expect` and `--expect-tier` before any new number is read, including
`results/mobile_gate_distant/`'s per-tier column (160/152/149/145/116).
