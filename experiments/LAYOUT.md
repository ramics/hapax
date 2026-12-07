# What is in `experiments/`, and which of it may be touched

Imo, 2026-12-03: the repo should look like a product. From outside, `experiments/` is 246
scripts that all look alike. They are not alike: three different things are mixed in there
and they have opposite handling rules. This page says which is which, and the census that
derives it is `experiments/layout_census.py`, whose output is `experiments/LAYOUT.tsv`.

Counts as regenerated 2026-12-07 (`python3 experiments/layout_census.py --out experiments/LAYOUT.tsv`).
The counts this page first carried were typed on 2026-12-03 and were not regenerated as
scripts landed, so they had drifted by 64 files; the table is the census's output, not prose:

| class | files | rule |
|---|---|---|
| `product` | 50 | `hapax run` starts it, or a started script imports it. Breaking one breaks the tool. |
| `package` | 12 | `src/hapax/` or `hapax.py` names it by path. Moving one breaks an install. |
| `provenance` | 196 | a committed result names it and pins its hash. Removing one breaks the record. |
| `test-pinned` | 8 | only a test names it, the figure generators among them, held to their committed output. |
| `support` | 12 | called only by another script in this directory. |
| `unreferenced` | 0 | nothing names it and no committed output is recorded for it. |

A file can be in two of those at once, and the order above is the order of precedence. A
results reference outranks a test mention on purpose: the first settles whether the file may
be removed, the second only settles whether somebody would notice. The `why` column of the
TSV names both when both apply.

## The three rules

**A `product` or `package` script is load-bearing and byte-identical on purpose.** The
science stages stay child processes rather than being lifted into the package, because the
process boundary is what scopes a stage's `code_sha256` to its own code
(`src/hapax/scripts.py`). The list is not typed anywhere: the census imports
`hapax.scripts.declared()` and the import closure it already computes, so a stage added
tomorrow appears here without an edit.

**A `provenance` script is finished, and that is not the same as dead.** CLAUDE.md ties a
committed number to the `script_sha256` of the script that wrote it. A script whose only
reference is a results manifest is the record of a published figure. Deleting it does not
break a run; it breaks the record, silently, which is worse.

**The product class grew by six on 2026-12-07, and five of those are a dependency chain
rather than new code.** Wiring the RNA-scoped output made `classify_contigs.py` import
`rna_only_scope.py`, which imports `plasmid_below_one.py`, `distant_range.py`, `dna_arm.py`
and `opensource_bench_protein_tier.py` — all four were `provenance` the day before. The
import is lazy and only fires when `[databases] rna_scope` is set, but the classification is
right: a started script names them, so breaking one can break a run. That is the price of
this repo's rule that a measured rule is imported and never re-typed, and it is cheaper than
the two bugs the rule exists to prevent.

**Only `unreferenced` is removable, and the set is empty.** This is the finding of this
pass and it is the opposite of what the cleanup audit assumed.

## The nine files grep calls dead, and what each one actually wrote

A reference graph over names finds callers. It does not find authors. Nine files have no
textual reference anywhere in the tree. Eight of them wrote a file that is committed, and
the ninth was renamed after its run, so the manifests that pin it name the path it used to
have:

| file | what it wrote |
|---|---|
| `contig_pile_names.py` | the comparator arms of `results/known_positive/` (its `--out` files are the `work/arms/*.jsonl` those manifests name) |
| `divergent_contig_queries.py` | the query set behind `results/divergent_contigs/`; it reuses `ec2_bigindex.py` unchanged, which is why nothing names the builder |
| `ec2_unknown_fold.py` | `results/unknown_fold/launch_i-*.json` — three committed launch records |
| `measure_shuffle_fallbacks.py` | the measured fallback rates in `experiments/SHARED.md` §1; it reports to stdout, so that table is its only record |
| `report_nucladder.py` | `results/nucleotide_ladder/TABLES.md` |
| `report_protladder.py` | `results/residue_protladder/ladder_summary.json` and that directory's tables |
| `report_spike.py` | `results/spike_holdout/TABLES.md` |
| `subsample_fasta.py` | the subsampled protein indexes the absence and mate-correlation ladders are measured against (`uniref50_1pct`, `uniref50_10pct` in `results/absence_curve/`) |
| `subsample_uniref_seeded.py` | `results/subtract_known/` — it ran as `experiments/subsample_uniref.py`, so those manifests name the old path; the rename changed no bytes, so the `script_sha256` beside that name still pins this code |

Each of those lines lives in `UNREFERENCED` in the census, and
`tests/test_layout_census.py` fails when the set moves in either direction. So a new orphan
has to be looked at before it can be dismissed, and an entry for a file something now calls
is stale and says so. The next person to ask "can I delete this?" gets an answer that was
checked rather than inferred.

## Why there is no `experiments/archive/`

The plan was to move the eleven shell runners and the six `ec2_*.py` launchers into an
archive subdirectory, since `hapax fetch-db` plus `hapax run` replaced the old way of
running a pass by hand on an instance. Checked against the tree, the move cannot be made
without breaking something it was supposed to leave alone:

- **Four of them are live fixtures, not history.** `prod_run.sh`, `prod_oneshot.sh`,
  `prod_userdata.sh` and `ec2_prod.py` are read by `src/hapax/prepare.py`,
  `src/hapax/fetchdb.py`, `hapax.py` and four tests, which assert that the package and the
  launcher agree on the database names and the stage list. That agreement is the only thing
  stopping the two drifting apart. Moving them means editing those tests for no gain.
- **Moving the rest breaks the re-run, which is the point of keeping them.** `ec2_common.py`
  holds this account's launch-time refusals and is imported by `fetch_run.py`,
  `recurrence_pass.py` and `run_ledger.py`, which stay. The other launchers do a bare
  `import ec2_common` against their own directory. Move the launcher and the import no
  longer resolves; move `ec2_common.py` too and the three scripts that stay no longer
  resolve. Either way a committed number stops being reproducible from a committed script,
  which CLAUDE.md requires. Editing the import instead changes the launcher's
  `script_sha256`, and that hash is what ties it to the launch records in
  `results/unknown_fold/`, `results/reach/`, `results/bigindex/` and `results/recurrence/`.
  The launchers also ship their payload to the instance by repo-relative path
  (`experiments/ec2_common.py` and `experiments/bigindex_userdata.sh` are literal strings
  in their payload lists), so a move empties the payload rather than failing at import.
- **Two of the shell runners say in their own first lines that they are provenance**, not a
  superseded way of working: `holdout_cascade_run.sh` and `path_settings_run.sh` record the
  argument sequence behind `results/holdout_cascade/` and `results/path_settings/`, which
  the per-script manifests do not make readable as an order. The first is also read by
  `tests/test_prod_run.py`, so it is a live fixture as well.

So the boundary is drawn here as a document instead of a directory, and nothing was moved.
Archiving by path would have cost either a test, a hash or a re-run; archiving by label
costs nothing and answers the same question.

The two subdirectories are not in the census and are not alike either.
`experiments/codon_assembler/` is the one thing here that genuinely is an archive: the
first direction, moved in unchanged with its own `METHOD.md` and its own results so that
provenance survived the recut, and run from that directory. `experiments/kmer_coverage/` is
the opposite — a Rust k-mer counter that `src/hapax/driver.py` and the end-to-end CI job
build and call, so it is a product dependency that happens to be compiled.

## If you are about to remove something

1. Run `python3 experiments/layout_census.py --check`. It is seven seconds.
2. If the file is `product` or `package`, stop: the install or a run depends on it.
3. If it is `provenance`, stop: `grep -rn <name> results/` names the number it wrote.
4. If it is genuinely `unreferenced`, find what it wrote before concluding it wrote
   nothing. That step is where this pass found eight of its nine.
