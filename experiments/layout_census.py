#!/usr/bin/env python3
"""Classify every file in `experiments/` by what it is for, from the repository itself.

WHY THIS EXISTS. `experiments/` holds 182 scripts and from the outside they all look the
same. Three different things are mixed in there and they have opposite handling rules:

  - a script the installed package starts (`hapax run` shells out to it, byte-identical,
    because the process boundary is what scopes a stage's `code_sha256` -- see
    `src/hapax/scripts.py`). Breaking one breaks the product;
  - a script that is the provenance of a committed number. Nothing calls it any more and
    nothing will; a results manifest names it and pins its `script_sha256`. Deleting one
    silently breaks the record CLAUDE.md's hash rule exists to keep;
  - a script that nothing names at all.

Only the third class is removable, and the audit that proposed removing it was run with
grep. **Grep is the wrong instrument for the second class**, and this script exists
because of what that cost: of the nine files with no textual reference anywhere in the
repository, eight turned out to have written a committed output and the ninth was renamed
after its run, so the manifests that pin it name the path it used to have. A reference
graph over names finds callers. It does not find authors.

So the census here derives what can be derived and refuses the rest:

  - the product class is taken from `hapax.scripts.declared()` and the import closure it
    already computes, imported rather than re-listed, because a list typed here would
    drift from the registry the moment a stage is added;
  - the referenced class is a reference graph over every text file small enough to be a
    manifest, a report or a script;
  - the unreferenced class is reported as a *question*, never as dead weight. `--check`
    fails when that set differs from `UNREFERENCED`, whose entries each name the committed
    output the file wrote and who checked it. A new orphan therefore shows up as a failure
    rather than as silence, and an entry can only be removed by someone who has looked.

WHAT IT IS NOT. Not an experiment: it measures the repository, not the water, so it takes
no `--seed` and writes no run manifest. Its output is a layout fact that changes when the
tree changes, which is why `LAYOUT.md` cites it rather than restating it.
"""

from __future__ import annotations

import argparse
import collections
import json
import os
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EXP = ROOT / "experiments"

#: Files with no textual reference anywhere in the tree, each with the committed output it
#: wrote. Checked by hand on 2026-12-03 against `results/`; the output path is the evidence
#: that the file is provenance rather than dead weight. An entry whose value is None is
#: genuinely unused: nothing references it and it produced nothing that was kept.
UNREFERENCED: dict[str, str | None] = {
    "contig_pile_names.py": (
        "the comparator arms of results/known_positive/ -- its --out files are the "
        "work/arms/*.jsonl that known_positive_s1.json and identified/family_sort_s1.json "
        "name"
    ),
    "divergent_contig_queries.py": (
        "the query set behind results/divergent_contigs/ (core_nt_block_001.jsonl, "
        "core_nt_s1.json); the launcher it feeds was reused unchanged, which is why "
        "nothing names this builder"
    ),
    "ec2_unknown_fold.py": (
        "results/unknown_fold/launch_i-*.json -- three committed launch records, written "
        "by this launcher"
    ),
    "measure_shuffle_fallbacks.py": (
        "the measured fallback rates in experiments/SHARED.md section 1; it reports to "
        "stdout, so the table is its only record"
    ),
    "report_nucladder.py": "results/nucleotide_ladder/TABLES.md",
    "report_protladder.py": (
        "results/residue_protladder/ladder_summary.json and that directory's tables"
    ),
    "report_spike.py": "results/spike_holdout/TABLES.md",
    "subsample_fasta.py": (
        "the subsampled protein indexes the absence and mate-correlation ladders are "
        "measured against (uniref50_1pct, uniref50_10pct in results/absence_curve/)"
    ),
    "subsample_uniref_seeded.py": (
        "results/subtract_known/ -- it was called experiments/subsample_uniref.py when the "
        "cascade ran it, so those manifests name it by the old path; the rename changed no "
        "bytes, so the script_sha256 beside that name still pins this code (see its "
        "docstring)"
    ),
}

#: A file this size is a row dump, an index or a FASTA, not something that can name a
#: script. Reading the whole of results/ costs about 650 MB for no additional reference.
MAX_BYTES = 2_000_000

#: The census's own files, which are left out of the corpus because they are *about* every
#: script rather than callers of any. This is not tidiness: `LAYOUT.tsv` has one row per
#: script, so a census that reads its own output finds every file referenced and can never
#: report an orphan again. It passed locally, where the output was not yet committed, and
#: failed the first time CI ran it with the file in the tree -- the shape of defect this
#: repo keeps paying for, which is a control that cannot fail.
NOT_A_CALLER = (
    "experiments/LAYOUT.tsv",
    "experiments/LAYOUT.md",
    "experiments/layout_census.py",
    "tests/test_layout_census.py",
)

_FILE = re.compile(r"([A-Za-z0-9_]+)\.(?:py|sh)\b")
_IMPORT = re.compile(r"(?:^|\n)[ \t]*(?:import|from)[ \t]+([A-Za-z0-9_]+)")


def tracked() -> list[str]:
    out = subprocess.run(
        ["git", "ls-files"], cwd=ROOT, capture_output=True, text=True, check=True
    )
    return out.stdout.split()


def experiment_files(files: list[str]) -> list[str]:
    """Top-level scripts in experiments/. Subdirectories are their own archives."""
    return sorted(
        f
        for f in files
        if f.startswith("experiments/")
        and (f.endswith(".py") or f.endswith(".sh"))
        and "/" not in f[len("experiments/") :]
    )


def reference_graph(files: list[str], targets: list[str]) -> dict[str, dict[str, int]]:
    """Who names whom, by file name and by import, over every readable text file.

    Counts both `x.py` as a path or a manifest field and `import x`, because a results
    manifest names a script by path and a sibling script names it as a module.
    """
    # A stem can name more than one target: `x.py` and `x.sh` are two scripts with one
    # stem, and a dict keyed by stem silently keeps whichever was built last. The shadowed
    # one then reads as referenced by nothing and classifies as removable, which is the
    # exact wrong answer from a census whose job is to say what cannot be removed.
    stems: dict[str, list[str]] = {}
    for t in targets:
        stems.setdefault(Path(t).stem, []).append(t)
    hits: dict[str, dict[str, int]] = {t: {} for t in targets}
    for f in files:
        if f in NOT_A_CALLER:
            continue
        p = ROOT / f
        try:
            if p.is_symlink() or not p.is_file() or p.stat().st_size > MAX_BYTES:
                continue
            text = p.read_text(encoding="utf-8", errors="ignore")
        except OSError:
            continue
        names = collections.Counter(_FILE.findall(text))
        for m in _IMPORT.findall(text):
            names[m] += 1
        for name, count in names.items():
            for target in stems.get(name, ()):
                if target != f:
                    hits[target][f] = count
    return hits


def product_set() -> dict[str, str]:
    """The scripts `hapax run` can start, and the modules they import.

    Imported from the package rather than listed here: `declared()` is derived from the
    stage registry, so a stage added tomorrow lands in this census without an edit.
    """
    sys.path.insert(0, str(ROOT / "src"))
    from hapax import scripts  # noqa: PLC0415  (deliberate: after the path insert)

    out: dict[str, str] = {}
    for name in scripts.declared():
        out[name] = "started by the package"
        path = EXP / name
        if path.exists():
            for mod in scripts.import_closure(path, EXP):
                out.setdefault(Path(mod).name, f"imported by {name}")
    return out


def classify(files: list[str]) -> list[dict]:
    targets = experiment_files(files)
    graph = reference_graph(files, targets)
    product = product_set()
    rows = []
    for t in targets:
        base = Path(t).name
        refs = graph[t]
        by_results = sorted(f for f in refs if f.startswith("results/"))
        by_package = sorted(f for f in refs if f.startswith("src/") or f == "hapax.py")
        by_test = sorted(f for f in refs if f.startswith("tests/"))
        if base in product:
            klass, why = "product", product[base]
        elif by_package:
            klass, why = "package", f"named by {by_package[0]}"
        elif by_results:
            # Provenance outranks a test mention deliberately: a results reference is the
            # record of a number and settles whether the file may be removed, where a test
            # only settles whether somebody would notice.
            why = f"named by {by_results[0]}"
            if by_test:
                why += f", also pinned by {by_test[0]}"
            klass = "provenance"
        elif by_test:
            klass, why = "test-pinned", f"named by {by_test[0]}"
        elif refs:
            klass, why = "support", f"used by {sorted(refs)[0]}"
        elif base in UNREFERENCED and UNREFERENCED[base]:
            klass, why = "provenance", f"wrote {UNREFERENCED[base]}"
        else:
            klass, why = "unreferenced", "nothing names it and no output is recorded"
        rows.append(
            {
                "path": t,
                "class": klass,
                "why": why,
                "referenced_by": len(refs),
                "results_refs": len(by_results),
            }
        )
    return rows


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, help="write the census as TSV here")
    ap.add_argument("--json", type=Path, help="write the census as JSON here")
    ap.add_argument(
        "--check",
        action="store_true",
        help="exit non-zero if the unreferenced set differs from UNREFERENCED",
    )
    args = ap.parse_args()

    files = tracked()
    rows = classify(files)
    counts = collections.Counter(r["class"] for r in rows)

    if args.out:
        lines = ["path\tclass\treferenced_by\tresults_refs\twhy"]
        lines += [
            "\t".join(
                [r["path"], r["class"], str(r["referenced_by"]), str(r["results_refs"]), r["why"]]
            )
            for r in rows
        ]
        args.out.write_text("\n".join(lines) + "\n")
    if args.json:
        args.json.write_text(json.dumps(rows, indent=1) + "\n")

    for klass in ("product", "package", "test-pinned", "provenance", "support", "unreferenced"):
        print(f"{klass:16s} {counts[klass]:4d}")
    print(f"{'total':16s} {len(rows):4d}")

    graph_unref = {
        Path(r["path"]).name
        for r in rows
        if r["referenced_by"] == 0
    }
    declared_unref = set(UNREFERENCED)
    if args.check:
        new = sorted(graph_unref - declared_unref)
        gone = sorted(declared_unref - graph_unref)
        if new:
            print(
                "\nFAIL: nothing in the tree names these, and no committed output is "
                "recorded for them. Find what each one wrote before removing it, and add "
                "it to UNREFERENCED:\n  " + "\n  ".join(new),
                file=sys.stderr,
            )
        if gone:
            print(
                "\nFAIL: these are named by something now, so their UNREFERENCED entry is "
                "stale:\n  " + "\n  ".join(gone),
                file=sys.stderr,
            )
        if new or gone:
            return 1
        print("\ncheck: the unreferenced set matches UNREFERENCED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
