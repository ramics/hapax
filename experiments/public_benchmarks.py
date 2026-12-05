#!/usr/bin/env python3
"""Declared facts about external benchmark data, with a refusal instead of a default.

Why this is a module. `experiments/public_benchmarks.json` says, per dataset, what the
labels are, who assigned them, and **which tool has seen it**. That last field is the one
the whole exercise turns on: a benchmark whose sequences sit in the evaluated tool's own
reference database measures database proximity, which is the dead reading SPEC 11.1 names.
`results/opensource_bench/` and `results/bench_matched/` both rank four tools on a panel
this repo built from RefSeq - the file hapax searches - and both say in their own words
that this cannot settle the comparison.

The rule is `library_facts.py`'s rule, for the same reason: **a dataset not declared here
raises.** A set used without a leak statement is a set whose leak nobody wrote down, and
the cost of that is a publishable-looking number that was the database talking.
"""
from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FACTS = ROOT / "experiments/public_benchmarks.json"


class UndeclaredDataset(KeyError):
    """Raised rather than assuming a set is clean. An unstated leak is the defect."""


def _doc() -> dict:
    return json.loads(FACTS.read_text())


def dataset(name: str) -> dict:
    d = _doc()["datasets"]
    if name not in d:
        raise UndeclaredDataset(
            f"{name} is not declared in {FACTS.relative_to(ROOT)}. Add an entry giving at "
            f"least `source`, `licence`, `labels`, `basis` and `leak` before any run uses "
            f"it: a benchmark without a leak statement cannot be read. "
            f"Declared: {', '.join(sorted(d))}")
    return d[name]


def leak(name: str) -> list[str]:
    """Which tools have seen this set. Empty list means the question does not apply."""
    entry = dataset(name)
    if "leak" not in entry:
        raise UndeclaredDataset(f"{name} has no `leak` field; see the file's own rule")
    classes = _doc()["leak_classes"]
    for cls in entry["leak"]:
        if cls not in classes:
            raise UndeclaredDataset(
                f"{name} declares leak class {cls!r}, which is not one of "
                f"{', '.join(sorted(classes))}. Add it to `leak_classes` with what it means.")
    return list(entry["leak"])


def licence(name: str) -> str:
    return dataset(name)["licence"]


def release_used(release: str) -> str:
    """Why a particular RefSeq release is the cutoff, from the declaration not the code."""
    rel = dataset("refseq_release_catalogs")["releases_used"]
    if str(release) not in rel:
        raise UndeclaredDataset(
            f"RefSeq release {release} is not declared in {FACTS.relative_to(ROOT)}. A "
            f"cutoff date is the whole content of a time split; add it with why it was "
            f"chosen. Declared: {', '.join(sorted(rel))}")
    return rel[str(release)]


def asymmetry() -> str:
    """The sentence every report on these arms has to carry."""
    return _doc()["the_asymmetry_that_cannot_be_fixed"]


if __name__ == "__main__":
    doc = _doc()
    print(f"{FACTS.relative_to(ROOT)}: {len(doc['datasets'])} datasets declared")
    for name, entry in sorted(doc["datasets"].items()):
        print(f"  {name:24s} {entry['licence']:18s} leak={entry['leak'] or ['-']}")
    print()
    print(asymmetry())
