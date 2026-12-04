#!/usr/bin/env python3
"""What a reference index IS, from one committed file, with a refusal instead of a default.

WHY THIS EXISTS. `results/holdout_cascade/` measured the cascade removing a withheld virus
in tier 1 at 66.5% identity over 620 aa against a RefSeq **viral** protein, and reporting it
nowhere: `strains.json` and `layers.json` read the residue, and the contig was never in the
residue. The removal was correct - the reads really are explained by that contig - and the
silence was the defect. The three published tools benchmarked in `results/opensource_bench/`
all report that genome, because all three ask *is this viral* and hapax's tier 1 asked *can
anything name this* and then threw the answer's provenance away.

The missing fact is one word per index: a hit against RefSeq viral and a hit against
Swiss-Prot are both "named", and only one of them is "named as a virus". That word was
available at the moment of the search and nothing carried it.

THE REFUSAL IS THE POINT, and it is the same shape as `library_facts.py`. An index this file
does not know raises. It does **not** default to background, because defaulting to background
is precisely the behaviour that lost the holdout virus: the cascade pooled every index into
one `identified` set and no caller had to say what any of them were. It does not default to
viral either, which would call most of a metagenome. A new index is declared or the run
refuses.

WHAT A VIRAL CLASS DOES AND DOES NOT BUY. A hit against a viral index at the operating point
makes a contig reportable as a viral call. It does not make it a virus: the subject is the
nearest *named* relative, the index is a name test, and SPEC 5.2's two axes still hold - what
a record IS and what it INFECTS are different questions, and the phage bucket's complement
reads *virus, nothing says phage*, never *not a phage*. The wording this module hands the
caller says relative, and the band label says how far away it is.
"""
from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CLASSES = ROOT / "experiments/reference_classes.json"

#: The classes a hit can be read as a viral call from. One entry, deliberately: the
#: nucleotide taxonomic route carries a taxid and a confidence, not an identity and a
#: coverage, so it cannot populate a distance on SPEC 5.1's continuum and is declared
#: `taxonomic_mixed` rather than approximated. That understates sensitivity rather than
#: overstating it, which is the direction this repo errs in on purpose.
VIRAL_CLASSES = frozenset({"viral"})


class UnknownReference(KeyError):
    """Raised rather than falling back. A guess here is a silent class change."""


def _doc() -> dict:
    return json.loads(CLASSES.read_text())


def known() -> list[str]:
    return sorted(_doc()["indexes"])


def reference(index: str) -> dict:
    """The declared entry for an index stem, or a refusal naming what to add."""
    d = _doc()["indexes"]
    if index not in d:
        raise UnknownReference(
            f"{index!r} is not declared in {CLASSES.relative_to(ROOT)}, so this run cannot "
            f"say whether a hit against it is a viral call or background removal. Add an "
            f"entry giving `class` (one of {', '.join(sorted(_doc()['classes']))}), "
            f"`what_it_is` and `basis`. There is no default: an index silently treated as "
            f"background is how the holdout virus was lost (results/holdout_cascade/). "
            f"Declared: {', '.join(known())}")
    return d[index]


def reference_class(index: str) -> str:
    entry = reference(index)
    cls = entry.get("class")
    if cls not in _doc()["classes"]:
        raise UnknownReference(
            f"{index!r} declares class {cls!r}, which is not one of "
            f"{', '.join(sorted(_doc()['classes']))} in {CLASSES.relative_to(ROOT)}")
    return cls


def is_viral_reference(index: str) -> bool:
    """Whether a hit against this index is reportable as a viral call."""
    return reference_class(index) in VIRAL_CLASSES


def class_meanings() -> dict:
    return _doc()["classes"]


# ------------------------------------------------------------------ the reading, not a call
def band(identity_percent: float) -> str:
    """SPEC 5.1's band label for an amino-acid identity.

    A band is a READING printed beside the number it came from, never substituted for it.
    The ladder lives in the committed JSON so that the words have one place to be wrong in,
    which is the same correction `architecture_call.py` made to the web view's English.
    """
    if identity_percent is None:
        raise ValueError("a band without an identity is a label with no number under it")
    for rung in _doc()["bands"]["ladder"]:
        if identity_percent >= rung["min_identity_percent"]:
            return rung["label"]
    raise AssertionError("the ladder's last rung must be open at the bottom")


def band_warning() -> str:
    return _doc()["bands"]["the_warning_that_travels_with_them"]


def provenance_fields() -> dict:
    """What a manifest records so a reader can tell which vocabulary was applied."""
    import hashlib
    raw = CLASSES.read_bytes()
    return {"reference_classes": str(CLASSES.relative_to(ROOT)),
            "reference_classes_sha256": hashlib.sha256(raw).hexdigest(),
            "viral_classes": sorted(VIRAL_CLASSES),
            "declared_indexes": known()}
