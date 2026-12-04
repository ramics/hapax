"""The layout census stays true, so a new orphan is a failure and not a silence.

WHY THIS IS A TEST AND NOT A NOTE IN A DOCUMENT. `experiments/LAYOUT.md` says which
scripts the product starts, which are the provenance of a committed number, and which
nothing names. The third set is the only one anybody may remove, and the audit that
proposed removing it used grep: of the nine files with no textual reference, eight had
written a committed output and the ninth was renamed after its run. A document recording
that is a document that goes stale the next time a script is added. So the set is derived
here, and `experiments/layout_census.py --check` fails when it moves in either direction:
a file that nothing names and that carries no recorded output has to be looked at before
it can be dismissed, and an `UNREFERENCED` entry for a file something now calls is stale
and says so.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CENSUS = ROOT / "experiments/layout_census.py"


def _run(*args: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(CENSUS), *args],
        cwd=ROOT,
        capture_output=True,
        text=True,
    )


def test_unreferenced_set_matches_what_was_checked_by_hand():
    done = _run("--check")
    assert done.returncode == 0, (
        "the set of files nothing names has changed.\n"
        f"stdout:\n{done.stdout}\nstderr:\n{done.stderr}"
    )


def test_every_unreferenced_entry_still_names_a_file():
    """A stale entry is as bad as a missing one: it claims a check nobody can repeat."""
    sys.path.insert(0, str(ROOT / "experiments"))
    import layout_census

    for name, wrote in layout_census.UNREFERENCED.items():
        assert (ROOT / "experiments" / name).exists(), (
            f"{name} is in UNREFERENCED but not in the tree"
        )
        assert wrote is None or wrote.strip(), (
            f"{name} needs either the output it wrote or an explicit None"
        )


def test_the_product_class_comes_from_the_registry():
    """Not from a list typed into the census, which would drift the next time a stage lands."""
    sys.path.insert(0, str(ROOT / "experiments"))
    import layout_census

    rows = layout_census.classify(layout_census.tracked())
    by_path = {r["path"]: r for r in rows}
    # subtract_known.py is the first stage the package starts; make_web.py renders the page.
    assert by_path["experiments/subtract_known.py"]["class"] == "product"
    assert by_path["experiments/make_web.py"]["class"] == "product"
    # provenance.py is imported by a stage rather than started, and must not read as dead.
    assert by_path["experiments/provenance.py"]["class"] in ("product", "package")


def test_the_census_does_not_read_its_own_output():
    """The control has to be able to fail.

    `LAYOUT.tsv` carries one row per script, so a census whose corpus includes it finds
    every file referenced and can never report an orphan again. That is how this test
    first passed locally, where the output was not yet committed, and failed the moment CI
    ran it with the file in the tree. The check is therefore on the property and not on
    the exclusion list: the files nobody calls must still read as uncalled with the
    committed census output sitting beside them.
    """
    sys.path.insert(0, str(ROOT / "experiments"))
    import layout_census

    assert (ROOT / "experiments/LAYOUT.tsv").exists(), (
        "this test is vacuous without the committed census output"
    )
    rows = {r["path"]: r for r in layout_census.classify(layout_census.tracked())}
    for name in layout_census.UNREFERENCED:
        row = rows[f"experiments/{name}"]
        assert row["referenced_by"] == 0, (
            f"{name} reads as referenced by {row['referenced_by']} files; if LAYOUT.tsv or "
            "the page is back in the corpus, every orphan will hide"
        )
