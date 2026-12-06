"""The two partitions, re-derived here from the upstream files rather than read back.

WHY THIS TEST AND NOT A SPOT CHECK. `results/contig_fates/` is the only place that says what
happened to all 45,180 contigs, and it is now quoted by the shipped report, by that report's
generated tables and by SPEC §10. A test that read the JSON back and checked its own
arithmetic would pass on a partition derived from the wrong files. So the counts below are
re-derived from the five committed inputs — the run's evidence table, the re-derived pile,
the Swiss-Prot slice, the committed shipped-call list and the per-gene family table — and
compared with what the committed partition says.

THE CONTROL HAS TO BE ABLE TO FAIL. The script's own defence is that both partitions are
asserted to sum, in contigs and in bases. `test_the_sum_assertion_fires` moves the constant
and requires the script to refuse, because an assertion nobody has seen fail is a comment.

AND THE PROSE SIDE IS ASSERTED TOO, which is the failure this repo has actually had: a
result file and a sentence about it drifting apart. Every headline the partition carries is
checked to still appear in the three files that quote it.
"""

from __future__ import annotations

import collections
import csv
import json
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
DIR = ROOT / "results/contig_fates"
JSON = DIR / "contig_fates_s1.json"
TSV = DIR / "contig_fates_s1.tsv"
SCRIPT = ROOT / "experiments/contig_fates.py"

TOTAL_CONTIGS = 45_180
TOTAL_BASES = 25_843_777
PILE = 11_491

pytestmark = pytest.mark.skipif(
    not JSON.exists(), reason="results/contig_fates/ is not in this tree")


def _doc() -> dict:
    return json.loads(JSON.read_text())


def _tsv() -> list[dict]:
    with TSV.open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _rows(path: Path):
    with path.open() as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def _names(path: Path) -> set[str]:
    return {l.strip() for l in path.read_text().splitlines()
            if l.strip() and not l.startswith("#")}


# ----------------------------------------------------------------- the partitions themselves

def test_the_fates_tile_the_assembly_in_contigs_and_in_bases():
    rows = _tsv()
    assert len(rows) == TOTAL_CONTIGS
    assert len({r["contig"] for r in rows}) == TOTAL_CONTIGS, "a contig appears twice"
    assert sum(int(r["length_nt"]) for r in rows) == TOTAL_BASES
    doc = _doc()
    byfate = collections.Counter(r["fate"] for r in rows)
    assert dict(byfate) == doc["fates"]
    assert sum(doc["fates"].values()) == TOTAL_CONTIGS
    assert sum(doc["fate_bases"].values()) == TOTAL_BASES


def test_the_residue_causes_tile_the_residue():
    rows = [r for r in _tsv() if r["residue_cause"]]
    assert len(rows) == PILE
    doc = _doc()
    assert dict(collections.Counter(r["residue_cause"] for r in rows)) \
        == doc["residue"]["causes"]
    assert sum(doc["residue"]["causes"].values()) == PILE


def test_every_residue_contig_has_exactly_one_cause_and_nothing_else_has_one():
    """The two partitions are nested: a cause is set for the pile and for nothing else."""
    for r in _tsv():
        in_residue = r["fate"].startswith("residue")
        assert bool(r["residue_cause"]) == in_residue, r["contig"]


# ------------------------------------------- the counts, re-derived from the upstream files

def test_the_identified_set_is_the_runs_own_evidence_table():
    routes = collections.defaultdict(set)
    for row in _rows(ROOT / "results/prod_SRR34217566/run_s1/removal_evidence.tsv"):
        routes[row["contig"]].add(row["route"])
    doc = _doc()
    assert len(routes) == doc["identified_contigs"] == 20_738
    viral = {c for c, r in routes.items() if "protein" in r}
    assert len(viral) == doc["viral_hit_contigs"] == 5_804
    # The declared priority order, re-applied: a viral hit outranks any other name.
    assert doc["fates"]["named cellular, ribosomal or taxonomic background"] \
        == len(routes) - len(viral)


def test_the_shipped_call_set_is_the_committed_list_and_not_a_subtraction():
    shipped = _names(ROOT / "results/tool_adjudication/hapax_shipped_calls.txt")
    assert len(shipped) == 742
    doc = _doc()
    assert doc["fates"]["reported as a viral call"] == 742
    tsv = {r["contig"] for r in _tsv() if r["fate"] == "reported as a viral call"}
    assert tsv == shipped, "the partition's call set is not the committed one"


def test_the_swissprot_slice_is_counted_and_tiles_the_old_pile():
    """The one number that used to be arithmetic. Counted, then checked for disjointness."""
    sprot = {row["contig"]
             for row in _rows(ROOT / "results/redefine_pile/newly_identified_s1.tsv")}
    pile = _names(ROOT / "results/redefine_pile/pile_after_s1.txt")
    old = {json.loads(l)["contig"] for l in
           (ROOT / "results/prod_SRR34217566/run_s1/contigs.jsonl").read_text().splitlines()}
    assert len(sprot) == 12_951
    assert len(pile) == PILE
    assert not sprot & pile
    assert sprot | pile == old, "the slice and the pile do not tile the committed pile"
    assert _doc()["fates"]["named by the protein index the run never opened"] == len(sprot)


def test_the_family_placement_is_the_family_floors_own_calibrated_column():
    placed = set()
    asked = set()
    for row in _rows(ROOT / "results/family_floor/family_calls_s1.tsv"):
        asked.add(row["contig"])
        if row["placed_band_calibrated"] == "True":
            placed.add(row["contig"])
    assert len(asked) == 8_689 and len(placed) == 3_361
    doc = _doc()
    assert doc["residue"]["causes"][
        "curated family placed over its own band's null"] == 3_361
    assert doc["residue"]["causes"][
        "no gene of 60 aa or more was called, so nothing was searched"] == PILE - len(asked)


def test_nothing_in_the_residue_is_too_short_to_carry_the_gene_that_is_asked():
    """The finding the residue section rests on, asserted rather than quoted."""
    doc = _doc()["residue"]
    assert doc["min_nt_for_a_60_aa_gene"] == 183
    assert doc["assembler_shortest_contig_nt"] == 200
    assert doc["too_short_for_a_60_aa_gene_by_arithmetic"] == 0
    shortest = min(int(r["length_nt"]) for r in _tsv())
    assert shortest == 200 >= doc["min_nt_for_a_60_aa_gene"]


def test_low_complexity_is_reported_with_a_bar_it_could_have_cleared():
    """A census with no bar is unreadable, and a bar nothing reaches has to be stated."""
    lc = _doc()["low_complexity_is_not_the_cause"]
    assert lc["channel_2"]["max"] < lc["channel_2"]["bar"], (
        "the tandem channel now clears its bar; the residue section's claim has moved")
    assert lc["channel_1"]["max"] > lc["channel_1"]["bar"], (
        "channel 1's bar is no longer reachable by anything, which makes it a bar that "
        "cannot fail rather than a census")
    assert 0 < lc["channel_1"]["over_the_bar"] < lc["channel_1"]["contigs_with_a_reading"]


# ----------------------------------------------------------------------- can it fail at all

def test_the_sum_assertion_fires(tmp_path):
    """Move the total and the script must refuse rather than write a partition."""
    broken = tmp_path / "contig_fates_broken.py"
    broken.write_text(SCRIPT.read_text().replace(
        "TOTAL_CONTIGS = 45_180", "TOTAL_CONTIGS = 45_181"))
    done = subprocess.run(
        [sys.executable, "-I", str(broken), "--root", str(ROOT),
         "--out", str(tmp_path / "out.json"), "--table", str(tmp_path / "out.tsv")],
        capture_output=True, text=True, cwd=ROOT)
    assert done.returncode != 0, "a wrong total produced a partition"
    assert not (tmp_path / "out.json").exists()


def test_it_reproduces_byte_for_byte_from_the_committed_inputs(tmp_path):
    """Nothing is re-run and nothing is random, so a re-derivation must agree exactly."""
    out, table = tmp_path / "f.json", tmp_path / "f.tsv"
    done = subprocess.run(
        [sys.executable, "-I", str(SCRIPT), "--root", str(ROOT),
         "--out", str(out), "--table", str(table)],
        capture_output=True, text=True, cwd=ROOT)
    assert done.returncode == 0, done.stderr
    assert table.read_text() == TSV.read_text()
    # The JSON carries this tree's provenance, which moves with the tree; everything else
    # is the measurement and must not.
    fresh, committed = json.loads(out.read_text()), _doc()
    for key in ("git_sha", "tree_dirty", "script_sha256", "code_sha256",
                "modules_sha256", "git_sha_source"):
        fresh.pop(key, None)
        committed.pop(key, None)
    assert fresh == committed


# -------------------------------------------------------------------------- the prose side

#: Every string the partition's headlines are quoted by, and where. A number quoted with no
#: entry here can drift without this test noticing.
QUOTED = {
    "results/contig_fates/REPORT.md": [
        "**total** | **45,180** | **100.00%**", "| 12,951 | 28.67%",
        "**total** | **11,491** | **100.00%** |", "| 5,097 | 44.36% |",
        "| 2,802 | 24.38% |", "**not one**",
    ],
    "results/prod_SRR34217566/REPORT.md": [
        "**33,689 — 74.57% of contigs, 78.75% of bases**",
        "**742** (1.64% of the assembly)",
        "| no gene of 60 aa or more was called, so nothing was searched | 2,802 | 24.38% |",
        "11,491 contigs, not 24,442",
    ],
    "results/prod_SRR34217566/TABLES.md": [
        "| re-derived, both indexes | 33,689 | 74.57% | 78.75% |",
    ],
    "SPEC.md": [
        "7,899 nothing reached = 45,180",
        "The 12,951-contig Swiss-Prot slice is **counted, not subtracted**",
    ],
}


@pytest.mark.parametrize("relative", sorted(QUOTED))
def test_the_prose_still_quotes_the_partition(relative):
    text = (ROOT / relative).read_text()
    for needle in QUOTED[relative]:
        assert needle in text, (
            f"{relative} no longer says {needle!r}. If the partition moved, move it in the "
            f"file the test reads too")
