"""The false-call-cut headlines, recomputed from the committed JSON, and the prose checked.

WHAT THIS CATCHES AND WHAT IT DOES NOT. It does not re-run the searches: the comparators
are a 284 MB and an 18.18 GB DIAMOND index and the run is hours. It catches the failure
this repo has actually had twice - prose drifting from the outputs under it - by asserting
each headline against the file it was computed from AND asserting that REPORT.md still
says it. Both directions, because a number and a sentence about it can disagree either
way. `tests/test_headline_numbers.py` carries the same pattern for the cascade.

WHY THE LADDER IS ASSERTED AS AN EQUALITY RATHER THAN A VALUE. Arm B's claim is not "r20
is 91.1%", it is "arm B changed nothing the contest did" - at every rung, both indexes,
all three nucleic-acid splits. Pinning the values would pass if a change moved the contest
and the arm together; pinning the equality is the claim.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results/false_call_cut"
SHIPPED = RESULTS / "false_call_cut_sprot_nonviral_s1.json"
#: The arm that passed the pre-declared decision rule and is the one in the prose.
ARM = "B_subject_witness"


def _run() -> dict:
    if not SHIPPED.exists():
        pytest.skip(f"{SHIPPED.relative_to(ROOT)} is not in this tree")
    return json.loads(SHIPPED.read_text())


def test_the_comparator_is_the_one_the_prose_names():
    """A rate means nothing without its operating point, and the comparator is one."""
    d = _run()
    assert d["cellular_index"] == "sprot_nonviral"
    # The point, and the fact that it was imported from region_contest rather than
    # retyped here - a second copy of a production point is how two runs come to differ.
    assert d["contest_point"]["overlap"] == 0.5
    assert d["contest_point"]["margin_bits"] == 0.0
    assert "imported" in d["contest_point"]["from"]
    assert d["operating_bitscore"] == 50.0


def test_the_background_rates_are_what_the_report_says():
    d = _run()
    e = d["arms"]["background_taxonomic"]
    assert e["asked"] == 7046
    assert round(100 * e["contest_baseline_rate"], 3) == 1.561
    assert round(100 * e["arms"][ARM]["rate_after"], 3) == 0.454
    assert e["contest_baseline_called"] == 110
    assert e["arms"][ARM]["called_after"] == 32
    r = e["arms"][ARM]
    # The rate is over what the route was ASKED, never over the rows it wrote.
    assert round(r["called_after"] / e["asked"], 6) == r["rate_after"]


def test_the_rrna_arm_is_reported_too_and_moves_the_same_way():
    """Both denominators, not whichever one is lower. The rRNA arm is the easier of the
    two and reporting only it would flatter the result by a factor of twelve."""
    e = _run()["arms"]["background_rrna"]
    assert e["asked"] == 10906
    assert round(100 * e["contest_baseline_rate"], 3) == 0.073
    assert round(100 * e["arms"][ARM]["rate_after"], 3) == 0.037


def test_the_shipped_arm_changed_nothing_on_the_ladder():
    """The decision rule's hardest condition: unchanged, not within noise."""
    panel = _run()["panel"]
    checked = 0
    for index, rungs in panel.items():
        for rung, arms in rungs.items():
            assert "contest" in arms, f"{index}/{rung} has no contest row to compare to"
            for field in ("percent_all", "percent_RNA", "percent_DNA"):
                assert arms[ARM][field] == arms["contest"][field], (
                    f"{index}/{rung}/{field}: arm B reads {arms[ARM][field]} where the "
                    f"contest reads {arms['contest'][field]}. The arm ships on the claim "
                    f"that it costs nothing here")
                checked += 1
    assert checked >= 3 * 2 * 9, f"only {checked} ladder cells compared"


def test_the_shuffled_null_is_zero_under_the_shipped_arm():
    """A control that cannot fail is not a control. This one reads 0 and must keep to it."""
    panel = _run()["panel"]
    seen = 0
    for index, rungs in panel.items():
        if "shuffled" not in rungs:
            continue
        for field in ("percent_all", "percent_RNA", "percent_DNA"):
            assert rungs["shuffled"][ARM][field] == 0.0
        seen += 1
    assert seen, "no shuffled arm in the committed panel - an empty table and a control "\
                 "that never ran look identical"


def test_the_withheld_genome_keeps_its_published_numbers():
    """results/holdout_cascade/'s genome is the kill switch, and an arm that rejects it is
    a negative result whatever the background arms say."""
    h = _run()["holdout"]["candidate_withheld"]
    assert h["contest_kept"] is True
    assert h[f"{ARM}_kept"] is True
    assert h["call"]["subject"] == "YP_010771404.1"
    assert h["call"]["pident"] == 66.5
    assert h["call"]["bits"] == 812.0
    assert h["call"]["aln"] == 620


def test_arm_C_is_recorded_as_having_deleted_real_virus():
    """The negative result is asserted too. An arm reported as dead in the prose and
    looking harmless in the JSON is the drift this file exists to catch."""
    d = _run()
    k = d["arms"]["kraken2_viral"]
    assert k["asked"] == 9
    assert k["contest_baseline_called"] == 9
    assert k["arms"][ARM]["removed"] == 0, "arm B ships on costing this set nothing"
    assert k["arms"]["C_corroboration_min900"]["removed"] == 5
    assert k["arms"]["C_corroboration_min1500"]["removed"] == 3
    # And the ladder saw it, which the declaration predicted it would not.
    r20 = d["panel"]["in_index"]["r20"]  # the key name region_contest.py writes
    assert r20["C_corroboration_min1500"]["percent_RNA"] < r20["contest"]["percent_RNA"]


def test_arms_C_and_D_have_no_production_point_so_neither_can_quietly_ship():
    declared = _run()["declared_arms"]["the_four_arms"]
    assert declared["C_corroboration"]["grid"]["production_point"] is None
    assert declared["D_dominance"]["grid"]["production_point"] is None
    assert declared["B_subject_witness"]["grid"]["production_point"] == {
        "overlap": 0.5, "margin_bits": 0}


def test_the_declaration_behind_the_numbers_is_the_committed_one():
    """The arms were declared before any of them was measured, and the manifest carries
    the declaration's hash so that claim is checkable rather than asserted in prose."""
    import hashlib
    d = _run()
    src = (ROOT / "experiments/false_call_cut.json").read_bytes()
    assert d["declared_arms_sha256"] == hashlib.sha256(src).hexdigest()


QUOTED = {
    "results/false_call_cut/REPORT.md": [
        "1.561% to 0.454%", "38.6x", "110 → 32 calls", "23/7,046 = 0.33%",
    ],
}


@pytest.mark.parametrize("relative", sorted(QUOTED))
def test_the_prose_still_quotes_the_numbers(relative):
    path = ROOT / relative
    if not path.exists():
        pytest.skip(f"{relative} is not in this tree")
    text = path.read_text()
    for needle in QUOTED[relative]:
        assert needle in text, (
            f"{relative} no longer says {needle!r}. If the number moved, move it in the "
            f"committed JSON this file reads too")
