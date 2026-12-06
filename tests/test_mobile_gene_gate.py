"""Synthetic cases for the mobile-gene gate, with answers known before the code runs.

CLAUDE.md: a new metric gets a synthetic case whose answer is known in advance, because
checking a metric against its own output on real data proves nothing. The three things
worth asserting here are the three that were wrong at some point during the run: that the
virion condition can SPARE a call (it could not, for one commit), that the random-gate null
can FAIL (it could not, for one commit), and that the declared family lists are read as
lists rather than parsed out of prose (a regular expression lost `gag_pre-integrs` on its
hyphen).
"""

from __future__ import annotations

import json
import random
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments"))

import mobile_gene_gate as mgg  # noqa: E402

SETS = {"mobile_strict": ["Transposase_1", "Phage_integrase"],
        "virion": ["Terminase_1", "Phage_capsid"]}


def _row(subject, bits, qs=1, qe=300, pident=50.0):
    return {"subject": subject, "bits": bits, "qs": qs, "qe": qe, "ss": 1, "se": 100,
            "pident": pident}


def test_the_gate_removes_only_a_mobile_winning_subject():
    """One contig per answer, and the answers are written here before the call."""
    surv = {
        "mobile_only": [_row("tnp", 100)],
        "virion_only": [_row("cap", 100)],
        "mobile_plus_virion_elsewhere": [_row("tnp", 100), _row("ter", 90)],
        "virion_wins_mobile_second": [_row("cap", 100), _row("tnp", 90)],
    }
    kept = set(surv)
    mobile = {"tnp": ["Transposase_1"]}
    virion = {"cap": ["Phage_capsid"], "ter": ["Terminase_1"]}
    # Unconditioned: the two contigs whose BEST row is a transposase.
    out = mgg.gate(surv, kept, mobile=mobile, virion=virion, orf_fams=None, orf_pos=None,
                   side="S", condition="Hnone", virion_orf={})
    assert out["removed"] == ["mobile_only", "mobile_plus_virion_elsewhere"]
    # Hsubject: the terminase on the second row spares one of them. THIS IS THE ASSERTION
    # THAT FAILED TO BE POSSIBLE: the condition read equal to Hnone on every arm because
    # its virion side was filtered out of the wrong scan.
    out = mgg.gate(surv, kept, mobile=mobile, virion=virion, orf_fams=None, orf_pos=None,
                   side="S", condition="Hsubject", virion_orf={})
    assert out["removed"] == ["mobile_only"]


def test_hcontig_spares_on_a_virion_orf_and_only_there():
    surv = {"c1": [_row("tnp", 100, qs=10, qe=200)],
            "c2": [_row("tnp", 100, qs=10, qe=200)]}
    orf_pos = {"c1": [{"id": "c1#1", "start": 5, "end": 250},
                      {"id": "c1#2", "start": 400, "end": 900}],
               "c2": [{"id": "c2#1", "start": 5, "end": 250}]}
    mobile = {"tnp": ["Transposase_1"]}
    for cond, expected in (("Hnone", ["c1", "c2"]), ("Hcontig", ["c2"])):
        out = mgg.gate(surv, set(surv), mobile=mobile, virion={}, orf_fams={},
                       orf_pos=orf_pos, side="S", condition=cond,
                       virion_orf={"c1#2": ["Phage_capsid"]})
        assert out["removed"] == expected, cond


def test_the_query_side_reads_only_orfs_that_overlap_the_called_region():
    surv = {"c1": [_row("other", 100, qs=10, qe=200)]}
    orf_pos = {"c1": [{"id": "c1#1", "start": 5, "end": 250},
                      {"id": "c1#2", "start": 4000, "end": 4900}]}
    off = mgg.gate(surv, set(surv), mobile={}, virion={}, orf_fams={"c1#2": ["Transposase_1"]},
                   orf_pos=orf_pos, side="Q", condition="Hnone", virion_orf={})
    on = mgg.gate(surv, set(surv), mobile={}, virion={}, orf_fams={"c1#1": ["Transposase_1"]},
                  orf_pos=orf_pos, side="Q", condition="Hnone", virion_orf={})
    assert off["removed"] == [] and on["removed"] == ["c1"]


def test_carries_filters_by_set_membership():
    scan = {"hits": {"p1": [{"family": "Transposase_1"}, {"family": "Terminase_1"}],
                     "p2": [{"family": "Terminase_1"}]}}
    assert mgg.carries(scan, SETS, "mobile_strict") == {"p1": ["Transposase_1"]}
    assert mgg.carries(scan, SETS, "virion") == {"p1": ["Terminase_1"],
                                                 "p2": ["Terminase_1"]}


def test_the_random_gate_null_can_fail():
    """A gate with no content must land INSIDE the draws, and one with content outside.

    The first version of this control drew n calls from one arm and counted n, so it could
    not fail. Both directions are asserted here.
    """
    rng = random.Random(1)
    no_content = mgg.random_gate(100, 100, 10, 10, rng, 200)
    assert no_content["draws_at_or_below_the_measured_cost"] > 20
    with_content = mgg.random_gate(100, 100, 20, 0, random.Random(1), 200)
    assert with_content["draws_at_or_below_the_measured_cost"] == 0


def test_the_declaration_names_its_families_as_lists_not_prose():
    decl = json.loads((Path(mgg.__file__).parent / "mobile_gene_gate.json").read_text())
    a2 = decl["the_amendments_to_this_declaration"][
        "A2_the_three_declared_breadths_in_place_of_two"]
    recomb = a2["the_recombination_and_repair_families"]
    retro = a2["the_retroelement_integrase_families"]
    assert isinstance(recomb, list) and isinstance(retro, list)
    # The family a regular expression over the prose lost, on its hyphen.
    assert "gag_pre-integrs" in retro
    assert len(retro) == 7 and len(recomb) == 11
    drops = decl["the_amendments_to_this_declaration"]["A1_the_word_audit"][
        "the_drops_with_their_reason"]
    assert len(drops) == 17 and all(v for v in drops.values())


def test_an_undeclared_gate_refuses_to_run(tmp_path, monkeypatch):
    thin = tmp_path / "mobile_gene_gate.json"
    thin.write_text(json.dumps({"the_family_set": {}}))
    monkeypatch.setattr(mgg, "DECL", thin)
    with pytest.raises(SystemExit):
        mgg.declaration()
