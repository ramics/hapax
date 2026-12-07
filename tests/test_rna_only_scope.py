"""Synthetic cases for the RNA-only scope, each with its answer known in advance.

The repo's rule is that a new metric gets a case whose answer is known before it runs;
checking a metric against its own output on real data proves nothing. The cases that matter
here are the refusals: a label table that resolves nothing, a scope rule that is satisfied
by a row the call does not rest on, and a word test matched on substrings.
"""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments"))

import rna_only_scope as ros  # noqa: E402


# A three-node toy taxonomy: 1 -> 10239 (viruses) -> {Riboviria -> Orthornavirae, a DNA
# clade}. Written out rather than loaded so the lineage walk is tested, not the dump.
PARENT = {
    1: 1,
    10239: 1,
    ros.RIBOVIRIA: 10239,
    ros.ORTHORNAVIRAE: ros.RIBOVIRIA,
    777: ros.RIBOVIRIA,          # a reverse-transcribing kingdom under Riboviria
    555: ros.ORTHORNAVIRAE,      # an RNA family
    444: 10239,                  # a DNA clade, under viruses but outside Riboviria
}
CATALOG = {"RNA_1": 555, "RNA_2": ros.ORTHORNAVIRAE, "RT_1": 777, "DNA_1": 444,
           "DNA_2": 444}


def test_the_lineage_walk_puts_each_class_where_it_belongs():
    lab, census = ros.label_subjects(set(CATALOG), CATALOG, PARENT)
    assert lab["RNA_1"] == "rna"
    assert lab["RNA_2"] == "rna"
    assert lab["DNA_1"] == "dna"
    # The boundary this run is about: a reverse-transcribing virus is inside Riboviria and
    # outside Orthornavirae, so it is NOT RNA for the scope rule and is not lumped in with
    # the DNA viruses either.
    assert lab["RT_1"] == "reverse_transcribing"
    assert census["by_class"] == {"rna": 2, "reverse_transcribing": 1, "dna": 2}
    assert census["resolved_share"] == 1.0


def test_a_table_that_resolves_nothing_is_refused_rather_than_read_as_specificity():
    # Every subject absent from the catalogue. The scope rule reads unresolved as not-RNA,
    # so this table would refuse every call and read as a perfect false-call rate. It must
    # raise instead. Same shape as the oracle arm that read zero for every gene.
    with pytest.raises(ros.Disagrees) as e:
        ros.label_subjects({"x", "y", "z"}, {}, PARENT)
    assert "perfect specificity" in str(e.value)


def test_the_floor_is_a_share_and_not_a_count():
    many = {f"RNA_{i}": 555 for i in range(300)}
    lab, census = ros.label_subjects(set(many) | {"ghost"}, many, PARENT)
    assert lab["ghost"] == "unresolved"
    assert census["resolved_share"] == pytest.approx(300 / 301, abs=1e-6)


def test_an_empty_catalogue_file_is_refused(tmp_path):
    p = tmp_path / "cat.tsv"
    p.write_text("not\ta\tcatalogue\n")
    with pytest.raises(ros.Disagrees):
        ros.read_catalog(p)


def test_a_dump_that_is_not_a_dump_is_refused(tmp_path):
    p = tmp_path / "nodes.dmp"
    p.write_text("1\t|\t1\t|\tno rank\t|\n")
    with pytest.raises(ros.Disagrees):
        ros.read_taxonomy(p)


def test_the_lineage_walk_does_not_hang_on_a_cycle():
    assert ros.lineage(7, {7: 8, 8: 7}) == [7, 8]


LAB = {"RNA_1": "rna", "RT_1": "reverse_transcribing", "DNA_1": "dna"}


def test_the_scope_rule_and_its_strict_form_are_different_rules():
    # The call rests on the DNA row; an RNA row survives but is not what the witness left
    # the call standing on. Arm N keeps it, arm N-strict does not. If these two ever read
    # the same on real data that is a fact about the data, not a tautology in the code.
    surv = [{"subject": "DNA_1"}, {"subject": "RNA_1"}]
    win = {"subject": "DNA_1"}
    assert ros.scope_keeps("c", surv, win, LAB, variant="orthornavirae", strict=False)
    assert not ros.scope_keeps("c", surv, win, LAB, variant="orthornavirae", strict=True)


def test_the_kingdom_boundary_changes_the_answer_and_is_therefore_worth_declaring():
    surv = [{"subject": "RT_1"}]
    win = surv[0]
    assert not ros.scope_keeps("c", surv, win, LAB, variant="orthornavirae", strict=False)
    assert ros.scope_keeps("c", surv, win, LAB, variant="riboviria", strict=False)


def test_an_unknown_variant_raises_rather_than_falling_back_to_the_wider_one():
    with pytest.raises(ros.Disagrees):
        ros.scope_keeps("c", [], None, LAB, variant="rna_viruses", strict=False)


def test_an_unresolved_subject_refuses_the_call():
    surv = [{"subject": "NOT_IN_THE_TABLE"}]
    assert not ros.scope_keeps("c", surv, surv[0], LAB, variant="orthornavirae",
                               strict=False)


def test_a_call_with_no_winning_row_is_not_kept_by_the_strict_rule():
    assert not ros.scope_keeps("c", [{"subject": "RNA_1"}], None, LAB,
                               variant="orthornavirae", strict=True)


def test_the_rdrp_test_matches_words_and_not_substrings():
    hit = ros.rdrp_matcher(["rdrp", "replicase", "ns5"])
    assert hit("RNA-dependent RNA polymerase RdRp")
    assert hit("putative replicase")
    assert hit("NS5 protein")
    # The defect class this repo has paid for twice: `choline` contains `holin`, and here
    # `ns5` sits inside `ns56` and `rdrp` inside `rdrpx`. A substring test passes these.
    assert not hit("protein NS56")
    assert not hit("RdRpX domain")
    assert not hit("replicases")


def test_the_rdrp_test_is_case_folded_and_survives_punctuation():
    hit = ros.rdrp_matcher(["rna-dependent rna polymerase"])
    assert hit("RNA-DEPENDENT RNA POLYMERASE [Some virus]")
    assert not hit("RNA dependent RNA polymerase")  # a different spelling, declared apart


def test_the_rdrp_arm_reads_any_surviving_row_not_only_the_winner():
    hit = ros.rdrp_matcher(["rdrp"])
    defl = {"A": "capsid protein", "B": "RdRp"}
    assert ros.rdrp_keeps([{"subject": "A"}, {"subject": "B"}], defl, hit)
    assert not ros.rdrp_keeps([{"subject": "A"}], defl, hit)


def test_a_subject_with_no_defline_does_not_satisfy_the_rdrp_arm():
    hit = ros.rdrp_matcher(["rdrp"])
    assert not ros.rdrp_keeps([{"subject": "missing"}], {}, hit)
