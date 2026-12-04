"""The region contest: does a cellular protein explain this region better?

WHY THESE TESTS. `results/bench_matched/` measured that no global bitscore-by-coverage
threshold reaches a competitor's false-call rate, because a distant real virus and a shared
protein domain sit at the same identity. The rule tested here asks a different question and
cuts the rate 11-fold at no measured sensitivity cost - which is exactly the shape of result
that is usually a control unable to fail, so most of what follows is about whether it can.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))

import region_contest as rc  # noqa: E402
import reference_classes  # noqa: E402


def v(bits, qs, qe, subject="viral_1", pident=50.0):
    return {"subject": subject, "pident": pident, "aln": (qe - qs) // 3,
            "evalue": 1e-50, "bits": float(bits), "qs": qs, "qe": qe}


# ------------------------------------------------------- 1. the rule is declared, not guessed
def test_the_rule_and_grid_come_from_the_declaration():
    r = rc.rule()
    g = r["grid"]
    assert g["declared_before_any_result_was_read"] is True
    assert g["overlap"] == [0.25, 0.5, 0.75]
    assert g["margin_bits"] == [0, 10, 25, 50]
    assert rc.production_point() == (0.5, 0.0)
    assert len(rc.grid()) == 12
    # The declaration has to say how the rule could be wrong, or it is a claim and not a rule.
    assert "how_this_rule_could_be_wrong" in r
    assert "rejects the withheld genome" in r["how_this_rule_could_be_wrong"]


def test_the_declaration_names_what_had_to_be_measured_including_the_rna_split():
    must = rc.rule()["what_must_be_measured_for_the_rule_to_be_reportable"]
    joined = " ".join(must)
    assert "SPLIT BY NUCLEIC-ACID TYPE" in joined
    assert "shuffled" in joined
    assert "holdout_cascade" in joined
    assert "held-out" in joined


# ------------------------------------------------------- 2. the comparator must not be viral
def test_a_viral_comparator_is_refused():
    """The contest would be virus-against-virus on exactly the material it must not reject."""
    assert reference_classes.is_viral_reference("viral")
    assert not reference_classes.is_viral_reference("sprot_nonviral")
    # The declared comparator is the controlled index, not the shipped one.
    assert rc.rule()["the_cellular_comparator_must_be_the_controlled_index"]["index"] \
        == "sprot_nonviral"


def test_the_declaration_records_why_the_shipped_index_cannot_be_the_comparator():
    why = rc.rule()["the_cellular_comparator_must_be_the_controlled_index"]["why"]
    assert "3.14%" in why
    assert "5,982 of 5,982" in why
    # And what the control still does not fix, in the direction it fails.
    nf = rc.rule()["the_cellular_comparator_must_be_the_controlled_index"]["what_it_does_not_fix"]
    assert "NAME test" in nf and "prophage" in nf


# ------------------------------------------------------- 3. the contest itself
def test_a_better_cellular_hit_over_the_same_region_removes_the_call():
    out = rc.contest([v(100, 1, 300)], [v(200, 1, 300, subject="cell")],
                     overlap=0.5, margin=0, operating_bitscore=50.0)
    assert out["call"] is None
    assert out["strata"]["cellular_hit_explains_the_region_better"] == 1


def test_a_viral_hit_that_wins_its_region_survives():
    out = rc.contest([v(200, 1, 300)], [v(100, 1, 300, subject="cell")],
                     overlap=0.5, margin=0, operating_bitscore=50.0)
    assert out["call"]["subject"] == "viral_1"
    assert out["call"]["rival_bits"] == 100.0
    assert out["strata"]["viral_hit_wins_its_region"] == 1


def test_a_cellular_hit_somewhere_else_on_the_contig_does_not_contest():
    """The contest is per REGION. A bacterial gene at the other end of a contig says nothing
    about whether this stretch is viral - that is the whole point of not using the per-contig
    union, which `viral_share.py` computes and which cannot answer this question."""
    out = rc.contest([v(100, 1, 300)], [v(900, 5000, 5300, subject="cell")],
                     overlap=0.5, margin=0, operating_bitscore=50.0)
    assert out["call"] is not None
    assert out["strata"]["no_cellular_hit_over_the_region"] == 1


def test_a_tie_is_not_a_win():
    """`strictly higher` is the principled form: an equal-scoring cellular explanation means
    the region is not evidence of kind."""
    out = rc.contest([v(100, 1, 300)], [v(100, 1, 300, subject="cell")],
                     overlap=0.5, margin=0, operating_bitscore=50.0)
    assert out["call"] is None


def test_the_margin_requires_a_real_gap_not_a_tie_break():
    hsps, rivals = [v(100, 1, 300)], [v(80, 1, 300, subject="cell")]
    assert rc.contest(hsps, rivals, overlap=0.5, margin=0,
                      operating_bitscore=50.0)["call"] is not None
    assert rc.contest(hsps, rivals, overlap=0.5, margin=25,
                      operating_bitscore=50.0)["call"] is None


def test_the_operating_bitscore_is_not_lowered_by_the_rule():
    """The rule can only ever REMOVE calls. A region contest that promoted a hit below the
    operating point would be a second, undeclared threshold."""
    out = rc.contest([v(40, 1, 300)], [], overlap=0.5, margin=0, operating_bitscore=50.0)
    assert out["call"] is None
    assert not out["strata"]


# ------------------------------------------------------- 4. spans come from coordinates
def test_a_span_is_read_from_coordinates_and_never_from_the_alignment_length():
    """`length` counts alignment columns including gaps, so using it as a span overstates the
    region and lets a short gapped hit contest a long one - the defect `viral_share.py`
    records. A reversed-coordinate HSP (minus strand) must normalise, not go negative."""
    rows = rc.read_hsps.__doc__
    assert "qstart" in rows and "includes" in rows
    # A short cellular hit inside a long viral alignment must not contest it: the overlap
    # fraction is of the VIRAL span, so 30 nt of shared domain does not explain 900 nt.
    out = rc.contest([v(100, 1, 900)], [v(900, 1, 30, subject="cell")],
                     overlap=0.25, margin=0, operating_bitscore=50.0)
    assert out["call"] is not None
    # And a REVERSED span is refused rather than answered. This test found it: with
    # qs > qe the span goes negative, `overlap * span` goes negative, and `max(0, ov) >=`
    # a negative number is true for EVERY rival - so a cellular hit at the far end of the
    # contig silently removed the call. read_hsps normalises minus-strand coordinates so it
    # cannot arise from a search table, which is exactly why it would have gone unnoticed.
    with pytest.raises(ValueError) as e:
        rc.contest([{"subject": "s", "pident": 50.0, "aln": 9999, "evalue": 1e-50,
                     "bits": 100.0, "qs": 300, "qe": 1}],
                   [v(900, 1, 10, subject="cell")],
                   overlap=0.5, margin=0, operating_bitscore=50.0)
    assert "every rival" in str(e.value)


# ------------------------------------------------------- 5. the denominator and the arms
def test_the_arm_rate_is_over_what_was_asked_not_over_what_hit():
    names = [f"c{i}" for i in range(100)]
    viral = {"c0": [v(200, 1, 300)], "c1": [v(200, 1, 300)]}
    cellular = {"c1": [v(900, 1, 300, subject="cell")]}
    e = rc.apply_arm(names, viral, cellular, overlap=0.5, margin=0, operating_bitscore=50.0)
    assert e["asked"] == 100
    assert e["called_before"] == 2
    assert e["called_after"] == 1
    assert e["rate_before"] == 0.02 and e["rate_after"] == 0.01
    assert e["removed"] == 1
    assert sorted(e["kept"]) == ["c0"] and sorted(e["lost"]) == ["c1"]


def test_an_arm_where_nothing_is_removed_is_still_a_census():
    """An empty removal and a rule that never ran look identical otherwise."""
    e = rc.apply_arm(["a", "b"], {"a": [v(200, 1, 300)]}, {},
                     overlap=0.5, margin=0, operating_bitscore=50.0)
    assert e["removed"] == 0
    assert e["hsp_strata"] == {"no_cellular_hit_over_the_region": 1}
    assert e["rate_before"] == e["rate_after"] == 0.5


# ------------------------------------------------------- 6. the measured outcome, pinned
def test_the_measured_result_is_what_the_report_says():
    """Asserted rather than recomputed, so an edit that quietly changes the headline fails
    here. These are the production point's numbers on the committed manifest."""
    m = json.loads((ROOT / "results" / "region_contest"
                    / "region_contest_s1.json").read_text())
    k = "overlap0.5_margin0"
    taxo = m["arms"]["background_taxonomic"][k]
    assert taxo["is_production_point"] is True
    assert (taxo["asked"], taxo["called_before"], taxo["called_after"]) == (7046, 1235, 110)
    assert taxo["rate_before"] == 0.175277 and taxo["rate_after"] == 0.015612
    rrna = m["arms"]["background_rrna"][k]
    assert (rrna["called_before"], rrna["called_after"]) == (27, 8)
    lib = m["arms"]["all"][k]
    assert (lib["asked"], lib["called_before"], lib["called_after"]) == (45180, 5795, 1133)


def test_the_rule_costs_nothing_on_the_ladder_and_the_control_costs_plenty():
    """The two halves of one claim. If the second ever reads zero too, the first is a dead
    code path and the result is withdrawn, not explained."""
    m = json.loads((ROOT / "results" / "region_contest"
                    / "region_contest_s1.json").read_text())
    p = m["panel"]["overlap0.5_margin0"]
    for which in ("in_index", "heldout_index"):
        for rung, e in p[which].items():
            for tag in ("", "_RNA", "_DNA"):
                assert e[f"percent_after{tag}"] == e[f"percent_before{tag}"], (which, rung, tag)
    ctl = p["uncontrolled_comparator"]
    assert ctl["r20"]["percent_before_RNA"] == 100.0
    assert ctl["r20"]["percent_after_RNA"] == 42.2
    assert ctl["r40"]["percent_after_RNA"] == 26.7
    # And the shuffled rung stays at zero under every comparator.
    for which in ("in_index", "heldout_index", "uncontrolled_comparator"):
        assert p[which]["shuffled"]["percent_after"] == 0.0


def test_every_grid_point_gives_the_same_sensitivity():
    """A result that does not move when its parameters move is not a tuned threshold - and the
    pre-declared production point is the WORST specificity of the twelve, which is the thing
    pre-declaration is for."""
    m = json.loads((ROOT / "results" / "region_contest"
                    / "region_contest_s1.json").read_text())
    sens = {k: (p["in_index"]["r20"]["percent_after_RNA"],
                p["heldout_index"]["r20"]["percent_after_RNA"],
                p["heldout_index"]["r40"]["percent_after_RNA"])
            for k, p in m["panel"].items()}
    assert len(set(sens.values())) == 1, sens
    assert set(sens.values()) == {(100.0, 91.1, 68.9)}
    # The declared point is NOT the best specificity available: 1.02% exists on the grid and
    # is not claimed. It is the second-worst of the twelve, which is what pre-declaration is
    # for - the point was fixed before these numbers existed.
    rates = {k: e["rate_after"] for k, e in m["arms"]["background_taxonomic"].items()}
    prod = rates["overlap0.5_margin0"]
    assert prod == 0.015612
    assert min(rates.values()) == 0.010219
    assert sorted(rates.values()).index(prod) == 10, sorted(rates.values())


def test_the_manifest_pins_the_declaration_it_ran_under():
    m = json.loads((ROOT / "results" / "region_contest"
                    / "region_contest_s1.json").read_text())
    assert m["cellular_index"] == "sprot_nonviral"
    assert m["control_cellular_index"] == "sprot"
    assert m["script_sha256"]
    # The rule's own content hash, so "pre-declared" is checkable and not asserted.
    assert len(m["rule_sha256"]) == 64
    import hashlib
    assert m["rule_sha256"] == hashlib.sha256(
        (ROOT / "experiments" / "region_contest.json").read_bytes()).hexdigest()


def test_what_it_does_not_establish_names_the_prophage_cost():
    m = json.loads((ROOT / "results" / "region_contest"
                    / "region_contest_s1.json").read_text())
    joined = " ".join(m["what_this_does_not_establish"])
    assert "prophage" in joined
    assert "NAME test" in joined
    assert "11.1" in joined or "novel" in joined


def test_the_shipped_rule_is_the_same_rule_at_one_subject_per_index():
    """THE INTEGRATION CLAIM. results/region_contest/ measures the rule with 25 subjects per
    index; the cascade searches with --max-target-seqs 1, so what ships has one viral and one
    cellular HSP per contig. The report states 1.80% for that, against 1.56% measured, and
    both numbers have to be true of the same code or one of them is decoration.

    Asserted against the committed manifest's strata rather than recomputed from a 23 MB
    search table, so this runs in the fast suite - the shape of check that CI's heavy jobs
    should not be the only place a regression shows up.
    """
    import viral_calls
    # The parameters the shipped path uses are the declared ones, not a second copy.
    assert viral_calls._contest_params() == rc.production_point()
    # And the shipped path's own strata vocabulary matches the measurement's, so the two
    # censuses are readable against each other.
    out = rc.contest([v(812, 1, 1800)], [v(900, 1, 1800, subject="cell")],
                     overlap=0.5, margin=0, operating_bitscore=50.0)
    assert out["call"] is None
    shipped = viral_calls._region_contested(
        {"contig": "c", "bitscore": 812.0, "qstart": 1, "qend": 1800},
        [{"index": "sprot_nonviral", "subject": "cell", "bitscore": 900.0,
          "qstart": 1, "qend": 1800}])
    assert shipped is None


# ---------------------------------------------------------------------------
# What survives, and the length control that decides how to read it. This is the trap the
# measurement walked into: the uncontrolled figure is four-fold wrong in the direction that
# flatters the rule, for a reason that is about contig length and not biology.
# ---------------------------------------------------------------------------

def test_the_survivor_shape_census_is_length_controlled():
    m = json.loads((ROOT / "results" / "region_contest"
                    / "region_contest_s1.json").read_text())
    sh = m["arms"]["background_taxonomic"]["overlap0.5_margin0"]["surviving_call_shape"]
    PRO = "prophage_shaped: cellular protein outside the called region"
    assert sh["all"]["contigs"] == 110
    assert sh["ge1500"]["contigs"] == 26 and sh["lt1500"]["contigs"] == 84
    # The uncontrolled row and the split disagree four-fold, in the direction of length.
    assert sh["all"]["percent"][PRO] == 24.5
    assert sh["ge1500"]["percent"][PRO] == 57.7
    assert sh["lt1500"]["percent"][PRO] == 14.3
    assert sh["ge1500"]["percent"][PRO] > 3 * sh["lt1500"]["percent"][PRO]
    # And the manifest has to say that the split, not the aggregate, is the result.
    assert "cannot fire for reasons of length" in sh["why_the_split_is_the_result"]
    assert sh["what_this_is_not"].startswith("a prophage call")


def test_the_shape_census_is_skipped_rather_than_reported_without_lengths():
    """A census that cannot be length-controlled must not be reported at all here: the
    uncontrolled number is not a weaker version of the controlled one, it points the other
    way."""
    out = rc.survivor_shape(["c1"], {"c1": [v(200, 1, 300)]}, {}, {},
                            operating_bitscore=50.0)
    # With no length for c1 it falls in the short bucket rather than vanishing, so the
    # census still adds up - the SKIP is at the caller, which the runner exercises.
    assert out["all"]["contigs"] == 1
    assert sum(out["lt1500"]["shapes"].values()) == 1
    run = (ROOT / "experiments" / "viral_calls_run.sh").read_text()
    assert "--arm-fasta" in run


def test_a_contig_with_cellular_protein_only_inside_the_region_is_not_prophage_shaped():
    out = rc.survivor_shape(
        ["c1"], {"c1": [v(200, 1, 300)]}, {"c1": [v(100, 50, 250, subject="cell")]},
        {"c1": 3000}, operating_bitscore=50.0)
    shapes = out["ge1500"]["shapes"]
    assert shapes == {"cellular protein only inside or overlapping the region": 1}


def test_a_contig_with_cellular_protein_outside_the_region_is_prophage_shaped():
    out = rc.survivor_shape(
        ["c1"], {"c1": [v(200, 1, 300)]}, {"c1": [v(100, 2000, 2500, subject="cell")]},
        {"c1": 3000}, operating_bitscore=50.0)
    assert out["ge1500"]["shapes"] == {
        "prophage_shaped: cellular protein outside the called region": 1}


# -------------------------------------- 9. the manifest's prose names the run it describes
def test_the_control_arm_sentence_names_the_comparator_the_run_actually_used():
    """A manifest sentence that names Swiss-Prot while the run controlled UniRef50 is a
    false claim beside a true number, which is the drift this repo generates figures to
    avoid. The claims are larger than the figures, so this one is assembled too."""
    assert "3.14%" in rc._control_arm_sentence("sprot")
    wide = rc._control_arm_sentence("uniref50")
    assert "`uniref50`" in wide
    assert "Swiss-Prot" not in wide and "3.14%" not in wide


def test_no_control_arm_is_recorded_as_no_control_arm():
    """An empty control and a control that found nothing look identical otherwise, which is
    the census rule CLAUDE.md states for 'no significant hits'."""
    none = rc._control_arm_sentence(None)
    assert "No control arm was run" in none


def test_the_sentence_does_not_state_the_outcome_it_is_reporting():
    """It used to say the control 'does' cost sensitivity. That is a result, and a manifest
    asserting the result of the measurement it introduces is a bias statement dressed as
    provenance - whether it cost anything is in `uncontrolled_comparator` per rung."""
    for index in ("sprot", "uniref50"):
        s = rc._control_arm_sentence(index)
        assert "must be" in s and "ABLE to cost" in s
        assert "and it does" not in s
