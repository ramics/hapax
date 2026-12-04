"""The four arms for cutting the residual false viral calls, and what can go wrong in them.

WHY THESE TESTS. `results/region_contest/` cut the false-call rate 11-fold at zero measured
sensitivity cost, which is the shape of result that is usually a control unable to fail, and
its own tests are mostly about whether it can. The arms here sit on top of that rule and two
of the four are declared in advance as expected to buy specificity by removing calls that are
probably correct - so most of what follows is about whether each arm's cost is measurable at
all, and about the two bookkeeping defects that would hide it: a rate over the wrong
denominator, and an arm credited with keeping something the rule before it had already
dropped.
"""
from __future__ import annotations

import io
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))

import false_call_cut as fcc  # noqa: E402
import region_contest as rc  # noqa: E402
import reference_classes  # noqa: E402
import survivor_census as sc  # noqa: E402
import uniref_nonviral as un  # noqa: E402
import witness_subjects as ws  # noqa: E402


def h(bits, qs, qe, subject="s", ss=1, se=None, pident=50.0):
    se = (qe - qs) // 3 + ss if se is None else se
    return {"subject": subject, "pident": pident, "aln": (qe - qs) // 3, "evalue": 1e-50,
            "bits": float(bits), "qs": qs, "qe": qe, "ss": ss, "se": se}


# ------------------------------------------------------- 1. the arms are declared, not guessed
def test_the_arms_and_their_grids_come_from_the_declaration():
    r = fcc.rule()
    arms = r["the_four_arms"]
    assert set(k for k in arms if not k.startswith("_")) == {
        "A_wider_comparator", "B_subject_witness", "C_corroboration", "D_dominance"}
    assert fcc.arm_grid("B_subject_witness")["production_point"] == {
        "overlap": 0.5, "margin_bits": 0}
    # The two arms expected to be unshippable are declared with NO production point, so the
    # file cannot later be read as having intended to ship them.
    assert arms["C_corroboration"]["grid"]["production_point"] is None
    assert arms["D_dominance"]["grid"]["production_point"] is None


def test_every_arm_says_how_it_could_be_wrong_and_what_was_predicted():
    r = fcc.rule()
    for arm in ("A_wider_comparator", "B_subject_witness"):
        assert any("wrong" in k for k in r["the_four_arms"][arm]), arm
    assert set(r["the_predictions"]) >= {
        "A_wider_comparator", "B_subject_witness", "C_corroboration", "D_dominance"}


def test_the_decision_rule_requires_a_control_that_can_fail_and_an_unchanged_r20():
    d = fcc.rule()["the_decision_rule_declared_in_advance"]
    joined = " ".join(d["an_arm_ships_only_if_all_of"])
    assert "r20" in joined and "RNA" in joined
    assert "CAN cost sensitivity" in joined
    assert "withheld genome" in joined
    assert "shuffled" in joined
    assert "negative result" in d["what_happens_otherwise"]


def test_the_declaration_says_the_ladder_cannot_validate_corroboration():
    """The trap this arm exists to name: a panel of whole genomes makes it look free."""
    t = fcc.rule()["the_four_arms"]["C_corroboration"][
        "the_prediction_that_makes_this_arm_honest"]
    assert "CANNOT validate" in t
    assert "634 nt" in t


def test_arm_A_is_declared_as_needing_no_new_code():
    a = fcc.rule()["the_four_arms"]["A_wider_comparator"]
    assert "unchanged" in a["the_rule"]
    assert a["it_is_not_a_threshold"].startswith("The production point stays")


def test_the_contest_point_is_imported_and_not_restated():
    """Two copies of one operating point is how two arms come to differ and nothing says."""
    assert rc.production_point() == (0.5, 0.0)
    src = (ROOT / "experiments/false_call_cut.py").read_text()
    assert "rc.production_point()" in src
    # No hard-coded overlap/margin anywhere in the module.
    assert "overlap=0.5" not in src


# --------------------------------------------- 2. a wide comparator must still not be viral
def test_the_wide_comparator_is_declared_cellular_and_its_bias_is_recorded():
    assert reference_classes.reference_class("uniref50_nonviral") == "cellular"
    assert not reference_classes.is_viral_reference("uniref50_nonviral")
    entry = json.loads(
        (ROOT / "experiments/reference_classes.json").read_text())["indexes"]
    # The class says how a hit is READ. The direction of what the filter leaves behind has
    # to be written down beside it, same as sprot's 3.14%.
    assert "against sensitivity" in entry["uniref50_nonviral"]["the_residual_bias_stated"]
    assert entry["uniref50"]["class"] == "cellular"


# ------------------------------------------------------------ 3. the corroboration counter
def test_two_frames_of_one_gene_are_one_region():
    """Overlapping HSPs are the same evidence. Counting them twice would make every
    single-gene contig corroborated and the arm would remove nothing, silently."""
    hsps = [h(200, 100, 400), h(120, 110, 390), h(90, 150, 360)]
    assert len(fcc._non_overlapping(hsps)) == 1


def test_a_second_separate_region_counts_and_the_best_is_taken_first():
    hsps = [h(100, 1, 300, subject="a"), h(300, 400, 700, subject="b")]
    chosen = fcc._non_overlapping(hsps)
    assert [c["subject"] for c in chosen] == ["b", "a"]


def test_best_first_is_not_left_to_right():
    """A weak HSP that straddles two strong ones would, taken left to right, absorb both and
    report one region where there are two."""
    hsps = [h(60, 1, 1000, subject="straddler"), h(300, 10, 200, subject="x"),
            h(280, 800, 990, subject="y")]
    assert sorted(c["subject"] for c in fcc._non_overlapping(hsps)) == ["x", "y"]


# -------------------------------------------------------------------- 4. the dominance field
def test_the_dominance_denominator_is_the_explained_span_not_the_contig():
    """A long contig with one short gene would otherwise read a tiny share for a reason that
    is about the unsequenced remainder - the same length confound results/region_contest/
    caught once in this survivor set."""
    viral = [h(200, 1, 100)]
    assert fcc.viral_best_share(viral, []) == 1.0


def test_a_host_contig_with_a_viral_island_reads_a_low_share():
    viral = [h(200, 1, 100)]
    cellular = [h(300, 101, 400)]
    share = fcc.viral_best_share(viral, cellular)
    assert abs(share - 100 / 400) < 1e-9


def test_the_share_is_decided_per_position_by_bitscore_not_by_index():
    """Where both indexes cover a position the better hit owns it; otherwise an overlapping
    weak cellular hit would halve a wholly viral contig's share."""
    viral = [h(500, 1, 300)]
    cellular = [h(60, 1, 300)]
    assert fcc.viral_best_share(viral, cellular) == 1.0


def test_no_protein_anywhere_is_none_and_not_zero():
    """0.0 would read as 'nothing viral here' and be filtered out; None is 'not measurable'."""
    assert fcc.viral_best_share([], []) is None


# ---------------------------------------------------------------- 5. the witness test, arm B
def test_a_subject_better_explained_as_cellular_refuses_the_call():
    call = h(80, 1, 300, subject="viral_1", ss=10, se=110)
    subj = {"viral_1": [h(400, 10, 110, subject="some_bacterial_protein")]}
    out = fcc.witness_refuses(call, subj, overlap=0.5, margin=0.0)
    assert out is not None and out["subject_cellular_bits"] == 400.0


def test_a_subject_with_no_cellular_rival_over_that_region_stands():
    call = h(80, 1, 300, subject="viral_1", ss=10, se=110)
    subj = {"viral_1": [h(400, 900, 1000, subject="elsewhere_on_the_subject")]}
    assert fcc.witness_refuses(call, subj, overlap=0.5, margin=0.0) is None


def test_the_witness_compares_against_the_evidence_in_hand_not_a_database_property():
    """A floor on the subject alone would be a statement about the reference database - the
    shape results/bench_matched/ measured dead. A strong contig hit survives a cellular
    homologue of its subject that scores less than the hit does."""
    call = h(900, 1, 300, subject="viral_1", ss=10, se=110)
    subj = {"viral_1": [h(400, 10, 110, subject="some_bacterial_protein")]}
    assert fcc.witness_refuses(call, subj, overlap=0.5, margin=0.0) is None


def test_a_tie_is_not_a_refusal():
    call = h(400, 1, 300, subject="viral_1", ss=10, se=110)
    subj = {"viral_1": [h(400, 10, 110)]}
    assert fcc.witness_refuses(call, subj, overlap=0.5, margin=0.0) is None


def test_the_witness_overlap_fraction_is_of_the_subject_span_that_was_matched():
    call = h(80, 1, 300, subject="viral_1", ss=100, se=200)
    # A cellular hit covering 20 of the 101 matched residues is under the 0.5 fraction.
    subj = {"viral_1": [h(999, 100, 119)]}
    assert fcc.witness_refuses(call, subj, overlap=0.5, margin=0.0) is None
    subj = {"viral_1": [h(999, 100, 180)]}
    assert fcc.witness_refuses(call, subj, overlap=0.5, margin=0.0) is not None


def test_arm_B_is_skipped_rather_than_reported_as_removing_nothing():
    """An empty table and a search that never ran look identical - CLAUDE.md's census rule."""
    src = (ROOT / "experiments/false_call_cut.py").read_text()
    assert "skipped: --subject-cellular-hits was not given" in src


# ---------------------------------------------------- 6. the two bookkeeping defects
def test_the_arm_rate_is_over_what_was_asked():
    names = [f"c{i}" for i in range(100)]
    viral = {"c0": [h(200, 1, 300)], "c1": [h(200, 1, 300)]}
    lengths = {n: 600 for n in names}
    out = fcc.apply_arms(names, viral, {}, lengths, {}, operating_bitscore=50.0,
                         overlap=0.5, margin=0.0, arms_enabled={"D"})
    assert out["asked"] == 100
    assert out["contest_baseline_called"] == 2
    assert out["contest_baseline_rate"] == 0.02


def test_an_arm_cannot_keep_what_the_contest_already_dropped():
    """Leaving a contest-rejected rung sequence out of an arm's denominator would make each
    arm's retention a rate over a different population: the hit-only denominator defect, one
    level in."""
    rows = [{"name": "NC_001417.2__r00__s1", "accession": "NC_001417.2", "rate": "0.0",
             "seed": "1", "length": "3569", "arm": "ladder"}]
    # A cellular hit that wins the region, so the contest drops it.
    viral = {"NC_001417.2__r00__s1": [h(100, 1, 300)]}
    cellular = {"NC_001417.2__r00__s1": [h(900, 1, 300)]}
    out = fcc.ladder_arms(rows, viral, cellular, {}, {"NC_001417.2__r00__s1": 3569},
                          operating_bitscore=50.0, overlap=0.5, margin=0.0,
                          arms_enabled={"B", "C", "D"})
    r00 = out["r00"]
    assert r00["contest"]["percent_all"] == 0.0
    for arm, d in r00.items():
        assert d["percent_all"] == 0.0, arm
        assert d["sequences_all"] == 1, arm


def test_every_arm_reports_the_same_denominator_per_rung():
    rows = [{"name": "NC_001417.2__r00__s1", "accession": "NC_001417.2", "rate": "0.0",
             "seed": "1", "length": "3569", "arm": "ladder"},
            {"name": "NC_001422.1__r00__s1", "accession": "NC_001422.1", "rate": "0.0",
             "seed": "1", "length": "5386", "arm": "ladder"}]
    viral = {r["name"]: [h(900, 1, 300)] for r in rows}
    out = fcc.ladder_arms(rows, viral, {}, {}, {r["name"]: 5000 for r in rows},
                          operating_bitscore=50.0, overlap=0.5, margin=0.0,
                          arms_enabled={"C", "D"})
    counts = {d["sequences_all"] for d in out["r00"].values()}
    assert counts == {2}
    # And the RNA/DNA split is present, because the whole margin over the published tools is
    # an RNA margin and an aggregate would hide which kind an arm rejected.
    assert out["r00"]["contest"]["sequences_RNA"] == 1
    assert out["r00"]["contest"]["sequences_DNA"] == 1


def test_the_length_floor_is_reused_rather_than_rechosen():
    """A second experiment picking its own split on the same survivors would be picking the
    one that reads best."""
    assert fcc.LENGTH_FLOOR == 1500 == sc.LENGTH_FLOOR


# ------------------------------------------------- 7. the comparator filter is a lineage test
def test_the_uniref_filter_drops_by_lineage_and_keeps_cellular():
    viral = {"10239", "11320"}
    src = io.StringIO(
        ">UniRef50_A Flu thing n=1 Tax=Influenza TaxID=11320 RepID=A\nMKV\n"
        ">UniRef50_B Host thing n=1 Tax=Escherichia coli TaxID=562 RepID=B\nMGG\n")
    out = io.StringIO()
    census = un.filter_stream(src, out, viral)
    assert census == {"kept": 1, "dropped_viral_lineage": 1,
                      "kept_with_no_parsable_taxid": 0}
    assert "UniRef50_B" in out.getvalue() and "UniRef50_A" not in out.getvalue()


def test_a_header_with_no_taxid_is_kept_and_counted():
    """Silently dropped would shrink the comparator for a reason nothing records; silently
    kept is the same defect in the other direction. It is kept and said."""
    src = io.StringIO(">UniRef50_C Mystery n=1 RepID=C\nMGG\n")
    out = io.StringIO()
    census = un.filter_stream(src, out, {"10239"})
    assert census["kept"] == 1 and census["kept_with_no_parsable_taxid"] == 1


def test_the_dropped_half_is_captured_because_it_is_the_control():
    src = io.StringIO(
        ">UniRef50_A x n=1 TaxID=11320 RepID=A\nMKV\n"
        ">UniRef50_B y n=1 TaxID=562 RepID=B\nMGG\n")
    kept, dropped = io.StringIO(), io.StringIO()
    un.filter_stream(src, kept, {"11320"}, viral_out=dropped)
    assert "UniRef50_A" in dropped.getvalue()
    assert "UniRef50_B" not in dropped.getvalue()


def test_a_comparator_too_small_to_contest_anything_raises():
    assert un.MIN_KEPT >= 1_000_000


# --------------------------------------------------- 8. the witness query set, and its census
def test_no_implicated_subject_raises_rather_than_searching_an_empty_file():
    assert issubclass(ws.NoSubjectsImplicated, RuntimeError)
    src = (ROOT / "experiments/witness_subjects.py").read_text()
    assert "an empty query set and read as " in src


def test_a_subject_named_but_absent_from_the_fasta_is_reported(tmp_path):
    faa = tmp_path / "v.faa"
    faa.write_text(">YP_1 a protein\nMKV\n")
    out = tmp_path / "q.faa"
    census = ws.extract(faa, {"YP_1", "YP_missing"}, out)
    assert census["found_in_the_index"] == 1
    assert census["named_but_absent_count"] == 1


# --------------------------------------------------------- 9. the description census is a name
def test_the_description_groups_are_a_distribution_and_not_a_verdict():
    assert sc.group_of("integrase [Escherichia phage P88]") == "integrase_recombinase"
    assert sc.group_of("transposase [Bacillus phage G]") == "transposase_mobile"
    assert sc.group_of("aquaglyceroporin [Only Syngen Nebraska virus 5]") == "other"
    doc = sc.__doc__
    assert "NOT A VERDICT" in doc
    assert "nothing downstream keys a decision off a word" in doc


# ------------------------------------------- 10. the conjunction is a union, not a product
def test_the_conjunction_is_the_union_of_refusals_and_counts_overlap_once():
    """Two arms that remove the same class overlap entirely; multiplying their rates would
    assume an independence nothing here measured."""
    names = [f"c{i}" for i in range(10)]
    # Three contigs with a call; D at 0.5 removes the two with a better cellular region
    # outside, B removes one of the same two via its subject.
    viral = {"c0": [h(200, 1, 100, subject="v0")],
             "c1": [h(200, 1, 100, subject="v1")],
             "c2": [h(200, 1, 100, subject="v2")]}
    cellular = {"c0": [h(300, 101, 400)], "c1": [h(300, 101, 400)]}
    subject_cellular = {"v0": [h(900, 1, 40)]}
    lengths = {n: 600 for n in names}
    out = fcc.apply_arms(names, viral, cellular, lengths, subject_cellular,
                         operating_bitscore=50.0, overlap=0.5, margin=0.0,
                         arms_enabled={"B", "D"},
                         conjunction=["B_subject_witness", "D_dominance_f0.5"])
    arms = out["arms"]
    assert arms["B_subject_witness"]["removed"] == 1
    assert arms["D_dominance_f0.5"]["removed"] == 2
    # c0 is removed by both, so the conjunction removes 2 and not 3.
    assert arms["B_subject_witness+D_dominance_f0.5"]["removed"] == 2


def test_a_conjunction_naming_an_arm_that_did_not_run_refuses():
    """It would otherwise read as that arm removing nothing."""
    with pytest.raises(SystemExit):
        fcc.apply_arms(["c0"], {}, {}, {}, {}, operating_bitscore=50.0, overlap=0.5,
                       margin=0.0, arms_enabled={"D"},
                       conjunction=["B_subject_witness"])


def test_arm_B_is_measured_at_every_point_of_its_declared_grid():
    """A declared grid point that was never run is a promised measurement the report
    cannot account for. The declaration gives arm B three margins, so three rows exist,
    and the production point keeps the bare name the decision rule and the prose read."""
    pts = fcc._b_points()
    g = fcc.arm_grid("B_subject_witness")
    assert len(pts) == len(g["overlap"]) * len(g["margin_bits"])
    assert pts[0][0] == "B_subject_witness", "the production point is the first row"
    prod = g["production_point"]
    assert pts[0][1] == float(prod["overlap"])
    assert pts[0][2] == float(prod["margin_bits"])
    assert len({k for k, _, _ in pts}) == len(pts), "two grid points share a key"
    assert all(k.startswith("B_subject_witness") for k, _, _ in pts)


def test_a_larger_witness_margin_can_only_keep_more():
    """The direction of the knob, asserted rather than assumed. The witness refuses only
    where the cellular explanation beats the contig's own bitscore by MORE than the
    margin, so raising it is a relaxation - a reader who had it backwards would read the
    grid rows as a tightening sweep."""
    call = {"subject": "S1", "bits": 100.0, "ss": 1, "se": 100}
    subject_cellular = {"S1": [{"subject": "C1", "bits": 130.0, "qs": 1, "qe": 100}]}
    assert fcc.witness_refuses(call, subject_cellular, overlap=0.5, margin=0) is not None
    assert fcc.witness_refuses(call, subject_cellular, overlap=0.5, margin=50) is None
