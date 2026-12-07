"""Synthetic cases with answers known in advance, for the below-1% plasmid run.

Each one is a defect that would be silent in the result rather than loud:

* an AUROC that drops the queries a route made no call on reads 1.0 for a route that
  answers a tenth of an arm perfectly, which is the shape of every comparison in this run
  - two of the four tools decline part of these arms;
* an operating point found by walking UP from the strictest threshold returns the least
  recall that satisfies the constraint instead of the most, which understates every route
  including the baseline;
* the aggregation grid reads a gene's `pscore` off a table that does not carry one, so
  without the marker lookup every rule refuses nothing and the oracle ceiling reads as a
  clean inert pass;
* `exclude_called_gene` that drops a gene it cannot place turns itself into
  `exclude_nothing`.
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments"))

import plasmid_below_one as pbo  # noqa: E402


# --------------------------------------------------------------------------- AUROC

def test_auroc_separates_perfectly_and_ties_at_half():
    assert pbo.auroc([2.0, 3.0], 2, [0.0, 1.0], 2) == pytest.approx(1.0)
    assert pbo.auroc([0.0, 1.0], 2, [2.0, 3.0], 2) == pytest.approx(0.0)
    # every score equal: every comparison is a tie, so exactly 0.5
    assert pbo.auroc([1.0, 1.0], 2, [1.0, 1.0], 2) == pytest.approx(0.5)


def test_a_route_that_answers_a_tenth_of_the_arm_perfectly_is_not_auroc_one():
    """THE defect this function exists to avoid.

    Ten positives, ten negatives. The route scores ONE positive, above everything, and
    calls nothing else. Dropping the unscored queries gives 1 positive against 0
    negatives - an AUROC of 1.0 for a route with 10% recall. Padding the absent queries
    in at -inf gives 0.55: the one call wins its ten comparisons, and the nine positives
    the route missed tie with the ten negatives it also missed.
    """
    got = pbo.auroc([9.0], 10, [], 10)
    assert got == pytest.approx((10 + 9 * 0.5 * 10) / 100)
    assert got == pytest.approx(0.55)


def test_auroc_refuses_a_denominator_smaller_than_its_own_numerator():
    with pytest.raises(ValueError):
        pbo.auroc([1.0, 2.0, 3.0], 2, [0.0], 1)


def test_auroc_bootstrap_brackets_the_point_estimate():
    pos = [float(i) for i in range(40, 80)]
    neg = [float(i) for i in range(40)]
    point = pbo.auroc(pos, 40, neg, 40)
    import random
    ci = pbo.auroc_ci(pos, 40, neg, 40, draws=200, rng=random.Random(1))
    assert ci["p2.5"] <= point <= ci["p97.5"]
    assert ci["draws"] == 200


# ------------------------------------------------------------------ operating points

def test_operating_point_takes_the_loosest_threshold_that_satisfies_the_constraint():
    """Walking up from the strictest threshold would return 1 positive, not 3.

    Negatives at 1 and 10; 100 asked, so one negative call is 1%. Positives at 2, 3, 4
    and 11. A threshold of 2 calls one negative (10) and four positives: 1% is not
    strictly below 1%. A threshold of 3 calls one negative and three positives - still
    1%. Only above 10 does the negative rate reach 0. So the answer the question wants
    (how much recall survives "below 2%") is the LOOSEST qualifying cut.
    """
    pos = {f"p{i}": {"s": v} for i, v in enumerate([2.0, 3.0, 4.0, 11.0])}
    neg = {"n0": {"s": 1.0}, "n1": {"s": 10.0}}
    o = pbo.operating_point(pos, 100, neg, 100, "s", below=0.02)
    assert o["neg_called"] == 1 and o["pos_called"] == 4
    assert o["threshold"] == pytest.approx(2.0)
    strict = pbo.operating_point(pos, 100, neg, 100, "s", below=0.005)
    assert strict["neg_called"] == 0 and strict["pos_called"] == 1


def test_operating_point_is_none_when_the_constraint_cannot_be_met():
    neg = {f"n{i}": {"s": 5.0} for i in range(10)}
    pos = {"p0": {"s": 1.0}}
    # Every negative scores above the only positive, so no threshold calls a positive
    # while calling fewer than 10% of negatives... except one above 5, which calls none
    # of either. That satisfies the constraint with zero recall, and the function must
    # say so rather than returning None.
    o = pbo.operating_point(pos, 1, neg, 10, "s", below=0.05)
    assert o is not None and o["pos_called"] == 0


def test_operating_point_reports_the_extra_denominator_at_the_same_threshold():
    pos = {"p": {"s": 10.0}}
    neg = {"n0": {"s": 1.0}, "n1": {"s": 9.0}}
    sub = {"n1": {"s": 9.0}}
    o = pbo.operating_point(pos, 10, neg, 10, "s", below=0.5,
                            extra={"clean_tier": (sub, 4)})
    assert o["clean_tier"]["asked"] == 4
    assert o["clean_tier"]["called"] == sum(1 for v in sub.values()
                                            if v["s"] >= o["threshold"])


# ------------------------------------------------------------------ the ROC curve

def test_roc_starts_at_the_origin_and_is_monotone():
    pos = {f"p{i}": {"s": float(i)} for i in range(5, 10)}
    neg = {f"n{i}": {"s": float(i)} for i in range(5)}
    curve = pbo.roc(pos, 10, neg, 10, "s")
    assert curve[0]["neg_rate"] == 0.0 and curve[0]["pos_recall"] == 0.0
    rates = [p["neg_rate"] for p in curve]
    recalls = [p["pos_recall"] for p in curve]
    assert rates == sorted(rates)
    assert recalls == sorted(recalls)


# ------------------------------------------------------- the aggregation grid, arm G/O

def _gene(marker, start, end):
    return {"gene": "x", "marker": marker, "start": start, "end": end,
            "p": 0.0, "v": 0.0, "uscg_id": "0"}


META = {
    "PLASMIDY": {"c": 0.0, "p": 0.9, "v": 0.0, "klass": "PP",
                 "plasmid_hallmark": 1.0, "virus_hallmark": 0.0, "description": "relaxase"},
    "VIRALY": {"c": 0.0, "p": 0.0, "v": 0.9, "klass": "VV",
               "plasmid_hallmark": 0.0, "virus_hallmark": 1.0, "description": "capsid"},
}


def test_a_raw_gene_row_is_refused_rather_than_scored_zero():
    """The gene table carries no per-class score, so an un-looked-up gene would score zero.

    That is the control-that-cannot-fail shape: the grid runs, the manifest fills, and the
    oracle ceiling reads "no rule removes anything" for a reason with nothing to do with
    plasmids. So the grid refuses the raw row instead.
    """
    raw = [_gene("PLASMIDY", 1, 300), _gene("PLASMIDY", 400, 700)]
    with pytest.raises(pbo.Disagrees):
        pbo.aggregation_grid(raw, called_span=None, exclude_called_gene=False)
    # with the lookup, the same two genes fire every plasmid rule
    scored = pbo.with_marker_scores(raw, META)
    verdict = pbo.aggregation_grid(scored, called_span=None, exclude_called_gene=False)
    assert verdict["any_plasmid_gene"]
    assert verdict["plasmid_genes_outnumber_viral"]
    assert verdict["plasmid_score_sum_exceeds_viral"]
    assert verdict["a_plasmid_hallmark"]


def test_with_marker_scores_marks_what_resolved():
    out = pbo.with_marker_scores([_gene("PLASMIDY", 1, 9), _gene("NA", 1, 9)], META)
    assert [g["resolved"] for g in out] == [True, False]
    assert out[1]["klass"] == "unmarked"


def test_excluding_the_called_gene_changes_the_verdict():
    genes = pbo.with_marker_scores(
        [_gene("PLASMIDY", 1, 300), _gene("VIRALY", 400, 700)], META)
    # the plasmid gene IS the called region: including it, one each, so no rule that needs
    # a majority fires, but `any_plasmid_gene` does. Excluding it leaves one viral gene and
    # nothing plasmid, so nothing fires.
    inc = pbo.aggregation_grid(genes, called_span=(50, 200), exclude_called_gene=False)
    exc = pbo.aggregation_grid(genes, called_span=(50, 200), exclude_called_gene=True)
    assert inc["any_plasmid_gene"] and not exc["any_plasmid_gene"]
    assert not inc["plasmid_genes_outnumber_viral"]


def test_an_unplaceable_gene_is_kept_rather_than_dropped():
    """Dropping it would turn `exclude_called_gene` into `exclude_nothing` silently."""
    g = pbo.with_marker_scores([_gene("PLASMIDY", None, None)], META)
    assert pbo.aggregation_grid(g, called_span=(1, 10000),
                                exclude_called_gene=True)["any_plasmid_gene"]


def test_an_empty_gene_list_refuses_nothing_rather_than_raising():
    assert not any(pbo.aggregation_grid([], called_span=(1, 10),
                                        exclude_called_gene=True).values())


def test_marker_metadata_refuses_a_file_that_is_not_the_release(tmp_path):
    p = tmp_path / "meta.tsv"
    p.write_text("MARKER\tSPM_C\tSPM_P\tSPM_V\tSPECIFICITY_CLASS\tPLASMID_HALLMARK\t"
                 "VIRUS_HALLMARK\tANNOTATION_DESCRIPTION\n"
                 "GENOMAD.1.VV\t0\t0\t1\tVV\t0\t1\tcapsid\n")
    with pytest.raises(pbo.Disagrees):
        pbo.marker_metadata(p)


# ------------------------------------------------------------------ scores and groups

def test_the_contest_margin_treats_an_uncontested_region_as_a_zero_bit_rival():
    uncontested = {"bits": 100.0, "pident": 50.0, "aln": 50, "evalue": 1e-20,
                   "qs": 1, "qe": 150, "ss": 1, "se": 50}
    contested = dict(uncontested, rival_bits=60.0)
    assert pbo.scores(uncontested)["R4_contest_margin"] == pytest.approx(100.0)
    assert pbo.scores(contested)["R4_contest_margin"] == pytest.approx(40.0)
    assert pbo.scores(uncontested)["R3_bits_per_aln_aa"] == pytest.approx(2.0)


def test_group_is_the_source_record_not_the_fragment():
    assert pbo.group_of("NZ_CP007048.1|b1500|303534") == "NZ_CP007048.1"
    assert pbo.group_of("NC_003132.1|b1500|1") == pbo.group_of("NC_003132.1|b1500|9999")


def test_logistic_learns_a_separable_problem_and_the_cv_is_grouped():
    import random
    rows = []
    for i in range(40):
        y = i % 2
        rows.append({"name": f"q{i}", "group": f"g{i // 2}", "y": y,
                     "x": [float(y) * 3 + random.Random(i).gauss(0, 0.2)]})
    cv = pbo.grouped_cv(rows, ["f"], folds=4, rng=random.Random(1), iters=200, lr=1.0,
                        l2=0.0)
    assert len(cv["oof"]) == len(rows)
    pos = [cv["oof"][r["name"]] for r in rows if r["y"] == 1]
    neg = [cv["oof"][r["name"]] for r in rows if r["y"] == 0]
    assert pbo.auroc(pos, len(pos), neg, len(neg)) > 0.95
    # the degeneracy census must be able to see a non-constant model
    assert all(f["spread"] > 0.1 for f in cv["per_fold"])


def test_name_derived_features_are_named_and_droppable():
    row = {"bits": 100.0, "pident": 40.0, "aln": 50, "evalue": 1e-10,
           "qs": 1, "qe": 150, "ss": 1, "se": 50}
    f = pbo.features(row, product="putative transposase", has_rival=False)
    assert f["is_mobile_product"] == 1.0
    assert set(pbo.NAME_DERIVED) <= set(f)
    clean = pbo.features(row, product="hypothetical protein", has_rival=True)
    assert clean["is_hypothetical_product"] == 1.0 and clean["has_cellular_rival"] == 1.0


# ------------------------------------------------------- the NaN that nearly shipped

def test_a_nan_score_is_refused_by_every_ranking_function():
    nan = float("nan")
    with pytest.raises(ValueError):
        pbo.auroc([1.0, nan], 2, [0.0], 1)
    with pytest.raises(ValueError):
        pbo.auroc([1.0], 1, [nan], 1)
    with pytest.raises(ValueError):
        pbo.operating_point({"p": {"s": nan}}, 1, {"n": {"s": 0.0}}, 1, "s", below=0.5)
    with pytest.raises(ValueError):
        pbo.roc({"p": {"s": 1.0}}, 1, {"n": {"s": nan}}, 1, "s")


def test_vs2_table_scores_a_nan_row_at_infinity_and_counts_it(tmp_path):
    """VirSorter2 writes `max_score = nan` into its own call table.

    Every comparison against a NaN is False, so a sorted list holding one is not sorted
    and `bisect` returns arbitrary positions: before this was caught the tool read 11.25%
    recall at 0.30% plasmid, a headline built on three NaNs. A NaN row is scored at +inf
    because the tool wrote it into the table it calls from, and the count is returned so
    the choice is visible rather than buried.
    """
    d = tmp_path / "vs2"
    d.mkdir()
    (d / "final-viral-score.tsv").write_text(
        "seqname\tmax_score\tlength\n"
        "a\t0.9\t1500\n"
        "b\tnan\t1500\n"
        "c||full\t0.5\t1500\n"
        "c||1_partial\t0.8\t1500\n")
    tbl, census = pbo.vs2_table(d)
    assert census["rows_with_a_nan_max_score"] == 1
    assert census["names"] == ["b"]
    assert tbl["b"] == math.inf
    # the duplicated sequence takes the better of its two rows, not the last seen
    assert tbl["c"] == pytest.approx(0.8)
    assert set(tbl) == {"a", "b", "c"}


def test_vs2_table_refuses_a_table_with_no_score_column(tmp_path):
    d = tmp_path / "vs2"
    d.mkdir()
    (d / "final-viral-score.tsv").write_text("seqname\tlength\na\t1500\n")
    with pytest.raises(pbo.Disagrees):
        pbo.vs2_table(d)
