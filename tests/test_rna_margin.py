"""Unit tests for experiments/rna_margin.py.

Each one has an answer known before the code ran, which is the repo's rule for a new metric:
checking a metric against its own output on real data proves nothing.
"""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments"))

import rna_margin  # noqa: E402


def test_fisher_matches_the_tea_tasting_table():
    # Fisher's own 2x2, whose two-sided p is 0.0027 to four places in every textbook.
    assert round(rna_margin.fisher_two_sided(1, 9, 11, 3), 4) == 0.0028


def test_fisher_reads_one_on_a_table_with_no_effect():
    assert rna_margin.fisher_two_sided(5, 5, 5, 5) == pytest.approx(1.0)


def test_fisher_is_symmetric_under_swapping_the_rows():
    assert rna_margin.fisher_two_sided(4, 3, 20, 1) == pytest.approx(
        rna_margin.fisher_two_sided(20, 1, 4, 3))


def hsp(qstart: int, qend: int, bitscore: float = 10.0) -> dict:
    return {"qstart": qstart, "qend": qend, "bitscore": bitscore}


def test_distinct_regions_counts_non_overlapping_spans():
    assert rna_margin.distinct_regions([hsp(1, 100), hsp(200, 300), hsp(400, 500)]) == 3


def test_distinct_regions_collapses_overlaps():
    assert rna_margin.distinct_regions([hsp(1, 100), hsp(50, 150), hsp(90, 200)]) == 1


def test_distinct_regions_reads_a_reverse_strand_hsp_the_same_as_a_forward_one():
    # A blastx HSP on the minus strand reports qstart > qend. A rule that took the span as
    # qend - qstart would give it negative length and count it as no region at all, which
    # would read every minus-strand-only genome as narrower than it is - in the direction
    # that would make the ablation in this experiment look stronger than it is.
    forward = rna_margin.distinct_regions([hsp(1, 100), hsp(200, 300)])
    reverse = rna_margin.distinct_regions([hsp(100, 1), hsp(300, 200)])
    assert forward == reverse == 2


def test_distinct_regions_is_one_for_a_single_hsp():
    assert rna_margin.distinct_regions([hsp(500, 1)]) == 1


def test_distinct_regions_uses_the_shared_best_first_rule_not_a_local_one():
    # The two plausible rules disagree here and the answer is the shared module's. Greedy
    # maximum-independent-set over interval ends takes the two flanks and returns 2;
    # false_call_cut._non_overlapping is greedy BEST-FIRST by bitscore, so the high-scoring
    # middle HSP is taken and blocks both flanks, giving 1. This experiment reports what a
    # second region is worth, so it has to count regions the way the repo already does.
    spans = [hsp(1, 100, 10.0), hsp(50, 150, 100.0), hsp(120, 200, 10.0)]
    assert rna_margin.distinct_regions(spans) == 1


def test_distinct_regions_is_the_shared_module_and_not_a_copy_of_it():
    import false_call_cut
    assert rna_margin.false_call_cut._non_overlapping is false_call_cut._non_overlapping


def test_breadth_bins_none_with_one_not_with_zero_of_its_own():
    # Zero and one answer "can a rule needing two observations fire" the same way, so they
    # share a bin; the per-genome count is kept in the output so the distinction survives.
    assert rna_margin.breadth_bin(None) == "<=1"
    assert rna_margin.breadth_bin(0) == "<=1"
    assert rna_margin.breadth_bin(1) == "<=1"
    assert rna_margin.breadth_bin(2) == "2-4"
    assert rna_margin.breadth_bin(5) == ">=5"


def test_gene_bins_put_a_single_orf_genome_in_a_bin_of_its_own():
    assert rna_margin.gene_bin(1) == "1"
    assert rna_margin.gene_bin(2) == "2-4"
    assert rna_margin.gene_bin(19) == "5-19"
    assert rna_margin.gene_bin(1062) == "20+"


def test_committed_calls_refuses_a_tool_whose_missed_list_is_truncated():
    # results/distant_range/report.json caps each cell's missed list at 20 accessions. A
    # per-genome analysis built from a truncated list would silently treat the missing tail
    # as called, which is the direction that flatters the tool.
    report = {
        "competitors": {
            "honest": {"all": {"[20,30)": {"asked": 10, "called": 8,
                                           "missed": ["a", "b"]}}},
            "truncated": {"all": {"[20,30)": {"asked": 100, "called": 60,
                                              "missed": ["x"] * 20}}},
        },
        "hapax": {
            "no_gate_classify_contigs": {
                "id35": {"all": {"[20,30)": {"asked": 10, "called": 10, "missed": []}}}},
            "evalue_1e-5_region_contest": {
                "id35": {"all": {"[20,30)": {"asked": 10, "called": 9, "missed": ["c"]}}}},
        },
    }
    calls, refused = rna_margin.committed_calls(report)
    assert "honest" in calls
    assert "truncated" not in calls
    assert "truncated" in refused
    assert calls["honest"] == {"a", "b"}


def test_committed_calls_raises_when_the_hapax_baseline_itself_is_truncated():
    report = {
        "competitors": {},
        "hapax": {
            "no_gate_classify_contigs": {
                "id35": {"all": {"none": {"asked": 160, "called": 0,
                                          "missed": ["x"] * 20}}}},
            "evalue_1e-5_region_contest": {
                "id35": {"all": {"none": {"asked": 160, "called": 160, "missed": []}}}},
        },
    }
    with pytest.raises(SystemExit, match="truncated"):
        rna_margin.committed_calls(report)
