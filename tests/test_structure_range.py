"""The removal logic of `structure_range`, on inputs whose answer is known in advance.

WHY THESE AND NOT OTHERS. The scoring arms are hours of pyhmmer and their correctness is
cognate's benchmark's to establish. What is new here, and what no other test in either
repository covers, is the REMOVAL: which superfamilies a tier takes away from which query,
read off three DIAMOND tables with two different id spellings. Every defect this family of
experiments has shipped was in that layer -- `results/distant_range/`'s two route bugs were
both removals that did not remove, and both would have produced a headline.

So the cases below are the ones that would hide a leak:

* a tier removes on IDENTITY and `found_e3` removes on SIGNIFICANCE, and a subject can be
  above one and below the other;
* the three routes use different query ids for the same genome (`NC_1.1__orf2` from the
  ORF route, `lcl|NC_1.1_prot_X_1` from the CDS route, `NC_1.1` from the genome route) and
  all three have to reduce to the same accession, or a removal applies to a genome that
  does not exist;
* a superfamily is removed when ANY of its domains is hit, including a domain no profile
  was built from, because the profile is a model of the superfamily;
* the pairwise arm must read ZERO at `found_e3` by construction -- if it ever reads more,
  the tier is not what it says it is.
"""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

EXP = Path(__file__).resolve().parents[1] / "experiments"
sys.path.insert(0, str(EXP))

import structure_range as SR  # noqa: E402

#: Two superfamilies, three domains. `d3` is in `a.1.1` and is deliberately NOT one a
#: capped library would necessarily sample, which is the point of the last test.
SCCS = {"d1": "a.1.1.1", "d2": "b.2.2.2", "d3": "a.1.1.9", "d4": "zz"}


def write(path: Path, rows: list[tuple]) -> Path:
    path.write_text("".join("\t".join(str(c) for c in row) + "\n" for row in rows))
    return path


def test_genome_of_reduces_all_three_route_spellings():
    assert SR.genome_of("NC_1.1__orf2") == "NC_1.1"
    assert SR.genome_of("lcl|NC_1.1_prot_YP_009.1_3") == "NC_1.1"
    assert SR.genome_of("NC_1.1") == "NC_1.1"


def test_superfamily_is_the_first_three_fields():
    assert SR.superfamily_of("a.1.1.1") == "a.1.1"
    assert SR.superfamily_of("a.1") is None


def test_identity_and_significance_are_different_tiers(tmp_path):
    """A 40%-identity hit at E=1e-9 is removed by id35 and not by id50.

    The rung boundaries are the whole axis, so a test that only checked "something was
    removed" would pass with the comparisons reversed.
    """
    hits = write(tmp_path / "h.tsv", [
        ("NC_1.1__orf1", "d1", 40.0, 120, 1e-9, 200),
    ])
    removed, _ = SR.removal_sets([hits], SCCS, ["NC_1.1"])
    assert removed["id50"].get("NC_1.1", set()) == set()
    assert removed["id35"]["NC_1.1"] == {"a.1.1"}
    assert removed["id25"]["NC_1.1"] == {"a.1.1"}
    assert removed["found_e3"]["NC_1.1"] == {"a.1.1"}


def test_a_loud_but_insignificant_hit_is_only_found_e10(tmp_path):
    """E=5 at 90% identity over a short HSP is noise, and an identity tier that removed
    for it would label the band with something a search cannot see."""
    hits = write(tmp_path / "h.tsv", [
        ("NC_1.1__orf1", "d1", 90.0, 18, 5.0, 25),
    ])
    removed, _ = SR.removal_sets([hits], SCCS, ["NC_1.1"])
    assert removed["id50"].get("NC_1.1", set()) == set()
    assert removed["found_e3"].get("NC_1.1", set()) == set()
    assert removed["found_e10"]["NC_1.1"] == {"a.1.1"}


def test_the_removal_is_the_union_over_routes(tmp_path):
    """One superfamily reachable only by the CDS route and one only by the genome route.

    This is `results/distant_range/`'s own bug, in miniature: its tier was defined on one
    route's hits while the tool searched by another, and 2,738 subjects were visible only
    to the second. With one route's table the assertion below fails by exactly one family.
    """
    orfs = write(tmp_path / "orfs.tsv", [])
    cds = write(tmp_path / "cds.tsv", [
        ("lcl|NC_1.1_prot_YP_1.1_1", "d1", 80.0, 200, 1e-30, 400)])
    genome = write(tmp_path / "genome.tsv", [
        ("NC_1.1", "d2", 70.0, 150, 1e-20, 300)])
    removed, _ = SR.removal_sets([orfs, cds, genome], SCCS, ["NC_1.1"])
    assert removed["found_e3"]["NC_1.1"] == {"a.1.1", "b.2.2"}
    one_route, _ = SR.removal_sets([cds], SCCS, ["NC_1.1"])
    assert one_route["found_e3"]["NC_1.1"] == {"a.1.1"}


def test_any_domain_of_the_superfamily_removes_it(tmp_path):
    """The hit is on `d3`, which a 1-member cap need not have sampled.

    The profile is a model of the superfamily, so leaving the superfamily in because the
    hit landed on an unsampled member would be a leak with a sampling rule in front of it.
    """
    hits = write(tmp_path / "h.tsv", [("NC_1.1__orf1", "d3", 60.0, 200, 1e-25, 400)])
    removed, _ = SR.removal_sets([hits], SCCS, ["NC_1.1"])
    assert removed["found_e3"]["NC_1.1"] == {"a.1.1"}


def test_a_subject_with_no_superfamily_is_counted_not_dropped_silently(tmp_path):
    hits = write(tmp_path / "h.tsv", [("NC_1.1__orf1", "d4", 60.0, 200, 1e-25, 400)])
    removed, census = SR.removal_sets([hits], SCCS, ["NC_1.1"])
    assert census["subjects_with_no_superfamily"] == 1
    assert removed["found_e3"].get("NC_1.1", set()) == set()


def test_the_pairwise_arm_is_zero_at_found_e3_by_construction(tmp_path):
    """The tier is defined by removing everything this search reaches, so the arm that
    defines it must read zero. If it ever reads more, the tier is not what it says."""
    hits = write(tmp_path / "h.tsv", [
        ("NC_1.1__orf1", "d1", 80.0, 200, 1e-30, 400),
        ("NC_2.1__orf1", "d2", 30.0, 100, 1e-5, 90),
    ])
    genomes = ["NC_1.1", "NC_2.1", "NC_3.1"]
    removed, _ = SR.removal_sets([hits], SCCS, genomes)
    arm = SR.pairwise_calls([hits], SCCS, removed, genomes)
    assert arm["none"]["genomes_reached"] == 2
    assert arm["id50"]["genomes_reached"] == 1
    assert arm["found_e3"]["genomes_reached"] == 0
    assert arm["found_e3"]["by_construction"] is True


def test_best_per_query_scores_an_unreported_query_as_minus_infinity():
    """A query the search never reported on did not fire; dropping it would divide by the
    queries that happened to be scored."""
    scores = {"q1": {"a.1.1": 50.0, "b.2.2": 10.0}}
    out = SR.best_per_query(scores, ["q1", "q2"], gone=set())
    assert out["q1"] == ("a.1.1", 50.0)
    assert out["q2"][0] is None
    assert out["q2"][1] == float("-inf")


def test_best_per_query_respects_the_removal():
    scores = {"q1": {"a.1.1": 50.0, "b.2.2": 10.0}}
    out = SR.best_per_query(scores, ["q1"], gone={"a.1.1"})
    assert out["q1"] == ("b.2.2", 10.0)


def test_the_imported_thresholds_are_the_ones_cognate_fitted():
    """A threshold typed from memory is a threshold without provenance."""
    assert SR.IMPORTED["tdi"] == pytest.approx(94.85364532470705)
    assert SR.IMPORTED["aa"] == pytest.approx(7.596471786499023)
    assert "report_sprof_nofilt" in SR.IMPORTED_FROM
