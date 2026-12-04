"""The census arithmetic of the open-source benchmark, on cases with known answers.

WHAT THESE ARE FOR. Every number in `results/opensource_bench/` is a count over contigs
ASKED, and the defect that makes such a table wrong is silent: a query that produced no row
drops out of its own denominator and every rate reads high. `results/known_positive/`
published 0.707 instead of 0.097 that way. So the tests below hand the census a tool output
with a query missing, a query the tool invented, and a tool output that does not exist, and
assert what each does - rather than checking the census against its own output on real
data, which proves nothing.
"""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))

import opensource_bench as osb
import opensource_bench_report as osr


def test_band_boundaries_are_half_open():
    assert osb.band_of(0) == "0-500"
    assert osb.band_of(499) == "0-500"
    assert osb.band_of(500) == "500-1000"
    assert osb.band_of(1999) == "1500-2000"
    assert osb.band_of(2000) == "2000+"
    assert osb.band_of(17625) == "2000+"


def _result(calls, scored):
    return {"calls": set(calls), "scored": None if scored is None else set(scored),
            "score": {}}


def test_the_denominator_is_the_ask_not_the_response():
    """A tool that answers about two of four contigs has called two of FOUR, not of two."""
    arms = {"all": ["c1", "c2", "c3", "c4"]}
    lengths = {"c1": 300, "c2": 600, "c3": 2500, "c4": 2500}
    census = osr.census(_result(["c1", "c3"], ["c1", "c3"]), arms, lengths)["all"]
    assert census["asked"] == 4
    assert census["called"] == 2
    assert census["called_frac"] == pytest.approx(0.5)
    assert census["scored"] == 2
    assert census["unscored"] == 2


def test_a_call_on_a_contig_outside_the_arm_is_not_counted():
    """Subsets are read out of one whole-library run, so the other arms' calls are present.

    `pile_redefined` is a subset of the library, and the run that produced these calls was
    over the library. A census that counted every row in the tool's output would report the
    whole library's calls against the subset's denominator.
    """
    arms = {"pile": ["c1", "c2"]}
    lengths = {"c1": 2500, "c2": 2500, "c9": 2500}
    census = osr.census(_result(["c1", "c9"], ["c1", "c2", "c9"]), arms, lengths)["pile"]
    assert census["asked"] == 2
    assert census["called"] == 1


def test_bands_partition_the_arm():
    arms = {"all": ["a", "b", "c", "d", "e"]}
    lengths = {"a": 100, "b": 700, "c": 1200, "d": 1700, "e": 9000}
    bands = osr.census(_result(["a", "e"], None), arms, lengths)["all"]["bands"]
    assert sum(b["asked"] for b in bands.values()) == 5
    assert bands["0-500"] == {"asked": 1, "called": 1, "scored": None}
    assert bands["2000+"] == {"asked": 1, "called": 1, "scored": None}
    assert bands["500-1000"]["called"] == 0


def test_a_tool_that_reports_no_score_table_says_so_rather_than_zero():
    """VirSorter2 writes only the sequences above its cutoff, so `scored` is unknown.

    Unknown has to stay unknown: filling it with the number of calls would say the tool
    declined to score everything it did not call, and filling it with the ask would say it
    scored everything. Both are claims the output does not support.
    """
    arms = {"all": ["c1", "c2"]}
    census = osr.census(_result(["c1"], None), arms, {"c1": 2500, "c2": 2500})["all"]
    assert census["scored"] is None
    assert census["unscored"] is None
    assert census["called"] == 1


def test_a_missing_tool_output_raises_rather_than_reporting_nothing():
    """An empty table and a search that never ran look identical in a count."""
    with pytest.raises(osr.ToolOutputMissing):
        osr.parse_jaeger(Path("/nonexistent/jaeger/run"))
    with pytest.raises(osr.ToolOutputMissing):
        osr.parse_genomad(Path("/nonexistent/genomad/run"))
    with pytest.raises(osr.ToolOutputMissing):
        osr.parse_virsorter2(Path("/nonexistent/vs2/run"))


def test_virsorter2_and_genomad_suffixes_resolve_to_the_contig(tmp_path):
    """Both tools rename what they call, and the call belongs to the contig asked about."""
    (tmp_path / "final-viral-score.tsv").write_text(
        "seqname\tmax_score\n" "NODE_1||full\t0.9\n" "NODE_2||0_partial\t0.7\n")
    res = osr.parse_virsorter2(tmp_path)
    assert res["calls"] == {"NODE_1", "NODE_2"}

    agg = tmp_path / "x_aggregated_classification"
    agg.mkdir()
    (agg / "x_aggregated_classification.tsv").write_text(
        "seq_name\tchromosome_score\tplasmid_score\tvirus_score\n"
        "NODE_1\t0.1\t0.0\t0.9\nNODE_3\t0.9\t0.0\t0.1\n")
    summ = tmp_path / "x_summary"
    summ.mkdir()
    (summ / "x_virus_summary.tsv").write_text(
        "seq_name\tvirus_score\nNODE_1|provirus_1_2000\t0.9\n")
    res = osr.parse_genomad(tmp_path)
    assert res["calls"] == {"NODE_1"}
    assert res["scored"] == {"NODE_1", "NODE_3"}


def test_the_ladder_puts_one_sequence_on_its_control_rung(tmp_path):
    """Rate 0 is one sequence per genome, not five.

    Five copies of an unmutated genome are five copies of one answer, and weighting the
    control rung five-fold would make the rung the ladder is read against the least noisy
    thing in the table for a reason that is not measurement.
    """
    fa = tmp_path / "panel.fa"
    fa.write_text(">G1\n" + "ACGTACGTTGCA" * 40 + "\n>G2\n" + "TTACGGCATTGC" * 40 + "\n")
    out = osb.build_panel(tmp_path, fa, seed=1, seeds=5)
    assert out["genomes"] == 2
    # 2 genomes x (1 control + 5 rates x 5 seeds + 5 shuffled)
    assert out["sequences"] == 2 * (1 + 25 + 5)
    rows = [r for r in (tmp_path / "panel_rows.tsv").read_text().splitlines()[1:]]
    controls = [r for r in rows if "__r00__" in r]
    assert len(controls) == 2


def test_the_ladder_is_reproducible_across_processes(tmp_path):
    """A string seed is hashed by `random.seed`; `hash()` is salted per process.

    This is the test for a bug that would not show up in one session: the arms would
    rebuild identically all afternoon and differ tomorrow, and nothing in the manifest
    would say so.
    """
    fa = tmp_path / "panel.fa"
    fa.write_text(">G1\n" + "ACGTTGCAACGT" * 40 + "\n")
    first = osb.build_panel(tmp_path / "a", fa, seed=1, seeds=2)
    second = osb.build_panel(tmp_path / "b", fa, seed=1, seeds=2)
    assert first == second
    assert ((tmp_path / "a/panel_ladder.fa").read_text()
            == (tmp_path / "b/panel_ladder.fa").read_text())
