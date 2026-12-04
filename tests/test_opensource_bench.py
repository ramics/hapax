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


def test_virsorter2_reads_its_refusal_census_from_the_feature_table(tmp_path):
    """Half the arm never reaches the classifier, and that is a refusal, not a negative."""
    (tmp_path / "final-viral-score.tsv").write_text(
        "seqname\tmax_score\n" "NODE_1||full\t0.9\n")
    assert osr.parse_virsorter2(tmp_path)["scored"] is None
    (tmp_path / "iter-0").mkdir()
    (tmp_path / "iter-0/all.pdg.gff.ftr").write_text(
        "seqname\tcontig_size\n" "NODE_1||rbs:common\t2500\n"
        "NODE_1||rbs:common\t2500\n" "NODE_2||rbs:common\t1800\n")
    res = osr.parse_virsorter2(tmp_path)
    assert res["scored"] == {"NODE_1", "NODE_2"}
    assert res["calls"] == {"NODE_1"}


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


def test_the_known_positive_denominator_is_the_withheld_contigs():
    """A tool that mentions one of the two contigs has read one of TWO.

    The known positive is the arm where a tool is SUPPOSED to fire, so the defect runs the
    other way from the pile's: a census taken over the tool's own output would divide one
    call by one mention and report a perfect score for a tool that saw half the genome.
    """
    kp = {"candidate_withheld": 3990, "leak_already_referenced": 6383}
    res = _result(["candidate_withheld"], ["candidate_withheld"])
    c = osr.census(res, {"holdout": sorted(kp)}, kp)["holdout"]
    assert (c["asked"], c["called"], c["scored"]) == (2, 1, 1)
    assert c["called_frac"] == pytest.approx(0.5)


def _bench(tmp_path):
    """The smallest tree the timings collector will read: one artefact per tool."""
    (tmp_path / "jaeger_all_default/default").mkdir(parents=True)
    (tmp_path / "jaeger_all_default/default/all_jaeger.log").write_text(
        "[jaeger] CPU time(s) : 3.79\n[jaeger] wall time(s) : 4.99\n"
        "[jaeger] CPU time(s) : 36.36\n[jaeger] wall time(s) : 33.38\n")
    # `set -x` echoes the echo itself, so each TIMING line appears twice in a real log.
    (tmp_path / "genomad_mini.log").write_text(
        "+ echo 'TIMING gn_all_mini 1049s'\nTIMING gn_all_mini 1049s\n")
    (tmp_path / "vs2_runs.log").write_text(
        "+ echo 'TIMING vs2_panel 1043s FAILED'\nTIMING vs2_panel 1043s FAILED\n")
    (tmp_path / "ec2").mkdir()
    (tmp_path / "ec2/timings.jsonl").write_text(
        '{"arm": "all", "seconds": 864, "status": "ok"}\n')
    for name in ("protein_tier", "protein_tier_heldout"):
        (tmp_path / name).mkdir()
        (tmp_path / name / "protein_tier_s1.json").write_text(
            '{"arms": {"all": {"seconds": 265.0}}}')
    return tmp_path


def _timings(bench, out, *extra):
    import subprocess
    return subprocess.run(
        [sys.executable, str(ROOT / "experiments/opensource_bench_timings.py"),
         "--bench", str(bench), "--out", str(out), *extra],
        capture_output=True, text=True)


def test_a_traced_runner_log_is_not_counted_twice(tmp_path):
    """`set -x` prints the `echo TIMING ...` command before running it.

    A grep for TIMING reads every arm twice and the second copy carries the same seconds,
    so nothing in the table looks wrong - there are just twice as many rows as runs.
    """
    bench = _bench(tmp_path / "b")
    res = _timings(bench, tmp_path / "out")
    assert res.returncode == 0, res.stderr
    rows = (tmp_path / "out/timings.tsv").read_text().splitlines()[1:]
    arms = [r.split("\t")[1] for r in rows]
    assert arms.count("gn_all_mini") == 1
    assert arms.count("vs2_panel") == 1
    assert [r for r in rows if "vs2_panel" in r][0].split("\t")[3] == "FAILED"


def test_a_timing_note_must_name_an_arm_that_ran(tmp_path):
    """`FAILED` in a runner log does not distinguish a crash from an operator's kill.

    The note that says which it was is hand-written - it is the one thing in the benchmark
    no log records - so it is checked against the arms that exist, because a note whose
    label is a typo would silently annotate nothing and leave the row reading as an
    unexplained tool failure.
    """
    bench = _bench(tmp_path / "b")
    bad = _timings(bench, tmp_path / "o1", "--note", "no_such_arm=whatever")
    assert bad.returncode != 0
    assert "no_such_arm" in bad.stdout + bad.stderr
    good = _timings(bench, tmp_path / "o2", "--note", "vs2_panel=killed by the operator")
    assert good.returncode == 0, good.stderr
    assert "killed by the operator" in (tmp_path / "o2/timings.tsv").read_text()


def test_agreement_is_read_against_independence_not_against_zero():
    """Two tools that each call a lot of an arm share contigs by arithmetic.

    Constructed so the raw intersection looks like agreement and is not: each tool calls
    half of a four-contig arm and they share one, which is exactly what independence gives.
    A ratio of 1.0 is the answer; the intersection of 1 is not.
    """
    arms = {"pile_redefined": ["c1", "c2", "c3", "c4"]}
    report = {"real": {
        "a": {"call_ids": ["c1", "c2"], "census": {"pile_redefined": {}}},
        "b": {"call_ids": ["c2", "c3"], "census": {"pile_redefined": {}}},
        "elsewhere": {"call_ids": ["c9"], "census": {"ge1500": {}}}}}
    rows = osr.agreement(report, arms, "pile_redefined")
    assert len(rows) == 1, "a run that never searched the arm must not be paired"
    assert rows[0]["both"] == 1
    assert rows[0]["expected_if_independent"] == pytest.approx(1.0)
    assert rows[0]["ratio"] == pytest.approx(1.0)
    assert rows[0]["jaccard"] == pytest.approx(1 / 3, abs=1e-4)
