"""The witness search as a STAGE: it runs, or the run refuses. It never quietly skips.

WHY THIS FILE EXISTS. `results/false_call_cut/` measured arm B at 1.56% -> 0.45% and
`experiments/viral_calls.py` applies it, but a rule the pipeline does not feed is a rule
that does not run - and the shape of that failure in this repo is well documented: an
`if not db.exists(): continue` defined a whole production pile against one index while the
stage reported success, and a lazy cross-repo import wrote a clean "0 placed" from a silent
null. So every way the witness can fail to happen is asserted here to be loud: a refusal
before any search, or an exception, or a census entry a reader cannot mistake for "the rule
ran and removed nothing".

THE SEARCH ITSELF IS NOT RUN HERE. DIAMOND and a comparator index are not staged on every
machine. What is asserted is everything around the subprocess call, with synthetic inputs
whose answers are known in advance.
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))

import classify_contigs as cc  # noqa: E402


def _evidence(index="viral", subject="YP_1", bits=100.0):
    return {("c1", index): {"contig": "c1", "index": index, "subject": subject,
                            "bitscore": bits}}


def _faa(tmp_path, accessions):
    p = tmp_path / "viral.faa"
    p.write_text("".join(f">{a} some protein\nMKV\n" for a in accessions))
    return p


# ------------------------------------------------------------ 1. nothing to witness
def test_no_implicated_subject_is_a_census_entry_not_an_exception():
    """A run whose viral index produced no call has nothing for the witness to do. That is
    legitimate and is said rather than inferred from an empty result."""
    sc, census = cc.subject_witness_search(
        {}, viral_indexes={"viral"}, witness_fastas={}, witness_db=Path("x"),
        diamond_bin=Path("diamond"), work=Path("/tmp"), threads=1,
        operating_bitscore=50.0)
    assert sc == {}
    assert "nothing to search" in census["state"]


def test_a_hit_below_the_operating_point_implicates_nothing():
    """The witness reads the same floor as the call. A subject named by a row that was
    never a call is not a subject this rule has an opinion about."""
    _, census = cc.subject_witness_search(
        _evidence(bits=10.0), viral_indexes={"viral"}, witness_fastas={},
        witness_db=Path("x"), diamond_bin=Path("diamond"), work=Path("/tmp"), threads=1,
        operating_bitscore=50.0)
    assert census["subjects_implicated"] == {}


def test_a_cellular_index_row_does_not_implicate_a_subject():
    """Only viral indexes name subjects worth witnessing; a cellular row is the rival, not
    the subject."""
    _, census = cc.subject_witness_search(
        _evidence(index="sprot_nonviral"), viral_indexes={"viral"}, witness_fastas={},
        witness_db=Path("x"), diamond_bin=Path("diamond"), work=Path("/tmp"), threads=1,
        operating_bitscore=50.0)
    assert census["subjects_implicated"] == {}


# ------------------------------------------------------------ 2. the loud failure
def test_the_wrong_fasta_for_an_index_raises_rather_than_searching_nothing(tmp_path):
    """THE defect this guards. An empty query set searches cleanly, writes an empty hit
    table, and makes the rule keep every call - so the run reports the pre-witness rate
    under the post-witness label."""
    with pytest.raises(cc.WitnessSearchFailed) as exc:
        cc.subject_witness_search(
            _evidence(subject="YP_1"), viral_indexes={"viral"},
            witness_fastas={"viral": _faa(tmp_path, ["SOMETHING_ELSE"])},
            witness_db=tmp_path / "db.dmnd", diamond_bin=Path("diamond"),
            work=tmp_path, threads=1, operating_bitscore=50.0)
    assert "not the one it was built from" in str(exc.value)
    assert "read as the witness finding nothing" in str(exc.value)


def test_the_subjects_come_from_the_index_s_own_records(tmp_path, monkeypatch):
    """The sequence the rule reasons about is the record DIAMOND scored, not a re-fetch of
    the accession, which can have been revised since the index was built."""
    calls = {}

    def fake_run(cmd, **kw):
        calls["cmd"] = cmd
        Path(cmd[cmd.index("--out") + 1]).write_text("")
        return subprocess.CompletedProcess(cmd, 0)

    monkeypatch.setattr(cc.subprocess, "run", fake_run)
    sc, census = cc.subject_witness_search(
        _evidence(subject="YP_1"), viral_indexes={"viral"},
        witness_fastas={"viral": _faa(tmp_path, ["YP_1", "YP_2"])},
        witness_db=tmp_path / "db.dmnd", diamond_bin=Path("diamond"),
        work=tmp_path, threads=1, operating_bitscore=50.0)
    assert census["per_index"]["viral"]["found_in_the_index"] == 1
    assert census["subjects_searched"] == 1
    assert census["state"] == "the witness search ran"
    assert sc == {}
    # blastp, not blastx: the query is protein now.
    assert calls["cmd"][1] == "blastp"
    query = Path(calls["cmd"][calls["cmd"].index("--query") + 1]).read_text()
    assert ">YP_1" in query and "YP_2" not in query


def test_a_search_that_wrote_no_file_raises(tmp_path, monkeypatch):
    monkeypatch.setattr(cc.subprocess, "run",
                        lambda cmd, **kw: subprocess.CompletedProcess(cmd, 0))
    with pytest.raises(cc.WitnessSearchFailed) as exc:
        cc.subject_witness_search(
            _evidence(subject="YP_1"), viral_indexes={"viral"},
            witness_fastas={"viral": _faa(tmp_path, ["YP_1"])},
            witness_db=tmp_path / "db.dmnd", diamond_bin=Path("diamond"),
            work=tmp_path, threads=1, operating_bitscore=50.0)
    assert "was not written" in str(exc.value)


# ------------------------------------------------------------ 3. the preflight refusals
def _preflight(extra):
    """Run the stage's preflight only, and return its output and exit status.

    THE EXIT STATUS IS NOT THE EVIDENCE HERE, and saying so is the point. On a machine
    with none of the pipeline's indexes staged the preflight refuses for eight reasons
    anyway, so `returncode != 0` would pass with this whole change reverted - a control
    that cannot fail. What these tests assert is the presence or ABSENCE of the witness's
    own refusal lines, which does move with the change: the `--no-subject-witness` case
    below is the negative control for exactly that.
    """
    cmd = [sys.executable, "-I", "experiments/classify_contigs.py", "--preflight", *extra]
    return subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)


def test_a_viral_index_with_no_fasta_refuses_before_any_search():
    """The cheap answer has to arrive before the expensive part: by the point of use, hours
    of DIAMOND have run and the run is about to report the wrong rate."""
    r = _preflight(["--dmnd", "data/prot/viral.dmnd"])
    assert r.returncode != 0
    out = r.stdout + r.stderr
    assert "no --viral-index-fasta viral=PATH was given" in out
    assert "--no-subject-witness" in out, "the refusal has to say what the way out is"


def test_turning_the_rule_off_is_allowed_and_is_recorded_as_off():
    """A legitimate configuration said out loud. The refusal above must not be reachable
    only by passing an index that does not exist on this machine, so this asserts the
    OTHER branch: with the witness off, the missing FASTA is not what stops the run."""
    r = _preflight(["--dmnd", "data/prot/viral.dmnd", "--no-subject-witness"])
    out = r.stdout + r.stderr
    assert "--viral-index-fasta" not in out
    assert "virus-against-virus" not in out
    assert "subject witness" not in out


def test_a_viral_comparator_for_the_witness_is_refused():
    """The test would be virus-against-virus on exactly the material it must not reject,
    which on the ladder costs 58 points of r20 RNA retention."""
    r = _preflight(["--dmnd", "data/prot/viral.dmnd",
                    "--viral-index-fasta", "viral=data/prot/viral.faa",
                    "--witness-db", "data/prot/viral.dmnd"])
    out = r.stdout + r.stderr
    assert r.returncode != 0
    assert "virus-against-virus" in out


def test_the_default_is_on():
    """A rule that has to be asked for is a rule a production run forgets. The default is
    the measured configuration, and turning it off takes a flag whose help text says what
    the rate reverts to."""
    import argparse
    src = (ROOT / "experiments/classify_contigs.py").read_text()
    assert '"--no-subject-witness", action="store_true"' in src
    assert '"--subject-witness", action="store_true"' not in src
    assert "results/region_contest/'s 1.56%" in src
    del argparse


# ------------------------------------------------------------ 4. no runner skips it quietly
#: The runners that INVOKE the stage, not the ones that merely name the file: the EC2
#: template lists it in a payload check and drives it through prod_run.sh.
RUNNERS = sorted(p for p in (ROOT / "experiments").glob("*.sh")
                 if "-I experiments/classify_contigs.py" in p.read_text())


def test_there_is_at_least_one_runner_to_check():
    """An empty glob and a clean sweep look identical, which is this repo's standing rule."""
    assert RUNNERS, "no shell runner invokes classify_contigs.py, so this file checks nothing"


@pytest.mark.parametrize("runner", RUNNERS, ids=[p.name for p in RUNNERS])
def test_every_runner_states_what_it_does_about_the_witness(runner):
    """Either it feeds the rule or it says it is off. The one thing a committed recipe must
    not do is leave it to the default and have the refusal surface as a mystery to whoever
    runs it next - or worse, be edited into passing by someone who does not know what the
    flag costs."""
    text = runner.read_text()
    off = "--no-subject-witness" in text
    on = "--viral-index-fasta" in text and "--witness-db" in text
    assert off or on, (
        f"{runner.name} invokes classify_contigs.py and says nothing about the subject "
        f"witness. The stage refuses to start without its inputs, so this recipe no longer "
        f"runs: pass --viral-index-fasta and --witness-db, or pass --no-subject-witness and "
        f"say in a comment why this recipe runs without the rule.")
    if off and not on:
        assert "PREDATES ARM B" in text or "results/false_call_cut/" in text, (
            f"{runner.name} turns the rule off without saying why. A flag that silently "
            f"reverts the false-call rate from 0.45% to 1.56% needs its reason beside it.")


@pytest.mark.parametrize("runner", RUNNERS, ids=[p.name for p in RUNNERS])
def test_no_runner_hides_a_flag_behind_a_comment_on_a_continued_line(runner):
    """A real bug from writing this change, which `bash -n` does not catch. A `#` comment
    between two backslash-continued lines is joined into the command, and the comment eats
    every argument after it - so the flag it was explaining never reaches the program and
    the command still parses and still runs."""
    lines = runner.read_text().split("\n")
    for i, line in enumerate(lines[:-1]):
        if line.rstrip().endswith("\\"):
            nxt = lines[i + 1].lstrip()
            assert not nxt.startswith("#"), (
                f"{runner.name}:{i + 2} is a comment inside a line continuation. It is "
                f"joined into the command and swallows every argument after it.")
