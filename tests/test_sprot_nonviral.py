"""The de-contaminated comparator's filter, on synthetic entries with known answers.

WHY A SYNTHETIC CASE. CLAUDE.md: a new metric gets a case whose answer is known in
advance, because checking it against its own output on real data proves nothing. The real
release's counts (557,962 kept, 18,111 dropped of 576,073) are the RELEASE check and live
in `experiments/false_call_cut_run.sh`'s header; what is asserted here is the rule.
"""
from __future__ import annotations

import io
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))

import sprot_nonviral as sn  # noqa: E402

FASTA = """>sp|P1|KINASE_ECOLI Serine kinase OS=Escherichia coli
MKV
>sp|P2|CAPSID_TOBAC Capsid protein OS=Tobacco mosaic virus
MKA
>sp|P3|HOST_ECOLI Ubiquitin OS=Escherichia coli
MKB
>sp|P4|TAIL_PHAGE Tail protein OS=Escherichia phage T4
MKC
>sp|P5|POL_HEPB Polymerase OS=Hepadnaviridae sp.
MKD
>sp|P6|VP_VIROID Something OS=Potato spindle tuber viroid
MKE
"""


def _run(text, viral=False):
    out, vout = io.StringIO(), io.StringIO() if viral else None
    census = sn.filter_stream(io.StringIO(text), out, viral_out=vout)
    return out.getvalue(), (vout.getvalue() if viral else None), census


def test_the_four_words_each_remove_an_entry():
    """virus, phage, viridae and viroid - and the test fails if any one is dropped from the
    constant, which is the point of the constant being one."""
    kept, _, census = _run(FASTA)
    assert census == {**census, "kept": 2, "dropped_by_name": 4, "entries": 6}
    assert "KINASE_ECOLI" in kept and "HOST_ECOLI" in kept
    for name in ("CAPSID_TOBAC", "TAIL_PHAGE", "POL_HEPB", "VP_VIROID"):
        assert name not in kept


def test_the_match_is_over_the_organism_as_well_as_the_description():
    """`OS=Escherichia phage T4` is as disqualifying as the word 'Capsid', and a filter
    reading only the description would keep the tail protein."""
    kept, _, _ = _run(">sp|X|A Tail protein OS=Escherichia phage T4\nMK\n")
    assert kept == ""


def test_sequence_lines_follow_their_header_either_way():
    """A filter that drops a header and keeps its residues writes a FASTA whose sequences
    belong to the wrong entries, which searches cleanly."""
    kept, dropped, _ = _run(FASTA, viral=True)
    assert "MKA" not in kept and "MKA" in dropped
    assert "MKV" in kept and "MKV" not in dropped
    assert kept.count(">") == 2 and kept.count("MK") == 2


def test_the_dropped_half_is_written_because_it_is_the_control():
    """A control that was never written cannot fail, and this half IS the control
    comparator: results/region_contest/ reports the rule against it precisely to show the
    contest is capable of rejecting a genuine virus."""
    _, dropped, _ = _run(FASTA, viral=True)
    assert dropped.count(">") == 4


def test_the_census_states_the_bias_the_filter_does_not_remove():
    """A null is not a bias statement, and a number needs both. The name test leaves
    prophage genes annotated as bacterial in the index, which refuses some genuine
    prophage-borne calls - a bias AGAINST sensitivity, so it cannot inflate a specificity
    claim. The direction has to travel with the census, not live only in a docstring."""
    _, _, census = _run(FASTA)
    assert "NAME test" in census["the_filter_is"]
    assert "AGAINST" in census["what_it_does_not_remove"]
    assert "prophage" in census["what_it_does_not_remove"]


def test_a_truncated_release_raises_rather_than_building_a_small_index(tmp_path):
    """An index built from half a download searches cleanly and removes almost nothing,
    which reads downstream as the comparator having no opinion."""
    src = tmp_path / "sprot.fasta"
    src.write_text(FASTA)
    out = tmp_path / "out.fasta"
    import subprocess
    r = subprocess.run([sys.executable, "-I", "experiments/sprot_nonviral.py",
                        "--sprot", str(src), "--out", str(out)],
                       cwd=ROOT, capture_output=True, text=True)
    assert r.returncode != 0
    assert "NotASwissProtRelease" in r.stderr
    assert "557,962" in r.stderr, "the refusal has to name the release it expected"


def test_the_filter_has_one_implementation():
    """It was a heredoc in false_call_cut_run.sh and was about to become a second copy in
    prod_userdata.sh. The same shuffle shipped twice in two days that way."""
    for runner in ("experiments/false_call_cut_run.sh", "experiments/prod_userdata.sh"):
        text = (ROOT / runner).read_text()
        assert "sprot_nonviral.py" in text, f"{runner} should call the module"
        assert '"viridae"' not in text, f"{runner} carries its own copy of the word list"


@pytest.mark.parametrize("word", sn.VIRAL_WORDS)
def test_every_declared_word_is_load_bearing(word):
    """A word in the constant that removes nothing is a word nobody has checked."""
    kept, _, _ = _run(f">sp|X|A protein OS=Something {word} sp.\nMK\n")
    assert kept == "", f"{word!r} is in VIRAL_WORDS and removes nothing"
