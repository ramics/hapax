"""The second ported module: pinned by hash, and checked on cases with known answers.

WHY A HASH, and it is the same reason as `tests/test_token_profile.py`'s. `experiments/
profile_arms.py` is a copy of two functions in `ramics/cognate`, where they are measured
and where their own suite lives, and an unpinned copy is the worst of both: two
repositories whose runs carry the same provenance and different code.

The behavioural tests are not a re-run of cognate's suite. They are the properties
`structure_range` depends on, each on an input whose answer is known before the function
is called (CLAUDE.md, and cognate's rule that a new metric gets a synthetic case):

* `threshold_at_fpr` decides every operating point in that experiment, and the case that
  matters is the one cognate's docstring is about -- a pool where the arm never fired as
  often as the asked-for rate, which must come back `resolvable=False` with the achieved
  rate left to the caller rather than silently reporting the rate it was asked for.
* `build_aa_profile` is the BASELINE arm. A baseline that quietly fails to build reads as
  a zero, which is the shape of result this repository has had to withdraw twice
  (`structure_sort`'s own "all profiles failed to build" refusal, and the shuffle bug).
"""
from __future__ import annotations

import hashlib
import sys
from pathlib import Path

import numpy as np
import pytest

EXP = Path(__file__).resolve().parents[1] / "experiments"
sys.path.insert(0, str(EXP))

import profile_arms as PA  # noqa: E402

#: sha256 of the copy, and the cognate commit it was taken from. Both fields, because the
#: hash says the file has not moved and the commit says what to diff it against.
COGNATE_COMMIT = "630d8519b8"
PINNED = {
    "profile_arms.py":
        "ffce583da5bbe7e71fb855be3ffe6acd7952273d9315d7301e6ea2a9515d6fed",
}


@pytest.mark.parametrize("name", sorted(PINNED))
def test_the_ported_copy_has_not_been_edited_here(name):
    got = hashlib.sha256((EXP / name).read_bytes()).hexdigest()
    assert got == PINNED[name], (
        f"experiments/{name} has changed and it is a copy of ramics/cognate at "
        f"{COGNATE_COMMIT}. Change it there, re-run cognate's deep-family benchmark, "
        f"copy it across and update PINNED."
    )


def test_the_ported_header_names_the_commit_and_what_was_left_behind():
    head = (EXP / "profile_arms.py").read_text()[:3000]
    assert COGNATE_COMMIT in head
    assert "prior=None" in head, (
        "the header has to say the prior ablation was not carried and why, or the next "
        "copy reintroduces a call path that segfaults hmmsearch")


def test_the_threshold_is_the_kth_highest_negative():
    """A pool of 1,000 scores 0..999: at fpr=1e-2 the threshold is the 10th highest."""
    scores = np.arange(1000, dtype=float)
    value, resolvable = PA.threshold_at_fpr(scores, 0.01)
    assert resolvable
    assert value == 990.0


def test_an_unresolvable_rate_says_so_rather_than_pretending():
    """Three scored negatives in a pool of 3 cannot express a rate of 1e-3.

    The caller has to know, because the arm is then being given MORE latitude than the
    matched rate and a comparison it still loses it loses conservatively.
    """
    value, resolvable = PA.threshold_at_fpr(np.array([5.0, 3.0, 1.0]), 0.001)
    assert not resolvable
    assert value == float("inf")


def test_unreported_negatives_count_in_the_denominator():
    """-inf is a negative the search did not fire on, not a negative to drop.

    Two pools with the same five reported scores and different numbers of silent targets
    must give different thresholds, or the arm that reports fewer targets gets a stricter
    threshold for the same nominal rate.
    """
    reported = [100.0, 90.0, 80.0, 70.0, 60.0]
    small = np.array(reported + [-np.inf] * 5)
    large = np.array(reported + [-np.inf] * 95)
    assert PA.threshold_at_fpr(small, 0.1)[0] == 100.0
    assert PA.threshold_at_fpr(large, 0.1)[1] is False


def test_the_baseline_builds_and_scores_its_own_members():
    """A profile over three near-identical sequences scores a fourth one loudly.

    The point is not the number; it is that the baseline arm builds at all. A build
    failure here reads downstream as "the amino-acid profile placed nothing", which is a
    statement about this module masquerading as a result about the queries.
    """
    base = ("MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKA"
            "LPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRLSPLHSVYVDQWDWERV")
    members = {
        "m1": base,
        "m2": base.replace("MKTAYIAKQ", "MKTAWIAKQ"),
        "m3": base.replace("GDGTQDNLS", "GDGSQDNLS"),
    }
    hmm, background = PA.build_aa_profile(members, "synthetic", threads=1)
    assert hmm.M > 50

    import structure_alphabet as SA
    pyhmmer = SA._easel()
    alphabet = pyhmmer.easel.Alphabet.amino()
    block = pyhmmer.easel.DigitalSequenceBlock(alphabet)
    block.append(pyhmmer.easel.TextSequence(
        name=b"query", sequence=base.replace("VQVKVKA", "VQVKIKA")).digitize(alphabet))
    best = 0.0
    for hits in pyhmmer.hmmsearch([hmm], block, cpus=1, E=1000.0,
                                  background=background):
        for hit in hits:
            best = max(best, float(hit.score))
    assert best > 50.0


def test_one_sequence_is_a_refusal_not_a_profile():
    with pytest.raises(ValueError, match="phmmer wearing a hat"):
        PA.build_aa_profile({"only": "MKTAYIAKQRQISFVKSHFSRQ"}, "lonely")
