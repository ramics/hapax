"""The ported 3Di profile builder: pinned by hash, and checked where it can be cheaply.

WHY A HASH. `experiments/token_profile.py` and `experiments/structure_alphabet.py` are
copies of modules in the sibling repository `ramics/cognate`, where they are measured
(`notes/deep_families.md` §10, PR 12) and where their own 16-test suite lives. A copy is
the only option -- hapax installs no part of cognate -- and an unpinned copy is the worst
of both: two repositories whose runs carry the same provenance and different code.

So the copies are pinned by content. An edit made on this side fails here with the reason,
which is the cross-repository version of CLAUDE.md's rule that a provenance change forces
a re-run: change it in cognate, re-run cognate's benchmark, copy it across, update the
hash. The three deliberate differences from the original are listed in the ported module's
own header and nowhere else, so they cannot drift silently either.

The behavioural tests below are not a re-run of cognate's suite. They are the two
properties this repository's own stage depends on and would be broken by a bad copy: that
the matrix survived the trip intact, and that the prior it builds is a statement about
geometry rather than about chemistry.
"""
from __future__ import annotations

import hashlib
import sys
from pathlib import Path

import numpy as np
import pytest

EXP = Path(__file__).resolve().parents[1] / "experiments"
sys.path.insert(0, str(EXP))

import structure_alphabet as SA  # noqa: E402
import token_profile as TP  # noqa: E402

#: sha256 of each copy, and the cognate commit it was taken from. Both fields, because the
#: hash says the file has not moved and the commit says what to diff it against.
COGNATE_COMMIT = "8fc2de06a7"
PINNED = {
    "token_profile.py":
        "11fbcc37950f9eb47df76f44c761c83562f8f02095fb771ed4b69b7e01181eac",
    "structure_alphabet.py":
        "6f75b083bf0ca2b81e4b1297c33e880bad64b12f960cc195d80ddee366986d64",
}


@pytest.mark.parametrize("name", sorted(PINNED))
def test_the_ported_copy_has_not_been_edited_here(name):
    got = hashlib.sha256((EXP / name).read_bytes()).hexdigest()
    assert got == PINNED[name], (
        f"experiments/{name} has changed and it is a copy of ramics/cognate at "
        f"{COGNATE_COMMIT}. Change it there, re-run cognate's deep-family benchmark "
        f"(its numbers are what justifies this stage), copy it across and update PINNED. "
        f"Editing it here gives two repositories the same provenance and different code."
    )


def test_the_ported_header_names_the_commit_and_its_three_differences():
    """The header is the only record of how the copy differs, so it has to carry one."""
    head = (EXP / "token_profile.py").read_text()[:3000]
    assert COGNATE_COMMIT in head
    assert "structure_alphabet" in head
    assert "_easel" in head, (
        "the header has to name the two pyhmmer helpers that moved, or the next copy "
        "will reintroduce the cognate import that made every profile fail to build")
    assert "shuffled_tokens" in head and "shuffle_control" in head, (
        "the header has to say that the token shuffle was deleted and where the null "
        "comes from instead, or a reader will add a second shuffle back"
    )


def test_the_matrix_survived_the_trip():
    """mat3di as a distribution, which is the check cognate uses on its own scale.

    The matrix is in bit/2 units, so the joint it is a log-odds of is recovered by
    inverting `s = 2 log2(q / p_i p_j)`. Against a real 3Di background that joint has to
    sum to about 1: a transcription error in any cell moves this, and a wrong scale moves
    it by a factor.
    """
    matrix = SA.substitution_matrix()
    assert len(matrix) == len(SA.ALPHABET) ** 2
    for a in SA.ALPHABET:
        for b in SA.ALPHABET:
            assert matrix[(a, b)] == matrix[(b, a)], f"{a}{b} is not symmetric"
    # A background measured on nothing but this test, so the number is the matrix's.
    background = np.full(len(TP.LETTERS), 1.0 / len(TP.LETTERS))
    _, mass = TP.target_frequencies(background)
    assert 0.5 < mass < 2.0, mass
    TP._check_scale()


def test_the_prior_is_about_geometry_not_chemistry():
    """A column of pure `I` puts its prior mass where mat3di says, not where BLOSUM would.

    This is the one property the whole stage rests on: cognate measured the emission prior
    to be 0.211 of the arm's 0.409, so a copy whose prior had reverted to an amino-acid
    one would still run, still produce a table, and quietly be the uncalibrated arm.
    """
    background = np.full(len(TP.LETTERS), 1.0 / len(TP.LETTERS))
    joint, _ = TP.target_frequencies(background)
    # One aligned row of one column is the minimal case the prior can be read from.
    emissions = TP.profile_emissions(
        ["I"], [0], background=background, joint=joint)
    row = emissions[0]
    top = sorted(zip(row, TP.LETTERS), reverse=True)[:4]
    letters = {letter for _, letter in top}
    assert "I" in letters
    assert letters & {"M", "T"}, (
        f"the prior put its mass on {sorted(letters)}; mat3di says `I` substitutes with "
        "M and T, and an amino-acid prior would say V and L"
    )
