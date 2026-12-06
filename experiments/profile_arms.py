"""COPIED FROM ramics/cognate AT 630d8519b8. DO NOT EDIT HERE.

Two functions `structure_range` needs and this repository does not have, lifted from the
sibling repository where they are measured rather than retyped here from memory, which is
how the same shuffle bug shipped twice in two days (CLAUDE.md). Pinned by hash:
`tests/test_profile_arms.py` asserts the sha256 of this file, so an edit made on this side
fails the suite with the reason. Change it in cognate, re-run cognate's benchmark, copy it
across, update the hash.

* :func:`threshold_at_fpr` -- `cognate/token_search.py`, verbatim including its docstring.
  It is the only honest way to put two alphabets at one operating point: a nominal
  E-value is a statement in HMMER's amino-acid calibration, so at equal nominal E two
  alphabets are at different stringencies and a recall difference between them is partly a
  threshold difference. cognate measured a 3Di arm firing on 11.5-14.2% of known
  non-homologues at E<1e-3 where the amino-acid profile fired on 0.0016% of them.

* :func:`build_aa_profile` -- `cognate/families.py`'s `profile_from_sequences`, reduced to
  the one call path `structure_range`'s amino-acid arm uses (unaligned input, FAMSA, the
  default amino-acid prior). This is cognate's `aa_hmm` arm, the baseline the 3Di arm is
  4.6x below 10% identity, and it has to be the same object here or the ratio is a
  comparison of two different baselines. The `prior=None` ablation is NOT carried: it
  segfaults `hmmsearch` through zero-probability emissions (`cognate-3di-run-traps`) and
  nothing in this experiment asks the question it answers.

The two refusals in `build_aa_profile` are kept exactly as cognate wrote them: a profile
over one sequence is phmmer wearing a hat, and reporting it as a family model would be a
lie about where the signal came from.
"""
from __future__ import annotations

import numpy as np


def threshold_at_fpr(negative_scores, fpr: float) -> tuple[float, bool]:
    """The bit score a method needs so that it fires on ``fpr`` of known non-homologues.

    The comparison this benchmark needs between two alphabets. A nominal E-value is a
    statement in HMMER's own amino-acid calibration, so at equal nominal E two alphabets
    are not at equal stringency and a recall difference between them is partly a
    threshold difference (``hapax/CLAUDE.md``: every number ships with its operating
    point). A rank of the out-of-fold negative pool is denominated in this run's own
    false positives instead, and the negatives carry no information about the positives,
    so choosing the threshold on them does not leak.

    The threshold is the *k*-th highest negative score for ``k = round(fpr * n)``, which
    is an equal-false-positive-count comparison stated as a rate. A negative the search
    never reported is a negative the method did not fire on, so it counts in ``n`` as a
    score of ``-inf`` rather than being dropped: dividing by the negatives that happened
    to get a score would hand the arm that reports fewer targets a *stricter* threshold
    for the same nominal rate, which is a denominator difference dressed as a sensitivity
    difference (``cognate-assay-partner-denominator``).

    Returns ``(threshold, resolvable)``. ``resolvable`` is False when the pool holds fewer
    than ``k`` scored negatives at all -- the arm cannot be made that permissive, because
    it never fired that many times -- in which case the threshold is its lowest reported
    score and the caller must report the *achieved* rate, which is below the one asked
    for. That case is not a failure; it means the arm is being given more latitude than
    the matched rate, so a comparison it still loses it loses conservatively.
    """
    scores = np.asarray(negative_scores, dtype=float)
    if scores.size == 0 or fpr <= 0:
        return float("inf"), False
    k = int(round(fpr * scores.size))
    if k < 1:
        return float("inf"), False
    finite = np.sort(scores[np.isfinite(scores)])[::-1]
    if finite.size == 0:
        return float("inf"), False
    if finite.size < k:
        return float(finite[-1]), False
    return float(finite[k - 1]), True


def build_aa_profile(sequences: dict[str, str], name: str, *, threads: int = 4):
    """Build an amino-acid profile from unaligned sequences: FAMSA, then hmmbuild.

    This is the "new family out of an MSA" arm. It is a different object from a Pfam
    model in one way that has to be reported wherever it is used: a Pfam seed is curated
    over the whole family's known diversity, while this alignment is over whatever
    sequences were handed in, so its reach is bounded by the diversity of its input.
    """
    from structure_alphabet import _easel

    pyhmmer = _easel()
    from pyfamsa import Aligner, Sequence

    alphabet = pyhmmer.easel.Alphabet.amino()
    clean = {
        k: v.upper().replace("*", "").replace("-", "").replace(".", "")
        for k, v in sequences.items()
    }
    clean = {k: v for k, v in clean.items() if v}
    if len(clean) < 2:
        raise ValueError(
            f"{name}: {len(clean)} sequence(s) -- a profile over one sequence is phmmer "
            "wearing a hat, and reporting it as a family model would be a lie about "
            "where the signal came from."
        )
    aligner = Aligner(threads=threads)
    msa = aligner.align([Sequence(k.encode(), v.encode()) for k, v in clean.items()])
    rows = [(s.id.decode(), s.sequence.decode()) for s in msa]
    text = pyhmmer.easel.TextMSA(
        name=name.encode(),
        sequences=[
            pyhmmer.easel.TextSequence(name=k.encode(), sequence=v) for k, v in rows
        ],
    )
    builder = pyhmmer.plan7.Builder(alphabet)
    background = pyhmmer.plan7.Background(alphabet)
    hmm, _, _ = builder.build_msa(text.digitize(alphabet), background)
    hmm.name = name.encode()
    return hmm, background


__all__ = ["threshold_at_fpr", "build_aa_profile"]
