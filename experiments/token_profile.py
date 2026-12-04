"""COPIED FROM ramics/cognate AT 8fc2de06a7, `cognate/token_profile.py`. DO NOT EDIT HERE.

This is the 3Di-calibrated profile builder, measured in cognate `notes/deep_families.md`
§10 and cognate PR 12. It is a copy rather than a dependency because hapax installs no
part of cognate, and it is pinned by hash rather than by trust: `tests/test_token_profile.py`
asserts the sha256 of this file against a recorded constant, so an edit made here instead
of upstream fails the suite with the reason. Change it in cognate, re-run cognate's
benchmark, then copy it across and update the hash -- which is the same rule as a
provenance change forcing a re-run (CLAUDE.md), applied across the repository boundary.

Four changes from the original, and only these four: the alphabet and matrix import comes
from `experiments/structure_alphabet.py` rather than from `cognate.structure_tokens`; the
two `cognate.families` helpers `_easel` and `_name` come from there too, where they are
written out with the same pyhmmer pin; the `shuffle_protein` import goes with them; and
`shuffled_tokens()` is **deleted**, because
hapax's null is a dinucleotide shuffle of the CONTIGS through
`experiments/shuffle_control.py` -- a token-space shuffle here would be a second shuffle in
a repository whose rule is that there is one, and it would skip the ORF caller and the
translator, which are the steps worth controlling.

Original docstring follows.

==========================================================================

Original module docstring
-------------------------
A profile HMM that is calibrated for a structural alphabet, not for amino acids.

Why this module exists
----------------------
``notes/deep_families.md`` §9 ran Foldseek 3Di through ``pyhmmer`` unchanged -- the
alphabet is twenty of the same single letters, so it digitises into easel's amino-acid
alphabet and ``hmmbuild``/``hmmsearch`` run on it with no modification -- and measured
0.293 recall at a matched false-positive rate of 1e-3 in the 0-10% identity band, against
0.052 for the same engine on amino acids and **0.634 for Foldseek's own pairwise aligner**
(``cognate-3di-family-recognition``). A profile that loses to a pairwise search by 2.2x,
in an alphabet where the pairwise search wins, says the profile is the part that is
broken: §9's own open item 3a is that *the gap between* ``tdi_hmm`` *and* ``foldseek``
*is where a structural profile would live*.

Three things in that arm are amino-acid statements applied to 3Di letters, and each is a
candidate for the gap. This module replaces all three and lets each be switched off
independently, so the run can say which one mattered rather than only that something did:

1. **The null model.** A bit score is a log-odds against a background, and HMMER's is the
   amino-acid background (``A`` 7.9%, ``C`` 1.5%, ...). 3Di's letter frequencies are not
   those: ``D``, ``V``, ``P`` and ``L`` carry most of the mass, so a profile scoring a
   ``V``-rich target against an amino-acid null is comparing it to a distribution no 3Di
   string is drawn from. :func:`token_background` measures the background from the token
   corpus instead, and it goes into both the model's insert states and the search's null.
2. **The emission prior.** HMMER regularises sparse columns towards a Dirichlet mixture
   **fitted to amino-acid alignments** -- the chemistry of which residues substitute for
   which. 3Di substitution is a statement about which local backbone geometries
   substitute for each other, which is mat3di, which the repository already pins
   (:data:`cognate.structure_tokens.MAT3DI_ROWS`). :func:`target_frequencies` turns
   mat3di back into the joint distribution it is a log-odds of, and
   :func:`profile_emissions` uses that for substitution-matrix pseudocounts in the
   PSI-BLAST sense: a column holding only ``I`` gets weight on ``M`` and ``T``, which
   mat3di says are the geometries ``I`` substitutes with, rather than on amino-acid
   neighbours of isoleucine, which is what the incumbent arm does.
3. **The alignment the profile is built from.** §9's arm aligns token strings with FAMSA,
   whose scoring is also amino-acid. :func:`star_alignment` aligns them with mat3di
   through parasail instead, anchored on the training set's medoid, and the resulting
   reference columns become the model's match states exactly (``architecture="hand"``
   with an RF line), so the profile's coordinate system is one training domain's
   positions rather than whatever a progressive aligner produced.

What this is *not*: it is not Foldseek, and it does not use coordinates. Everything here
runs on token strings, which is the only form a wastewater contig can be put in
(``cognate-hapax-coverage-measured``) -- the library side as much as the query side, so a
family whose members have no solved structure is still usable. That is a deliberate
restriction and it is why the honest comparison for this module is
``foldseek``-the-aligner on the same splits, reported beside it rather than left out.

Calibration, and the filter cascade
-----------------------------------
Overwriting a built model's emissions leaves its E-value parameters describing the model
that was built, not the one being searched, and this module has no way to recalibrate
them: pyhmmer exposes no equivalent of ``hmmsim``. Two consequences, both handled rather
than noted.

**No headline is read off an E-value.** Every comparison is at a bit-score threshold that
equalises the *measured* false-positive rate on a pool of known non-homologues
(:func:`cognate.token_search.threshold_at_fpr`), which needs no calibration at all. The
nominal-E numbers are reported beside it because §4 and §9 quote them, with the stale
calibration stated.

**The filter cascade is measured, not assumed.** HMMER's MSV/Viterbi/Forward filters
threshold on P-values from exactly those parameters, so a miscalibrated model could lose
hits in the filters with nothing saying so. :func:`search_profile` takes ``filters``, and
the benchmark runs a development slice both ways: with the cascade on (HMMER's defaults,
which is what §4 and §9 ran, and what the headline uses so that the harness check
reproduces them) and with it off, every target scored by full Forward. If the two differ
for this arm, the filters are costing it hits and the headline moves to the slower
setting. Running them on for the incumbents and off for the new arm would be the version
of this that flatters the new arm, and is not an available choice
(``cognate-serve-the-baseline``).
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from structure_alphabet import ALPHABET, TokenError, substitution_matrix as mat3di

#: easel's amino-acid alphabet order, which is also the column order of
#: :data:`cognate.structure_tokens.MAT3DI_ROWS` for its first twenty letters. A profile's
#: emission vector is indexed in this order, so the two have to be the same order or the
#: emissions are a permutation of themselves -- which scores, and is wrong.
LETTERS = "ACDEFGHIKLMNPQRSTVWY"

#: mat3di is written in bit/2 units (``structure_tokens.MAT3DI_ROWS``), i.e.
#: ``s = 2 * log2(q / (p_i p_j))``.
MAT3DI_SCALE = 2.0

#: Pre-registered gap costs for the token alignment, in mat3di's own half-bit units.
#: These are Foldseek's own defaults for its 3Di alignment rather than a value tuned on
#: this benchmark: a per-run optimum is not a method (``cognate-wide-mixture-unfitted``).
#: ``scripts/scop_profile_benchmark.py --gap-sweep`` reads the sensitivity to them on a
#: development slice, and the headline is always at these values.
GAP_OPEN = 10
GAP_EXTEND = 1

#: Pseudocount weight in the PSI-BLAST sense: the number of prior counts the
#: substitution-matrix term is worth, against ``n_effective - 1`` observed ones. 10 is
#: PSI-BLAST's published default and is pre-registered here for the same reason as the
#: gap costs.
PSEUDOCOUNT_WEIGHT = 10.0


def _parasail():
    try:
        import parasail
    except ImportError as exc:  # pragma: no cover - environment
        raise TokenError(
            "parasail is required for mat3di-scored token alignment: pip install "
            "parasail==1.3.4"
        ) from exc
    return parasail


def token_background(tokens: dict[str, str] | list[str]) -> np.ndarray:
    """Measured 3Di letter frequencies over a token corpus, in :data:`LETTERS` order.

    The one number in a bit score that is not about the model. ``X`` is Foldseek's
    unassigned state (chain termini, residues whose neighbourhood it could not describe)
    and is excluded from the background for the same reason an amino-acid background
    excludes it: it is a statement that the alphabet did not apply, not a letter the
    alphabet emits. It is left in the token strings, where easel treats it as a degenerate
    residue, which is what the incumbent arm does too -- changing both at once would make
    the arms differ in two ways.

    Raises rather than falling back on an empty corpus: a background of zeros produces
    infinite bit scores, and the fallback is the bug (``hapax/CLAUDE.md``).
    """
    strings = list(tokens.values()) if isinstance(tokens, dict) else list(tokens)
    counts = np.zeros(len(LETTERS), dtype=float)
    index = {c: i for i, c in enumerate(LETTERS)}
    for s in strings:
        for ch in s.upper():
            i = index.get(ch)
            if i is not None:
                counts[i] += 1.0
    total = counts.sum()
    if total <= 0:
        raise TokenError(
            f"token background over {len(strings)} strings counted no letter of "
            f"{LETTERS!r}: this is not a 3Di corpus"
        )
    if (counts == 0).any():
        missing = "".join(c for c, n in zip(LETTERS, counts) if n == 0)
        raise TokenError(
            f"token background has zero count for {missing!r}; a zero-probability "
            "background makes a bit score infinite. Use a corpus that covers the "
            "alphabet."
        )
    return counts / total


def target_frequencies(background: np.ndarray) -> tuple[np.ndarray, float]:
    """The joint substitution distribution mat3di is a log-odds of, plus its residual.

    mat3di ships as integer half-bits, ``s_ij = 2 log2(q_ij / (p_i p_j))``, so
    ``q_ij = p_i p_j 2^(s_ij / 2)`` recovers the joint target frequencies that generated
    it -- *if* ``p`` is the background Foldseek fitted it against. Foldseek does not
    distribute that vector, and this module has a background it measured itself
    (:func:`token_background`), so the reconstruction is done against the measured one and
    the sum of the result is reported.

    That sum is the diagnostic, and it is the reason this returns it rather than hiding
    it: ``sum(q) == 1`` exactly only when the background and the matrix agree, and how
    far it sits from 1 is how much the matrix is being asked to describe a corpus other
    than its own. It is renormalised to 1 afterwards -- a joint distribution has to sum
    to one to be used as a conditional -- but a run that does not record the
    pre-normalisation mass has thrown away the only cheap check that mat3di applies to
    its token corpus at all.
    """
    p = np.asarray(background, dtype=float)
    if p.shape != (len(LETTERS),):
        raise TokenError(f"background has shape {p.shape}, expected ({len(LETTERS)},)")
    table = mat3di()
    s = np.array(
        [[table[(a, b)] for b in LETTERS] for a in LETTERS], dtype=float
    )
    if not np.allclose(s, s.T):
        raise TokenError("mat3di is not symmetric; it cannot be a log-odds of a joint")
    q = np.outer(p, p) * np.power(2.0, s / MAT3DI_SCALE)
    mass = float(q.sum())
    return q / mass, mass


def henikoff_weights(rows: list[str]) -> np.ndarray:
    """Position-based sequence weights (Henikoff & Henikoff 1994).

    A superfamily's training set is not a sample of independent sequences -- two
    near-identical members would otherwise count twice and pull the profile towards
    whatever they share. HMMER applies its own weighting when it builds from an MSA;
    these emissions are computed outside that, so they need their own, and the
    position-based scheme is the one HMMER itself defaults to (``--wpb``).

    Weight of sequence *k* is the mean over its occupied columns of ``1 / (r_c * n_ic)``
    where ``r_c`` is the number of distinct letters in column *c* and ``n_ic`` the count
    of that sequence's letter in it; normalised to sum to the number of sequences.
    """
    if not rows:
        raise TokenError("no rows to weight")
    width = len(rows[0])
    if any(len(r) != width for r in rows):
        raise TokenError("rows are not an alignment: unequal widths")
    weights = np.zeros(len(rows), dtype=float)
    seen = np.zeros(len(rows), dtype=float)
    for c in range(width):
        column = [r[c] for r in rows]
        counts: dict[str, int] = {}
        for ch in column:
            if ch not in "-.":
                counts[ch] = counts.get(ch, 0) + 1
        distinct = len(counts)
        if distinct < 1:
            continue
        for k, ch in enumerate(column):
            if ch in "-.":
                continue
            weights[k] += 1.0 / (distinct * counts[ch])
            seen[k] += 1.0
    with np.errstate(invalid="ignore", divide="ignore"):
        weights = np.where(seen > 0, weights / np.maximum(seen, 1.0), 0.0)
    total = weights.sum()
    if total <= 0:
        raise TokenError("all sequence weights are zero")
    return weights * (len(rows) / total)


def profile_emissions(
    rows: list[str],
    columns: list[int],
    *,
    background: np.ndarray,
    joint: np.ndarray,
    pseudocount_weight: float = PSEUDOCOUNT_WEIGHT,
) -> np.ndarray:
    """Match-state emissions with substitution-matrix pseudocounts, one row per column.

    The PSI-BLAST construction, with mat3di in place of BLOSUM. For a column with
    weighted observed frequencies ``f``, the pseudocount term is

        ``g_i = sum_j f_j * q_ij / p_j``

    -- the probability of seeing geometry *i* given that the column's members show the
    geometries they do, under mat3di's own joint ``q``. The returned emission is
    ``(alpha f + beta g) / (alpha + beta)`` with ``alpha = n_effective - 1`` and ``beta``
    the pseudocount weight, so a column with one effective sequence is entirely prior and
    a deep column is almost entirely counts.

    Why this is the ingredient worth replacing: at 0-10% identity a superfamily's columns
    hold a handful of letters each, which is the regime where the answer *is* the prior.
    An amino-acid Dirichlet mixture asked what geometry substitutes for ``I`` answers with
    the chemistry of isoleucine, which is not a statement about backbones.
    """
    p = np.asarray(background, dtype=float)
    q = np.asarray(joint, dtype=float)
    weights = henikoff_weights(rows)
    index = {c: i for i, c in enumerate(LETTERS)}
    out = np.zeros((len(columns), len(LETTERS)), dtype=float)
    conditional = q / p[None, :]  # q_ij / p_j
    for k, c in enumerate(columns):
        f = np.zeros(len(LETTERS), dtype=float)
        n_eff = 0.0
        for w, row in zip(weights, rows):
            i = index.get(row[c])
            if i is None:
                continue
            f[i] += w
            n_eff += w
        if n_eff <= 0:
            out[k] = p
            continue
        f = f / n_eff
        g = conditional @ f
        g = g / g.sum()
        alpha = max(n_eff - 1.0, 0.0)
        beta = pseudocount_weight
        out[k] = (alpha * f + beta * g) / (alpha + beta)
        out[k] /= out[k].sum()
    return out


@dataclass(frozen=True)
class TokenAlignment:
    """A reference-anchored MSA of token strings, with the reference's columns marked."""

    names: list[str]
    rows: list[str]
    reference: str
    #: Indices into every row that are the reference's own residues, in order. These
    #: become the model's match states, one per reference position.
    match_columns: list[int]

    @property
    def reference_mask(self) -> str:
        mask = ["."] * len(self.rows[0])
        for c in self.match_columns:
            mask[c] = "x"
        return "".join(mask)


def _mat3di_matrix():
    """mat3di as a parasail matrix over :data:`ALPHABET`, integer half-bits unchanged.

    Not rescaled. ``cognate.pocket.column_similarity`` rescales mat3di into a 0-1
    similarity because a softmax needs a bounded range; an alignment score does not, and
    rescaling would change the ratio between a match and a gap, which is the only thing
    an affine-gap alignment is sensitive to.
    """
    parasail = _parasail()
    table = mat3di()
    matrix = parasail.matrix_create(ALPHABET, 0, 0)
    for i, a in enumerate(ALPHABET):
        for j, b in enumerate(ALPHABET):
            matrix.set_value(i, j, int(table[(a, b)]))
    return matrix


def pairwise_token_score(a: str, b: str) -> float:
    """Local mat3di alignment score of two token strings, for choosing a medoid."""
    parasail = _parasail()
    matrix = _mat3di_matrix()
    return float(
        parasail.sw_scan_16(a, b, GAP_OPEN, GAP_EXTEND, matrix).score
    )


def star_alignment(tokens: dict[str, str], *, reference: str | None = None) -> TokenAlignment:
    """Align token strings to a reference with mat3di, keeping insert columns.

    A star alignment, not a progressive one, and deliberately: the profile's match states
    are one real domain's positions, so the model has a coordinate system that can be
    named and checked (which reference domain, which position), and the alignment of each
    member is a pairwise mat3di alignment rather than the output of a tree whose internal
    nodes are amino-acid consensus sequences.

    Local alignment (Smith-Waterman) for each member, because a superfamily's members
    share a core and not their termini; a member's unaligned flanks contribute nothing to
    the column it has no residue in, which is the correct statement and is what a global
    alignment would get wrong by forcing them opposite something.

    Insertions relative to the reference are kept as their own columns, marked ``.`` in
    :attr:`TokenAlignment.reference_mask`, so HMMER estimates insert transitions from the
    gaps that are actually there. Dropping them -- the cheaper implementation -- would
    hand the builder an alignment with no insertions in it and a model that cannot expect
    any.

    ``reference`` defaults to the medoid: the member with the highest total local score
    against the others, resolved by name on a tie so two sessions get the same model
    (invariant 3).
    """
    if len(tokens) < 2:
        raise TokenError(
            f"{len(tokens)} token string(s): a profile over one sequence is a pairwise "
            "search wearing a hat"
        )
    parasail = _parasail()
    matrix = _mat3di_matrix()
    names = sorted(tokens)
    if reference is None:
        totals = {
            n: sum(
                float(parasail.sw_scan_16(tokens[n], tokens[m], GAP_OPEN, GAP_EXTEND,
                                          matrix).score)
                for m in names if m != n
            )
            for n in names
        }
        reference = max(names, key=lambda n: (totals[n], [-ord(c) for c in n]))
    if reference not in tokens:
        raise TokenError(f"reference {reference!r} is not one of the token strings")

    ref = tokens[reference]
    # Per member: what it puts opposite each reference position, and what it inserts
    # between reference positions i-1 and i (``inserts[i]``, with ``inserts[len(ref)]``
    # the C-terminal tail -- which is dropped, see below).
    opposite: dict[str, list[str]] = {}
    inserts: dict[str, dict[int, str]] = {}
    for name in names:
        if name == reference:
            opposite[name] = list(ref)
            inserts[name] = {}
            continue
        result = parasail.sw_trace_scan_16(
            tokens[name], ref, GAP_OPEN, GAP_EXTEND, matrix
        )
        # parasail's traceback: ``query`` is the first argument's aligned string,
        # ``ref`` the second's. The second argument is the reference here, so walking
        # the pair left to right advances a reference position whenever ``ref`` is not a
        # gap. ``end_ref`` is the last reference index the local alignment reached, so
        # the walk starts at ``end_ref - (aligned reference length) + 1``.
        q_aln = result.traceback.query
        r_aln = result.traceback.ref
        ref_consumed = sum(1 for c in r_aln if c != "-")
        pos = int(result.end_ref) - ref_consumed + 1
        row = ["-"] * len(ref)
        ins: dict[int, str] = {}
        for qc, rc in zip(q_aln, r_aln):
            if rc == "-":
                if qc != "-":
                    ins[pos] = ins.get(pos, "") + qc
                continue
            if 0 <= pos < len(ref):
                row[pos] = qc
            pos += 1
        opposite[name] = row
        inserts[name] = ins

    widths = {
        i: max((len(inserts[n].get(i, "")) for n in names), default=0)
        for i in range(len(ref) + 1)
    }
    rows, match_columns = [], []
    for name in names:
        out: list[str] = []
        for i in range(len(ref)):
            pad = widths[i]
            if pad:
                text = inserts[name].get(i, "")
                out.append(text + "." * (pad - len(text)))
            out.append(opposite[name][i])
        rows.append("".join(out))
    # Column indices of the reference's own residues, recomputed from the widths rather
    # than tracked inside the loop so the two cannot drift apart.
    cursor = 0
    for i in range(len(ref)):
        cursor += widths[i]
        match_columns.append(cursor)
        cursor += 1
    return TokenAlignment(
        names=names, rows=rows, reference=reference, match_columns=match_columns
    )


def build_token_profile(
    tokens: dict[str, str],
    name: str,
    *,
    background: np.ndarray,
    joint: np.ndarray,
    msa: TokenAlignment | None = None,
    pseudocount_weight: float = PSEUDOCOUNT_WEIGHT,
    calibrated_emissions: bool = True,
    threads: int = 1,
):
    """A profile HMM over 3Di tokens, with 3Di emissions and a 3Di null.

    ``calibrated_emissions=False`` leaves HMMER's amino-acid Dirichlet mixture in place
    and changes only the alignment and the background: that is the ablation that says
    whether the emissions or the alignment carried whatever the headline arm gains, and
    it exists because an arm that changes three things at once cannot be read
    (``cognate-control-must-be-able-to-fail``).

    Returns ``(hmm, alignment)``. The alignment is returned rather than discarded because
    the reference domain's identity is part of the model's provenance: a match state is a
    position in that domain.
    """
    from structure_alphabet import _easel

    pyhmmer = _easel()
    alignment = msa if msa is not None else star_alignment(tokens)
    abc = pyhmmer.easel.Alphabet.amino()
    text = pyhmmer.easel.TextMSA(
        name=name.encode(),
        sequences=[
            pyhmmer.easel.TextSequence(name=n.encode(), sequence=r)
            for n, r in zip(alignment.names, alignment.rows)
        ],
    )
    text.reference = alignment.reference_mask
    digital = text.digitize(abc)

    bg = pyhmmer.plan7.Background(abc)
    p = np.asarray(background, dtype=float)
    for i, v in enumerate(p):
        bg.residue_frequencies[i] = float(v)

    builder = pyhmmer.plan7.Builder(abc, architecture="hand")
    hmm, _, _ = builder.build_msa(digital, bg)
    if hmm.M != len(alignment.match_columns):
        raise TokenError(
            f"{name}: hand architecture gave {hmm.M} match states for "
            f"{len(alignment.match_columns)} reference columns -- the RF line and the "
            "column map disagree, so the emissions would be written to the wrong states"
        )
    if calibrated_emissions:
        emissions = profile_emissions(
            alignment.rows,
            alignment.match_columns,
            background=background,
            joint=joint,
            pseudocount_weight=pseudocount_weight,
        )
        for k in range(hmm.M):
            for i in range(len(LETTERS)):
                hmm.match_emissions[k + 1, i] = float(emissions[k, i])
        # Insert states emit the background. HMMER's own default is the background too,
        # but it is the *amino-acid* one, and an insert scoring against the wrong null is
        # a per-residue bias on exactly the members that have insertions.
        for k in range(hmm.M + 1):
            for i in range(len(LETTERS)):
                hmm.insert_emissions[k, i] = float(p[i])
        hmm.renormalize()
    hmm.name = name.encode()
    return hmm, alignment, bg


def search_profile(hmm, bg, targets, *, threads: int = 4, filters: bool = True):
    """``{target: (bits, evalue)}`` for one profile against one target block.

    ``bg`` is the null the bit scores are log-odds against, and passing it is the point:
    ``pyhmmer.hmmsearch`` forwards unknown keywords to the pipeline it builds, so a
    measured 3Di background reaches the search the same way it reached the model. On the
    first split of seed 1 the same profile puts its three positives at ranks 1, 2 and 10
    of 1,495 targets against the 3Di null and at 117, 135 and 303 against the amino-acid
    one, which is the size of the thing this argument controls.

    ``filters=False`` sets ``F1=F2=F3=1`` and turns the bias filter off, so every target
    gets a full Forward score. That is the arm that answers whether HMMER's filter
    cascade -- which thresholds on E-value parameters describing the model as it was
    *built*, not as this module rewrites it -- costs this arm any hits. It is ~20x slower
    (95 s against 7.5 s for one phmmer arm on one split), so it is measured on a
    development slice and the headline runs with HMMER's defaults, which is also what
    ``notes/deep_families.md`` §4 and §9 ran with. Both are reported.
    """
    from structure_alphabet import _easel, _name

    pyhmmer = _easel()
    opts: dict[str, object] = {"E": 1000.0, "background": bg}
    if not filters:
        opts |= {"F1": 1.0, "F2": 1.0, "F3": 1.0, "bias_filter": False}
    out: dict[str, tuple[float, float]] = {}
    for hits in pyhmmer.hmmsearch(
        [hmm], targets, cpus=threads, parallel="targets", **opts
    ):
        for hit in hits:
            out[_name(hit.name)] = (float(hit.score), float(hit.evalue))
    return out


def relative_entropy(emissions: np.ndarray, background: np.ndarray) -> float:
    """Mean per-column information of a profile, in bits, against its own background.

    The cheap diagnostic that says whether a calibration change did anything to the model
    rather than only to the score. A profile regularised towards the wrong prior is
    *more* confident than it should be about letters the alphabet rarely emits, so this
    number moving is the mechanism; it is reported beside every arm.
    """
    e = np.asarray(emissions, dtype=float)
    p = np.asarray(background, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        terms = np.where(e > 0, e * (np.log2(e) - np.log2(p)[None, :]), 0.0)
    return float(terms.sum(axis=1).mean())


def _check_scale() -> None:
    """mat3di's reconstruction is only a joint if the scale is right; assert the sign.

    A sanity condition rather than a test: with the correct half-bit scale, the diagonal
    of the reconstructed joint has to dominate its own row (a geometry substitutes with
    itself more often than with anything else). Wrong by a factor of two and it still
    looks plausible, which is why the benchmark asserts it on the corpus it runs on.
    """
    p = np.full(len(LETTERS), 1.0 / len(LETTERS))
    q, _ = target_frequencies(p)
    if not all(q[i, i] >= q[i].max() - 1e-12 for i in range(len(LETTERS))):
        raise TokenError("reconstructed mat3di joint is not diagonally dominant")


__all__ = [
    "GAP_EXTEND",
    "GAP_OPEN",
    "LETTERS",
    "PSEUDOCOUNT_WEIGHT",
    "TokenAlignment",
    "build_token_profile",
    "henikoff_weights",
    "pairwise_token_score",
    "profile_emissions",
    "relative_entropy",
    "search_profile",
    "shuffled_tokens",
    "star_alignment",
    "target_frequencies",
    "token_background",
]
