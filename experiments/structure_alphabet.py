"""The 3Di alphabet and its substitution matrix, in one place.

COPIED FROM ramics/cognate AT 8fc2de06a7, the alphabet, matrix and error class of
`cognate/structure_tokens.py`, with nothing else from that module: the Foldseek and
ProstT5 plumbing around it is hapax's own (`reach_structure.py` already has it, pinned
differently, because the two repositories hold different ProstT5 weight formats).

Pinned by hash in `tests/test_token_profile.py` for the same reason the profile builder is:
a matrix edited on one side of the repository boundary and not the other gives two runs
the same provenance and different numbers.
"""

ALPHABET = "ACDEFGHIKLMNPQRSTVWYX"

#: ``data/mat3di.out`` at Foldseek ``427df8a``, in bit/2 units. Rows and columns follow
#: :data:`ALPHABET`. Written out rather than parsed from the binary so the matrix is in
#: git (invariant 3) -- two sessions must score the same pair identically.
MAT3DI_ROWS = """
A   6  -3   1   2   3  -2  -2  -7  -3  -3 -10  -5  -1   1  -4  -7  -5  -6   0  -2   0
C  -3   6  -2  -8  -5  -4  -4 -12 -13   1 -14   0   0   1  -1   0  -8   1  -7  -9   0
D   1  -2   4  -3   0   1   1  -3  -5  -4  -5  -2   1  -1  -1  -4  -2  -3  -2  -2   0
E   2  -8  -3   9  -2  -7  -4 -12 -10  -7 -17  -8  -6  -3  -8 -10 -10 -13  -6  -3   0
F   3  -5   0  -2   7  -3  -3  -5   1  -3  -9  -5  -2   2  -5  -8  -3  -7   4  -4   0
G  -2  -4   1  -7  -3   6   3   0  -7  -7  -1  -2  -2  -4   3  -3   4  -6  -4  -2   0
H  -2  -4   1  -4  -3   3   6  -4  -7  -6  -6   0  -1  -3   1  -3  -1  -5  -5   3   0
I  -7 -12  -3 -12  -5   0  -4   8  -5 -11   7  -7  -6  -6  -3  -9   6 -12  -5  -8   0
K  -3 -13  -5 -10   1  -7  -7  -5   9 -11  -8 -12  -6  -5  -9 -14  -5 -15   5  -8   0
L  -3   1  -4  -7  -3  -7  -6 -11 -11   6 -16  -3  -2   2  -4  -4  -9   0  -8  -9   0
M -10 -14  -5 -17  -9  -1  -6   7  -8 -16  10  -9  -9 -10  -5 -10   3 -16  -6  -9   0
N  -5   0  -2  -8  -5  -2   0  -7 -12  -3  -9   7   0  -2   2   3  -4   0  -8  -5   0
P  -1   0   1  -6  -2  -2  -1  -6  -6  -2  -9   0   4   0   0  -2  -4   0  -4  -5   0
Q   1   1  -1  -3   2  -4  -3  -6  -5   2 -10  -2   0   5  -2  -4  -5  -1  -2  -5   0
R  -4  -1  -1  -8  -5   3   1  -3  -9  -4  -5   2   0  -2   6   2   0  -1  -6  -3   0
S  -7   0  -4 -10  -8  -3  -3  -9 -14  -4 -10   3  -2  -4   2   6  -6   0 -11  -9   0
T  -5  -8  -2 -10  -3   4  -1   6  -5  -9   3  -4  -4  -5   0  -6   8  -9  -5  -5   0
V  -6   1  -3 -13  -7  -6  -5 -12 -15   0 -16   0   0  -1  -1   0  -9   3 -10 -11   0
W   0  -7  -2  -6   4  -4  -5  -5   5  -8  -6  -8  -4  -2  -6 -11  -5 -10   8  -6   0
Y  -2  -9  -2  -3  -4  -2   3  -8  -8  -9  -9  -5  -5  -5  -3  -9  -5 -11  -6   9   0
X   0   0   0   0   0   0   0   0   0   0   0   0   0   0   0   0   0   0   0   0   0
"""

#: mat3di runs about -17 to +10 against BLOSUM62's -4 to +11, so the rescaling bounds in
#: :func:`cognate.pocket.column_similarity` differ per matrix. They are recorded here
#: beside the matrix they belong to rather than guessed at the call site; a linear map
#: changes no ordering, which is all a pointing arm consumes, but it does change where
#: the softmax temperature bites.
SCORE_FLOOR = -17.0
SCORE_CEILING = 10.0


class TokenError(RuntimeError):
    """The structural tokens could not be produced the way this module requires."""


def substitution_matrix() -> dict[tuple[str, str], float]:
    """mat3di as a lookup, keyed by pairs of 3Di letters."""
    table: dict[tuple[str, str], float] = {}
    for line in MAT3DI_ROWS.strip().splitlines():
        fields = line.split()
        row, values = fields[0], [float(v) for v in fields[1:]]
        if len(values) != len(ALPHABET):
            raise TokenError(
                f"mat3di row {row!r} has {len(values)} values, expected {len(ALPHABET)}"
            )
        for column, value in zip(ALPHABET, values):
            table[(row, column)] = value
    return table

#: The pyhmmer this module's engine is pinned to, mirroring cognate's own pin: two runs of
#: the same profile against the same query must give the same bit score, and the operating
#: point this stage imports was fitted on this engine. `requirements.txt` says `>=0.12.3`,
#: so the pin is asserted at the call rather than assumed from the install.
PYHMMER_PIN = "0.12.3"


def _name(obj) -> str:
    """pyhmmer returns names as ``str`` in 0.12 and ``bytes`` earlier. Tolerate both."""
    return obj.decode() if isinstance(obj, bytes) else str(obj)


def _easel():
    """Import pyhmmer and assert the pin. An unpinned engine raises.

    This is the fourth difference from the cognate original: there, these two helpers live
    in `cognate.families`. They are here rather than in the copied profile builder so the
    builder stays a copy of one file, with its import line as the only change.
    """
    import pyhmmer

    if pyhmmer.__version__ != PYHMMER_PIN:
        raise TokenError(
            f"pyhmmer {pyhmmer.__version__} is installed but this module is pinned to "
            f"{PYHMMER_PIN}. The bit threshold this stage imports was fitted on that "
            "engine, so a different one makes the operating point unreadable."
        )
    return pyhmmer
