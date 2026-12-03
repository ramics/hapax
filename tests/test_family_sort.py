"""The family sort, and the two controls that have to be able to fail.

WHAT THESE TESTS ARE. Not a check that the script runs. Each one is a way this
measurement could read as a result and be an artefact, and the three that matter most are
the ones a synthetic fixture can decide where real data cannot:

  * A call on noise. The shuffled arm goes through the identical path, ORF caller
    included, and a family call on it is a false call. The last time this repository
    shipped a shuffle that could quietly return its input, 304 of 304 of a null's
    significant hits came from exactly those sequences, and the published claim was
    withdrawn. So the null here is asserted at zero rather than inspected.
  * A viral claim on something that is not a virus. Pfam is overwhelmingly a cellular
    resource, so a bacterial gene carrying a helicase domain is a CORRECT call, and a
    control built on "did it get any family" would therefore be a control that cannot
    fail. The quantity that can be false is the claim the page makes - that the thing
    looks like part of a virus particle - so that is what the non-viral arm is scored on,
    and the fixture carries a non-viral gene that really does belong to a family.
  * A rate whose denominator is the response rather than the ask. Queries that hit
    nothing are absent from a search's output, so a call table built by grouping that
    output has its silent genes missing from every denominator. Measured on this exact
    material in the sibling repository, that read a false-call rate of 0.707 where the
    answer was 0.097, and coverage over the genes that answered rather than the genes
    that were asked -- both in the flattering direction at once. So one test does nothing
    but count rows against genes.

THE FIXTURE IS SYNTHETIC AND KNOWN IN ADVANCE, which is the repository's rule for a new
metric: checking a measurement against its own output on real data proves nothing. Two
toy families are built here from seeds this file writes, so membership is a fact of the
fixture and not of a database, and nothing in these tests needs Pfam, a network or a
staged index.
"""
from __future__ import annotations

import json
import random
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))

pytest.importorskip("pyhmmer")
pytest.importorskip("pyrodigal")

import family_sort  # noqa: E402

#: One codon per residue. A fixture protein has to arrive as nucleotide, because the
#: stage takes contigs and calls its own ORFs: handing it proteins would skip the step
#: that decides what a protein is, which is precisely the step the shuffled control is
#: there to put under test.
CODON = {"A": "GCT", "C": "TGT", "D": "GAT", "E": "GAA", "F": "TTT", "G": "GGT",
         "H": "CAT", "I": "ATT", "K": "AAA", "L": "CTT", "M": "ATG", "N": "AAT",
         "P": "CCT", "Q": "CAA", "R": "CGT", "S": "TCT", "T": "ACT", "V": "GTT",
         "W": "TGG", "Y": "TAT"}

AA = "ACDEFGHIKLMNPQRSTVWY"


def _gc_rich(n: int, rng: random.Random) -> str:
    """Random nucleotide at 78% GC, which is what makes the shuffled arm non-vacuous.

    A control that produced no genes could not have fired, and a test that read that as a
    pass would be the defect this file is mostly about. The gene caller needs a reading
    frame without a stop codon for 60 codons, and all three stops are AT-rich, so a short
    AT-neutral fixture shuffles into sequence with no callable gene in it. A GC-rich
    filler contig yields genes on BOTH arms -- the dinucleotide shuffle preserves
    composition, so this is the one property of the fixture that survives it -- which is
    the only way the null can be asserted at zero rather than inspected.
    """
    return "".join(rng.choices("ACGT", weights=[11, 39, 39, 11], k=n))


def longest_per_contig(doc: dict) -> dict:
    """One row per contig: the longest gene on it.

    The fixture's designed contigs carry one gene each and the filler carries several, so
    a plain dict comprehension over the rows would silently keep whichever came last.
    """
    out: dict = {}
    for r in doc["orfs"]:
        cur = out.get(r["contig"])
        if cur is None or (r["aa_len"] or 0) > (cur["aa_len"] or 0):
            out[r["contig"]] = r
    return out

#: Long enough that a 90-residue gene clears the stage's amino-acid floor, and written
#: out rather than generated so that the fixture is the same on every machine.
COAT_SEED = (
    "MKVLAWQDTRGPFYNSIHECLKMADEGTVRWQPLNYFSAHIDKCEMTVRGQPWLNYFSAIHDKCEMTVAGRQPWLNYFSAI"
    "HDKCEMTVAGRQPWLNYFSAIHDKCEMTVAG")
HELI_SEED = (
    "MTRDWNFYACGIVPQSLKHEMTDAVRNGWQYFCPLSIKHEATDMVRNGWQYFCPLSIKHEATDMVRNGWQYFCPLSIKHEA"
    "TDMVRNGWQYFCPLSIKHEATDMVRNG")


def _variant(seq: str, n: int, rng: random.Random) -> str:
    """`n` point substitutions, so every variant is the same length as the seed.

    Same length on purpose: the family model is built from these without an aligner, and
    a sequence set of one length is already an alignment. It keeps a second third-party
    dependency out of the test, and the fixture's diversity stays a number this file set.
    """
    out = list(seq)
    for _ in range(n):
        i = rng.randrange(len(out))
        out[i] = rng.choice(AA)
    return "".join(out)


def _nt(protein: str) -> str:
    """Reverse-translate, with a start and a stop, plus flanks the gene caller needs."""
    body = "".join(CODON[a] for a in protein)
    return "ACGTTCAGGATCAACGTAAC" + "ATG" + body + "TAA" + "GTTACGTTGATCCTGAACGT"


def _hmm(name: str, accession: str, description: str, members: list[str], ga: float):
    import pyhmmer

    alphabet = pyhmmer.easel.Alphabet.amino()
    msa = pyhmmer.easel.TextMSA(
        name=name.encode(),
        sequences=[pyhmmer.easel.TextSequence(name=f"m{i}".encode(), sequence=s)
                   for i, s in enumerate(members)])
    hmm, _, _ = pyhmmer.plan7.Builder(alphabet).build_msa(
        msa.digitize(alphabet), pyhmmer.plan7.Background(alphabet))
    hmm.name = name.encode()
    hmm.accession = accession.encode()
    hmm.description = description.encode()
    # A BUILT MODEL CARRIES NO GATHERING CUTOFF, and the stage reports one of its two
    # operating points at the curators'. Set here, explicitly, at a value this fixture
    # chose: without it `bit_cutoffs="gathering"` has nothing to apply and the gathering
    # column would silently become a second E-value column, which would make the test
    # that the two points differ unable to fail.
    hmm.cutoffs.gathering = (ga, ga)
    return hmm


@pytest.fixture(scope="module")
def fixture(tmp_path_factory) -> dict:
    """A whole run of the stage over material whose answers this file fixed in advance."""
    rng = random.Random(11)
    d = tmp_path_factory.mktemp("family_sort")

    coat = [_variant(COAT_SEED, 10, rng) for _ in range(14)]
    heli = [_variant(HELI_SEED, 10, rng) for _ in range(14)]
    atlas = d / "toy_atlas.hmm"
    with atlas.open("wb") as fh:
        # The viral family's name carries the word the role vocabulary reads, which is
        # what makes the non-viral arm scoreable: a call in this family is a claim about
        # a virus particle and a call in the other one is not.
        _hmm("Toy_coat", "TOY00001", "Toy virus coat protein family", coat, 30.0).write(fh)
        _hmm("Toy_heli", "TOY00002", "Toy helicase family", heli, 30.0).write(fh)

    # Queries. Every one is a fact of this fixture:
    #  - two coat members at different distances from the seed, so one is near and one is
    #    far and both should still be placed;
    #  - a chimaera carrying half of each family, which is what makes the graded column
    #    testable: a single call would report one family and lose the other;
    #  - a pair of identical-but-for-noise orphans belonging to neither family, which no
    #    reference can place and which must therefore find each other;
    #  - one lone orphan, which must stay unplaced and ungrouped.
    near = _variant(COAT_SEED, 12, rng)
    far = _variant(COAT_SEED, 40, rng)
    chim = _variant(COAT_SEED, 14, rng)[:55] + _variant(HELI_SEED, 14, rng)[55:]
    orphan_seed = "".join(rng.choice(AA) for _ in range(95))
    orphan_a = _variant(orphan_seed, 6, rng)
    orphan_b = _variant(orphan_seed, 6, rng)
    lone = "".join(rng.choice(AA) for _ in range(95))
    contigs = {"ctg_near": near, "ctg_far": far, "ctg_chimaera": chim,
               "ctg_orphan_a": orphan_a, "ctg_orphan_b": orphan_b, "ctg_lone": lone}
    fasta = d / "contigs.fa"
    body = "".join(f">{k}\n{_nt(v)}\n" for k, v in contigs.items())
    # The filler, whose only job is to give the shuffled arm something to call genes on.
    # See `_gc_rich`: without it the null has no genes, cannot fire, and asserting zero
    # on it would be asserting that the fixture is short.
    body += ">ctg_filler\n" + _gc_rich(3000, random.Random(29)) + "\n"
    fasta.write_text(body)

    # The non-viral arm: a real member of the helicase family. It SHOULD get a family,
    # and it must not get a viral role. A control arm carrying only noise would pass this
    # test without measuring it.
    nonviral = d / "nonviral.fa"
    nonviral.write_text(">ecoli_like\n" + _nt(_variant(HELI_SEED, 12, rng)) + "\n")

    # The pairwise reference: one published relative of the near coat sequence, with a
    # defline in the shape the role vocabulary reads, and one unrelated protein so the
    # reference is not a single sequence that every query must hit.
    ref = d / "viral_proteins.faa"
    ref.write_text(
        ">TOY_1.1 Toy coat protein [Toyvirus bergense]\n"
        + _variant(COAT_SEED, 6, rng) + "\n"
        ">TOY_2.1 hypothetical protein [Toyvirus bergense]\n"
        + "".join(rng.choice(AA) for _ in range(120)) + "\n")

    out = d / "family_sort_s1.json"
    table = d / "family_calls_s1.tsv"
    proc = subprocess.run(
        [sys.executable, "-I", str(ROOT / "experiments/family_sort.py"),
         "--contigs", str(fasta), "--pfam", str(atlas),
         "--viral-proteins", str(ref), "--nonviral", str(nonviral),
         "--min-aa", "60", "--threads", "1", "--seed", "1",
         "--work", str(d / "work"), "--out", str(out), "--table", str(table)],
        cwd=ROOT, capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr[-4000:]
    return {"doc": json.loads(out.read_text()), "table": table, "dir": d,
            "atlas": atlas, "ref": ref, "contigs": fasta, "stdout": proc.stdout}


# --------------------------------------------------------------- it places what it should


def test_a_family_member_is_placed_in_its_family(fixture):
    """The positive. Without it every control below passes on a stage that calls nothing."""
    rows = longest_per_contig(fixture["doc"])
    for name in ("ctg_near", "ctg_far"):
        r = rows[name]
        assert r["family"] == "Toy_coat", (name, r["family"])
        assert r["placed"] and r["resemblance_family"] == "pfam:Toy_coat"
        assert r["evidence"] in ("profile", "both")


def test_the_named_arm_reaches_some_genes_and_not_others(fixture):
    """Both arms run on every gene, and the row says which one fired.

    WHAT THIS FIXTURE CANNOT SHOW, written down rather than engineered around. The
    measured case for the profile arm is that it places 83.5% of the genes pairwise
    misses -- and that happens because a real protein family has a conserved core held by
    selection while the rest drifts, so a model of the family reads something where a
    comparison against one member of it does not. A fixture whose variation is uniform
    random substitution has no such structure: the profile outscores pairwise here by
    about 35 bits and pairwise still clears any sensible E-value, so on this material the
    rescue count is legitimately zero. Tuning the fixture until it showed a rescue would
    be tuning a simulator until it looked good, which this repository does not do. The
    rescue arithmetic is pinned instead by `test_the_census_counts_what_was_asked`, on
    rows whose answer is known in advance, and the real number belongs to real data.
    """
    rows = longest_per_contig(fixture["doc"])
    assert rows["ctg_near"]["relative_significant"], rows["ctg_near"]
    assert rows["ctg_near"]["relative"] == "TOY_1.1"
    assert rows["ctg_near"]["relative_role"] == "coat", rows["ctg_near"]
    assert not rows["ctg_orphan_a"]["relative_significant"]
    c = fixture["doc"]["census"]
    assert 0 < c["pairwise_share"] < 1, c
    assert c["pairwise_misses"] == c["orfs_asked"] - c["pairwise_significant"]
    assert c["profile_rescues_of_pairwise_misses"] == 0, (
        "a rescue appeared on a fixture whose variation is uniform random, where the "
        "docstring above says there should be none. Read it before changing the "
        "assertion: " + json.dumps(c))


def test_the_census_counts_what_was_asked(fixture):
    """The cascade's own arithmetic, on four rows whose answer is known in advance.

    A new metric gets a synthetic case with a known answer; checking it against its own
    output on real data proves nothing. These four rows are one of each kind, so every
    denominator in the census is decidable by hand: four asked, two with a named
    relative, three placed by a profile at the E-value floor and two at the gathering
    cutoff, two missed by the named arm and one of those rescued by the profile.
    """
    def row(rel, ga, ev, role):
        return {"contig": "c", "relative_significant": rel, "placed_at_gathering": ga,
                "placed_at_evalue": ev, "role": role, "placed": bool(ga or ev or rel),
                "evidence": ("both" if (rel and ga) else "profile" if ga
                             else "pairwise" if rel else "none"),
                "relative_pident_over_query": 42.0 if rel else None}
    rows = [row(True, True, True, "coat"),      # both
            row(True, False, False, "helicase"),  # pairwise only
            row(False, True, True, "coat"),     # profile only: the rescue
            row(False, False, True, None)]      # E-value floor only, no role
    c = family_sort.census(rows, "gathering")
    assert c["orfs_asked"] == 4
    assert c["pairwise_significant"] == 2 and c["pairwise_share"] == 0.5
    assert c["profile_placed_at_gathering"] == 2
    assert c["profile_placed_at_evalue"] == 3
    assert c["pairwise_misses"] == 2
    assert c["profile_rescues_of_pairwise_misses"] == 1, c
    assert c["rescue_share"] == 0.5
    # The viral-role share is over the genes ASKED, which is what makes the non-viral
    # arm's number comparable with the real arm's. Two of the four carry a role the
    # vocabulary calls viral; the helicase does not, and neither does the one with none.
    assert c["viral_role_calls"] == 2 and c["viral_role_share"] == 0.5
    # And the operating point decides the reported column, not the measurement: the same
    # rows read at the E-value floor rescue two rather than one.
    assert family_sort.census(rows, "evalue")[
        "profile_rescues_of_pairwise_misses"] == 2


# ------------------------------------------------------------------ the controls can fail


def test_the_shuffled_arm_makes_no_family_call(fixture):
    """The null, asserted rather than inspected.

    The shuffle is of the CONTIGS, so a gene has to be called on the shuffled nucleotide
    before anything can be scored: this is a null over the whole path and not over the
    proteins the real arm happened to produce. A single family call here is a false call,
    and the assertion is zero rather than "fewer than the real arm" because a control
    that is allowed to fire a little is a control whose threshold moves to suit the
    result.
    """
    arm = fixture["doc"]["arms"]["shuffled"]["census"]
    assert arm["orfs_asked"] >= 1, (
        "the shuffled arm called no genes at all, so it cannot have failed and is not a "
        "control. Lengthen the fixture rather than reading this as a pass.")
    assert arm["profile_placed_at_gathering"] == 0, arm
    assert arm["profile_placed_at_evalue"] == 0, arm
    assert arm["pairwise_significant"] == 0, arm
    assert arm["viral_role_share"] == 0, arm


def test_the_nonviral_arm_gets_a_family_and_no_viral_role(fixture):
    """The bias control, and the one that would pass vacuously if it were built wrong.

    The non-viral gene is a real member of the helicase family, so it is PLACED. What it
    must not acquire is the claim the page makes about a virus particle. A control built
    on placement rather than on the claim would have to be satisfied by a stage that
    placed nothing, which is the shape of a control that cannot fail.
    """
    doc = fixture["doc"]
    nv = doc["arms"]["nonviral"]["census"]
    assert nv["orfs_asked"] >= 1, nv
    assert nv["profile_placed_at_gathering"] >= 1, (
        "the non-viral gene was not placed at all, so this arm is measuring whether the "
        "fixture works rather than whether the viral claim leans: " + json.dumps(nv))
    assert nv["viral_role_share"] == 0, nv
    assert doc["census"]["viral_role_share"] > 0, (
        "no gene on the real arm carries a viral role, so the non-viral arm's zero is "
        "not a comparison: " + json.dumps(doc["census"]))


def test_the_shuffle_is_the_shared_one_and_this_script_implements_none(fixture):
    """`experiments/shuffle_control.py`, imported. The tripwire's entry is not a licence.

    `tests/test_shuffle_control.py` lists this script's wrapper under IMPORTERS so the
    name-based tripwire does not fire on it. That entry would otherwise be exactly the
    hole the tripwire exists to close, so the delegation is asserted here: the wrapper
    calls the shared arm and contains no permutation of its own.
    """
    src = (ROOT / "experiments/family_sort.py").read_text()
    assert "shuffle_control.shuffle_arm(" in src
    for forbidden in ("rng.shuffle(", "random.shuffle(", "def dinuc", "Counter(zip("):
        assert forbidden not in src, (
            f"family_sort.py contains {forbidden!r}, which is the beginning of a second "
            f"shuffle. Import from shuffle_control.py instead.")


# ------------------------------------------------------- the denominator is what was asked


def test_every_gene_asked_has_a_row_including_the_ones_nothing_found(fixture):
    """A rate's denominator is the ask, not the response.

    Three counts have to agree: the genes the stage called, the rows in the call table,
    and `orfs_asked` in the census. They disagree exactly when the table is built by
    grouping a search's output, which is the defect that read 0.707 for 0.097.
    """
    doc = fixture["doc"]
    lines = fixture["table"].read_text().strip().splitlines()
    header, rows = lines[0].split("\t"), lines[1:]
    assert header == family_sort.TABLE_COLUMNS
    assert len(rows) == doc["census"]["orfs_asked"] == doc["orfs_total"]
    # And the silent genes are among them, not missing from them.
    unplaced = [r for r in doc["orfs"] if not r["placed"]]
    assert unplaced, "nothing in this fixture went unplaced, so this test cannot fail"
    assert doc["census"]["unplaced"] == len(
        [r for r in doc["orfs"] if not r["placed"]]) or doc["orfs_total"] > len(doc["orfs"])


def test_the_unplaced_bucket_is_a_row_in_the_family_table(fixture):
    """"Nothing reached it" is a finding with a name, not an absence from a table."""
    fams = {f["resemblance_family"]: f for f in fixture["doc"]["families"]}
    assert "unplaced" in fams, sorted(fams)
    assert fams["unplaced"]["orfs"] >= 1
    assert fams["unplaced"]["kind"] == "unplaced"
    # AND IT CARRIES NO CAPTION. A row holds `relative_title` whenever the pairwise arm
    # returned anything at all, a hit below the floor included, so reading it
    # unconditionally would caption the unplaced bucket and the mutual-resemblance groups
    # with the name of a virus nothing was placed against - the one caption on this table
    # a reader would act on.
    assert fams["unplaced"]["description"] is None, fams["unplaced"]
    for key, f in fams.items():
        if key.startswith("group:"):
            assert f["description"] is None, f


def test_a_pile_too_large_to_group_says_so_rather_than_reporting_no_groups(
        tmp_path, fixture):
    """A skipped step and a step that found nothing must not be the same output.

    The grouping is all-against-all and so quadratic in the unplaced count, which makes
    the size it ran at an operating point. Run here with the cap at zero: the output has
    to say the grouping did not run, and the unplaced genes have to stay unplaced rather
    than acquiring a group that was never computed.
    """
    out = tmp_path / "o.json"
    proc = subprocess.run(
        [sys.executable, "-I", str(ROOT / "experiments/family_sort.py"),
         "--contigs", str(fixture["contigs"]), "--pfam", str(fixture["atlas"]),
         "--viral-proteins", str(fixture["ref"]), "--group-max", "0",
         "--threads", "1", "--work", str(tmp_path / "w"), "--out", str(out),
         "--table", str(tmp_path / "t.tsv")],
        cwd=ROOT, capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr[-3000:]
    doc = json.loads(out.read_text())
    g = doc["arms"]["real"]["groups"]
    assert "not_run" in g and "quadratic" in g["not_run"], g
    assert g["n_groups"] is None and g["orfs_offered"] >= 1, g
    rows = longest_per_contig(doc)
    assert rows["ctg_orphan_a"]["resemblance_family"] is None
    assert rows["ctg_orphan_a"]["evidence"] == "none"
    assert doc["operating_points"]["group_max"] == 0


# ---------------------------------------------------------------------------- the grading


def test_a_gene_hitting_two_families_reports_both(fixture):
    """Graded, not a single call.

    The chimaera carries half of each family. A single-call column would report one of
    them and lose the other, and more than one family per gene is ordinary rather than
    exceptional: a multi-domain protein belongs to several at once, and two families of one
    clan on one gene is the curators' own statement that they are related below the
    identity floor, which is the regime this pile sits in.
    """
    rows = longest_per_contig(fixture["doc"])
    r = rows["ctg_chimaera"]
    fams = [g["family"] for g in r["families"]]
    assert len(fams) >= 2, r
    assert set(fams) >= {"Toy_coat", "Toy_heli"}, fams
    assert r["n_families_evalue"] >= 2
    # Ranked on bits per model position and not on raw bits: an atlas ranked on bits puts
    # long models on top for every query, which is a degenerate ranking reached through
    # model length.
    order = [g["bits_per_pos"] for g in r["families"]]
    assert order == sorted(order, reverse=True), order


def test_both_profile_operating_points_are_reported(fixture):
    """A placement share without its operating point is unreadable.

    The two are not interchangeable and the fixture is built so they differ: the E-value
    floor includes hits the gathering cutoff excludes. A run that reported one number
    would be reporting whichever it happened to pick.
    """
    doc = fixture["doc"]
    c = doc["census"]
    assert c["profile_share_at_gathering"] is not None
    assert c["profile_share_at_evalue"] is not None
    assert doc["operating_points"]["profile_evalue"] == 1e-3
    assert c["profile_placed_at_evalue"] >= c["profile_placed_at_gathering"], c
    assert "gathering" in json.dumps(doc["operating_points"])


# ------------------------------------------------------------------- the mutual grouping


def test_the_orphans_find_each_other_and_the_lone_one_stays_alone(fixture):
    """The remainder against itself, with its collapse check in the output.

    Two near-copies of a sequence no reference holds must land in one group, and the
    unrelated singleton must not join them. The largest group's share is asserted to be
    PRESENT rather than to have a value: it is the number that says whether single linkage
    has chained the pile into one component, and a grouping reported without it reads as
    informative when it is collapsed.
    """
    doc = fixture["doc"]
    rows = {r["contig"]: r for r in doc["orfs"]}
    a, b = rows["ctg_orphan_a"], rows["ctg_orphan_b"]
    assert a["resemblance_family"] == b["resemblance_family"], (a, b)
    assert str(a["resemblance_family"]).startswith("group:"), a
    assert a["evidence"] == "orf_group"
    assert rows["ctg_lone"]["resemblance_family"] is None, rows["ctg_lone"]
    assert rows["ctg_lone"]["evidence"] == "none"
    g = doc["arms"]["real"]["groups"]
    assert g["n_groups"] >= 1, g
    assert g["largest_group_share_of_grouped"] is not None
    assert "collapse" in g["collapse_reading"]


def test_grouping_is_mutual_and_drops_self_hits():
    """A one-directional hit between two genes of very different length is the asymmetry
    that makes a local score not a distance, so a pair is kept only when both directions
    clear the threshold. Checked here directly rather than through a whole run: a
    sequence and a copy of itself group; a sequence and noise do not; and nothing groups
    with itself, which would otherwise make every gene its own group of one."""
    rng = random.Random(3)
    seed = "".join(rng.choice(AA) for _ in range(120))
    qs = {"a": seed, "b": _variant(seed, 8, rng),
          "c": "".join(rng.choice(AA) for _ in range(120))}
    g = family_sort.mutual_groups(qs, threads=1, evalue=1e-5)
    assert g["n_groups"] == 1, g
    members = sorted(next(iter(g["groups"].values())))
    assert members == ["a", "b"], members
    assert g["orfs_in_a_group"] == 2
    assert g["largest_group_share_of_grouped"] == 1.0


# ----------------------------------------------------------------- identity is not one number


def test_identity_is_reported_over_the_alignment_and_over_the_gene(fixture):
    """Local identity is not a distance, and this is where the two part company.

    Smith-Waterman and phmmer alike return the best-scoring span, so a gene sharing one
    conserved stretch with a long subject aligns over that stretch and reads high there
    while being distant over its whole length. This repository has already read one such
    column as a distance, so both are computed, both are named, and the test pins the
    direction rather than a value.
    """
    rng = random.Random(5)
    shared = "".join(rng.choice(AA) for _ in range(45))
    subject = ("".join(rng.choice(AA) for _ in range(120)) + shared
               + "".join(rng.choice(AA) for _ in range(120)))
    query = shared + "".join(rng.choice(AA) for _ in range(150))
    hits = family_sort.pairwise({"q": query}, {"S_1.1": {"seq": subject, "title": "x"}},
                                threads=1, evalue=1.0)
    row = hits["best"]["q"]
    assert row["pident_aligned"] > 80, row
    assert row["pident_over_query"] < row["pident_aligned"] / 2, row


# ------------------------------------------------------------------------------ refusals


def test_it_refuses_rather_than_running_one_arm(tmp_path, fixture):
    """An arm that did not run and an arm that found nothing look identical in an output.

    That distinction has cost a claim here: an empty table and a search that never ran
    are the same file, which is why "no significant hits" is recorded as an explicit
    census. The same reasoning applies one level up, to a whole arm.
    """
    proc = subprocess.run(
        [sys.executable, "-I", str(ROOT / "experiments/family_sort.py"),
         "--contigs", str(fixture["contigs"]),
         "--pfam", str(tmp_path / "not_here.hmm"),
         "--viral-proteins", str(fixture["ref"]),
         "--work", str(tmp_path / "w"), "--out", str(tmp_path / "o.json")],
        cwd=ROOT, capture_output=True, text=True)
    assert proc.returncode != 0
    assert "Refusing to run one arm" in proc.stderr, proc.stderr[-2000:]
    assert not (tmp_path / "o.json").exists()


def test_an_empty_selection_is_a_property_of_the_arguments_and_says_so(tmp_path, fixture):
    """A length floor that selects nothing must not report as an empty family table.

    An empty table reads as "nothing on this pile resembles anything", which is a
    statement about the water. It would here be a statement about a flag.
    """
    proc = subprocess.run(
        [sys.executable, "-I", str(ROOT / "experiments/family_sort.py"),
         "--contigs", str(fixture["contigs"]), "--pfam", str(fixture["atlas"]),
         "--viral-proteins", str(fixture["ref"]), "--min-contig-nt", "100000",
         "--work", str(tmp_path / "w"), "--out", str(tmp_path / "o.json")],
        cwd=ROOT, capture_output=True, text=True)
    assert proc.returncode != 0
    assert "property of the arguments" in proc.stderr, proc.stderr[-2000:]


# ------------------------------------------------------------- the output meets its contract


def test_a_pile_with_no_callable_gene_is_a_census_and_not_a_refusal(tmp_path, fixture):
    """Zero genes asked is a measurement, and the report must still build.

    THIS TEST EXISTS BECAUSE THE SCHEMA SAID OTHERWISE AND THE END-TO-END FIXTURE CAUGHT
    IT. The schema's own comment said what the rule is - what is required is the census,
    not a non-zero count in it - and the line under it required at least one gene anyway.
    The CI fixture's unidentified pile is short contigs with no open reading frame over
    the residue floor, so the stage wrote a correct census of nothing and the report
    refused the whole page over it. A reader of their own water would have been told a
    section was missing when what was missing was a gene over 60 residues.

    So: short contigs in, a census out, and the census meets the contract.
    """
    from hapax.schemas import validate

    short = tmp_path / "short.fa"
    short.write_text(">s1\n" + "ACGTTCAGGATCAACGTAACGT" * 6 + "\n"
                     ">s2\n" + "TTGACCAGTTCAGGATCAACGT" * 6 + "\n")
    out = tmp_path / "o.json"
    proc = subprocess.run(
        [sys.executable, "-I", str(ROOT / "experiments/family_sort.py"),
         "--contigs", str(short), "--pfam", str(fixture["atlas"]),
         "--viral-proteins", str(fixture["ref"]), "--min-aa", "60", "--threads", "1",
         "--work", str(tmp_path / "w"), "--out", str(out),
         "--table", str(tmp_path / "t.tsv")],
        cwd=ROOT, capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr[-3000:]
    doc = json.loads(out.read_text())
    assert doc["census"]["orfs_asked"] == 0, doc["census"]
    assert doc["census"]["placed"] == 0 and doc["census"]["unplaced"] == 0
    assert doc["orfs"] == [] and doc["families"] == []
    assert not validate("families", doc), validate("families", doc)
    # The table is a header and no rows, which is the explicit census of nothing: an
    # absent file and a file saying nothing was found must not be the same thing.
    lines = (tmp_path / "t.tsv").read_text().strip().splitlines()
    assert lines == ["\t".join(family_sort.TABLE_COLUMNS)], lines
    # And the page has the floor to name, so it can say the answer is about length.
    assert doc["parameters"]["min_aa"] == 60
    assert doc["parameters"]["contigs_scored"] == 2


def test_the_output_meets_the_report_contract(fixture):
    """The schema the report validates this against, checked here too.

    The report refuses to draw a section from a file that does not meet its schema, and
    the failure that costs is a page that renders a column of dashes. Validating in the
    stage's own test means a change to the stage's output fails beside the change rather
    than at the next run on real water.
    """
    from hapax.schemas import validate

    problems = validate("families", fixture["doc"])
    assert not problems, problems


def test_the_manifest_pins_the_code_the_atlas_and_both_references(fixture):
    """Provenance, and the atlas identity in particular.

    "Hits no family" always means "no family in THIS atlas", so an output that does not
    carry which atlas it consulted cannot be compared with another run's. The engine is
    pinned by the Python package because pyhmmer carries its own HMMER build and nothing
    is taken from PATH.
    """
    doc = fixture["doc"]
    assert doc["script_sha256"] and doc["code_sha256"]
    assert doc["atlas"]["sha256_16"] and doc["atlas"]["engine"].startswith("pyhmmer==")
    assert doc["atlas"]["models_searched"] == 2, doc["atlas"]
    assert doc["pairwise_reference"]["sequences"] == 2
    assert doc["parameters"]["seed"] == 1
    assert doc["controls"]["shuffled"]["module"].endswith("shuffle_control.py, imported")
    assert set(doc["bias"]) >= {"profile_placement", "pairwise_identity",
                                "mutual_grouping", "the_whole_pile"}


def test_the_stage_is_declared_with_a_schema_and_a_stated_absence():
    """The registry side of it: a stage nothing declares runs nowhere, and an optional
    output with no stated consequence is an absence a reader cannot weigh."""
    from hapax.stages import R, REPORT_INPUTS

    stage = R.stages["families"]
    assert stage.script == "family_sort.py"
    assert not stage.in_driver and "families" not in R.stages["report"].needs[:0]
    assert "families" in R.stages["report"].needs
    assert REPORT_INPUTS["family_sort_s*.json"] == "families"
    for out in stage.outputs:
        assert out.optional and len(out.absence_means) > 40, out
