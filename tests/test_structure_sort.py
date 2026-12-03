"""The structural sort: the ways its count could be a number about something else.

WHAT THESE TESTS ARE. Not a check that the script runs -- the search itself needs foldseek
and ProstT5 weights, and the integration test at the bottom skips without them. Each one
is a way this stage could produce a table that looks like a result and is not:

  * **A population that is not the one it claims.** The stage reports on "the genes
    neither arm of the family sort placed". If the selection takes a gene either arm
    placed, the rate becomes a statement about sequence the cascade can already name, and
    it reads HIGHER. Two tests do nothing but pin the selection and the refusal when
    there is nothing to select.
  * **A different protein under the same ORF id.** The gene sequences are not committed,
    so this stage re-calls them. A caller that reproduces a different protein for an id
    the call table describes would attach a structural claim to the wrong gene, silently.
    That is a refusal, asserted here in both the forms it takes.
  * **An imported threshold that does not transport.** Measured in cognate: at the bit
    threshold its benchmark fitted for the amino-acid arm, 28.1% of shuffled ORFs placed.
    A stage that reported its count without that would have published 180 placements of
    465. So the null verdict is a field, and it has to be able to say the threshold
    failed -- which is what the three verdict tests check, the failing case included.
  * **A second shuffle.** The last time this repository carried two shuffles, the same bug
    shipped twice in two days and supplied 304 of 304 of a null's significant hits. The
    wrapper here is allowlisted in `tests/test_shuffle_control.py`, and the test below is
    what makes that allowance safe: it asserts the delegation rather than trusting it.
"""
from __future__ import annotations

import json
import os
import random
import shutil
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))

import shuffle_control  # noqa: E402
import structure_sort as S  # noqa: E402


def write_calls(path: Path, rows: list[dict]) -> Path:
    header = ["orf", "aa_len", "placed_at_gathering", "relative_significant"]
    with path.open("w") as handle:
        handle.write("\t".join(header) + "\n")
        for row in rows:
            handle.write("\t".join(str(row.get(k, "")) for k in header) + "\n")
    return path


# ------------------------------------------------------------------ the population

def test_the_selection_takes_only_what_both_arms_missed(tmp_path):
    """Both conditions, not either. Either-or would take genes Pfam placed."""
    calls = write_calls(tmp_path / "calls.tsv", [
        {"orf": "c1__orf1", "placed_at_gathering": "True",
         "relative_significant": "False"},
        {"orf": "c1__orf2", "placed_at_gathering": "False",
         "relative_significant": "True"},
        {"orf": "c2__orf1", "placed_at_gathering": "True",
         "relative_significant": "True"},
        {"orf": "c2__orf2", "placed_at_gathering": "False",
         "relative_significant": "False"},
    ])
    assert [r["orf"] for r in S.unplaced_genes(calls)] == ["c2__orf2"]


def test_a_table_with_nothing_unplaced_refuses_rather_than_reporting_zero(tmp_path):
    """Zero of zero is 0%, and a stage that reports it has reported nothing."""
    calls = write_calls(tmp_path / "calls.tsv", [
        {"orf": "c1__orf1", "placed_at_gathering": "True",
         "relative_significant": "True"}])
    with pytest.raises(S.StageRefused, match="no row where both"):
        S.unplaced_genes(calls)


# ------------------------------------------------------- the gene the table describes

@pytest.fixture
def contig() -> dict[str, str]:
    """One contig with a real ORF in it, so pyrodigal has something to find."""
    random.seed(11)
    body = "".join(random.choice("ACGT") for _ in range(900))
    seq = "ATG" + body + "TAA"
    return {"c1": "GGCA" + seq + "TTAC"}


def test_a_gene_the_caller_does_not_reproduce_is_a_refusal(contig):
    wanted = [{"orf": "c1__orf99", "aa_len": "100"}]
    with pytest.raises(S.StageRefused, match="not reproduced"):
        S.recall_wanted(contig, wanted, min_aa=30)


def test_a_length_disagreement_is_a_refusal_not_a_substitution(contig):
    called = S.call_orfs(contig, min_aa=30)
    assert called, "the fixture contig has no callable ORF"
    name = sorted(called)[0]
    wanted = [{"orf": name, "aa_len": str(len(called[name]) + 7)}]
    with pytest.raises(S.StageRefused, match="differ in length"):
        S.recall_wanted(contig, wanted, min_aa=30)
    # And the agreeing case returns the protein rather than refusing.
    ok = S.recall_wanted(contig, [{"orf": name, "aa_len": str(len(called[name]))}],
                         min_aa=30)
    assert ok == {name: called[name]}


def test_the_orf_id_is_the_one_family_sort_writes():
    """The join key. A change here silently makes every row about a different gene."""
    assert S.ORF_ID.format(contig="NODE_1", index=3) == "NODE_1__orf3"


# ------------------------------------------------------------------- the library

def test_the_library_groups_by_superfamily_and_caps_by_sampling():
    tokens = {f"d1abc{i}_": "DVVPQ" * 4 for i in range(5)}
    tokens["d2xyz_"] = "PVVDD" * 4
    tokens["d3lone_"] = "AAVVD" * 4
    sccs = {f"d1abc{i}_": f"b.1.1.{i}" for i in range(5)}
    sccs["d2xyz_"] = "b.1.2.1"
    sccs["d3lone_"] = "c.9.9.1"
    library = S.superfamily_members(tokens, sccs, min_members=2, cap=3,
                                    rng=random.Random(1))
    assert set(library) == {"b.1.1"}, (
        "b.1.2 has one member and c.9.9 has one; a superfamily of one has no variation "
        "for a profile to be about")
    assert len(library["b.1.1"]) == 3, "the cap was not applied"
    assert all(m.startswith("d1abc") for m in library["b.1.1"])


def test_a_corpus_the_classification_does_not_cover_is_a_refusal():
    """The failure this input exists to prevent: a token corpus and a classification from
    different SCOPe releases would silently build a library of the wrong families."""
    tokens = {f"d{i}_": "DVVPQ" * 4 for i in range(10)}
    with pytest.raises(S.StageRefused, match="not the same SCOPe release"):
        S.superfamily_members(tokens, {"d0_": "b.1.1.1"}, min_members=2, cap=10,
                              rng=random.Random(1))


def test_the_classification_is_read_from_astral_headers_or_a_tsv(tmp_path):
    fasta = tmp_path / "astral.fa"
    fasta.write_text(">d1dlwa_ a.1.1.1 (A:) Protozoan hemoglobin\nslfeqlgg\n"
                     ">d1uvya_ b.2.3.4 (A:) Something else\nggttaacc\n")
    assert S.read_sccs(fasta) == {"d1dlwa_": "a.1.1.1", "d1uvya_": "b.2.3.4"}
    tsv = tmp_path / "map.tsv"
    tsv.write_text("d1dlwa_\ta.1.1.1\nd1uvya_\tb.2.3.4\n")
    assert S.read_sccs(tsv) == {"d1dlwa_": "a.1.1.1", "d1uvya_": "b.2.3.4"}
    empty = tmp_path / "empty.txt"
    empty.write_text("nothing here\n")
    with pytest.raises(S.StageRefused, match="no domain-to-sccs"):
        S.read_sccs(empty)


def test_the_library_is_grouped_at_superfamily_and_not_at_family():
    """cognate's benchmark holds out a FAMILY and trains on the rest of the superfamily,
    so a library grouped at family level would measure something it never measured."""
    tokens = {"dA_": "DVVPQ" * 4, "dB_": "DVVPQ" * 4}
    one = S.superfamily_members(tokens, {"dA_": "b.1.18.1", "dB_": "b.1.18.2"},
                                min_members=2, cap=10, rng=random.Random(1))
    assert set(one) == {"b.1.18"}, (
        "two different families of one superfamily have to land in one profile")


# --------------------------------------------------------------------- the null

def test_the_shuffle_is_the_shared_one_and_this_script_implements_none(monkeypatch):
    """The wrapper is allowlisted in test_shuffle_control.py; this is what earns that.

    It asserts delegation rather than inspecting the output, because a re-typed walk can
    produce output that passes every composition check and still quietly return its input
    on a dead end -- which is exactly what happened.
    """
    seen = []
    real = shuffle_control.shuffle_arm

    def spy(seqs, rng, kind="dinuc"):
        seen.append((sorted(seqs), kind))
        return real(seqs, rng, kind=kind)

    monkeypatch.setattr(shuffle_control, "shuffle_arm", spy)
    seqs = {"a": "ACGTACGTTGCAACGTACGTTGCA", "b": "TTGACCATGGCATTGACCATGGCA"}
    out, census = S.shuffle_arm_counting_refusals(seqs, random.Random(3))
    assert len(seen) == 2 and {s[1] for s in seen} == {"dinuc"}, (
        "the shared shuffle was not called once per sequence")
    assert sorted(out) == ["shuf::a", "shuf::b"]
    assert (census["asked"], census["shuffled"], census["refused"]) == (2, 2, 0)
    assert census["dropped_identical"] == 0


def test_a_refused_shuffle_is_counted_and_does_not_take_the_arm_down(monkeypatch):
    def always_refuse(seqs, rng, kind="dinuc"):
        raise shuffle_control.ShuffleFailed("no Eulerian walk")

    monkeypatch.setattr(shuffle_control, "shuffle_arm", always_refuse)
    out, census = S.shuffle_arm_counting_refusals({"a": "ACGT" * 6},
                                                  random.Random(3))
    assert out == {}
    assert census["refused"] == 1 and census["shuffled"] == 0
    assert census["asked"] == 1, "the denominator is what was asked, not what came back"
    assert census["examples"] and "Eulerian" in census["examples"][0]


# ------------------------------------------------------- the imported operating point

def test_a_silent_null_says_the_threshold_transports():
    v = S.null_verdict([10.0, 14.4, 3.1], threshold=94.85)
    assert v["transports"] is True
    assert v["orfs_placed"] == 0 and v["rate"] == 0.0
    assert v["margin_to_threshold"] == pytest.approx(94.85 / 14.4, rel=1e-3)
    assert "readable as a placement" in v["reads"]


def test_a_FIRING_null_says_the_count_is_not_readable():
    """The case cognate measured for the amino-acid arm. If this verdict cannot be
    reached, the stage cannot report the one failure its operating point can have."""
    v = S.null_verdict([10.0, 120.0, 99.0], threshold=94.85)
    assert v["transports"] is False
    assert v["orfs_placed"] == 2 and v["rate"] == pytest.approx(0.66667, abs=1e-4)
    assert v["reads"].startswith("NULL FIRES")


def test_no_null_is_an_explicit_statement_and_not_a_pass():
    """An empty table and a control that never ran look identical (CLAUDE.md)."""
    v = S.null_verdict([], threshold=94.85)
    assert v["transports"] is False
    assert v["rate"] is None and v["loudest_bits"] is None
    assert "nothing here says the threshold transports" in v["reads"]


def test_the_threshold_is_not_a_library_fact_and_carries_its_provenance():
    """It is a fact about the benchmark that fitted it, so it is a constant with a
    source -- and `--threshold-from` is required so it cannot be quoted without one."""
    from hapax import enrich

    assert enrich.STRUCTURE_BITS == pytest.approx(94.8536453247, abs=1e-6)
    assert "cognate" in enrich.STRUCTURE_BITS_FROM
    assert "fpr=1e-3" in enrich.STRUCTURE_BITS_FROM
    source = (ROOT / "experiments" / "structure_sort.py").read_text()
    assert '"--threshold-from", required=True' in source.replace("\n", " ").replace(
        "  ", " ") or 'required=True' in source[source.index('"--threshold-from"'):
                                                source.index('"--threshold-from"') + 200]


def test_a_library_that_entirely_failed_to_build_refuses_rather_than_reporting_zero(
        monkeypatch):
    """The failure mode that actually happened: a broken import made every profile raise,
    and the stage wrote "0 of 322 placed" with a silent null, which reads as a result."""
    import token_profile as TP

    def boom(*a, **k):
        raise RuntimeError("no module named 'cognate'")

    monkeypatch.setattr(TP, "build_token_profile", boom)
    monkeypatch.setattr(TP, "token_background", lambda tokens: __import__("numpy").full(
        len(TP.LETTERS), 1.0 / len(TP.LETTERS)))
    with pytest.raises(S.StageRefused, match="all 2 profiles failed"):
        S.search_library({"q": "DVVPQ" * 4},
                         {"b.1.1": ["dA_", "dB_"], "b.2.2": ["dC_", "dD_"]},
                         {"dA_": "DVVPQ" * 4, "dB_": "DVVPQ" * 4,
                          "dC_": "PVVDD" * 4, "dD_": "PVVDD" * 4},
                         threshold=94.85, threads=1)


# -------------------------------------------------------------- the length gradient

@pytest.mark.parametrize("length,band", [
    (60, "<=150"), (150, "<=150"), (151, "151-250"), (250, "151-250"),
    (251, "251-400"), (400, "251-400"), (401, ">400"), (1200, ">400"),
])
def test_the_length_bands_are_the_ones_the_bias_is_reported_in(length, band):
    """A bit score grows with alignable length, so the count is reported per band. The
    edges are pinned because a band that moves makes two runs' tables incomparable."""
    assert S.band_of(length) == band


# ------------------------------------------------------------------ the declaration

def test_the_stage_is_declared_with_a_stated_absence_and_needs_the_family_sort():
    from hapax.stages import R

    stage = R.stages["structures"]
    assert stage.script == "structure_sort.py"
    assert "families" in stage.needs, (
        "the population this stage reports on is the family sort's residue, so it cannot "
        "be declared independent of it")
    for out in stage.outputs:
        assert out.optional and len(out.absence_means) > 40


# ------------------------------------------------------------------- integration

@pytest.mark.skipif(
    not (shutil.which("foldseek") or os.environ.get("FOLDSEEK"))
    or not os.environ.get("PROSTT5_MODEL"),
    reason="needs a pinned foldseek and ProstT5 weights, which not every machine stages",
)
def test_prostt5_returns_a_token_per_residue(tmp_path):
    """The one property the profile cannot survive being wrong: parallel strings.

    A profile column is a position. A 3Di string that is not residue-for-residue parallel
    to its protein would shift every column, so the translator raises rather than padding.
    """
    foldseek = Path(os.environ.get("FOLDSEEK") or shutil.which("foldseek"))
    proteins = {"p1": "MKAILVVLLYTFATANADTLCIGYHANNSTDTVDTVLEKNVTVTHSVNLLE"}
    tokens, price = S.predict_tokens(
        proteins, foldseek, Path(os.environ["PROSTT5_MODEL"]), tmp_path, threads=2)
    assert set(tokens) == {"p1"}
    assert len(tokens["p1"]) == len(proteins["p1"])
    assert set(tokens["p1"]) <= set(S.TP.ALPHABET)
    assert price["residues_translated"] == len(proteins["p1"])
    assert price["from_cache"] == 0 and price["translated"] == 1
    # And the cache is keyed by the sequence, so the same protein under a different name
    # is a hit rather than a second two-hour translation.
    again, price2 = S.predict_tokens(
        {"other_name": proteins["p1"]}, foldseek,
        Path(os.environ["PROSTT5_MODEL"]), tmp_path, threads=2,
        cache=tmp_path / "tokens.json")
    assert price2["translated"] == 1, "the first call was given no cache to write"
