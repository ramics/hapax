"""Synthetic cases with known answers for the unknown-pile census.

Every case here is constructed so the right answer is known before the code runs
(CLAUDE.md: checking a metric against its own output on real data proves nothing). The
join test in particular is checked in both directions - it must fire on a sequence built
as a join and stay silent on the two sequences it was built from - because a flag that
cannot fail on intact sequence is the defect this repo keeps paying for.
"""
from __future__ import annotations

import random
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments"))

import unknown_census as UC  # noqa: E402


def rand_seq(n: int, rng: random.Random) -> str:
    return "".join(rng.choice("ACGT") for _ in range(n))


def revcomp(s: str) -> str:
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def named(seq: str, i: int, cov: float = 4.0) -> str:
    return f"SRRTEST_NODE_{i}_length_{len(seq)}_cov_{cov:.4f}_megahit_k141_{i}"


# ---------------------------------------------------------------- k-mers

def test_kmer_count_and_n_handling():
    rng = random.Random(0)
    s = rand_seq(100, rng)
    assert UC.canonical_kmers(s).size == 100 - UC.K + 1
    # a single N removes exactly the K windows that span it
    withn = s[:50] + "N" + s[51:]
    assert UC.canonical_kmers(withn).size == (100 - UC.K + 1) - UC.K


def test_canonical_is_strand_free():
    rng = random.Random(1)
    s = rand_seq(200, rng)
    a = np.sort(UC.canonical_kmers(s))
    b = np.sort(UC.canonical_kmers(revcomp(s)))
    assert np.array_equal(a, b)


def test_table_finds_the_owner_it_was_built_from():
    rng = random.Random(2)
    seqs = {named(rand_seq(400, rng), i): None for i in range(3)}
    seqs = {k: rand_seq(400, rng) for k in seqs}
    t = UC.KmerTable(seqs)
    for name, seq in seqs.items():
        owner, cov = t.best_parent(np.unique(UC.canonical_kmers(seq)), set())
        assert t.names[owner] == name
        assert cov == pytest.approx(1.0)


# ---------------------------------------------------------------- grouping

def test_containment_grouping_counts_known_duplicates():
    """Three distinct contigs plus one exact copy of the first: two groups at any
    threshold, and the copy absorbed by a centroid."""
    rng = random.Random(3)
    a, b, c = (rand_seq(500, rng) for _ in range(3))
    seqs = {named(a, 1): a, named(b, 2): b, named(c, 3): c, named(a, 4): a}
    out = UC.group_by_containment(seqs, [0.5, 0.95])
    for t in ("0.50", "0.95"):
        assert out["by_threshold"][t]["components"] == 3
        assert out["by_threshold"][t]["contigs_absorbed_by_a_centroid"] == 1


def test_unrelated_contigs_group_into_nothing():
    rng = random.Random(4)
    seqs = {named(s, i): s for i, s in
            enumerate(rand_seq(400, rng) for _ in range(6))}
    out = UC.group_by_containment(seqs, [0.3])
    assert out["by_threshold"]["0.30"]["edges"] == 0
    assert out["by_threshold"]["0.30"]["components"] == 6


# ---------------------------------------------------------------- the join test

def _join_fixture(rng: random.Random, pad: int = 0):
    a = rand_seq(900, rng)
    b = rand_seq(1100, rng)
    others = {named(rand_seq(600, rng), 90 + i): None for i in range(3)}
    table_seqs = {named(a, 1): a, named(b, 2): b}
    table_seqs.update({k: rand_seq(600, rng) for k in others})
    joined = a[:len(a) // 2] + rand_seq(pad, rng) + b[len(b) // 2:]
    return a, b, table_seqs, joined


def test_join_flag_fires_on_a_constructed_join():
    rng = random.Random(5)
    a, b, table_seqs, joined = _join_fixture(rng)
    table = UC.KmerTable(table_seqs)
    rows = UC.parent_test({named(joined, 7): joined}, table, table_seqs,
                          0.90, 0.80, 300)
    assert rows[0]["join_flag"] is True
    assert rows[0]["left_parent"] != rows[0]["right_parent"]
    # and the breakpoint lands near the real junction, not at the midpoint of the query
    true_break = len(a) // 2 - UC.K + 1
    assert abs(rows[0]["breakpoint_kmer"] - true_break) <= UC.K


def test_join_flag_is_silent_on_the_parents_themselves():
    """The false-flag arm, in miniature: an intact contig that IS in the table must not
    be called a join, and neither must a piece of one."""
    rng = random.Random(6)
    a, b, table_seqs, _ = _join_fixture(rng)
    an, bn = named(a, 1), named(b, 2)
    rows = UC.parent_test({an: a, bn: b}, UC.KmerTable(table_seqs), table_seqs,
                          0.90, 0.80, 300)
    assert [r["join_flag"] for r in rows] == [False, False]
    piece = a[100:700]
    r = UC.parent_test({named(piece, 8): piece}, UC.KmerTable(table_seqs),
                       table_seqs, 0.90, 0.80, 300)[0]
    assert r["join_flag"] is False
    assert r["whole_cov"] == pytest.approx(1.0)


def test_join_flag_is_silent_when_no_parent_is_present():
    """Novel sequence - the thing the pile is supposed to be - is not a join."""
    rng = random.Random(7)
    _, _, table_seqs, _ = _join_fixture(rng)
    novel = rand_seq(800, rng)
    r = UC.parent_test({named(novel, 9): novel}, UC.KmerTable(table_seqs),
                       table_seqs, 0.90, 0.80, 300)[0]
    assert r["join_flag"] is False
    assert r["whole_cov"] == 0.0


def test_short_queries_are_refused_with_a_reason_not_a_false():
    rng = random.Random(8)
    _, _, table_seqs, _ = _join_fixture(rng)
    short = rand_seq(120, rng)
    r = UC.parent_test({named(short, 11): short}, UC.KmerTable(table_seqs),
                       table_seqs, 0.90, 0.80, 300)[0]
    assert r["tested"] is False and r["reason"]
    assert "join_flag" not in r


def test_flag_rate_counts_only_what_was_tested():
    rows = [{"tested": True, "join_flag": True}, {"tested": True, "join_flag": False},
            {"tested": False, "reason": "shorter than min_nt"}]
    out = UC.flag_rate(rows)
    assert out == {"offered": 3, "tested": 2, "flagged": 1, "rate": 0.5}


# ---------------------------------------------------------------- coding scores

def test_coding_band_bar_is_per_band_and_declines_without_a_null():
    real = [{"aa_len": 90, "score": 30.0}, {"aa_len": 90, "score": 5.0},
            {"aa_len": 300, "score": 50.0}]
    null = [{"aa_len": 90, "score": 10.0}]
    out = UC.coding_score_arm(real, null)
    assert out["by_band"]["<=100"]["real_over_loudest_null"] == 1
    assert out["by_band"]["<=100"]["null_loudest_score"] == 10.0
    # no null gene in the 251-400 band, so that band is declared uncalibrated rather
    # than being given a free pass
    assert out["by_band"]["251-400"]["calibrated"] is False
    assert out["by_band"]["251-400"]["share"] is None
    assert out["genes_over_their_band_null"] == 1


def test_junction_fields_read_a_homopolymer_as_repetitive():
    rng = random.Random(9)
    ordinary = UC.junction_fields(rand_seq(600, rng))
    repeat = UC.junction_fields("AC" * 300)
    assert repeat["tandem_identity"] > ordinary["tandem_identity"]
    assert repeat["kmer16_duplicate_frac"] > ordinary["kmer16_duplicate_frac"]
