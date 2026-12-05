"""Tests for the tool-adjudication stage.

WHAT THESE ASSERT AND WHY. The run's numbers are reproduced by its own script and checked
against four committed integers inside it; what a test can add is the behaviour that would
be silently wrong on another population:

  * the declaration has to exist, because choosing the confirmation criteria after seeing
    the answer is the failure the declaration exists to prevent;
  * the witness has to decide on the contig's BEST surviving call, not per region - the
    quantifier alone moved the shipped count from 742 to 768 while this was being written,
    and no number in the rule changed;
  * the length-matched negative has to be matched band by band and REPORT a shortfall
    rather than fill it from a neighbouring band;
  * the mobile-element flag has to fire on the plasmid and conjugation words the
    declaration names, which `survivor_census.GROUPS` does not carry.
"""
from __future__ import annotations

import json
import random
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))

import tool_adjudication as ta  # noqa: E402


def test_the_declaration_exists_and_names_its_channels():
    decl = ta.declaration()
    assert decl["seed"] == 1
    channels = decl["the_confirmation_channels"]
    assert {"C1_taxonomy", "C2_family", "C3_structure"} <= set(channels)
    # Each channel has to say what its null is, including where there is none.
    assert "its_null" in channels["C1_taxonomy"]
    assert "its_null" in channels["C2_family"]
    # The predictions have to be in the file, or "it failed" is unfalsifiable afterwards.
    assert len([k for k in decl["the_predictions_written_before_the_run"]
                if k.startswith("P")]) >= 5


def test_declaration_missing_raises(tmp_path, monkeypatch):
    monkeypatch.setattr(ta, "DECLARATION", tmp_path / "absent.json")
    with pytest.raises(ta.AdjudicationError):
        ta.declaration()


def _hsp(subject, qs, qe, bits, ss=1, se=100):
    return {"subject": subject, "pident": 40.0, "aln": qe - qs + 1, "evalue": 1e-20,
            "bits": float(bits), "qs": qs, "qe": qe, "ss": ss, "se": se}


def test_the_witness_decides_on_the_best_call_not_per_region():
    """Two surviving regions, the better one refused: the contig must go.

    Per-region logic would keep this contig on the strength of the weaker region, which
    is the 768-against-742 defect.
    """
    viral = {"c": [_hsp("S_big", 1, 300, 400.0, ss=1, se=100),
                   _hsp("S_small", 500, 700, 120.0, ss=1, se=70)]}
    cellular: dict = {}
    subject_cellular = {"S_big": [_hsp("cellular", 1, 100, 900.0)]}
    out = ta.shipped_calls(["c"], viral, cellular, subject_cellular,
                           overlap=0.5, margin=0.0)
    assert list(out["bare"]) == ["c"]
    assert list(out["contested"]) == ["c"]
    assert out["shipped"] == {}, "the best call was refused, so the contig must not ship"


def test_the_witness_keeps_a_call_whose_subject_has_no_cellular_rival():
    viral = {"c": [_hsp("S", 1, 300, 400.0)]}
    out = ta.shipped_calls(["c"], viral, {}, {}, overlap=0.5, margin=0.0)
    assert list(out["shipped"]) == ["c"]


def test_the_bare_tier_floor_is_the_operating_bitscore():
    below = {"c": [_hsp("S", 1, 300, ta.OPERATING_BITSCORE - 0.1)]}
    assert ta.shipped_calls(["c"], below, {}, {}, overlap=0.5, margin=0.0)["bare"] == {}
    at = {"c": [_hsp("S", 1, 300, ta.OPERATING_BITSCORE)]}
    assert list(ta.shipped_calls(["c"], at, {}, {}, overlap=0.5, margin=0.0)["bare"]) == ["c"]


def test_mobile_flag_covers_the_words_the_declaration_names():
    assert ta.mobile_flag("IS1182-like element transposase") == "transposase_mobile"
    assert ta.mobile_flag("integrase") == "integrase_recombinase"
    # These four are the extension: survivor_census.GROUPS does not carry them, and the
    # declaration names them, so a silent regression here would under-flag exactly the
    # class the plasmid weakness lives in.
    for desc in ("plasmid replication protein", "conjugal transfer protein",
                 "relaxase/mobilisation nuclease", "type IV secretion protein"):
        assert ta.mobile_flag(desc) == "plasmid_conjugation", desc
    assert ta.mobile_flag("major capsid protein") is None
    assert ta.mobile_flag("") is None


def test_the_negative_arm_is_band_matched_and_reports_a_shortfall():
    lengths = {f"t{i}": 300 for i in range(3)}
    lengths.update({f"t{i}": 1800 for i in range(3, 5)})
    lengths.update({f"p{i}": 300 for i in range(10)})
    lengths["p99"] = 1800
    target = [f"t{i}" for i in range(5)]
    pool = [f"p{i}" for i in range(10)] + ["p99"]
    picked, short = ta.matched_negative(target, pool, lengths, seed=1)
    assert len(picked) == 4, "three 0-500 and the one 1500-2000 available"
    assert short == {"1500-2000": {"wanted": 2, "available": 1}}
    assert ta.matched_negative(target, pool, lengths, seed=1)[0] == picked


def test_band_boundaries_match_the_benchs_own():
    assert [ta._band(n) for n in (1, 499, 500, 999, 1000, 1499, 1500, 1999, 2000)] == [
        "0-500", "0-500", "500-1000", "500-1000", "1000-1500", "1000-1500",
        "1500-2000", "1500-2000", "2000+"]


def test_a_comparator_without_a_declared_scored_set_rule_raises():
    with pytest.raises(ta.AdjudicationError):
        ta.scored_set("some_new_tool", {"searched": ["all"], "census": {}}, {}, {})


def test_adjudication_separates_a_refusal_from_a_miss():
    tools = {
        "genomad_full": {"called": set(), "census": {}, "searched": ["all"]},
        "jaeger_f500": {"called": {"b"}, "census": {}, "searched": ["all"]},
        "virsorter2": {"called": set(), "census": {}, "searched": ["ge1500"]},
    }
    scored = {"genomad_full": {"a", "b"}, "jaeger_f500": {"a", "b"}, "virsorter2": {"a"}}
    out = ta.adjudicate({"a", "b"}, tools, scored)
    assert out["hapax_only_strict"] == ["a"], "b is called by Jaeger"
    assert out["hapax_only_weak"] == ["a"]
    # VirSorter2 never scored b, which is a refusal and not a miss.
    assert out["per_comparator"]["virsorter2"]["hapax_called_and_it_never_scored"] == 1
    assert out["hapax_only_strict_known_denominators"] == ["a"]


def test_the_committed_results_carry_their_declaration_and_reproduce():
    """The committed run must still say it reproduced, and say which declaration it ran."""
    res = ROOT / "results" / "tool_adjudication"
    lib = json.loads((res / "adjudication_library_s1.json").read_text())
    assert lib["reproduction"]["recomputed"] == {
        "bare_tier": ta.COMMITTED["bare_tier_region_contest_arm"],
        "after_the_contest": ta.COMMITTED["after_the_contest"],
        "after_the_witness": ta.COMMITTED["after_the_witness"]}
    assert lib["committed_agreement_check"]["reproduced"] is True
    assert lib["declaration_sha256_16"]
    holdout = json.loads((res / "holdout.json").read_text())
    assert holdout["kept"] and holdout["matches_to_the_digit"]
    shuf = json.loads((res / "adjudication_shuffled_s1.json").read_text())
    assert shuf["stage_counts"] == {"bare": 0, "contested": 0, "shipped": 0}


def test_the_family_channels_null_is_clean_at_the_gathering_cutoff():
    """A census, not a filter: an empty null is the result, and it is asserted.

    If a later atlas or a later ORF caller makes the null non-empty at the gathering
    cutoff, the channel is unreadable on this population and the committed 15 is not a
    confirmation. That has to fail loudly rather than be noticed in prose.
    """
    res = ROOT / "results" / "tool_adjudication"
    for arm in ("hapax_only_weak", "negative_matched", "shared_calls"):
        d = json.loads((res / f"families_{arm}_s1.json").read_text())
        null = d["null"]["by_point"]["gathering"]
        assert null["contigs_with_any_family"] == 0, arm
        assert null["contigs_with_a_viral_role"] == 0, arm
        assert d["null_census"]["dropped_identical"] == 0, arm
    weak = json.loads((res / "families_hapax_only_weak_s1.json").read_text())
    neg = json.loads((res / "families_negative_matched_s1.json").read_text())
    assert weak["real"]["by_point"]["gathering"]["contigs_with_a_viral_role"] > 0
    assert neg["real"]["by_point"]["gathering"]["contigs_with_a_viral_role"] == 0


def test_shuffle_arm_is_imported_not_reimplemented():
    """CLAUDE.md's tripwire, applied to this module: no local shuffle.

    The same dinucleotide-shuffle bug shipped twice in two days in this repo. This module
    must reach the shared one and nothing else.
    """
    src = (ROOT / "experiments" / "tool_adjudication.py").read_text()
    assert "shuffle_control.shuffle_arm" in src
    assert "def dinuc_shuffle" not in src and "def _shuffle" not in src
    import shuffle_control
    arm = shuffle_control.shuffle_arm({"a": "ACGTACGTACGTTTGCA"}, random.Random(1))
    assert set(arm["census"]) >= {"offered", "shuffled", "dropped_identical"}
