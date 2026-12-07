"""The additive RNA-scoped call set: control C6 of `experiments/rna_all.json`.

The declaration's C6 is one sentence - "if anything is wired, a test asserts the existing
call set is byte-identical with the new output enabled and disabled" - and it is the only
thing standing between an additive output and a mode. The scope keeps 34.64% of this
sample's shipped calls, so an accidental filter on the primary output deletes two thirds of
a run's results and every downstream number in `results/prod_SRR34217566/` with it.

The cases below use a toy taxonomy and a toy catalogue, so each answer is known before it
runs; they are about the WIRING, which is what the measurement cannot check.
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))

import rna_only_scope as ros  # noqa: E402
import viral_calls  # noqa: E402

#: Viruses -> Riboviria -> Orthornavirae, plus a DNA clade. Written out rather than loaded.
PARENT = {1: 1, 10239: 1, ros.RIBOVIRIA: 10239, ros.ORTHORNAVIRAE: ros.RIBOVIRIA,
          777: ros.RIBOVIRIA, 555: ros.ORTHORNAVIRAE, 444: 10239}
CATALOG = {"RNA_1": 555, "RT_1": 777, "DNA_1": 444, "DNA_2": 444}
# The 99% resolved floor is a SHARE over distinct subjects, so a toy with one unresolved
# subject in four is below it by construction. The pad is named rather than silent: these
# are resolved DNA subjects whose only job is to put the share above the floor, which is
# the same floor a real run needs and is not lowered for the test.
PAD = {f"DNA_pad_{i}": 444 for i in range(200)}
CATALOG_PADDED = {**CATALOG, **PAD}

ROWS = [
    {"contig": "c1", "subject": "RNA_1", "index": "viral", "bitscore": 120.0},
    {"contig": "c2", "subject": "DNA_1", "index": "viral", "bitscore": 99.0},
    {"contig": "c3", "subject": "RT_1", "index": "viral", "bitscore": 80.0},
] + [{"contig": f"p{i}", "subject": f"DNA_pad_{i}", "index": "viral", "bitscore": 60.0}
     for i in range(200)]
#: One more call whose subject is in no catalogue. `unresolved` is a class, not a default.
GHOST = {"contig": "cg", "subject": "GHOST", "index": "viral", "bitscore": 70.0}


@pytest.fixture()
def scope_dir(tmp_path):
    d = tmp_path / "rna_scope"
    d.mkdir()
    (d / "catalog.tsv").write_text(
        "".join(f"{a}\t{t}\torganism\t1000\n" for a, t in CATALOG_PADDED.items()))
    # nodes.dmp's own format, because `read_taxonomy` parses that and not a dict. The
    # real reader refuses a dump below 100,000 nodes - a truncated taxdump labels most
    # subjects unresolved - so the tests below patch the READER rather than lowering the
    # floor, and the test at the bottom asserts the floor still bites.
    (d / "nodes.dmp").write_text(
        "".join(f"{t}\t|\t{p}\t|\tno rank\t|\n" for t, p in PARENT.items()))
    return d


def _labels(d):
    return ros.labels_for_dir(d, {r["subject"] for r in ROWS})


def test_the_primary_call_set_is_byte_identical_with_the_scope_on_and_off(
        scope_dir, tmp_path, monkeypatch):
    monkeypatch.setattr(ros, "read_taxonomy", lambda p: PARENT)
    off = tmp_path / "off.tsv"
    viral_calls.write_calls(off, ROWS)
    kept, census = ros.scoped_call_set(ROWS, scope_dir, "orthornavirae")
    on = tmp_path / "on.tsv"
    viral_calls.write_calls(on, ROWS)
    assert on.read_bytes() == off.read_bytes()
    # And the list itself was not filtered in place, which is the defect this guards.
    assert len(ROWS) == 203
    assert census["calls_asked"] == 203


def test_the_scoped_set_is_a_subset_in_the_same_order(scope_dir, monkeypatch):
    monkeypatch.setattr(ros, "read_taxonomy", lambda p: PARENT)
    kept, _ = ros.scoped_call_set(ROWS, scope_dir, "orthornavirae")
    assert [r["contig"] for r in kept] == ["c1"]
    assert all(r in ROWS for r in kept)


def test_the_realm_variant_keeps_a_reverse_transcribing_call_the_kingdom_drops(
        scope_dir, monkeypatch):
    monkeypatch.setattr(ros, "read_taxonomy", lambda p: PARENT)
    k_kingdom, _ = ros.scoped_call_set(ROWS, scope_dir, "orthornavirae")
    k_realm, _ = ros.scoped_call_set(ROWS, scope_dir, "riboviria")
    assert [r["contig"] for r in k_kingdom] == ["c1"]
    assert [r["contig"] for r in k_realm] == ["c1", "c3"]


def test_an_unresolved_subject_is_dropped_and_counted(scope_dir, monkeypatch):
    monkeypatch.setattr(ros, "read_taxonomy", lambda p: PARENT)
    kept, census = ros.scoped_call_set(ROWS + [GHOST], scope_dir, "orthornavirae")
    assert "GHOST" not in {r["subject"] for r in kept}
    # Counted, not silent: an empty scoped file and a table that resolved nothing look
    # identical without this census.
    assert census["by_class"]["unresolved"] == 1
    assert census["by_class"] == {"rna": 1, "dna": 201, "reverse_transcribing": 1,
                                  "unresolved": 1}


def test_a_scope_directory_missing_either_file_is_refused(tmp_path):
    d = tmp_path / "half"
    d.mkdir()
    (d / "catalog.tsv").write_text("RNA_1\t555\torganism\t1000\n")
    with pytest.raises(ros.Disagrees) as e:
        ros.labels_for_dir(d, {"RNA_1"})
    assert "nodes.dmp" in str(e.value)
    d2 = tmp_path / "none"
    d2.mkdir()
    with pytest.raises(ros.Disagrees):
        ros.labels_for_dir(d2, {"RNA_1"})


def test_the_census_says_so_when_the_scope_did_not_run():
    # The `witness` / `mobile_gate` / `nonviral_control` convention: a run without the
    # directory and a run whose RNA output was empty must be distinguishable.
    src = (ROOT / "experiments/classify_contigs.py").read_text()
    assert "--rna-scope-dir was not passed" in src
    assert '"rna_scope": rna_scope_census' in src


def test_the_config_key_reaches_the_stage_as_a_flag(tmp_path):
    from hapax.config import Config
    import hapax.prepare as prepare
    cfg = Config.__new__(Config)
    cfg.databases = {}
    assert prepare._scope_args(cfg) == []
    cfg.databases = {"rna_scope": str(tmp_path)}
    assert prepare._scope_args(cfg) == ["--rna-scope-dir", Path(tmp_path)]


def test_the_stage_accepts_the_flag_and_the_variant_is_closed():
    out = subprocess.run([sys.executable, "-I",
                          str(ROOT / "experiments/classify_contigs.py"), "--help"],
                         capture_output=True, text=True, timeout=120)
    assert "--rna-scope-dir" in out.stdout
    assert "--rna-scope-variant" in out.stdout
    # A free-text variant would make the kingdom boundary a typo away from the realm.
    assert "orthornavirae" in out.stdout and "riboviria" in out.stdout


def test_a_truncated_taxdump_is_refused_rather_than_labelling_everything_unresolved(
        scope_dir):
    # No monkeypatch here: this is the floor itself. A truncated dump resolves almost
    # nothing, the scope keeps almost nothing, and the scoped output reads as a clean
    # empty file. Same failure class as the catalogue that resolves nothing.
    with pytest.raises(ros.Disagrees) as e:
        ros.labels_for_dir(scope_dir, {"RNA_1"})
    assert "not a taxdump" in str(e.value)


def test_the_helper_refuses_before_it_reads_anything(tmp_path):
    # The order matters: a missing file must be named as missing, not as "0 nodes".
    (tmp_path / "nodes.dmp").write_text("1\t|\t1\t|\n")
    with pytest.raises(ros.Disagrees) as e:
        ros.labels_for_dir(tmp_path, {"RNA_1"})
    assert "catalog.tsv" in str(e.value)
