"""The contig-identification stage consults every protein index it was given, or refuses.

WHY THESE TESTS EXIST. `results/prod_SRR34217566/run_s1/contig_identification.json`
records `protein_dbs: ["viral"]` from a run whose config declared viral AND Swiss-Prot,
and that one word defines the 24,442-contig pile tiers 2 and 3 are entirely about. Two
separate defects put it there, one on each side of the call:

  1. `prepare.split` passed `cfg.database("protein")` -- ONE index -- while the read-level
     cascade was given the declared pair. Swiss-Prot was fetched, declared in
     `[databases]`, and never handed to the stage that defines the pile.
  2. `classify_contigs.py` then did `if not db.exists(): continue`, so even the correct
     pair would have been reduced to whichever half happened to be on disk, with the
     stage reporting success and `protein_dbs` recording what existed rather than what was
     asked for. That is `loud.py`'s rule 1 in the one stage that had no preflight.

Both are the same family as the trim: a value that decides WHAT IS MEASURED, resolved
quietly. So the tests here assert the two halves separately -- the pair reaches the stage,
and the stage refuses an index it cannot open -- because fixing either one alone leaves a
run that still silently measures against the wrong indexes.
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))

from hapax.config import load
from hapax.prepare import _protein_indexes

BASE = """
[run]
seed = 1
seeds = 1

[inputs]
label = "fixture"
"""


def _cfg(tmp_path, extra):
    p = tmp_path / "run.toml"
    p.write_text(BASE + extra)
    return load(p)


def test_both_protein_tiers_reach_the_contig_stage_in_order(tmp_path):
    """Viral then Swiss-Prot, the same ordered pair the read cascade is given.

    The order is part of the answer rather than an implementation detail: the first tier
    is the one that answers "like what" with a name, and the removal evidence records
    which index produced the nearest relative.
    """
    cfg = _cfg(tmp_path, '[databases]\nsprot = "/b/sprot.dmnd"\n'
                         'protein = "/a/viral.dmnd"\n')
    assert [str(p) for p in _protein_indexes(cfg)] == ["/a/viral.dmnd", "/b/sprot.dmnd"]


def test_a_config_naming_one_protein_index_runs_with_one(tmp_path):
    """A one-index run is legitimate and says so in its manifest; it is the SILENT
    reduction from two to one that is the bug."""
    cfg = _cfg(tmp_path, '[databases]\nprotein = "/a/viral.dmnd"\n')
    assert [str(p) for p in _protein_indexes(cfg)] == ["/a/viral.dmnd"]


def test_the_contig_stage_refuses_a_declared_index_it_cannot_open(tmp_path):
    """The replaced line, as a refusal.

    Run as a subprocess because the refusal is an exit status, which is what a caller
    sees: `loud.EXIT_PREFLIGHT` (2), distinct from a stage that broke while running.
    """
    import loud

    present = tmp_path / "viral.dmnd"
    present.write_bytes(b"not a real index, but it is on disk")
    proc = subprocess.run(
        [sys.executable, "-I", str(ROOT / "experiments/classify_contigs.py"),
         "--preflight",
         "--contigs", str(present), "--k2-db", str(tmp_path / "k2.d"),
         "--classify-bin", str(present), "--diamond-bin", str(present),
         "--silva-mmi", str(present),
         "--dmnd", str(present), str(tmp_path / "sprot.dmnd"),
         "--work", str(tmp_path / "wk"), "--out", str(tmp_path / "out")],
        capture_output=True, text=True)
    assert proc.returncode == loud.EXIT_PREFLIGHT, proc.stdout + proc.stderr
    assert "sprot.dmnd" in proc.stderr
    assert "REFUSING TO START" in proc.stderr


def test_the_contig_stage_names_every_problem_at_once(tmp_path):
    """One refusal listing all of them, not the first one found an hour in."""
    import loud

    proc = subprocess.run(
        [sys.executable, "-I", str(ROOT / "experiments/classify_contigs.py"),
         "--preflight",
         "--contigs", str(tmp_path / "absent.fa"), "--k2-db", str(tmp_path / "k2.d"),
         "--classify-bin", str(tmp_path / "classify"),
         "--diamond-bin", str(tmp_path / "diamond"),
         "--silva-mmi", str(tmp_path / "silva.mmi"),
         "--dmnd", str(tmp_path / "viral.dmnd"), str(tmp_path / "sprot.dmnd"),
         "--work", str(tmp_path / "wk"), "--out", str(tmp_path / "out")],
        capture_output=True, text=True)
    assert proc.returncode == loud.EXIT_PREFLIGHT
    for expected in ("absent.fa", "viral.dmnd", "sprot.dmnd", "silva.mmi"):
        assert expected in proc.stderr, f"{expected} missing from the refusal"


def test_no_code_path_skips_a_declared_protein_index():
    """A tripwire on the line itself.

    The fix is one deletion and it would be re-typed by anyone adding a third index, so
    the shape is asserted rather than only its effect -- the same reason a tripwire test
    guards against a new dinucleotide shuffle.
    """
    src = (ROOT / "experiments/classify_contigs.py").read_text()
    assert "if not db.exists():\n            continue" not in src
    assert "for d in args.dmnd if d.exists()" not in src, (
        "`protein_dbs` must record what was asked for and consulted, not what happened "
        "to be on disk: the two differing silently is what this file is about")
