"""Synthetic cases with known answers for the grown DNA/RNA arm.

Run with `python3 -m pytest tests/test_dna_arm.py`. Pure Python, no external tools, no
network, under a second.

WHY THIS FILE EXISTS. Three defects in `experiments/dna_arm.py` and
`experiments/dna_arm_tables.py` survived every arm being run, because the arms exercise
`build` and `tiers` and the defects were all in `report`:

1. **`main()` was called in the middle of the module**, so the twelve functions defined
   below that line - the score curves, the gene census, the genome-level cue, the region
   contest - did not exist when `report` ran. Nothing raised until the report was asked
   for, which was after every measurement had been taken. `test_entrypoint_is_last`
   checks it by parsing the file, not by running it, so it fails even if `report` is
   never called.
2. **A rung a tool was never handed printed 0.0%.** VirSorter2 gets a three-rung subset
   for cost, so its row read 95.0 / 0.0 / 0.0 / 63.5 / 0.0 / 0.0: the shape of a tool
   that collapses either side of the operating point rather than one that was not asked.
   Same rule as the repo's "record no significant hits as an explicit census".
3. **The report read the OOM-degraded `-s 7.5` directories**, whose
   `marker-classification` never ran. That one is a path, not logic, so it is checked by
   `test_report_runner_does_not_read_stale`.

The answers below are known in advance by construction, which is the point: checking a
metric against its own output on real data proves nothing.
"""
from __future__ import annotations

import ast
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))

import dna_arm  # noqa: E402
import dna_arm_tables  # noqa: E402

HITS_COLUMNS = ["qseqid", "sseqid", "pident", "length", "mismatch", "gapopen", "qstart",
                "qend", "sstart", "send", "evalue", "bitscore", "qlen", "slen"]


def hit(q, s, bits, qstart=1, qend=100, qlen=1000, pident=50.0):
    """One DIAMOND blastx row in the shared outfmt's column order."""
    return "\t".join(str(x) for x in [
        q, s, pident, (qend - qstart + 1) // 3, 0, 0, qstart, qend, 1, 30, "1e-10",
        bits, qlen, 300])


def write_hits(tmp_path, rows, name="hits.tsv"):
    p = tmp_path / name
    p.write_text("".join(r + "\n" for r in rows))
    return p


def row(name, rate, arm="ladder"):
    return {"name": name, "rate": str(rate), "arm": arm}


# ---------------------------------------------------------------- defect 1, by parsing

def test_entrypoint_is_last():
    """`if __name__ == "__main__"` must be the module's final statement.

    A call to main() anywhere above a function definition means that function does not
    exist when main runs, and the import-time failure is a NameError raised halfway
    through a subcommand rather than at import.
    """
    for mod in ("dna_arm.py", "dna_arm_tables.py", "dna_panel_fetch.py"):
        tree = ast.parse((ROOT / "experiments" / mod).read_text())
        guards = [i for i, node in enumerate(tree.body)
                  if isinstance(node, ast.If)
                  and ast.unparse(node.test).replace('"', "'") == "__name__ == '__main__'"]
        assert guards, f"{mod} has no __main__ guard"
        assert guards == [len(tree.body) - 1], (
            f"{mod} calls main() at statement {guards[0]} of {len(tree.body)}; every "
            f"definition after it is missing when main runs")


# ---------------------------------------------------------- defect 2, not asked vs zero

def test_not_asked_rung_is_not_zero():
    lad = {"r00": {"percent": 95.0}, "r20": {"percent": 63.5},
           "shuffled": {"percent": 0.0}}
    rungs = ["r00", "r05", "r20", "r40"]
    asked = dna_arm_tables.ladder_row("vs2", lad, None, rungs, not_asked=("r05", "r40"))
    assert "| n/a |" in asked
    assert asked.count("n/a") == 2
    assert "95.0%" in asked and "63.5%" in asked
    # and with nothing declared unasked, a missing rung is still not a zero
    plain = dna_arm_tables.ladder_row("vs2", lad, None, rungs)
    assert "0.0%" in plain  # the shuffled rung, which WAS asked
    assert plain.count("—") == 2


def test_not_asked_split_row_says_so():
    out = dna_arm_tables.split_row("vs2", {"r20": {"percent": 1.0}}, "r20", None,
                                   not_asked=("r20",))
    assert out.count("n/a") == 5 and "1.0%" not in out


def test_rung_of_spells_rungs_the_same_way_as_the_shared_module():
    assert dna_arm.rung_of(row("x", 0.0)) == "r00"
    assert dna_arm.rung_of(row("x", 0.05)) == "r05"
    assert dna_arm.rung_of(row("x", 0.2)) == "r20"
    assert dna_arm.rung_of(row("x", 0.4)) == "r40"
    assert dna_arm.rung_of(row("x", 0.2, arm="shuffled")) == "shuffled"


# ------------------------------------------------------------------ defect 3, by path

def test_report_runner_does_not_read_stale():
    """No label may point at the OOM-degraded -s 7.5 directories."""
    text = (ROOT / "experiments" / "dna_arm_report.sh").read_text()
    for tool_line in [l for l in text.splitlines() if l.strip().startswith("--tool ")]:
        assert "gn_s75_" not in tool_line and "gn_s75relax_" not in tool_line, tool_line
        assert "/stale/" not in tool_line, tool_line


# ------------------------------------------------------------------ the length control

def test_length_matched_keeps_only_the_short_genomes():
    meta = dna_arm.panel_meta()
    short = [a for a, m in meta.items() if m["length_nt"] <= dna_arm.LENGTH_MATCHED_MAX_NT]
    long_ = [a for a, m in meta.items() if m["length_nt"] > dna_arm.LENGTH_MATCHED_MAX_NT]
    assert short and long_, "the control is vacuous unless the panel spans the cut"
    rows = ([row(f"{a}__r20__s1", 0.2) for a in short]
            + [row(f"{a}__r20__s1", 0.2) for a in long_])
    kept = dna_arm.length_matched_rows(rows)
    assert len(kept) == len(short)
    assert all(dna_arm.genome_of(r["name"]) in set(short) for r in kept)


def test_length_matched_control_spans_both_types():
    """A length-matched DNA-against-RNA split needs genomes of both types under the cut."""
    meta, types = dna_arm.panel_meta(), dna_arm.panel_types()
    under = [a for a, m in meta.items() if m["length_nt"] <= dna_arm.LENGTH_MATCHED_MAX_NT]
    assert sum(1 for a in under if types[a] == "DNA") >= 3
    assert sum(1 for a in under if types[a] == "RNA") >= 3


# ------------------------------------------------------------------- the panel itself

def test_every_panel_genome_is_typed_and_sized():
    meta, types = dna_arm.panel_meta(), dna_arm.panel_types()
    assert len(meta) == 40 and set(meta) == set(types)
    assert sum(1 for t in types.values() if t == "DNA") == 20
    assert sum(1 for t in types.values() if t == "RNA") == 20
    assert all(m["length_nt"] > 0 for m in meta.values())


def test_panel_declaration_records_how_each_type_was_established():
    decl = json.loads((ROOT / "experiments" / "dna_panel.json").read_text())
    assert "basis" in decl and "LOCUS" in json.dumps(decl["basis"])
    for acc, m in decl["genomes"].items():
        assert m["locus_molecule"], acc
        assert (m["type"] == "DNA") == ("DNA" in m["locus_molecule"].upper()), acc


# ------------------------------------------------------------------ the genome cue

def test_genome_level_cues_separate_one_strong_hit_from_two_weak_ones(tmp_path):
    """Built so the answer is known: `one` passes `best` only, `two` passes all three.

    The r20 sequence has a single 200-bit HSP covering 30 nt of 1,000: above every
    declared floor, one subject, 3% coverage - so it passes `best` and fails both
    genome-level rules everywhere. The shuffled sequence has two 35-bit HSPs on distinct
    subjects covering 300 nt: two subjects and 30% coverage, which fires both rules at
    the 20 and 30 floors and neither at 40 and 50. The cue's cost is therefore paid in
    the null and its only reach is below the production floor, which is the arm's answer
    in miniature.
    """
    rows = [row("NC_001422.1__r20__s1", 0.2), row("NC_001422.1___s1", 0.2, "shuffled")]
    hits = write_hits(tmp_path, [
        hit("NC_001422.1__r20__s1", "P1", 200, qstart=1, qend=30, qlen=1000),
        hit("NC_001422.1___s1", "Q1", 35, qstart=1, qend=150, qlen=1000),
        hit("NC_001422.1___s1", "Q2", 35, qstart=151, qend=300, qlen=1000),
    ])
    cues = dna_arm.genome_level_cues(hits, rows, "r20")
    by = {(c["rule"], c["floor_bitscore"]): c for c in cues}
    assert by[("best", 50.0)]["r20_percent"] == 100.0
    # the strong single hit fails both genome-level rules at every floor
    for floor in dna_arm.CUE_FLOORS:
        assert by[("subjects2", floor)]["r20_percent"] == 0.0
        assert by[("coverage", floor)]["r20_percent"] == 0.0
    # and the two weak hits fire the genome-level rules in the NULL, which is the point:
    # the cue's cost is paid on sequence carrying no information
    assert by[("subjects2", 20.0)]["shuffled_percent"] == 100.0
    assert by[("coverage", 20.0)]["shuffled_percent"] == 100.0
    assert by[("subjects2", 40.0)]["shuffled_percent"] == 0.0
    assert by[("subjects2", 50.0)]["shuffled_percent"] == 0.0


# ------------------------------------------------------------------- the score curve

def test_score_curve_is_monotone_and_counts_an_unscored_sequence_as_uncalled(tmp_path):
    rows = [row("NC_001422.1__r20__s1", 0.2), row("NC_005856.1__r20__s1", 0.2),
            row("NC_001422.1___s1", 0.2, "shuffled")]
    # one sequence scored 0.9, one scored 0.1, one never scored at all
    scores = {"NC_001422.1__r20__s1": 0.9, "NC_005856.1__r20__s1": 0.1}
    curve = dna_arm.score_curve(scores, rows, {}, [], (0.0, 0.5, 1.0), rung="r20")
    got = {c["threshold"]: c["r20_percent"] for c in curve}
    assert got[0.0] == 100.0, "both scored sequences pass a zero floor"
    assert got[0.5] == 50.0
    assert got[1.0] == 0.0
    assert got[0.0] >= got[0.5] >= got[1.0]


def test_score_curve_unscored_sequence_never_counts_as_called(tmp_path):
    rows = [row("NC_001422.1__r20__s1", 0.2), row("NC_005856.1__r20__s1", 0.2)]
    curve = dna_arm.score_curve({"NC_001422.1__r20__s1": 1.0}, rows, {}, [],
                                (0.0,), rung="r20")
    assert curve[0]["r20_percent"] == 50.0, (
        "a sequence the tool declined is absent from `scores` and must read as not "
        "called, not as missing from the denominator")


# ------------------------------------------------------- the tiers must remove something

def test_tier_removed_raises_when_it_removes_nothing(tmp_path):
    index = tmp_path / "index.faa"
    index.write_text(">A\nMKV\n>B\nMKW\n")
    hits = write_hits(tmp_path, [hit("panelprot", "A", 100, pident=20.0)])
    out = tmp_path / "out.faa"
    with pytest.raises(SystemExit):
        dna_arm.tier_removed(index, hits, 90.0, out)


def test_tier_removed_drops_exactly_the_subjects_above_the_threshold(tmp_path):
    index = tmp_path / "index.faa"
    index.write_text(">A\nMKV\n>B\nMKW\n>C\nMKY\n")
    hits = write_hits(tmp_path, [
        hit("panelprot", "A", 100, pident=95.0),
        hit("panelprot", "B", 100, pident=60.0),
    ])
    out = tmp_path / "out.faa"
    stats = dna_arm.tier_removed(index, hits, 90.0, out)
    kept = [l[1:] for l in out.read_text().splitlines() if l.startswith(">")]
    assert kept == ["B", "C"] and stats["dropped"] == 1
    out2 = tmp_path / "out2.faa"
    dna_arm.tier_removed(index, hits, 50.0, out2)
    kept2 = [l[1:] for l in out2.read_text().splitlines() if l.startswith(">")]
    assert kept2 == ["C"], "a lower tier must be a strict superset of a higher one"


# ------------------------------------- the refusal census must contain the calls

def test_virsorter2_scored_set_contains_its_own_calls(tmp_path):
    """A rate cannot exceed 100%, and this parser's could.

    VirSorter2 admits a sequence with fewer than two genes if it carries a hallmark, and
    that channel does not pass through featurisation, so `final-viral-score.tsv` holds
    sequences `iter-0/all.pdg.gff.ftr` does not. Taking the feature table alone as the
    "scored" denominator made the DNA arm's sensitive background arm read 141 calls out
    of 137 scored. The synthetic case below is that shape in miniature: two featurised
    sequences, one of which is called, plus one called sequence that was never
    featurised.
    """
    import opensource_bench_report as obr
    (tmp_path / "iter-0").mkdir()
    (tmp_path / "iter-0/all.pdg.gff.ftr").write_text(
        "seqname\tx\nfeat_and_called||full\t1\nfeat_only\t1\n")
    (tmp_path / "final-viral-score.tsv").write_text(
        "seqname\tmax_score\nfeat_and_called||full\t0.9\nhallmark_only||full\t0.8\n")
    parsed = obr.PARSERS["virsorter2"](tmp_path)
    assert parsed["calls"] == {"feat_and_called", "hallmark_only"}
    assert parsed["calls"] <= parsed["scored"], (
        "a called sequence was scored by some route, so the denominator must contain it")
    assert parsed["scored"] == {"feat_and_called", "feat_only", "hallmark_only"}
    assert parsed["featurised"] == 2
    assert parsed["called_without_being_featurised"] == ["hallmark_only"]
    assert len(parsed["calls"]) / len(parsed["scored"]) <= 1.0


def test_virsorter2_scored_is_unknown_without_the_feature_table(tmp_path):
    """Absent, not filled in from the calls: unknown and zero are different."""
    import opensource_bench_report as obr
    (tmp_path / "final-viral-score.tsv").write_text("seqname\tmax_score\na||full\t0.9\n")
    parsed = obr.PARSERS["virsorter2"](tmp_path)
    assert parsed["scored"] is None
    assert "featurised" not in parsed
